//! Host-connected, sample-derived DNA evidence for guarded HiFi reads.
use anyhow::{ensure, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};
use std::ops::Range;
use std::path::Path;

use crate::kmer::CanonicalKmers;
use crate::recruit;

const K: usize = 31;
const FOREIGN_PADDING: usize = 250;
const MAX_HIT_GAP: usize = 160;
const MIN_OVERLAP: usize = 4_000;
// Match the minimum span of the native HiFi MTPT bridge's mitochondrial anchor.
const MIN_FLANK: usize = 1_000;
const SAMPLE_MASK: u64 = 15;
const ONT_K: usize = 21;
const ONT_MAX_HIT_GAP: usize = 192;
const ONT_MIN_OVERLAP: usize = 3_000;
const ONT_MIN_FLANK_RUNS: usize = 512;

#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(super) enum Mode {
    #[default]
    Hifi,
    Ont,
}

type Roots = FxHashMap<Vec<u8>, String>;

#[derive(Clone, Copy)]
struct Word {
    start: usize,
    key: u64,
}

fn sample_key(key: u64, mask: u64) -> bool {
    let hash = (key ^ (key >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    let hash = (hash ^ (hash >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    (hash ^ (hash >> 31)) & mask == 0
}

fn sketch(seq: &[u8]) -> Vec<Word> {
    CanonicalKmers::new(seq, K)
        .filter(|&(_, key)| sample_key(key, SAMPLE_MASK))
        .map(|(start, key)| Word { start, key })
        .collect()
}

fn sketch_hpc(compressed: &[u8]) -> Vec<Word> {
    CanonicalKmers::new(compressed, ONT_K)
        .filter(|&(_, key)| sample_key(key, 7))
        .map(|(start, key)| Word { start, key })
        .collect()
}

#[derive(Default)]
struct Support {
    last_read: usize,
    independent_reads: u8,
}

#[derive(Debug, Clone, Copy, Serialize)]
pub(super) struct Block {
    pub(super) interval: [usize; 2],
    pub(super) solid_words: usize,
    pub(super) sampled_words: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) hpc_interval: Option<[usize; 2]>,
}

impl Block {
    fn span(self) -> usize {
        self.interval[1] - self.interval[0]
    }
}

struct PoolRead {
    words: Vec<Word>,
    linked: bool,
}

#[derive(Default)]
pub(super) struct Backbone {
    index: FxHashMap<u64, Support>,
    mode: Mode,
    pub(super) root_reads: usize,
    pub(super) linked_reads: usize,
}

impl Backbone {
    fn add(&mut self, words: &[Word], read: usize) {
        for word in words {
            let count = self.index.entry(word.key).or_default();
            if count.independent_reads < 2 && count.last_read != read {
                count.last_read = read;
                count.independent_reads += 1;
            }
        }
    }

    fn strongest(&self, words: &[Word], region: Range<usize>) -> Option<Block> {
        let (k, gap) = match self.mode {
            Mode::Hifi => (K, MAX_HIT_GAP),
            Mode::Ont => (ONT_K, ONT_MAX_HIT_GAP),
        };
        let low = words.partition_point(|word| word.start < region.start);
        let high = words.partition_point(|word| word.start + k <= region.end);
        let mut block_start = 0;
        let mut previous = None::<usize>;
        let mut solid = 0;
        let mut best = None;
        for (offset, word) in words.get(low..high).unwrap_or_default().iter().enumerate() {
            if !self.index.get(&word.key).is_some_and(|count| count.independent_reads >= 2) {
                continue;
            }
            if previous.map_or(true, |start| word.start - start > gap) {
                block_start = offset;
                solid = 0;
            }
            previous = Some(word.start);
            solid += 1;
            let start = words[low + block_start].start;
            let width = word.start + k - start;
            let sampled = offset - block_start + 1;
            // Most of the sampled words in the block must be solid, with enough
            // absolute hits that an unusually sparse block cannot certify a flank.
            let enough = match self.mode {
                Mode::Hifi => solid * 4 >= sampled * 3 && solid * 32 >= width,
                Mode::Ont => solid * 3 >= sampled && solid * 32 >= width,
            };
            if enough && best.map_or(true, |b: Block| width > b.span()) {
                best = Some(Block { interval: [start, word.start + k],
                    solid_words: solid, sampled_words: sampled, hpc_interval: None });
            }
        }
        best
    }

    pub(super) fn from_pools(
        roots: &Roots, pool: &Path, partial: &Path, mode: Mode, excluded: impl Fn(&[u8]) -> bool,
    ) -> Result<Self> {
        let mut evidence = Self { mode, ..Self::default() };
        if roots.is_empty() {
            return Ok(evidence);
        }
        let mut seen = FxHashSet::default();
        let mut reads = Vec::new();
        let mut root_changed = false;
        let mut invalid_compression = None;
        for path in [pool, partial] {
            recruit::for_each_rec(path, |rec| {
                if excluded(&rec.id) || !seen.insert(rec.id.clone()) {
                    return;
                }
                let linked = roots.get(&rec.id).is_some_and(|sha| {
                    let matches = crate::ovseed_recruit::fingerprint(&rec.seq) == *sha;
                    root_changed |= !matches;
                    matches
                });
                let words = match mode {
                    Mode::Hifi => sketch(&rec.seq),
                    Mode::Ont => match crate::hpc::compress(&rec.seq) {
                        Ok((compressed, _)) => sketch_hpc(&compressed),
                        Err(err) => { invalid_compression = Some(err); return; }
                    },
                };
                if linked {
                    evidence.add(&words, reads.len() + 1);
                    evidence.root_reads += 1;
                }
                reads.push(PoolRead { words, linked });
            })?;
        }
        if let Some(err) = invalid_compression { return Err(err); }
        ensure!(!root_changed, "host backbone root sequence differs from its guarded original");
        evidence.extend(&mut reads);
        Ok(evidence)
    }

    fn extend(&mut self, reads: &mut [PoolRead]) {
        if self.root_reads == 0 {
            return;
        }
        // Promote a wave only after measuring every candidate against the preceding
        // backbone. No guarded read can support itself or another guarded read.
        let min_overlap = match self.mode { Mode::Hifi => MIN_OVERLAP, Mode::Ont => ONT_MIN_OVERLAP };
        loop {
            let next: Vec<_> = reads.par_iter().enumerate().filter_map(|(id, read)| {
                (!read.linked && self.strongest(&read.words, 0..usize::MAX)
                    .is_some_and(|b| b.span() >= min_overlap)).then_some(id)
            }).collect();
            if next.is_empty() {
                return;
            }
            for id in next {
                reads[id].linked = true;
                self.add(&reads[id].words, id + 1);
                self.linked_reads += 1;
            }
        }
    }

    pub(super) fn evaluate(&self, seq: &[u8], foreign: &[[usize; 2]]) -> Assessment {
        let flanks = unmasked_flanks(seq.len(), foreign);
        if flanks.is_empty() {
            return Assessment { decision: "no_unmasked_flank", strongest: None };
        }
        if self.root_reads == 0 {
            return Assessment { decision: "no_host_backbone_roots", strongest: None };
        }
        let strongest = match self.mode {
            Mode::Hifi => {
                let words = sketch(seq);
                flanks.into_iter().filter_map(|range| self.strongest(&words, range))
                    .max_by_key(|block| block.span())
            }
            Mode::Ont => {
                let Ok((compressed, runs)) = crate::hpc::compress(seq) else {
                    return Assessment { decision: "invalid_homopolymer_coordinates", strongest: None };
                };
                let words = sketch_hpc(&compressed);
                // Boundaries in raw bases, including the final one-past-end. A
                // run that straddles a masked foreign interval stays masked.
                let ends: Vec<_> = std::iter::once(0).chain(runs.into_iter().scan(0usize, |sum, length| {
                    *sum += length as usize;
                    Some(*sum)
                })).collect();
                flanks.into_iter().filter_map(|range| {
                    let low = ends.partition_point(|&bp| bp < range.start);
                    let high = ends.partition_point(|&bp| bp <= range.end).saturating_sub(1);
                    let mut result = self.strongest(&words, low..high)?;
                    result.hpc_interval = Some(result.interval);
                    result.interval = result.interval.map(|coordinate| ends[coordinate]);
                    Some(result)
                }).max_by_key(|block| (qualifies(*block), block.span()))
            }
        };
        let decision = if strongest.is_some_and(qualifies) {
            "admitted_after_baiting"
        } else {
            "insufficient_linked_host_kmers"
        };
        Assessment { decision, strongest }
    }
}

fn qualifies(block: Block) -> bool {
    block.span() >= MIN_FLANK
        && block.hpc_interval.is_none_or(|[start, end]| end - start >= ONT_MIN_FLANK_RUNS)
}

fn unmasked_flanks(len: usize, foreign: &[[usize; 2]]) -> Vec<Range<usize>> {
    let mut masked: Vec<_> = foreign.iter().filter(|&&[start, end]| start < len && start < end)
        .map(|&[start, end]| (start.saturating_sub(FOREIGN_PADDING),
            end.saturating_add(FOREIGN_PADDING).min(len))).collect();
    if masked.is_empty() {
        return Vec::new();
    }
    masked.sort_unstable();
    let mut cursor = 0;
    let mut flanks = Vec::new();
    for (left, right) in masked {
        if left > cursor {
            flanks.push(cursor..left);
        }
        cursor = cursor.max(right);
    }
    if cursor < len {
        flanks.push(cursor..len);
    }
    flanks
}

#[derive(Debug, Clone, Serialize)]
pub(super) struct Assessment {
    pub(super) decision: &'static str,
    pub(super) strongest: Option<Block>,
}

impl Assessment {
    pub(super) fn admitted(&self) -> bool {
        self.decision == "admitted_after_baiting"
    }
}

#[derive(Deserialize)]
pub(super) struct Identity {
    pub(super) read_id_hex: String,
    pub(super) sequence_sha256: String,
    pub(super) quality_sha256: Option<String>,
}

#[derive(Deserialize)]
pub(super) struct Locus {
    pub(super) read_interval: [usize; 2],
}

#[derive(Deserialize)]
pub(super) struct Decision {
    pub(super) original: Identity,
    pub(super) host_mitochondrial_backbone: bool,
    pub(super) excluded_from_primary: bool,
    pub(super) loci: Vec<Locus>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(len: usize, initial: u64) -> Vec<u8> {
        let mut state = initial;
        (0..len).map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state & 3) as usize]
        }).collect()
    }

    #[test]
    fn single_foreign_protein_with_host_flank_is_admitted() {
        let host = dna(8_000, 7);
        let local_ancestry = dna(850, 11);
        let mut existing = Backbone { root_reads: 2, ..Default::default() };
        existing.add(&sketch(&host), 1);
        existing.add(&sketch(&host), 2);
        let query = [&host[..3_000], &local_ancestry, &host[3_000..]].concat();
        let got = existing.evaluate(&query, &[[3_000, 3_850]]);
        assert!(got.admitted());
        let span = got.strongest.unwrap().interval;
        assert!(span[1] <= 2_750 || span[0] >= 4_100);
    }

    #[test]
    fn a_free_foreign_read_sharing_only_the_protein_locus_stays_excluded() {
        let host = dna(8_000, 7);
        let unrelated = dna(8_000, 21);
        let mut existing = Backbone { root_reads: 2, ..Default::default() };
        existing.add(&sketch(&host), 1);
        existing.add(&sketch(&host), 2);
        let query = [&unrelated[..3_000], &host[3_000..5_000], &unrelated[5_000..]].concat();
        assert!(!existing.evaluate(&query, &[[3_000, 5_000]]).admitted());
    }

    #[test]
    fn ont_homopolymer_lengths_change_without_destroying_raw_flank_coordinates() {
        let host = dna(6_000, 7);
        let outside = dna(6_000, 13);
        let mut noisy = Vec::new();
        for (i, &base) in host.iter().enumerate() {
            noisy.push(base);
            if i % 23 == 0 { noisy.push(base); }
        }
        let mut backbone = Backbone { mode: Mode::Ont, root_reads: 2, ..Default::default() };
        let words = sketch_hpc(&crate::hpc::compress(&host).unwrap().0);
        backbone.add(&words, 1);
        assert!(!backbone.evaluate(&noisy, &[[2_100, 3_100]]).admitted());
        backbone.add(&words, 2);
        let got = backbone.evaluate(&noisy, &[[2_100, 3_100]]);
        assert!(got.admitted());
        let block = got.strongest.unwrap();
        assert!(block.interval[1] <= 1_850 || block.interval[0] >= 3_350);
        assert!(block.hpc_interval.is_some());
        let foreign = [&outside[..2_100], &noisy[2_100..3_100], &outside[3_100..]].concat();
        assert!(!backbone.evaluate(&foreign, &[[2_100, 3_100]]).admitted());
    }

    #[test]
    fn overlapping_partials_bridge_to_a_backbone_with_independent_originals() {
        let same_molecule = dna(24_000, 9);
        let prefix = sketch(&same_molecule[..8_000]);
        let suffix = sketch(&same_molecule[3_000..16_000]);
        let mut reads = vec![
            PoolRead { words: prefix.clone(), linked: true },
            PoolRead { words: prefix.clone(), linked: true },
            PoolRead { words: suffix.clone(), linked: false },
            PoolRead { words: suffix, linked: false },
        ];
        let mut existing = Backbone { root_reads: 1, ..Default::default() };
        existing.add(&prefix, 1);
        existing.add(&prefix, 1);
        let candidate = &same_molecule[9_000..];
        assert!(!existing.evaluate(candidate, &[[4_000, 7_000]]).admitted());
        existing.add(&prefix, 2);
        existing.root_reads = 2;
        existing.extend(&mut reads);
        assert_eq!(existing.linked_reads, 2);
        assert!(existing.evaluate(candidate, &[[4_000, 7_000]]).admitted());
    }
}
