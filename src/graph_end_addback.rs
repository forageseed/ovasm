//! One HiFi rescue from the original recruited pools, after plastid assembly.
//! The negative evidence is the delivered plastid molecules, not bait or graph branches.

use crate::evidence::{revcomp, Graph, Oriented};
use crate::kmer::CanonicalKmers;
use crate::recruit::{for_each_rec, read_batches, sample_name, write_rec};
use anyhow::Result;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

const K: usize = 21;
const TIP_BP: usize = crate::tip_rescue::TIP_WINDOW;
const ANCHOR_BP: usize = 1_000;
const MIN_EXTENSION_BP: usize = 200;
const MIN_READS: usize = crate::tip_rescue::MIN_SUPPORT as usize;
// Bridge small HiFi errors; longer interruptions cannot count as one exclusive block.
const MAX_ANCHOR_GAP: usize = 50;
const END_SLOP: usize = 50;
const DIAGONAL_BIN: isize = 64;
const MAX_WORD_PLACEMENTS: usize = 32;
const FINGERPRINT_BP: usize = 250;
const FINGERPRINT_WINDOW: usize = 16;
// Whole records include the anchored flank as well as the missing sequence.
const WHOLE_READ_OVERHEAD: f64 = 2.0;
const MIN_RETAINED_MT_SHARE: f64 = 0.99;

pub(crate) type Words = FxHashSet<u64>;
type Junction = (usize, u64); // oriented graph end, outward word

pub(crate) fn plastid_words(molecules: &[(String, Vec<u8>)]) -> Words {
    let mut words = Words::default();
    for (header, seq) in molecules {
        words.extend(CanonicalKmers::new(seq, K).map(|(_, k)| k));
        if seq.len() >= K && header.split_whitespace().any(|field| field == "circular=true") {
            let seam = [&seq[seq.len() - (K - 1)..], &seq[..K - 1]].concat();
            words.extend(CanonicalKmers::new(&seam, K).map(|(_, k)| k));
        }
    }
    words
}

/// GFA dead ends plus actual endpoints of the solver's unresolved linear paths.
pub(crate) fn ends(g: &Graph, linear_paths: impl IntoIterator<Item = (Oriented, Oriented)>) -> Vec<Oriented> {
    let mut outgoing = vec![[false; 2]; g.seqs.len()];
    for &(from, to) in &g.links {
        outgoing[from.0][usize::from(from.1)] = true;
        outgoing[to.0][usize::from(!to.1)] = true;
    }
    let mut ends = std::collections::BTreeSet::new();
    for (i, directions) in outgoing.into_iter().enumerate() {
        for (j, linked) in directions.into_iter().enumerate() {
            if !linked { ends.insert((i, j != 0)); }
        }
    }
    for (first, last) in linear_paths {
        ends.insert((first.0, !first.1));
        ends.insert(last);
    }
    ends.into_iter().collect()
}

#[derive(Clone, Copy)]
struct Placement { end: usize, pos: usize, strand: bool, exclusive: bool }

struct Tips {
    lengths: Vec<usize>,
    words: FxHashMap<u64, Vec<Placement>>,
}

impl Tips {
    fn new(g: &Graph, open_ends: &[Oriented], plastid: &Words) -> Self {
        let mut tips = Self { lengths: vec![0; open_ends.len()], words: FxHashMap::default() };
        for (end, &(node, forward)) in open_ends.iter().enumerate() {
            let seq = &g.seqs[node];
            let n = seq.len().min(TIP_BP);
            if n < ANCHOR_BP { continue; }
            let reverse;
            let tip = if forward { &seq[seq.len() - n..] } else { reverse = revcomp(&seq[..n]); &reverse };
            if !has_anchor(tip, |k| !plastid.contains(&k)) { continue; }
            tips.lengths[end] = n;
            let mut it = CanonicalKmers::new(tip, K);
            while let Some((pos, key, strand)) = it.next_oriented() {
                let hits = tips.words.entry(key).or_default();
                if hits.len() <= MAX_WORD_PLACEMENTS {
                    hits.push(Placement { end, pos, strand, exclusive: !plastid.contains(&key) });
                }
            }
        }
        tips.words.retain(|_, p| p.len() <= MAX_WORD_PLACEMENTS);
        tips
    }

    fn crossings(&self, seq: &[u8]) -> Vec<Crossing> {
        let mut bands = FxHashMap::<_, Vec<(usize, Placement)>>::default();
        let mut it = CanonicalKmers::new(seq, K);
        while let Some((q, key, strand)) = it.next_oriented() {
            let Some(hits) = self.words.get(&key) else { continue };
            for &p in hits {
                let same = strand == p.strand;
                let q = if same { q } else { seq.len() - q - K };
                let boundary = q + self.lengths[p.end] - p.pos;
                if boundary + MIN_EXTENSION_BP > seq.len() { continue; }
                let d = q as isize - p.pos as isize;
                // Offset bands avoid splitting a placement across a bin boundary.
                for shift in [0, DIAGONAL_BIN / 2] {
                    let band = (d + shift).div_euclid(DIAGONAL_BIN);
                    bands.entry((p.end, same, shift, band)).or_default().push((q, p));
                }
            }
        }
        let mut best = FxHashMap::<(usize, bool), (usize, usize)>::default();
        for ((end, same, _, _), mut hits) in bands {
            if !same { hits.reverse(); }
            let Some(key) = crossing_boundary(&hits, self.lengths[end]) else { continue };
            best.entry((end, same)).and_modify(|x| *x = (*x).max(key)).or_insert(key);
        }
        let mut crossings = Vec::new();
        for ((end, same), (_, boundary)) in best {
            let available = seq.len() - boundary;
            let n = available.min(FINGERPRINT_BP);
            let reverse;
            let outward = if same { &seq[boundary..boundary+n] } else {
                reverse = revcomp(&seq[available-n..available]); &reverse
            };
            let words: Vec<_> = CanonicalKmers::new(outward, K).map(|(_, word)| word).collect();
            let mut keys: Vec<_> = words.windows(FINGERPRINT_WINDOW).step_by(FINGERPRINT_WINDOW / 2)
                .filter_map(|window| window.iter().min().map(|&word| (end, word))).collect();
            keys.sort_unstable();
            keys.dedup();
            if !keys.is_empty() { crossings.push(Crossing { end, extension: available, keys }); }
        }
        crossings.sort_unstable_by_key(|c| c.end);
        crossings
    }
}

// The anchor must span a kilobase in both the read and the oriented tip.
struct Anchor(Option<(usize, usize, usize, usize)>);
impl Anchor {
    fn push(&mut self, q: usize, t: usize, exclusive: bool) -> bool {
        if !exclusive { self.0 = None; return false; }
        let first = match self.0 {
            Some((a, b, last_q, last_t)) if q <= last_q + K + MAX_ANCHOR_GAP
                && t <= last_t + K + MAX_ANCHOR_GAP => (a, b),
            _ => (q, t),
        };
        self.0 = Some((first.0, first.1, q, t));
        q + K - first.0 >= ANCHOR_BP && t + K - first.1 >= ANCHOR_BP
    }
}

fn has_anchor(seq: &[u8], mut exclusive: impl FnMut(u64) -> bool) -> bool {
    let mut anchor = Anchor(None);
    CanonicalKmers::new(seq, K).any(|(i, k)| anchor.push(i, i, exclusive(k)))
}

fn crossing_boundary(hits: &[(usize, Placement)], tip_len: usize) -> Option<(usize, usize)> {
    let mut anchor = Anchor(None);
    let mut supported = false;
    let mut last: Option<(usize, usize)> = None;
    let mut best = None;
    for &(q, p) in hits {
        if let Some((prev_q, prev_t)) = last {
            if q <= prev_q || p.pos <= prev_t { continue; }
            if q > prev_q + K + MAX_ANCHOR_GAP || p.pos > prev_t + K + MAX_ANCHOR_GAP {
                anchor = Anchor(None);
                supported = false;
            }
        }
        last = Some((q, p.pos));
        supported |= anchor.push(q, p.pos, p.exclusive);
        if supported && p.pos + K + END_SLOP >= tip_len {
            best = best.max(Some((p.pos, q + tip_len - p.pos)));
        }
    }
    best
}

struct Crossing { end: usize, extension: usize, keys: Vec<Junction> }
struct Candidate { pool: usize, row: usize, len: usize, crossings: Vec<Crossing> }

#[derive(Debug, Default, Serialize)]
pub(crate) struct Report {
    pub open_ends: usize,
    pub anchored_reads: usize,
    pub supported_reads: usize,
    pub supported_ends: usize,
    pub reads: usize,
    pub bases: u64,
    pub cap_bases: u64,
    pub missing_bp_estimate: usize,
}

fn support(candidates: &[&Candidate]) -> FxHashMap<Junction, usize> {
    let mut counts = FxHashMap::<_, usize>::default();
    for c in candidates {
        let keys: FxHashSet<_> = c.crossings.iter().flat_map(|hit| hit.keys.iter().copied()).collect();
        for k in keys { *counts.entry(k).or_default() += 1; }
    }
    counts
}

fn select<'a>(candidates: &'a [Candidate], depth: f64, recruited_bases: u64, report: &mut Report) -> Vec<&'a Candidate> {
    let all: Vec<_> = candidates.iter().collect();
    let votes = support(&all);
    let carries = |h: &Crossing| h.keys.iter().any(|k| votes[k] >= MIN_READS);
    let mut lengths = vec![Vec::new(); report.open_ends];
    let mut ranked = Vec::new();
    for c in all {
        let mut best = 0;
        for h in c.crossings.iter().filter(|h| carries(h)) {
            best = best.max(h.extension);
            lengths[h.end].push(h.extension);
        }
        if best > 0 { ranked.push((c, best)); }
    }
    report.supported_reads = ranked.len();
    // The median anchored overhang estimates the gap at each end without a reference.
    // A gap reached from both ends can be counted twice, hence the independent share cap.
    report.missing_bp_estimate = lengths.iter_mut().filter(|v| v.len() >= MIN_READS).map(|v| {
        v.sort_unstable();
        v[v.len() / 2]
    }).sum();
    report.cap_bases = ((depth * report.missing_bp_estimate as f64 * WHOLE_READ_OVERHEAD) as u64)
        .min((recruited_bases as f64 * crate::tip_rescue::MAX_SHARE) as u64);
    ranked.sort_unstable_by_key(|(c, ext)| (std::cmp::Reverse(*ext), c.pool, c.row));
    let mut bases = 0u64;
    let mut selected = Vec::new();
    for (c, _) in ranked {
        if bases + c.len as u64 <= report.cap_bases {
            bases += c.len as u64;
            selected.push(c);
        }
    }
    // The budget must not leave an end supported by only one or two reads.
    let votes = support(&selected);
    let mut supported_ends = FxHashSet::default();
    selected.retain(|c| {
        let mut ok = false;
        for h in &c.crossings {
            if h.keys.iter().any(|k| votes[k] >= MIN_READS) {
                supported_ends.insert(h.end);
                ok = true;
            }
        }
        ok
    });
    report.supported_ends = supported_ends.len();
    report.reads = selected.len();
    report.bases = selected.iter().map(|c| c.len as u64).sum();
    selected
}

pub(crate) fn collect(
    graph: &Graph, open_ends: &[Oriented], plastid: &Words, pools: &[PathBuf],
    baseline: &[PathBuf], depth: f64, recruited_bases: u64, out: &Path,
) -> Result<Report> {
    let mut report = Report { open_ends: open_ends.len(), ..Report::default() };
    let tips = Tips::new(graph, open_ends, plastid);
    if tips.words.is_empty() { return Ok(report); }
    let mut seen = FxHashSet::default();
    for path in baseline {
        for_each_rec(path, |r| { seen.insert(sample_name(&r.id, true).to_vec()); })?;
    }
    let mut candidates = Vec::new();
    for (pool, path) in pools.iter().enumerate() {
        if fs::metadata(path)?.len() == 0 { continue; }
        let (batches, reader) = read_batches(std::slice::from_ref(path));
        let mut offset = 0;
        for batch in batches {
            let matches: Vec<_> = batch.par_iter().map(|r| {
                if seen.contains(sample_name(&r.id, true)) { Vec::new() } else { tips.crossings(&r.seq) }
            }).collect();
            for (i, (r, crossings)) in batch.iter().zip(matches).enumerate() {
                if !crossings.is_empty() && seen.insert(sample_name(&r.id, true).to_vec()) {
                    candidates.push(Candidate { pool, row: offset + i, len: r.seq.len(), crossings });
                }
            }
            offset += batch.len();
        }
        reader.join().expect("add-back pool reader panicked")?;
    }
    report.anchored_reads = candidates.len();
    let selected = select(&candidates, depth, recruited_bases, &mut report);
    if selected.is_empty() { return Ok(report); }
    let mut rows = vec![FxHashSet::default(); pools.len()];
    for c in selected { rows[c.pool].insert(c.row); }
    let mut writer = BufWriter::new(File::create(out)?);
    for (path, rows) in pools.iter().zip(rows) {
        if rows.is_empty() { continue; }
        let mut index = 0;
        let mut write = Ok(());
        for_each_rec(path, |r| {
            if rows.contains(&index) && write.is_ok() { write = write_rec(&mut writer, &r); }
            index += 1;
        })?;
        write?;
    }
    writer.flush()?;
    Ok(report)
}

/// Reject loss of original mt-specific sequence or a detached pt-like molecule.
pub(crate) fn preserves_mitochondrion(
    before: &[(String, Vec<u8>)], after: &[(String, Vec<u8>)], plastid: &Words,
) -> bool {
    let mt: Words = before.iter().flat_map(|(_, seq)| CanonicalKmers::new(seq, K))
        .map(|(_, k)| k).filter(|k| !plastid.contains(k)).collect();
    let after_words: Words = after.iter().flat_map(|(_, seq)| CanonicalKmers::new(seq, K)).map(|(_, k)| k).collect();
    !mt.is_empty() && (mt.intersection(&after_words).count() as f64) >= MIN_RETAINED_MT_SHARE * mt.len() as f64
        && after.iter().all(|(_, seq)| !has_anchor(seq, |k| plastid.contains(&k)) || has_anchor(seq, |k| mt.contains(&k)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recruit::Rec;

    fn dna(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n).map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(seed >> 35 & 3) as usize]
        }).collect()
    }

    fn graph(seq: Vec<u8>) -> Graph {
        Graph { names: vec!["tip".into()], seqs: vec![seq], links: vec![], overlaps: vec![] }
    }

    fn record(seq: Vec<u8>) -> (String, Vec<u8>) { ("molecule circular=false".into(), seq) }

    #[test]
    fn finished_plastid_does_not_exclude_a_mitochondrial_graph_branch() {
        let tip = dna(1_200, 1);
        let donor = dna(3_000, 5);
        let bridge = [&tip[..], &donor[..]].concat();
        let g = graph(tip);
        let pt = plastid_words(&[record(donor.clone())]);
        let tips = Tips::new(&g, &[(0, true)], &pt);
        let hits = tips.crossings(&bridge);
        let reversed = tips.crossings(&revcomp(&bridge));
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].extension, donor.len());
        assert_eq!(hits[0].keys, reversed[0].keys);
        let contaminated_plastid_graph = plastid_words(&[record(donor), record(bridge.clone())]);
        assert!(Tips::new(&g, &[(0, true)], &contaminated_plastid_graph).crossings(&bridge).is_empty());
    }

    #[test]
    fn short_mito_overlap_shared_tip_and_wrong_direction_are_ineligible() {
        let tip = dna(1_500, 9);
        let donor = dna(3_000, 12);
        let short = [&tip[tip.len() - (ANCHOR_BP - 1)..], &donor[..]].concat();
        let opposite = [&donor[..], &tip[..]].concat();
        let g = graph(tip.clone());
        let pt = plastid_words(&[record(donor.clone())]);
        let tips = Tips::new(&g, &[(0, true)], &pt);
        assert!(tips.crossings(&short).is_empty());
        assert!(tips.crossings(&opposite).is_empty());
        assert!(tips.crossings(&tip).is_empty());
        let shared_graph = graph(donor[..1_500].to_vec());
        assert!(Tips::new(&shared_graph, &[(0, true)], &pt).crossings(&donor).is_empty());
    }

    #[test]
    fn three_distinct_crossing_records_survive_dedup_and_budget() {
        let scratch = std::env::temp_dir().join(format!("ovasm-addback-{}", std::process::id()));
        fs::create_dir_all(&scratch).unwrap();
        let p = |name| scratch.join(name);
        let tip = dna(1_200, 7);
        let donor = dna(3_000, 23);
        let bridge = [&tip[..], &donor[..]].concat();
        let g = graph(tip);
        let pt = plastid_words(&[record(donor)]);
        let write = |path: &Path, ids: &[&str]| {
            let mut file = File::create(path).unwrap();
            for id in ids {
                write_rec(&mut file, &Rec { id: id.as_bytes().to_vec(), seq: bridge.clone(), qual: Some(vec![b'H'; bridge.len()]) }).unwrap();
            }
        };
        write(&p("base.fastq"), &["duplicate"]);
        write(&p("mt.fastq"), &["one", "duplicate another copy"]);
        write(&p("pt.fastq"), &["one repeated", "two"]);
        let run = |depth| collect(&g, &[(0, true)], &pt, &[p("mt.fastq"), p("pt.fastq")],
            &[p("base.fastq")], depth, 1_000_000, &p("add.fastq")).unwrap();
        let report = run(100.0);
        assert_eq!(report.anchored_reads, 2);
        assert_eq!(report.reads, 0);
        write(&p("pt.fastq"), &["one repeated", "two", "three"]);
        let budgeted = run(1.5);
        assert_eq!(budgeted.supported_reads, 3);
        assert_eq!(budgeted.reads, 0); // cap allows two, not three
        let report = run(100.0);
        assert_eq!(report.reads, 3);
        assert_eq!(report.supported_ends, 1);
        assert!(report.bases <= report.cap_bases);
        let mut kept = Vec::new();
        for_each_rec(&p("add.fastq"), |r| {
            assert_eq!(r.qual.as_ref().unwrap(), &vec![b'H'; bridge.len()]);
            kept.push(r.id);
        }).unwrap();
        assert_eq!(kept, [b"one".to_vec(), b"two".to_vec(), b"three".to_vec()]);
        fs::remove_dir_all(scratch).unwrap();
    }

    #[test]
    fn closed_exit_and_detached_plastid_cannot_improve_the_assembly() {
        let mt = dna(2_000, 99);
        let donor = dna(3_000, 12);
        let mut g = graph(mt.clone());
        g.links.push(((0, true), (0, true)));
        assert!(ends(&g, []).is_empty());
        assert_eq!(ends(&g, [((0, true), (0, true))]), [(0, false), (0, true)]);
        let before = [record(mt.clone())];
        let pt = plastid_words(&[record(donor.clone())]);
        assert!(preserves_mitochondrion(&before, &[record([&mt[..], &donor[..]].concat())], &pt));
        assert!(!preserves_mitochondrion(&before, &[record(mt), record(donor)], &pt));
    }
}
