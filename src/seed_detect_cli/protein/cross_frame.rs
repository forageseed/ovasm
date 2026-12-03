//! Pair short protein anchors in DNA coordinates, including across a frame change.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use anyhow::{ensure, Context, Result};
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::panel::{genetic_code, residue_code, BLOSUM62, STOP};

mod indel;

use super::translate::{Codons, Frames};
use super::{MAX_GAP, MAX_INDEX_RESIDUES, MAX_KEY_POSTINGS, MAX_READ_PAIR_CHECKS, MAX_READ_POSTINGS, REDUCED};

const MIN_MOTIF_WIDTH: usize = 6;
const MAX_MOTIF_WIDTH: usize = 12;
const MAX_NET_INDEL_BASES: usize = 24;
const MAX_REPORTED_LOCI: usize = 512;
const MAX_KEYS_PER_MASKED_ANCHOR: usize = 256;
const MAX_MASKED_POSTINGS: usize = 1_048_576;

#[derive(Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub(in crate::seed_detect_cli) struct MotifPair {
    pub(in crate::seed_detect_cli) target: String,
    pub(in crate::seed_detect_cli) family: String,
    pub(in crate::seed_detect_cli) id: String,
    pub(in crate::seed_detect_cli) left: String,
    pub(in crate::seed_detect_cli) right: String,
    /// Zero-based sites that require exact residues after reduced-alphabet lookup.
    #[serde(default)]
    pub(in crate::seed_detect_cli) left_fixed: Vec<usize>,
    #[serde(default)]
    pub(in crate::seed_detect_cli) right_fixed: Vec<usize>,
    /// Allowed standard residues per position. A supplied list replaces the
    /// reduced-group and fixed-site rules for this anchor only.
    #[serde(default)]
    pub(in crate::seed_detect_cli) left_allowed: Option<Vec<String>>,
    #[serde(default)]
    pub(in crate::seed_detect_cli) right_allowed: Option<Vec<String>>,
    /// Both bounds are inclusive and measure the distance between motif starts.
    pub(in crate::seed_detect_cli) gap_min_aa: usize,
    pub(in crate::seed_detect_cli) gap_max_aa: usize,
    pub(in crate::seed_detect_cli) layer: String,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub(in crate::seed_detect_cli) struct AnchorEvidence {
    pub(in crate::seed_detect_cli) read_interval: [usize; 2],
    /// The offset in the oriented read, zero through two.
    pub(in crate::seed_detect_cli) frame: usize,
    pub(in crate::seed_detect_cli) representative_interval_aa: [usize; 2],
    /// Bases present (+1) or missing (-1) inside a repaired anchor.
    #[serde(skip_serializing_if = "is_zero")]
    pub(in crate::seed_detect_cli) indel_bases: i8,
}

fn is_zero(value: &i8) -> bool {
    *value == 0
}

#[derive(Clone, Copy, Debug, Serialize)]
pub(in crate::seed_detect_cli) struct Pair {
    pub(in crate::seed_detect_cli) left: AnchorEvidence,
    pub(in crate::seed_detect_cli) right: AnchorEvidence,
    pub(in crate::seed_detect_cli) query_gap_bases: usize,
    pub(in crate::seed_detect_cli) donor_gap_aa: usize,
    /// Observed DNA gap minus three times the compatible representative gap.
    pub(in crate::seed_detect_cli) net_indel_bases: i32,
}

#[derive(Debug, Serialize)]
pub(in crate::seed_detect_cli) struct Hit {
    pub(in crate::seed_detect_cli) target: String,
    pub(in crate::seed_detect_cli) family: String,
    pub(in crate::seed_detect_cli) representative: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(in crate::seed_detect_cli) layer: Option<String>,
    pub(in crate::seed_detect_cli) read_interval: [usize; 2],
    pub(in crate::seed_detect_cli) strand: char,
    pub(in crate::seed_detect_cli) anchor_blocks: usize,
    pub(in crate::seed_detect_cli) cross_frame_links: usize,
    pub(in crate::seed_detect_cli) anchor_score: i32,
    /// Motif alignment score relative to its self-score.
    #[serde(skip)]
    pub(in crate::seed_detect_cli) confidence: u8,
    pub(in crate::seed_detect_cli) pair: Pair,
}

#[derive(Debug, Default, Serialize)]
pub(in crate::seed_detect_cli) struct Evidence {
    pub(in crate::seed_detect_cli) truncated: bool,
    pub(in crate::seed_detect_cli) hits: Vec<Hit>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(in crate::seed_detect_cli) clr_indel: Option<ClrIndelEvidence>,
}

#[derive(Debug, Default, Serialize)]
pub(in crate::seed_detect_cli) struct ClrIndelEvidence {
    pub(in crate::seed_detect_cli) fragment_postings: usize,
    pub(in crate::seed_detect_cli) checked_anchors: usize,
    pub(in crate::seed_detect_cli) repaired_anchors: usize,
    pub(in crate::seed_detect_cli) pair_checks: usize,
    /// The rescue budget was reached. No incomplete rescue votes are returned.
    pub(in crate::seed_detect_cli) saturated: bool,
}

fn truncated() -> Evidence {
    Evidence { truncated: true, ..Evidence::default() }
}

#[derive(Clone, Copy)]
struct Orientation {
    reverse: bool,
    read_len: usize,
}

impl Orientation {
    fn interval(self, begin: usize, end: usize) -> [usize; 2] {
        if self.reverse {
            [self.read_len - end, self.read_len - begin]
        } else {
            [begin, end]
        }
    }

    fn strand(self) -> char {
        if self.reverse { '-' } else { '+' }
    }
}

#[derive(Clone, Copy)]
struct Anchor {
    query: usize,
    width: usize,
    score: i32,
    indel_bases: i8,
}

impl Anchor {
    fn end(self) -> usize {
        self.query + (3 * self.width).saturating_add_signed(isize::from(self.indel_bases))
    }

    fn evidence(self, orientation: Orientation, donor: usize) -> AnchorEvidence {
        AnchorEvidence {
            read_interval: orientation.interval(self.query, self.end()),
            frame: self.query % 3,
            representative_interval_aa: [donor, donor + self.width],
            indel_bases: self.indel_bases,
        }
    }
}

fn pair(
    left: Anchor,
    right: Anchor,
    donor_gap_aa: usize,
    orientation: Orientation,
) -> Pair {
    let query_gap_bases = right.query - left.query;
    Pair {
        left: left.evidence(orientation, 0),
        right: right.evidence(orientation, donor_gap_aa),
        query_gap_bases,
        donor_gap_aa,
        net_indel_bases: query_gap_bases as i32 - (3 * donor_gap_aa) as i32,
    }
}

impl Pair {
    fn changes_frame(self) -> bool {
        self.left.frame != self.right.frame
    }
}

fn compatible(query_gap: usize, donor_gap: usize) -> bool {
    let expected = 3 * donor_gap;
    let tolerance = (expected / 8).clamp(4, MAX_NET_INDEL_BASES);
    query_gap.abs_diff(expected) <= tolerance
}

#[derive(Default)]
struct Budget {
    postings: usize,
    pairs: usize,
}

impl Budget {
    fn postings(&mut self, count: usize) -> Option<()> {
        self.postings += count;
        (self.postings <= MAX_READ_POSTINGS).then_some(())
    }

    fn pair(&mut self) -> Option<()> {
        self.pairs += 1;
        (self.pairs <= MAX_READ_PAIR_CHECKS).then_some(())
    }
}

#[derive(Clone, Copy)]
struct Label<'a> {
    target: &'a str,
    family: &'a str,
    representative: &'a str,
    layer: Option<&'a str>,
}

struct Locus<'a> {
    label: Label<'a>,
    read_interval: [usize; 2],
    strand: char,
    anchor_score: i32,
    confidence: u8,
    pair: Pair,
}

fn propose<'a>(hits: &mut Vec<Locus<'a>>, hit: Locus<'a>) -> Option<()> {
    if hits.len() == MAX_READ_POSTINGS {
        return None;
    }
    hits.push(hit);
    Some(())
}

fn reduce(mut candidates: Vec<Locus<'_>>) -> Evidence {
    // Keep one strongest representation of an overlapping locus in a family and
    // orientation. Other families/targets or separate copies remain available
    // for independent competition in the caller.
    candidates.sort_unstable_by_key(|x| {
        (Reverse(x.anchor_score),
         x.pair.net_indel_bases.unsigned_abs(), x.read_interval[1] - x.read_interval[0],
         x.read_interval, x.label.target, x.label.family, x.strand, x.label.layer,
         x.label.representative, x.pair.left.read_interval, x.pair.right.read_interval)
    });
    let mut covered = BTreeMap::<_, BTreeMap<usize, usize>>::new();
    let mut hits = Vec::new();
    for x in candidates {
        let [start, end] = x.read_interval;
        let previous = covered.entry((x.label.target, x.label.family, x.strand)).or_default();
        let overlaps = previous.range(..=start).next_back().is_some_and(|(_, &r)| r > start)
            || previous.range(start..end).next().is_some();
        if overlaps {
            continue;
        }
        if hits.len() == MAX_REPORTED_LOCI {
            return truncated();
        }
        previous.insert(start, end);
        hits.push(Hit {
            target: x.label.target.into(),
            family: x.label.family.into(),
            representative: x.label.representative.into(),
            layer: x.label.layer.map(str::to_string),
            read_interval: x.read_interval,
            strand: x.strand,
            anchor_blocks: 2,
            cross_frame_links: usize::from(x.pair.changes_frame()),
            anchor_score: x.anchor_score,
            confidence: x.confidence,
            pair: x.pair,
        });
    }
    Evidence { hits, ..Evidence::default() }
}

fn window_score(query: &[u8], motif: &[u8]) -> i32 {
    query.iter().zip(motif).map(|(&q, &m)| i32::from(BLOSUM62[q as usize][m as usize])).sum()
}

fn each_orf(
    codons: &Codons,
    read: &[u8],
    reverse: bool,
    mut visit: impl FnMut(usize, &[u8]) -> Option<()>,
) -> Option<()> {
    let mut residues = Vec::new();
    for frame in 0..3.min(read.len()) {
        residues.clear();
        residues.extend(codons.frame(read, frame, reverse));
        let mut start = frame;
        for orf in residues.split(|&aa| aa == STOP) {
            if orf.len() >= MIN_MOTIF_WIDTH {
                visit(start, orf)?;
            }
            start += 3 * (orf.len() + 1);
        }
    }
    Some(())
}

fn reduced_key(residues: &[u8]) -> u64 {
    residues.iter().fold(0, |word, &aa| (word << 4) | u64::from(REDUCED[aa as usize]))
}

fn allowed_masks(sites: Option<&[String]>, width: usize, id: &str) -> Result<Option<Vec<u32>>> {
    let Some(sites) = sites else { return Ok(None) };
    ensure!(sites.len() == width, "motif {id:?} needs one allowed residue set per anchor position");
    let masks = sites.iter().map(|site| {
        ensure!(!site.is_empty(), "motif {id:?} has an empty allowed residue set");
        let mut mask = 0;
        for residue in site.bytes() {
            let index = residue_code(residue)
                .with_context(|| format!("nonstandard residue in motif {id:?} allowed set"))?;
            mask |= 1u32 << index;
        }
        Ok(mask)
    }).collect::<Result<_>>()?;
    Ok(Some(masks))
}

struct PreparedPair {
    marker: MotifPair,
    windows: [Vec<u8>; 2],
    allowed: [Option<Vec<u32>>; 2],
    self_score: i32,
}

impl PreparedPair {
    fn fixed(&self, side: usize) -> &[usize] {
        if side == 0 { &self.marker.left_fixed } else { &self.marker.right_fixed }
    }

    fn lookup_keys(&self, side: usize, range: Range<usize>) -> Result<Vec<u64>> {
        let Some(masks) = &self.allowed[side] else {
            return Ok(vec![reduced_key(&self.windows[side][range])]);
        };
        let mut keys = vec![0];
        for &mask in &masks[range] {
            let mut groups = 0u16;
            for (aa, &group) in REDUCED.iter().enumerate() {
                if (mask >> aa) & 1 != 0 {
                    groups |= 1 << group;
                }
            }
            ensure!(keys.len() * groups.count_ones() as usize <= MAX_KEYS_PER_MASKED_ANCHOR,
                "motif {:?} allowed sets expand to more than {MAX_KEYS_PER_MASKED_ANCHOR} reduced keys",
                self.marker.id);
            let prior = std::mem::take(&mut keys);
            for group in 0..10 {
                if groups & (1 << group) != 0 {
                    keys.extend(prior.iter().map(|word| (word << 4) | group));
                }
            }
        }
        Ok(keys)
    }

    fn matches(&self, side: usize, observed: &[u8]) -> bool {
        if let Some(masks) = &self.allowed[side] {
            return observed.iter().zip(masks).all(|(&aa, mask)| (mask >> aa) & 1 != 0);
        }
        self.fixed(side).iter().all(|&site| observed[site] == self.windows[side][site])
    }

    fn matches_residue(&self, side: usize, site: usize, observed: u8) -> bool {
        if observed == STOP {
            return false;
        }
        if let Some(masks) = &self.allowed[side] {
            return (masks[site] >> observed) & 1 != 0;
        }
        let expected = self.windows[side][site];
        if self.fixed(side).contains(&site) {
            observed == expected
        } else {
            REDUCED[observed as usize] == REDUCED[expected as usize]
        }
    }
}

type Anchors = BTreeMap<usize, [Vec<Anchor>; 2]>;

/// One exact four-group suffix table per active width. A positive still needs
/// the original full key and fixed-residue checks.
pub(in crate::seed_detect_cli) struct SuffixIndex(Vec<(usize, Vec<u64>)>);

impl SuffixIndex {
    const SUFFIX_BITS: usize = 16;
    const WORDS: usize = (1 << Self::SUFFIX_BITS) / 64;

    fn suffix(word: u64) -> usize {
        (word as usize) & ((1 << Self::SUFFIX_BITS) - 1)
    }

    fn allows(table: &[u64], word: u64) -> bool {
        let position = Self::suffix(word);
        table[position / 64] & (1 << (position % 64)) != 0
    }
}

pub(in crate::seed_detect_cli) struct Scanner {
    codons: Codons,
    pairs: Vec<PreparedPair>,
    postings: FxHashMap<(usize, u64), Vec<(usize, usize)>>,
    widths: Vec<usize>,
    clr_indel: Option<indel::Index>,
}

impl Scanner {
    pub(in crate::seed_detect_cli) fn suffix_index(&self) -> SuffixIndex {
        let mut by_width: BTreeMap<_, _> = self.widths.iter().map(|&width| {
            (width, vec![0u64; SuffixIndex::WORDS])
        }).collect();
        for &(width, word) in self.postings.keys() {
            let position = SuffixIndex::suffix(word);
            by_width.get_mut(&width).expect("indexed motif width")[position / 64] |= 1 << (position % 64);
        }
        SuffixIndex(by_width.into_iter().collect())
    }

    pub(in crate::seed_detect_cli) fn detect_indexed(
        &self, read: &[u8], index: &SuffixIndex, min_orf: usize,
    ) -> Evidence {
        self.detect_translated_min(&Frames::new(&self.codons, read), index, min_orf.max(MIN_MOTIF_WIDTH))
    }

    pub(super) fn detect_translated(&self, frames: &Frames, index: &SuffixIndex) -> Evidence {
        self.detect_translated_min(frames, index, MIN_MOTIF_WIDTH)
    }

    fn detect_translated_min(&self, frames: &Frames, index: &SuffixIndex, min_orf: usize) -> Evidence {
        debug_assert!(self.clr_indel.is_none());
        let mut budget = Budget::default();
        let mut hits = Vec::new();
        for reverse in [false, true] {
            let orientation = Orientation { reverse, read_len: frames.read_len };
            let mut found = Anchors::new();
            for (_, start, residues) in frames.orfs(reverse, min_orf) {
                for (width, suffixes) in &index.0 {
                    if self.collect_width(start, residues, *width, |word| SuffixIndex::allows(suffixes, word),
                        &mut found, &mut budget).is_none()
                    {
                        return truncated();
                    }
                }
            }
            if self.pair_anchors(&mut found, orientation, false, &mut budget, &mut hits).is_none() {
                return truncated();
            }
        }
        reduce(hits)
    }

    pub(in crate::seed_detect_cli) fn detect(&self, read: &[u8]) -> Evidence {
        let mut budget = Budget::default();
        let mut hits = Vec::new();
        let mut anchors = [None, None];
        for reverse in [false, true] {
            let orientation = Orientation { reverse, read_len: read.len() };
            let Some(mut found) = self.collect_exact(read, orientation, &mut budget) else {
                return truncated();
            };
            if self.pair_anchors(&mut found, orientation, false, &mut budget, &mut hits).is_none() {
                return truncated();
            }
            if self.clr_indel.is_some() {
                anchors[usize::from(reverse)] = Some(found);
            }
        }
        if let Some(index) = &self.clr_indel {
            if hits.is_empty() {
                return index.rescue(self, read, anchors.map(Option::unwrap_or_default));
            }
        }
        reduce(hits)
    }

    /// Enable the bounded internal-indel fallback for mitochondrial motifs.
    pub(in crate::seed_detect_cli) fn from_pairs_clr(code: u8, input: Vec<MotifPair>) -> Result<Self> {
        let mut scanner = Self::from_pairs(code, input)?;
        scanner.clr_indel = Some(indel::Index::new(genetic_code(code)?, &scanner.pairs)?);
        Ok(scanner)
    }

    pub(in crate::seed_detect_cli) fn from_pairs(code: u8, input: Vec<MotifPair>) -> Result<Self> {
        ensure!(!input.is_empty(), "the motif index requires at least one pair");
        let mut pairs = Vec::new();
        let mut postings = FxHashMap::<_, Vec<_>>::default();
        let mut widths = BTreeSet::new();
        let mut names = BTreeSet::new();
        let mut residues = 0;
        let mut masked_postings = 0;
        for marker in input {
            ensure!(matches!(marker.target.as_str(), "mitochondrion" | "plastid" | "nucleus"),
                "invalid motif target {:?}", marker.target);
            ensure!([&marker.id, &marker.family, &marker.layer].iter().all(|x| !x.trim().is_empty()),
                "motif pair ID, family and layer must have a value");
            ensure!(names.insert((marker.target.clone(), marker.family.clone(), marker.layer.clone(), marker.id.clone())),
                "duplicate motif pair {:?} for {:?} {:?}", marker.id, marker.target, marker.family);
            ensure!(marker.left.len() <= marker.gap_min_aa && marker.gap_min_aa <= marker.gap_max_aa
                    && marker.gap_max_aa <= MAX_GAP, "invalid motif start distances for {:?}", marker.id);
            let read_window = |sequence: &str| -> Result<Vec<u8>> {
                ensure!((MIN_MOTIF_WIDTH..=MAX_MOTIF_WIDTH).contains(&sequence.len()),
                    "motif {:?} needs a window of 6 to 12 amino acids", marker.id);
                sequence.bytes().map(residue_code).collect::<Option<Vec<_>>>()
                    .with_context(|| format!("nonstandard residue in motif {:?}", marker.id))
            };
            let windows = [read_window(&marker.left)?, read_window(&marker.right)?];
            for (sites, window) in [&marker.left_fixed, &marker.right_fixed].into_iter().zip(&windows) {
                ensure!(sites.iter().all(|&site| site < window.len())
                        && sites.iter().copied().collect::<BTreeSet<_>>().len() == sites.len(),
                    "motif {:?} has duplicate or out-of-range fixed positions", marker.id);
            }
            let allowed = [
                allowed_masks(marker.left_allowed.as_deref(), windows[0].len(), &marker.id)?,
                allowed_masks(marker.right_allowed.as_deref(), windows[1].len(), &marker.id)?,
            ];
            let self_score = windows.iter().map(|window| window_score(window, window)).sum();
            let prepared = PreparedPair { marker, windows, allowed, self_score };
            for (side, window) in prepared.windows.iter().enumerate() {
                let width = window.len();
                residues += width;
                ensure!(residues <= MAX_INDEX_RESIDUES, "motif pairs exceed the residue limit");
                widths.insert(width);
                let keys = prepared.lookup_keys(side, 0..width)?;
                if prepared.allowed[side].is_some() {
                    masked_postings += keys.len();
                    ensure!(masked_postings <= MAX_MASKED_POSTINGS, "masked motif index exceeds its postings limit");
                }
                for word in keys {
                    postings.entry((width, word)).or_default().push((pairs.len(), side));
                }
            }
            pairs.push(prepared);
        }
        postings.retain(|_, items| {
            if items.len() > MAX_KEY_POSTINGS {
                // Overfull keys in the new index must not hide old motif hits.
                items.retain(|&(pair, side)| pairs[pair].allowed[side].is_none());
            }
            !items.is_empty() && items.len() <= MAX_KEY_POSTINGS
        });
        Ok(Self {
            codons: Codons::new(genetic_code(code)?), pairs, postings,
            widths: widths.into_iter().collect(), clr_indel: None,
        })
    }

    fn collect_exact(
        &self,
        read: &[u8],
        orientation: Orientation,
        budget: &mut Budget,
    ) -> Option<Anchors> {
        let mut found = Anchors::new();
        each_orf(&self.codons, read, orientation.reverse, |start, orf| {
            for &width in &self.widths {
                self.collect_width(start, orf, width, |_| true, &mut found, budget)?;
            }
            Some(())
        })?;
        Some(found)
    }

    fn collect_width(
        &self,
        start: usize,
        orf: &[u8],
        width: usize,
        allows: impl Fn(u64) -> bool,
        found: &mut Anchors,
        budget: &mut Budget,
    ) -> Option<()> {
        if orf.len() < width {
            return Some(());
        }
        let mask = (1u64 << (4 * width)) - 1;
        let mut word = reduced_key(&orf[..width - 1]);
        for (j, &aa) in orf[width - 1..].iter().enumerate() {
            word = ((word << 4) | u64::from(REDUCED[aa as usize])) & mask;
            if !allows(word) {
                continue;
            }
            let Some(postings) = self.postings.get(&(width, word)) else { continue };
            budget.postings(postings.len())?;
            for &(index, side) in postings {
                let prepared = &self.pairs[index];
                let observed = &orf[j..j + width];
                let expected = &prepared.windows[side];
                if !prepared.matches(side, observed) {
                    continue;
                }
                let score = window_score(observed, expected);
                found.entry(index).or_default()[side].push(Anchor {
                    query: start + 3 * j, width, score, indel_bases: 0,
                });
            }
        }
        Some(())
    }

    fn pair_anchors<'a>(
        &'a self,
        found: &mut Anchors,
        orientation: Orientation,
        require_edit: bool,
        budget: &mut Budget,
        hits: &mut Vec<Locus<'a>>,
    ) -> Option<()> {
        for (&id, [left, right]) in found {
            let prepared = &self.pairs[id];
            let marker = &prepared.marker;
            let label = Label { target: &marker.target, family: &marker.family, representative: &marker.id,
                                layer: Some(&marker.layer) };
            right.sort_unstable_by_key(|a| a.query);
            for &left in left.iter() {
                let first = right.partition_point(|a| a.query < left.end());
                for &seen in &right[first..] {
                    let gap = seen.query - left.query;
                    if gap > 3 * marker.gap_max_aa + MAX_NET_INDEL_BASES {
                        break;
                    }
                    budget.pair()?;
                    if require_edit && left.indel_bases == 0 && seen.indel_bases == 0 {
                        continue;
                    }
                    let donor_gap = ((gap + 1) / 3).clamp(marker.gap_min_aa, marker.gap_max_aa);
                    if !compatible(gap, donor_gap) {
                        continue;
                    }
                    let edge = pair(left, seen, donor_gap, orientation);
                    let anchor_score = left.score + seen.score - edge.net_indel_bases.abs();
                    let confidence = (100 * anchor_score / prepared.self_score).clamp(0, 100) as u8;
                    propose(hits, Locus {
                        label,
                        read_interval: orientation.interval(left.query, seen.end()),
                        strand: orientation.strand(),
                        anchor_score,
                        confidence,
                        pair: edge,
                    })?;
                }
            }
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::revcomp;

    const LEFT: &str = "WFQTPGAD";
    const RIGHT: &str = "FQMGSKIA";
    const GAP_AA: usize = 35;

    fn dna(protein: &str) -> Vec<u8> {
        let code = genetic_code(1).unwrap();
        let bases = b"ACGT";
        protein.bytes().flat_map(|aa| {
            let i = code.iter().position(|&x| x == aa).unwrap();
            [bases[i / 16], bases[i / 4 % 4], bases[i % 4]]
        }).collect()
    }

    fn motif_marker() -> MotifPair {
        MotifPair {
            target: "mitochondrion".into(), family: "test".into(), id: "pair".into(),
            left: LEFT.into(), right: RIGHT.into(), gap_min_aa: GAP_AA, gap_max_aa: GAP_AA,
            left_fixed: Vec::new(), right_fixed: Vec::new(),
            left_allowed: None, right_allowed: None,
            layer: "lineage_core".into(),
        }
    }

    #[test]
    fn allowed_sets_admit_cross_group_residues_and_reject_unlisted_members() {
        let mut marker = motif_marker();
        let mut left: Vec<_> = LEFT.chars().map(|aa| aa.to_string()).collect();
        left[0] = "WY".into();
        left[1].push('A');
        marker.left_allowed = Some(left);
        marker.left_fixed.push(0);
        let scanner = Scanner::from_pairs(1, vec![marker]).unwrap();
        let tail = dna(RIGHT);
        let mut read = dna(&format!("YA{}", &LEFT[2..]));
        read.resize(3 * GAP_AA, b'N');
        read.extend_from_slice(&tail);
        for strand in [read.clone(), revcomp(&read)] {
            assert_eq!(scanner.detect(&strand).hits.len(), 1);
            let frames = Frames::new(&scanner.codons, &strand);
            assert_eq!(scanner.detect_translated(&frames, &scanner.suffix_index()).hits.len(), 1);
        }
        read[..3].copy_from_slice(&dna("F"));
        assert!(scanner.detect(&read).hits.is_empty());
    }

    #[test]
    fn allowed_sets_validate_the_twenty_bit_boundary() {
        let full = "ACDEFGHIKLMNPQRSTVWY";
        assert_eq!(allowed_masks(Some(&[full.into()]), 1, "full").unwrap().unwrap(), [(1 << 20) - 1]);
        for values in [vec![], vec![String::new()], vec!["X".into()], vec!["*".into()]] {
            assert!(allowed_masks(Some(&values), 1, "bad").is_err());
        }
        let mut marker = motif_marker();
        marker.left_allowed = Some(vec![full.into(); LEFT.len()]);
        assert!(Scanner::from_pairs(1, vec![marker]).is_err());
    }

    fn motif_scanner() -> Scanner {
        Scanner::from_pairs(1, vec![motif_marker()]).unwrap()
    }

    fn motif_read(gap_bases: usize, tail: &[u8]) -> Vec<u8> {
        let mut read = dna(LEFT);
        read.resize(gap_bases, b'N');
        read.extend_from_slice(tail);
        read
    }

    #[test]
    fn explicit_motifs_keep_insertions_deletions_and_reverse_coordinates() {
        let scanner = motif_scanner();
        for delta in [-2, -1, 0, 1, 2] {
            let gap = (3 * GAP_AA) as i32 + delta;
            let observed = dna(RIGHT);
            let read = motif_read(gap as usize, &observed);
            for reverse in [false, true] {
                let bases = if reverse { revcomp(&read) } else { read.clone() };
                let got = scanner.detect(&bases);
                assert!(!got.truncated);
                let hit = got.hits.iter().find(|h| h.strand == if reverse { '-' } else { '+' }).unwrap();
                assert_eq!(hit.read_interval, [0, read.len()]);
                assert_eq!(hit.anchor_blocks, 2);
                assert_eq!(hit.pair.net_indel_bases, delta);
                assert_eq!(hit.pair.right.frame, gap as usize % 3);
                assert_eq!(hit.pair.donor_gap_aa, GAP_AA);
                let left = if reverse { [read.len() - 3 * LEFT.len(), read.len()] } else { [0, 3 * LEFT.len()] };
                let right = if reverse { [0, observed.len()] } else { [gap as usize, read.len()] };
                assert_eq!(hit.pair.left.read_interval, left);
                assert_eq!(hit.pair.right.read_interval, right);
                assert_eq!(hit.cross_frame_links, usize::from(delta != 0));
            }
        }
    }

    fn internal_edit(mut bases: Vec<u8>, delta: i8) -> Vec<u8> {
        match delta {
            1 => bases.insert(10, b'A'),
            -1 => { bases.remove(10); },
            0 => {}
            _ => panic!("invalid test edit"),
        }
        bases
    }

    #[test]
    fn clr_recovers_one_internal_base_edit_in_either_or_both_anchors() {
        let short_marker = || {
            let mut marker = motif_marker();
            marker.left.truncate(6);
            marker.right.truncate(6);
            marker
        };
        let strict = Scanner::from_pairs(1, vec![short_marker()]).unwrap();
        let tolerant = Scanner::from_pairs_clr(1, vec![short_marker()]).unwrap();
        for (left_delta, right_delta) in [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1)] {
            let mut read = internal_edit(dna(&LEFT[..6]), left_delta);
            let left_len = read.len();
            let right_start = (3 * GAP_AA).saturating_add_signed(isize::from(left_delta));
            read.resize(right_start, b'N');
            read.extend(internal_edit(dna(&RIGHT[..6]), right_delta));
            for reverse in [false, true] {
                let bases = if reverse { revcomp(&read) } else { read.clone() };
                assert!(strict.detect(&bases).hits.is_empty(), "strict unexpectedly matched");
                let got = tolerant.detect(&bases);
                assert!(!got.truncated);
                let diagnostic = got.clr_indel.as_ref().unwrap();
                assert!(!diagnostic.saturated && diagnostic.repaired_anchors >= 1);
                assert!(diagnostic.fragment_postings > 0 && diagnostic.checked_anchors > 0);
                let strand = if reverse { '-' } else { '+' };
                let hit = got.hits.iter().find(|h| h.strand == strand).unwrap();
                assert_eq!(hit.read_interval, [0, read.len()]);
                assert_eq!((hit.pair.left.indel_bases, hit.pair.right.indel_bases), (left_delta, right_delta));
                let left_interval = if reverse { [read.len() - left_len, read.len()] } else { [0, left_len] };
                assert_eq!(hit.pair.left.read_interval, left_interval);
                assert_eq!(hit.pair.net_indel_bases, i32::from(left_delta));
            }
        }
    }

    #[test]
    fn clr_repair_checks_allowed_sets_on_the_edited_anchor() {
        let mut marker = motif_marker();
        marker.left.truncate(6);
        marker.right.truncate(6);
        let mut masks: Vec<_> = marker.left.chars().map(|aa| aa.to_string()).collect();
        // The index uses the intact four-residue flank. Give it a different
        // reduced group at site 5, and keep the edited codon constrained.
        masks[5].push('R');
        marker.left_allowed = Some(masks);
        let scanner = Scanner::from_pairs_clr(1, vec![marker]).unwrap();
        let mut read = internal_edit(dna(&format!("{}R", &LEFT[..5])), 1);
        read.resize(3 * GAP_AA + 1, b'N');
        read.extend(dna(&RIGHT[..6]));
        let evidence = scanner.detect(&read);
        assert!(evidence.hits.iter().any(|hit| hit.pair.left.indel_bases == 1));
        read[15 + 1..18 + 1].copy_from_slice(&dna("K"));
        assert!(scanner.detect(&read).hits.is_empty());
    }

    #[test]
    fn clr_rescue_requires_both_flanks_fixed_sites_and_pair_spacing() {
        let mut marker = motif_marker();
        marker.left_fixed.push(0);
        let scanner = Scanner::from_pairs_clr(1, vec![marker]).unwrap();
        for left in ["YFQTPGAD", "WFQTPGAY"] {
            let mut read = internal_edit(dna(left), 1);
            read.resize(3 * GAP_AA + 1, b'N');
            read.extend(dna(RIGHT));
            assert!(scanner.detect(&read).hits.is_empty());
        }
        let mut distant = internal_edit(dna(LEFT), 1);
        distant.resize(3 * GAP_AA + 25, b'N');
        distant.extend(dna(RIGHT));
        assert!(scanner.detect(&distant).hits.is_empty());
        let mut ambiguous = internal_edit(dna(LEFT), 1);
        ambiguous[10] = b'N';
        ambiguous.resize(3 * GAP_AA + 1, b'N');
        ambiguous.extend(dna(RIGHT));
        assert!(scanner.detect(&ambiguous).hits.is_empty());
    }

    #[test]
    fn clr_rescue_limits_keep_strict_hits_and_never_vote_from_partial_work() {
        let markers = || {
            let mut common_fragment = motif_marker();
            common_fragment.id = "repetitive-fragment".into();
            common_fragment.left = "AAAACGWF".into();
            vec![motif_marker(), common_fragment]
        };
        let strict = Scanner::from_pairs(1, markers()).unwrap();
        let tolerant = Scanner::from_pairs_clr(1, markers()).unwrap();
        let mut repeats = b"GCA".repeat(MAX_READ_POSTINGS + 5);
        let got = tolerant.detect(&repeats);
        assert!(!got.truncated && got.hits.is_empty());
        let stats = got.clr_indel.unwrap();
        assert!(stats.saturated && stats.fragment_postings > MAX_READ_POSTINGS);
        repeats.extend(b"NNN");
        repeats.extend(motif_read(3 * GAP_AA, &dna(RIGHT)));
        let legacy_json = serde_json::to_value(strict.detect(&repeats)).unwrap();
        let opted_in_json = serde_json::to_value(tolerant.detect(&repeats)).unwrap();
        assert_eq!(legacy_json, opted_in_json);
        assert_eq!(legacy_json["hits"].as_array().unwrap().len(), 1);
    }

    #[test]
    fn clr_rescue_does_not_relax_plastid_pairs() {
        let mut plastid = motif_marker();
        plastid.target = "plastid".into();
        let mut mito = motif_marker();
        mito.left = "KPDGFCAV".into();
        let scanner = Scanner::from_pairs_clr(1, vec![plastid, mito]).unwrap();
        let exact = motif_read(3 * GAP_AA, &dna(RIGHT));
        assert_eq!(scanner.detect(&exact).hits[0].target, "plastid");
        let mut edited = internal_edit(dna(LEFT), 1);
        edited.resize(3 * GAP_AA + 1, b'N');
        edited.extend(dna(RIGHT));
        assert!(scanner.detect(&edited).hits.is_empty());
    }

    #[test]
    fn close_or_opposite_strand_motifs_do_not_form_a_pair() {
        let scanner = motif_scanner();
        assert!(scanner.detect(&dna(LEFT)).hits.is_empty());
        assert!(scanner.detect(&motif_read(3 * LEFT.len() + 1, &dna(RIGHT))).hits.is_empty());
        assert!(scanner.detect(&motif_read(3 * GAP_AA, &revcomp(&dna(RIGHT)))).hits.is_empty());
    }

    #[test]
    fn reduced_alphabet_motifs_match_conservative_substitutions() {
        let scanner = motif_scanner();
        let altered = "YFETPGAD";
        let mut read = dna(altered);
        read.resize(3 * GAP_AA + 1, b'N');
        read.extend(dna(RIGHT));
        let hit = scanner.detect(&read);
        assert!(hit.hits.iter().any(|x| x.strand == '+' && x.cross_frame_links == 1));
    }

    #[test]
    fn fixed_sites_reject_the_same_substitutions_allowed_at_open_sites() {
        let mut marker = motif_marker();
        marker.left_fixed.push(0);
        marker.right_fixed.push(0);
        let scanner = Scanner::from_pairs(1, vec![marker]).unwrap();
        let trial = |left: &str, right: &str| {
            let mut read = dna(left);
            read.resize(3 * GAP_AA + 1, b'N');
            read.extend(dna(right));
            scanner.detect(&read).hits
        };
        assert_eq!(trial("WFETPGAD", RIGHT).len(), 1);
        assert!(trial("YFETPGAD", RIGHT).is_empty());
        assert!(trial(LEFT, "WQMGSKIA").is_empty());
    }

    #[test]
    fn fixed_indices_are_unique_and_inside_each_window() {
        for sites in [vec![1, 1], vec![RIGHT.len()]] {
            let mut marker = motif_marker();
            marker.right_fixed = sites;
            assert!(Scanner::from_pairs(1, vec![marker]).is_err());
        }
    }

    #[test]
    fn windows_may_touch_but_cannot_overlap_even_within_the_gap_tolerance() {
        let touching_right = "DFQMGSKI";
        let mut marker = motif_marker();
        marker.right = touching_right.into();
        marker.gap_min_aa = LEFT.len();
        marker.gap_max_aa = LEFT.len();
        let scanner = Scanner::from_pairs(1, vec![marker]).unwrap();
        let adjacent = scanner.detect(&dna(&format!("{LEFT}{touching_right}")));
        assert_eq!(adjacent.hits.len(), 1);
        assert_eq!(adjacent.hits[0].pair.left.read_interval[1], adjacent.hits[0].pair.right.read_interval[0]);
        let overlap = scanner.detect(&dna(&format!("{LEFT}{}", &touching_right[1..])));
        assert!(overlap.hits.is_empty());
    }
}
