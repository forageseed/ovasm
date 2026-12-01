//! Pair short protein anchors in DNA coordinates, including across a frame change.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};

use anyhow::{ensure, Context, Result};
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::panel::{genetic_code, residue_code, BLOSUM62, STOP};

use super::translate::Codons;
use super::{
    motifs, Detector, Pack, MAX_GAP, MAX_INDEX_RESIDUES, MAX_KEY_POSTINGS, MAX_READ_PAIR_CHECKS,
    MAX_READ_POSTINGS, MIN_GAP, PATTERN_WIDTH, REDUCED,
};

const MIN_MOTIF_WIDTH: usize = 6;
const MAX_MOTIF_WIDTH: usize = 12;
const MAX_NET_INDEL_BASES: usize = 24;
const MAX_REPORTED_LOCI: usize = 512;

#[derive(Deserialize)]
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
    pub(in crate::seed_detect_cli) pair: Pair,
}

#[derive(Debug, Default, Serialize)]
pub(in crate::seed_detect_cli) struct Evidence {
    pub(in crate::seed_detect_cli) truncated: bool,
    pub(in crate::seed_detect_cli) hits: Vec<Hit>,
}

pub(in crate::seed_detect_cli) struct Scanner {
    index: Index,
}

enum Index {
    Representatives(Box<Detector>),
    Pairs(Box<PairIndex>),
}

impl Scanner {
    pub(in crate::seed_detect_cli) fn new(pack: Pack) -> Result<Self> {
        Ok(Self {
            index: Index::Representatives(Box::new(Detector::new(pack)?)),
        })
    }

    pub(in crate::seed_detect_cli) fn from_pairs(code: u8, pairs: Vec<MotifPair>) -> Result<Self> {
        Ok(Self {
            index: Index::Pairs(Box::new(PairIndex::new(code, pairs)?)),
        })
    }

    pub(in crate::seed_detect_cli) fn detect(&self, read: &[u8]) -> Evidence {
        let mut budget = Budget::default();
        let mut hits = Vec::new();
        for reverse in [false, true] {
            let orientation = Orientation { reverse, read_len: read.len() };
            let completed = match &self.index {
                Index::Representatives(detector) => {
                    scan_representatives(detector, read, orientation, &mut budget, &mut hits)
                }
                Index::Pairs(index) => index.scan(read, orientation, &mut budget, &mut hits),
            };
            if completed.is_none() {
                return truncated();
            }
        }
        reduce(hits)
    }
}

fn truncated() -> Evidence {
    Evidence { truncated: true, hits: Vec::new() }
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
    donor: usize,
    width: usize,
    score: i32,
    key: u32,
}

impl Anchor {
    fn end(self) -> usize {
        self.query + 3 * self.width
    }

    fn evidence(self, orientation: Orientation) -> AnchorEvidence {
        AnchorEvidence {
            read_interval: orientation.interval(self.query, self.end()),
            frame: self.query % 3,
            representative_interval_aa: [self.donor, self.donor + self.width],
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
        left: left.evidence(orientation),
        right: right.evidence(orientation),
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
    anchor_blocks: usize,
    cross_frame_links: usize,
    anchor_score: i32,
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
        (Reverse(x.anchor_blocks), Reverse(x.anchor_score),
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
            anchor_blocks: x.anchor_blocks,
            cross_frame_links: x.cross_frame_links,
            anchor_score: x.anchor_score,
            pair: x.pair,
        });
    }
    Evidence { hits, truncated: false }
}

fn compare_window(query: &[u8], donor: &[u8]) -> (i32, usize) {
    let mut score = 0;
    let mut identities = 0;
    for (&q, &d) in query.iter().zip(donor) {
        score += i32::from(BLOSUM62[q as usize][d as usize]);
        identities += usize::from(q == d);
    }
    (score, identities)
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

fn scan_representatives<'a>(
    detector: &'a Detector,
    read: &[u8],
    orientation: Orientation,
    budget: &mut Budget,
    hits: &mut Vec<Locus<'a>>,
) -> Option<()> {
    let mut anchors = BTreeMap::<_, Vec<Anchor>>::new();
    each_orf(&detector.codons, read, orientation.reverse, |start, orf| {
        for (query, key) in motifs(orf) {
            let Some(postings) = detector.index.get(&key) else { continue };
            budget.postings(postings.len())?;
            for &(index, donor) in postings {
                let observed = &orf[query..query + PATTERN_WIDTH];
                let expected = &detector.donors[index].sequence[donor..donor + PATTERN_WIDTH];
                let (score, identities) = compare_window(observed, expected);
                if identities >= 3 && score >= 20 {
                    anchors.entry(index).or_default().push(Anchor {
                        query: start + 3 * query,
                        donor,
                        width: PATTERN_WIDTH,
                        score,
                        key,
                    });
                }
            }
        }
        Some(())
    })?;
    for (i, mut anchors) in anchors {
        let donor = &detector.donors[i];
        let (family, target) = &detector.families[donor.family];
        let label = Label { target, family, representative: &donor.id, layer: None };
        anchors.sort_unstable_by_key(|x| (x.query, x.donor, x.key));
        chain(&anchors, label, orientation, budget, hits)?;
    }
    Some(())
}

#[derive(Clone, Copy)]
struct Chain {
    first: usize,
    blocks: usize,
    crossing: usize,
    score: i32,
    audit_pair: Option<Pair>,
}

fn chain<'a>(
    anchors: &[Anchor],
    label: Label<'a>,
    orientation: Orientation,
    budget: &mut Budget,
    hits: &mut Vec<Locus<'a>>,
) -> Option<()> {
    let mut state: Vec<_> = anchors.iter().enumerate().map(|(i, a)| Chain {
        first: i, blocks: 1, crossing: 0, score: a.score, audit_pair: None,
    }).collect();
    for (i, &left) in anchors.iter().enumerate() {
        let after = i + 1 + anchors[i + 1..].partition_point(|x| x.query < left.end());
        let prefix = state[i];
        for (j, &right) in anchors.iter().enumerate().skip(after) {
            let observed = right.query - left.query;
            if observed > 3 * MAX_GAP + MAX_NET_INDEL_BASES {
                break;
            }
            budget.pair()?;
            let Some(donor_gap) = right.donor.checked_sub(left.donor) else { continue };
            if !(MIN_GAP..=MAX_GAP).contains(&donor_gap)
                || left.key == right.key || !compatible(observed, donor_gap) {
                continue;
            }
            let edge = pair(left, right, donor_gap, orientation);
            let blocks = prefix.blocks + 1;
            let score = prefix.score + right.score - edge.net_indel_bases.abs();
            if (blocks, score) > (state[j].blocks, state[j].score) {
                let audit_pair = match prefix.audit_pair {
                    Some(previous) if previous.changes_frame() || !edge.changes_frame() => previous,
                    _ => edge,
                };
                state[j] = Chain {
                    first: prefix.first,
                    blocks,
                    crossing: prefix.crossing + usize::from(edge.changes_frame()),
                    score,
                    audit_pair: Some(audit_pair),
                };
            }
        }
    }
    for (last, state) in anchors.iter().zip(state) {
        if let Some(edge) = state.audit_pair {
            propose(hits, Locus {
                label,
                read_interval: orientation.interval(anchors[state.first].query, last.end()),
                strand: orientation.strand(),
                anchor_blocks: state.blocks,
                cross_frame_links: state.crossing,
                anchor_score: state.score,
                pair: edge,
            })?;
        }
    }
    Some(())
}

fn reduced_key(residues: &[u8]) -> u64 {
    residues.iter().fold(0, |word, &aa| (word << 4) | u64::from(REDUCED[aa as usize]))
}

struct PreparedPair {
    marker: MotifPair,
    windows: [Vec<u8>; 2],
}

impl PreparedPair {
    fn fixed(&self, side: usize) -> &[usize] {
        if side == 0 { &self.marker.left_fixed } else { &self.marker.right_fixed }
    }
}

struct PairIndex {
    codons: Codons,
    pairs: Vec<PreparedPair>,
    postings: FxHashMap<(usize, u64), Vec<(usize, usize)>>,
    widths: Vec<usize>,
}

impl PairIndex {
    fn new(code: u8, input: Vec<MotifPair>) -> Result<Self> {
        ensure!(!input.is_empty(), "the motif index requires at least one pair");
        let mut pairs = Vec::new();
        let mut postings = FxHashMap::<_, Vec<_>>::default();
        let mut widths = BTreeSet::new();
        let mut names = BTreeSet::new();
        let mut residues = 0;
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
            for (side, window) in windows.iter().enumerate() {
                residues += window.len();
                ensure!(residues <= MAX_INDEX_RESIDUES, "motif pairs exceed the residue limit");
                widths.insert(window.len());
                postings.entry((window.len(), reduced_key(window))).or_default().push((pairs.len(), side));
            }
            pairs.push(PreparedPair { marker, windows });
        }
        postings.retain(|_, items| items.len() <= MAX_KEY_POSTINGS);
        Ok(Self { codons: Codons::new(genetic_code(code)?), pairs, postings, widths: widths.into_iter().collect() })
    }

    fn scan<'a>(
        &'a self,
        read: &[u8],
        orientation: Orientation,
        budget: &mut Budget,
        hits: &mut Vec<Locus<'a>>,
    ) -> Option<()> {
        let mut found = BTreeMap::<usize, [Vec<Anchor>; 2]>::new();
        each_orf(&self.codons, read, orientation.reverse, |start, orf| {
            for &width in &self.widths {
                if orf.len() < width {
                    continue;
                }
                let mask = (1u64 << (4 * width)) - 1;
                let mut word = reduced_key(&orf[..width - 1]);
                for (j, &aa) in orf[width - 1..].iter().enumerate() {
                    word = ((word << 4) | u64::from(REDUCED[aa as usize])) & mask;
                    let Some(postings) = self.postings.get(&(width, word)) else { continue };
                    budget.postings(postings.len())?;
                    for &(index, side) in postings {
                        let prepared = &self.pairs[index];
                        let observed = &orf[j..j + width];
                        let expected = &prepared.windows[side];
                        if prepared.fixed(side).iter().any(|&site| observed[site] != expected[site]) {
                            continue;
                        }
                        let (score, _) = compare_window(observed, expected);
                        found.entry(index).or_default()[side].push(Anchor {
                            query: start + 3 * j, donor: 0, width, score, key: 0,
                        });
                    }
                }
            }
            Some(())
        })?;
        for (id, [left, mut right]) in found {
            let marker = &self.pairs[id].marker;
            let label = Label { target: &marker.target, family: &marker.family, representative: &marker.id,
                                layer: Some(&marker.layer) };
            right.sort_unstable_by_key(|a| a.query);
            for left in left {
                let first = right.partition_point(|a| a.query < left.end());
                for &seen in &right[first..] {
                    let gap = seen.query - left.query;
                    if gap > 3 * marker.gap_max_aa + MAX_NET_INDEL_BASES {
                        break;
                    }
                    budget.pair()?;
                    let donor_gap = ((gap + 1) / 3).clamp(marker.gap_min_aa, marker.gap_max_aa);
                    if !compatible(gap, donor_gap) {
                        continue;
                    }
                    let edge = pair(left, Anchor { donor: donor_gap, ..seen }, donor_gap, orientation);
                    propose(hits, Locus {
                        label,
                        read_interval: orientation.interval(left.query, seen.end()),
                        strand: orientation.strand(),
                        anchor_blocks: 2,
                        cross_frame_links: usize::from(edge.changes_frame()),
                        anchor_score: left.score + seen.score - edge.net_indel_bases.abs(),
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

    const DONOR: &str = concat!(
        "MIKWFQTPGADNVHSLERYCWQFLPGDRSNHYVATIEKMCHVQREQPKALD",
        "TNFGLMQVCAKEIRPLYNWDSHTVGRFQMGSKIAYRECHTDVNPASLMKQ",
    );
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
            layer: "lineage_core".into(),
        }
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
    fn representative_anchors_cross_a_local_frame_change() {
        let pack = serde_json::from_value(serde_json::json!({
            "genetic_code": 1, "families": [{
                "target": "mitochondrion", "id": "test",
                "representatives": [{"id":"ref","sequence":DONOR}]
            }]
        })).unwrap();
        let scanner = Scanner::new(pack).unwrap();
        for delta in [-1, 1] {
            let mut read = dna(DONOR);
            let junction = 3 * 49 + 1;
            if delta > 0 {
                read.insert(junction, b'T');
            } else {
                read.remove(junction);
            }
            let got = scanner.detect(&read);
            assert!(!got.truncated);
            let hit = got.hits.iter().find(|h| h.strand == '+' && h.cross_frame_links > 0).unwrap();
            assert!(hit.anchor_blocks >= 2);
            assert_eq!(hit.pair.net_indel_bases, delta);
        }
    }
}
