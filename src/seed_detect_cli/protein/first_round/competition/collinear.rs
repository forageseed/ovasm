//! Short translated anchors chained in original read coordinates for ONT.
//!
//! Each chain stays on one strand and one reference protein. Adjacent exact
//! anchors can change frame across a small, bounded indel between them.

use rustc_hash::FxHashMap;

use super::{Locus, Marker, Translation, STOP};

const WIDTH: usize = 6;
const WIDTH_BP: usize = 3 * WIDTH;
const MASK: u64 = (1 << (5 * WIDTH)) - 1;
const MAX_GAP: usize = 150;
const MAX_POSTINGS: usize = 32;
const MAX_ANCHORS: usize = 32_768;
const MIN_COVERED: usize = 96;
const MIN_DIVERGENT_COVERED: usize = 120;
const MIN_DIVERGENT_ANCHORS: usize = 8;

#[derive(Clone, Copy)]
struct Posting {
    representative: usize,
    reference_bp: usize,
}

#[derive(Clone, Copy)]
struct Anchor {
    read_bp: usize,
    reference_bp: usize,
}

#[derive(Clone, Copy)]
struct Chain {
    first: usize,
    covered: usize,
    anchors: usize,
}

#[derive(Default)]
pub(super) struct WordIndex {
    representatives: Vec<usize>,
    words: FxHashMap<u64, Vec<Posting>>,
}

impl WordIndex {
    pub(super) fn add(&mut self, marker: usize, residues: &[u8]) {
        let representative = self.representatives.len();
        self.representatives.push(marker);
        for (offset, word) in residues.windows(WIDTH).enumerate() {
            let diversity = word.iter().fold(0u32, |mask, aa| mask | (1 << aa));
            if diversity.count_ones() < 4 {
                continue;
            }
            let key = word.iter().fold(0, |w, &a| (w << 5) | u64::from(a));
            let postings = self.words.entry(key).or_default();
            if postings.len() <= MAX_POSTINGS {
                postings.push(Posting { representative, reference_bp: 3 * offset });
            }
        }
    }

    pub(super) fn finish(&mut self) {
        self.words.retain(|_, postings| postings.len() <= MAX_POSTINGS);
    }

    pub(super) fn scan(&self, read: &[u8], translations: &[Translation], markers: &[Marker]) -> Option<Vec<Locus>> {
        let mut loci = Vec::new();
        let mut total = 0;
        for table in translations {
            for reverse in [false, true] {
                let mut by_representative = FxHashMap::<usize, Vec<Anchor>>::default();
                for frame in 0..3.min(read.len()) {
                    let mut word = 0;
                    let mut length = 0;
                    for (i, aa) in table.codons.frame(read, frame, reverse).enumerate() {
                        if aa == STOP {
                            word = 0;
                            length = 0;
                            continue;
                        }
                        word = ((word << 5) | u64::from(aa)) & MASK;
                        length += 1;
                        if length < WIDTH {
                            continue;
                        }
                        let Some(postings) = self.words.get(&word) else { continue };
                        let read_bp = frame + 3 * (i + 1 - WIDTH);
                        for &Posting { representative, reference_bp } in postings {
                            let marker = self.representatives[representative];
                            if markers[marker].codes & table.mask != 0 {
                                total += 1;
                                if total > MAX_ANCHORS {
                                    // Insufficient reliable evidence, never a foreign veto.
                                    return None;
                                }
                                by_representative.entry(representative).or_default()
                                    .push(Anchor { read_bp, reference_bp });
                            }
                        }
                    }
                }
                for (representative, mut anchors) in by_representative {
                    if anchors.len() * WIDTH_BP < MIN_COVERED {
                        continue;
                    }
                    anchors.sort_unstable_by_key(|a| (a.read_bp, a.reference_bp));
                    let marker = self.representatives[representative];
                    for block in anchors.chunk_by(|a, b| b.read_bp - a.read_bp <= MAX_GAP) {
                        for locus in chain(block, marker) {
                            let mut locus = locus;
                            if reverse {
                                [locus.start, locus.end] = [read.len() - locus.end, read.len() - locus.start];
                            }
                            loci.push(locus);
                        }
                    }
                }
            }
        }
        Some(loci)
    }
}

fn chain(anchors: &[Anchor], marker: usize) -> Vec<Locus> {
    let mut paths = Vec::<Chain>::with_capacity(anchors.len());
    let mut candidates = Vec::new();
    for (i, current) in anchors.iter().enumerate() {
        let mut best = Chain { first: i, covered: WIDTH_BP, anchors: 1 };
        for (p, prior) in anchors[..i].iter().enumerate().rev() {
            let dq = current.read_bp - prior.read_bp;
            if dq > MAX_GAP {
                break;
            }
            if dq == 0 || current.reference_bp <= prior.reference_bp {
                continue;
            }
            let dr = current.reference_bp - prior.reference_bp;
            // Overlapping anchors must describe exactly the same coding bases.
            // Disjoint anchors allow a small drift on either side of a frameshift.
            if dq.min(dr) < WIDTH_BP {
                if dq != dr { continue; }
            } else if dq.abs_diff(dr) > 2 + dr / 16 {
                continue;
            }
            let covered = paths[p].covered + dq.min(WIDTH_BP);
            if covered > best.covered {
                best = Chain { first: paths[p].first, covered, anchors: paths[p].anchors + 1 };
            }
        }
        paths.push(best);
        let start = anchors[best.first].read_bp;
        let end = current.read_bp + WIDTH_BP;
        let span = end - start;
        let dense = best.covered >= MIN_COVERED && 2 * best.covered >= span;
        let divergent = best.covered >= MIN_DIVERGENT_COVERED
            && best.anchors >= MIN_DIVERGENT_ANCHORS
            && 9 * best.covered >= 2 * span;
        if dense || divergent {
            candidates.push(Locus { marker, start, end, covered: best.covered });
        }
    }
    // Retain disjoint occurrences of the same protein but avoid giving a locus
    // extra weight just because several prefixes of its chain also qualify.
    candidates.sort_unstable_by_key(|p| (std::cmp::Reverse(p.covered), p.start, p.end));
    let mut loci = Vec::<Locus>::new();
    for candidate in candidates {
        if loci.iter().all(|&locus| locus.disjoint(candidate)) {
            loci.push(candidate);
        }
    }
    loci
}
