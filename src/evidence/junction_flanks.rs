use rustc_hash::FxHashMap;

use super::backbone_hits::SliceGraph;
use super::{Crossing, EvidenceParams, JUNCTION_MIN_SHARE};
use crate::kmer::CanonicalKmers;

type WordPositions = FxHashMap<u64, usize>;

#[derive(Clone, Copy)]
struct Flank {
    sequence: usize,
    forward: bool,
}

/// Verify the two immediately adjacent flanks at the predicted position on the read.
/// A chain can tally hundreds of matches from the same words in a repeat-rich window.
/// Only distinct, position-consistent words count toward a restored junction.
pub(super) struct JunctionFlanks {
    positions: Vec<WordPositions>,
    links: Vec<[Flank; 2]>,
}

impl JunctionFlanks {
    pub(super) fn new(graph: &SliceGraph<'_>, params: &EvidenceParams) -> Self {
        let anchor = params.min_anchor;
        let mut positions = Vec::new();
        let mut intervals = FxHashMap::default();
        let mut make = |(slice, forward): (usize, bool), offset: usize| {
            let slice = graph.slices[slice];
            let start = slice.start
                + if forward {
                    offset
                } else {
                    slice.len - offset - anchor
                };
            let sequence = *intervals.entry((slice.segment, start)).or_insert_with(|| {
                let seq = &graph.backbone.seqs[slice.segment][start..start + anchor];
                let mut words = CanonicalKmers::new(seq, params.k);
                let mut at: WordPositions = FxHashMap::default();
                while let Some((pos, word, forward)) = words.next_oriented() {
                    at.entry((word << 1) | u64::from(forward))
                        .and_modify(|q| *q = usize::MAX)
                        .or_insert(pos);
                }
                at.retain(|_, pos| *pos != usize::MAX);
                positions.push(at);
                positions.len() - 1
            });
            Flank { sequence, forward }
        };
        let links = graph
            .links
            .iter()
            .zip(&graph.overlaps)
            .map(|(&(from, to), &overlap)| {
                [
                    make(from, graph.slices[from.0].len - overlap - anchor),
                    make(to, overlap),
                ]
            })
            .collect();
        Self { positions, links }
    }

    pub(super) fn supports(&self, c: &Crossing, read: &[u8], params: &EvidenceParams) -> bool {
        let [left, right] = self.links[c.link];
        let [left, right] = if c.along { [left, right] } else { [right, left] };
        self.matches(
            left,
            c.along,
            read,
            c.to_start - params.min_anchor as i64,
            params,
        ) && self.matches(right, c.along, read, c.from_end, params)
    }

    fn matches(
        &self,
        flank: Flank,
        along: bool,
        read: &[u8],
        predicted: i64,
        params: &EvidenceParams,
    ) -> bool {
        let at = &self.positions[flank.sequence];
        let last = params.min_anchor - params.k;
        let needed = ((last + 1) as f32 * JUNCTION_MIN_SHARE).ceil() as usize;
        if at.len() < needed {
            return false;
        }
        let forward = flank.forward == along;
        let tol = params.diag_tol;
        let start = (predicted - tol).clamp(0, read.len() as i64) as usize;
        let end = (predicted + params.min_anchor as i64 + tol).clamp(0, read.len() as i64) as usize;
        let mut words = CanonicalKmers::new(&read[start..end], params.k);
        let mut seen = vec![false; last + 1];
        let mut hits = 0;
        while let Some((pos, word, strand)) = words.next_oriented() {
            let key = (word << 1) | u64::from(strand == forward);
            let Some(&offset) = at.get(&key) else {
                continue;
            };
            let placed = if forward { offset } else { last - offset };
            if !seen[offset] && ((start + pos) as i64 - placed as i64 - predicted).abs() <= tol {
                seen[offset] = true;
                hits += 1;
                if hits == needed {
                    return true;
                }
            }
        }
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::backbone_hits::SliceSpec;
    use crate::evidence::{revcomp, Graph};

    #[test]
    fn repeating_flank_cannot_supply_distinct_positioned_words() {
        let params = crate::junctions::hifi_evidence();
        let mut state = 422201u64;
        let unit: Vec<u8> = (0..59)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state & 3) as usize]
            })
            .collect();
        let left = unit.repeat(9);
        let right = revcomp(&left);
        let read = [left.as_slice(), right.as_slice()].concat();
        let side = left.len();
        let graph = Graph {
            names: vec!["left".into(), "right".into()],
            seqs: vec![left, right],
            links: vec![((0, true), (1, true))],
            overlaps: vec![0],
        };
        let slices = SliceGraph {
            backbone: &graph,
            slices: (0..2)
                .map(|segment| SliceSpec {
                    segment,
                    start: 0,
                    len: side,
                })
                .collect(),
            links: graph.links.clone(),
            overlaps: graph.overlaps.clone(),
        };
        let crossing = Crossing {
            link: 0,
            along: true,
            to_start: side as i64,
            from_end: side as i64,
            score: 4_000,
            share: 1.2,
        };
        assert!(!JunctionFlanks::new(&slices, &params).supports(&crossing, &read, &params));
    }
}
