//! Project short-anchor clusters onto local query windows.

use std::ops::Range;
use std::time::Instant;

use super::{align, required_pairs, score_lead, Anchor, MIN_SCORE, PATTERN_WIDTH};

pub(super) fn windows(pairs: &[(Anchor, Anchor)], family_len: usize, outer: Range<usize>) -> Vec<Range<usize>> {
    let margin = (family_len / 3).clamp(24, 180);
    if outer.len() <= family_len + 2 * margin || pairs.len() > 2048 {
        return Vec::new();
    }
    let mut projected = Vec::with_capacity(pairs.len());
    for &(a, b) in pairs {
        // Project both anchors to the two ends of the same representative.
        // Large internal shifts receive the longer of the two projections.
        let da = a.query as isize - a.donor as isize;
        let db = b.query as isize - b.donor as isize;
        let lo = ((da.min(db) - margin as isize).max(0) as usize).max(outer.start);
        let hi = ((da.max(db) + (family_len + margin) as isize).max(0) as usize).min(outer.end);
        if lo < hi {
            projected.push(lo..hi);
        }
    }
    projected.sort_unstable_by_key(|region| region.start);
    let mut clusters: Vec<Range<usize>> = Vec::new();
    for region in projected {
        if let Some(last) = clusters.last_mut().filter(|last| region.start <= last.end) {
            last.end = last.end.max(region.end);
        } else {
            clusters.push(region);
        }
    }
    let compact: usize = clusters.iter().map(Range::len).sum();
    if compact * 5 > outer.len() * 4 || clusters.len() > 8 {
        return Vec::new();
    }
    clusters
}

#[derive(Default)]
pub(super) struct Trial {
    pub(super) hit: Option<align::Alignment>,
    pub(super) cells: usize,
    pub(super) bounded_cells_avoided: usize,
    pub(super) windows_aligned: u64,
    pub(super) seed_lookup_ns: u64,
}

pub(super) fn align_clusters(
    workspace: &mut align::Workspace,
    residues: &[u8],
    family: &[u8],
    pairs: &[(Anchor, Anchor)],
    outer: Range<usize>,
    clusters: &[Range<usize>],
) -> Trial {
    let border = (family.len() / 12).clamp(12, 32);
    let mut trial = Trial::default();
    let mut best: Option<align::Alignment> = None;
    let mut edge_hit = false;
    for range in clusters {
        let window = &residues[range.clone()];
        // A lower bound computed in the larger window is not necessarily
        // feasible here. Recompute the ungapped score on the local diagonal.
        let seed_started = Instant::now();
        let lower = super::sparse::best_ungapped_score(window, family, pairs, range.start);
        trial.seed_lookup_ns += seed_started.elapsed().as_nanos() as u64;
        let (mut hit, cells) = workspace.local_bounded(window, family, lower);
        trial.cells += cells;
        trial.bounded_cells_avoided += window.len() * family.len() - cells;
        trial.windows_aligned += 1;
        hit.query_start += range.start;
        hit.query_end += range.start;
        if hit.score >= MIN_SCORE {
            edge_hit |= (range.start > outer.start && hit.query_start - range.start < border)
                || (range.end < outer.end && range.end - hit.query_end < border);
        }
        let rank = |aln: &align::Alignment| (aln.score, aln.paired, aln.identical);
        if best.as_ref().is_none_or(|old| {
            rank(&hit) > rank(old)
                || (rank(&hit) == rank(old)
                    && (hit.query_end, hit.family_end) < (old.query_end, old.family_end))
        }) {
            best = Some(hit);
        }
    }
    if let Some(mut hit) = best {
        let supports = |a: Anchor| {
            (hit.query_start..hit.query_end).contains(&(a.query + PATTERN_WIDTH / 2))
                && (hit.family_start..hit.family_end).contains(&(a.donor + PATTERN_WIDTH / 2))
        };
        // Weak alignments and alignments reaching a cut require the old window.
        if !edge_hit && hit.score >= MIN_SCORE + score_lead(hit.score)
            && hit.paired >= required_pairs(family.len())
            && pairs.iter().any(|&(a, b)| supports(a) && supports(b))
        {
            hit.query_start -= outer.start;
            hit.query_end -= outer.start;
            trial.hit = Some(hit);
        }
    }
    trial
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pair(q: usize) -> (Anchor, Anchor) {
        (Anchor { query: q, donor: 0, key: 1 },
         Anchor { query: q + 35, donor: 35, key: 2 })
    }

    #[test]
    fn distant_seed_clusters_are_extended_and_the_best_is_selected() {
        let donor: Vec<u8> = (0..80).map(|i| ((i * 43 + i / 9) % 20) as u8).collect();
        let mut read = vec![18; 1400];
        read[160..240].copy_from_slice(&donor);
        read[950..1030].copy_from_slice(&donor);
        read[950 + 75] = 18;
        let (pairs, outer) = ([pair(160), pair(950)], 0..1400);
        let ranges = windows(&pairs, donor.len(), outer.clone());
        assert_eq!(ranges.len(), 2);
        let mut scratch = align::Workspace::default();
        let got = align_clusters(&mut scratch, &read, &donor, &pairs, outer, &ranges);
        assert_eq!(got.windows_aligned, 2);
        assert_eq!(got.hit.unwrap().query_start, 160);
        assert!(got.cells < read.len() * donor.len());
    }

    #[test]
    fn an_alignment_at_a_trimmed_edge_requires_full_verification() {
        let donor: Vec<u8> = (0..80).map(|i| ((i * 13 + i / 5) % 20) as u8).collect();
        let mut read = vec![18; 400];
        read[30..110].copy_from_slice(&donor);
        let got = align_clusters(&mut align::Workspace::default(), &read, &donor,
                                 &[pair(30)], 0..400, &[30..170]);
        assert_eq!(got.windows_aligned, 1);
        assert!(got.hit.is_none());
    }
}
