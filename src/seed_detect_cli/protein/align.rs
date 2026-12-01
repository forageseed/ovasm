//! Local alignment of a translated candidate to one observed family representative.

use std::ops::Range;

use crate::panel::BLOSUM62;

mod simd;

const GAP_OPEN: i32 = 11;
const GAP_EXTEND: i32 = 1;
const SCORE_SHIFT: u32 = 32;
const PAIRED_SHIFT: u32 = 16;
const COUNT_MASK: i64 = u16::MAX as i64;
const SCORE_UNIT: i64 = 1 << SCORE_SHIFT;
const GAP_OPEN_RANK: i64 = (GAP_OPEN as i64) * SCORE_UNIT;
const GAP_EXTEND_RANK: i64 = (GAP_EXTEND as i64) * SCORE_UNIT;

const fn pair_delta(substitution: i8, identical: bool) -> i64 {
    ((substitution as i64) << SCORE_SHIFT) + (1 << PAIRED_SHIFT) + (identical as i64)
}

const fn packed_substitutions() -> [[i64; 20]; 20] {
    let mut weights = [[0; 20]; 20];
    let mut query = 0;
    while query < weights.len() {
        let mut family = 0;
        while family < weights[query].len() {
            weights[query][family] = pair_delta(BLOSUM62[query][family], query == family);
            family += 1;
        }
        query += 1;
    }
    weights
}

const PACKED_SUBSTITUTIONS: [[i64; 20]; 20] = packed_substitutions();

const fn residue_reward_bounds() -> [i32; 20] {
    let mut bounds = [0; 20];
    let mut a = 0;
    while a < bounds.len() {
        let mut b = 0;
        while b < bounds.len() {
            let forward = BLOSUM62[a][b] as i32;
            let reverse = BLOSUM62[b][a] as i32;
            if forward > bounds[a] {
                bounds[a] = forward;
            }
            if reverse > bounds[a] {
                bounds[a] = reverse;
            }
            b += 1;
        }
        a += 1;
    }
    bounds
}

const RESIDUE_REWARD: [i32; 20] = residue_reward_bounds();

fn envelope(query: &[u8], family: &[u8], lower_bound: i32) -> Option<(Vec<Range<usize>>, usize)> {
    let query_total: i32 = query.iter().map(|&aa| RESIDUE_REWARD[aa as usize]).sum();
    let mut family_total = 0;
    let family_prefix: Vec<_> = family.iter().map(|&aa| {
        family_total += RESIDUE_REWARD[aa as usize];
        family_total
    }).collect();
    if lower_bound > query_total.min(family_total) {
        return None;
    }

    // Prefix and suffix rewards bound the score of any path through a cell.
    // Gaps only reduce score. A path scoring at least L can reach
    // a row with query prefix P_i only at donor prefixes Q_j satisfying
    // P_i + L - P_total <= Q_j <= P_i + Q_total - L.
    let mut query_prefix = 0;
    let (mut begin, mut end, mut cells) = (0, 0, 0);
    let rows: Vec<_> = query.iter().map(|&aa| {
        query_prefix += RESIDUE_REWARD[aa as usize];
        let lo = query_prefix + lower_bound - query_total;
        let hi = query_prefix + family_total - lower_bound;
        while begin < family_prefix.len() && family_prefix[begin] < lo {
            begin += 1;
        }
        end = end.max(begin);
        while end < family_prefix.len() && family_prefix[end] <= hi {
            end += 1;
        }
        cells += end - begin;
        begin..end
    }).collect();
    Some((rows, cells))
}

/// Gapped BLOSUM62 bit score using the NCBI BLAST (10, 1) parameters.
/// The first gap residue costs 11 in both conventions.
pub(super) fn bit_score(score: i32) -> f64 {
    const LAMBDA: f64 = 0.243;
    const K: f64 = 0.024;
    if score <= 0 {
        return 0.0;
    }
    (LAMBDA * f64::from(score) - K.ln()) / std::f64::consts::LN_2
}

#[derive(Clone, Copy, Default)]
struct Score {
    // A signed score followed by two unsigned residue counts. Integer order
    // preserves the (score, paired, identical) tie-breaking order.
    rank: i64,
    query_start: u32,
    family_start: u32,
}

impl Score {
    fn weighted(self, delta: i32) -> Self {
        Self {
            rank: self.rank + (i64::from(delta) << SCORE_SHIFT),
            ..self
        }
    }

    fn extended(
        mut self,
        substitution: i8,
        identical: bool,
        query_pos: u32,
        family_pos: u32,
    ) -> Self {
        if self.value() == 0 {
            self.query_start = query_pos;
            self.family_start = family_pos;
        }
        self.rank += pair_delta(substitution, identical);
        self
    }

    fn value(self) -> i32 {
        (self.rank >> SCORE_SHIFT) as i32
    }

    fn choose(self, later: Self) -> Self {
        // The later candidate wins an exact tie, as with Iterator::max_by_key.
        if self.rank > later.rank {
            self
        } else {
            later
        }
    }
}

#[derive(Debug, Default, PartialEq, Eq)]
pub(super) struct Alignment {
    pub(super) query_start: usize,
    pub(super) query_end: usize,
    pub(super) family_start: usize,
    pub(super) family_end: usize,
    pub(super) score: i32,
    pub(super) paired: usize,
    pub(super) identical: usize,
}

#[derive(Debug, PartialEq, Eq)]
pub(super) struct Counts {
    pub(super) score: i32,
    pub(super) paired: usize,
    pub(super) identical: usize,
}

impl Counts {
    fn from_rank(rank: i64) -> Self {
        Self {
            score: (rank >> SCORE_SHIFT) as i32,
            paired: ((rank >> PAIRED_SHIFT) & COUNT_MASK) as usize,
            identical: (rank & COUNT_MASK) as usize,
        }
    }
}

impl From<Alignment> for Counts {
    fn from(alignment: Alignment) -> Self {
        Self { score: alignment.score, paired: alignment.paired, identical: alignment.identical }
    }
}

#[derive(Default)]
pub(super) struct Workspace {
    row: Vec<Score>,
    vertical: Vec<Score>,
    rank_row: Vec<i64>,
    rank_vertical: Vec<i64>,
    backend: simd::Backend,
    pub(super) simd_forward_cells: u64,
    pub(super) simd_reverse_cells: u64,
}

impl Workspace {
    pub(super) fn enable_simd(&mut self) {
        self.backend = simd::Backend::detect();
    }

    pub(super) fn backend_name(&self) -> &'static str {
        self.backend.name()
    }

    pub(super) fn local(&mut self, query: &[u8], family: &[u8]) -> Alignment {
        let cells = query.len() * family.len();
        if let Some(result) = self.backend.align::<true>(query, family, false, None, cells) {
            self.simd_forward_cells += cells as u64;
            return result;
        }
        self.align(query.iter().copied(), family)
    }

    /// A feasible ungapped score can exclude cells without excluding any
    /// optimal path, including ties. Return the number of cells actually used.
    pub(super) fn local_bounded(&mut self, query: &[u8], family: &[u8], lower_bound: i32) -> (Alignment, usize) {
        let full = query.len() * family.len();
        if lower_bound > 0 {
            if let Some((rows, cells)) = envelope(query, family, lower_bound) {
                if cells <= full - full / 4 {
                    if let Some(result) = self.backend.align::<true>(query, family, false, Some(&rows), cells) {
                        self.simd_forward_cells += cells as u64;
                        return (result, cells);
                    }
                    return (self.align_in_rows(query, family, &rows), cells);
                }
            }
        }
        (self.local(query, family), full)
    }

    fn align_in_rows(&mut self, query: &[u8], family: &[u8], rows: &[Range<usize>]) -> Alignment {
        let zero = Score::default();
        self.row.resize(family.len(), zero);
        self.row.fill(zero);
        self.vertical.resize(family.len(), zero);
        self.vertical.fill(zero);
        let mut best = zero;
        let mut end = (0, 0);
        let mut previous = 0..0;
        for (query_pos, (&query_aa, columns)) in query.iter().zip(rows).enumerate() {
            let substitutions = &BLOSUM62[query_aa as usize];
            let mut diagonal = columns.start.checked_sub(1).filter(|pos| previous.contains(pos))
                .map_or(zero, |pos| self.row[pos]);
            let mut left = zero;
            let mut horizontal = zero;
            // Row boundaries move monotonically. Only newly exposed columns
            // need their previous-row and gap states cleared.
            let exposed = columns.start.max(previous.end)..columns.end;
            if !exposed.is_empty() {
                self.row[exposed.clone()].fill(zero);
                self.vertical[exposed].fill(zero);
            }
            for (offset, ((&family_aa, above), vertical)) in family[columns.clone()].iter()
                .zip(&mut self.row[columns.clone()])
                .zip(&mut self.vertical[columns.clone()])
                .enumerate()
            {
                let family_pos = columns.start + offset;
                let paired = diagonal.extended(
                    substitutions[family_aa as usize], query_aa == family_aa,
                    query_pos as u32, family_pos as u32,
                );
                horizontal = left.weighted(-GAP_OPEN).choose(horizontal.weighted(-GAP_EXTEND));
                *vertical = above.weighted(-GAP_OPEN).choose(vertical.weighted(-GAP_EXTEND));
                let cell = paired.choose(horizontal).choose(*vertical);
                diagonal = *above;
                left = if cell.value() > 0 { cell } else { zero };
                *above = left;
                if left.rank > best.rank {
                    best = left;
                    end = (query_pos + 1, family_pos + 1);
                }
            }
            previous = columns.clone();
        }
        alignment(best, end)
    }

    pub(super) fn reversed_local(&mut self, query: &[u8], family: &[u8]) -> Alignment {
        self.align(query.iter().rev().copied(), family)
    }

    pub(super) fn reversed_counts(&mut self, query: &[u8], family: &[u8]) -> Counts {
        let cells = query.len() * family.len();
        if let Some(result) = self.backend.align::<false>(query, family, true, None, cells) {
            self.simd_reverse_cells += cells as u64;
            return result.into();
        }
        debug_assert!(family.len() <= u16::MAX as usize);
        self.rank_row.resize(family.len(), 0);
        self.rank_row.fill(0);
        self.rank_vertical.resize(family.len(), 0);
        self.rank_vertical.fill(0);
        let mut best = 0i64;
        for &query_aa in query.iter().rev() {
            let substitutions = &PACKED_SUBSTITUTIONS[query_aa as usize];
            let mut diagonal = 0;
            let mut left = 0;
            let mut horizontal = 0;
            for ((&family_aa, above), vertical) in family
                .iter()
                .zip(&mut self.rank_row)
                .zip(&mut self.rank_vertical)
            {
                let paired = diagonal + substitutions[family_aa as usize];
                horizontal = (left - GAP_OPEN_RANK).max(horizontal - GAP_EXTEND_RANK);
                *vertical = (*above - GAP_OPEN_RANK).max(*vertical - GAP_EXTEND_RANK);
                let cell = paired.max(horizontal).max(*vertical);
                diagonal = *above;
                // Start coordinates cannot affect the packed rank on a tie.
                // Reset scores of zero even when their residue counts are positive.
                left = if cell >= SCORE_UNIT { cell } else { 0 };
                *above = left;
                best = best.max(left);
            }
        }
        Counts::from_rank(best)
    }

    fn align(
        &mut self,
        query: impl ExactSizeIterator<Item = u8>,
        family: &[u8],
    ) -> Alignment {
        // The verifier's cell budget bounds the query length. A pair consumes
        // one family residue and the representative length limit bounds both counts.
        debug_assert!(query.len() <= u32::MAX as usize && family.len() <= u16::MAX as usize);
        let zero = Score::default();
        self.row.resize(family.len(), zero);
        self.row.fill(zero);
        self.vertical.resize(family.len(), zero);
        self.vertical.fill(zero);
        let mut best = zero;
        let mut end = (0, 0);
        for (query_pos, query_aa) in query.enumerate() {
            let substitutions = &BLOSUM62[query_aa as usize];
            let mut diagonal = zero;
            let mut left = zero;
            let mut horizontal = zero;
            for (family_pos, ((&family_aa, above), vertical)) in family
                .iter()
                .zip(self.row.iter_mut())
                .zip(self.vertical.iter_mut())
                .enumerate()
            {
                let paired = diagonal.extended(
                    substitutions[family_aa as usize],
                    query_aa == family_aa,
                    query_pos as u32,
                    family_pos as u32,
                );
                horizontal = left.weighted(-GAP_OPEN).choose(horizontal.weighted(-GAP_EXTEND));
                *vertical = above.weighted(-GAP_OPEN).choose(vertical.weighted(-GAP_EXTEND));
                let cell = paired.choose(horizontal).choose(*vertical);
                // Preserve the old row's value before overwriting it for this row.
                diagonal = *above;
                left = if cell.value() > 0 { cell } else { zero };
                *above = left;
                if left.rank > best.rank {
                    best = left;
                    end = (query_pos + 1, family_pos + 1);
                }
            }
        }
        alignment(best, end)
    }
}

fn alignment(best: Score, end: (usize, usize)) -> Alignment {
    let counts = Counts::from_rank(best.rank);
    Alignment {
        query_start: best.query_start as usize,
        query_end: end.0,
        family_start: best.family_start as usize,
        family_end: end.1,
        score: counts.score,
        paired: counts.paired,
        identical: counts.identical,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::panel::residue_code;

    // The unpacked recurrence keeps two score rows and one gap row. Compare
    // complete output to exercise tie resolution and the path's start positions.
    fn unpacked(query: &[u8], family: &[u8]) -> Alignment {
        #[derive(Clone, Copy, Default)]
        struct Entry {
            rank: (i32, usize, usize),
            start: (usize, usize),
        }
        impl Entry {
            fn weighted(mut self, delta: i32) -> Self {
                self.rank.0 += delta;
                self
            }
        }
        let mut previous = vec![Entry::default(); family.len() + 1];
        let mut current = previous.clone();
        let mut vertical = previous.clone();
        let mut best = Entry::default();
        let mut end = (0, 0);
        for (i, &a) in query.iter().enumerate() {
            let mut horizontal = Entry::default();
            for (j, &b) in family.iter().enumerate() {
                let mut diagonal = previous[j];
                if diagonal.rank.0 == 0 {
                    diagonal.start = (i, j);
                }
                diagonal.rank.0 += i32::from(BLOSUM62[a as usize][b as usize]);
                diagonal.rank.1 += 1;
                diagonal.rank.2 += usize::from(a == b);
                horizontal = [current[j].weighted(-GAP_OPEN), horizontal.weighted(-GAP_EXTEND)]
                    .into_iter().max_by_key(|entry| entry.rank).unwrap();
                vertical[j + 1] = [previous[j + 1].weighted(-GAP_OPEN), vertical[j + 1].weighted(-GAP_EXTEND)]
                    .into_iter().max_by_key(|entry| entry.rank).unwrap();
                let cell = [diagonal, horizontal, vertical[j + 1]]
                    .into_iter().max_by_key(|entry| entry.rank).unwrap();
                current[j + 1] = if cell.rank.0 > 0 { cell } else { Entry::default() };
                if current[j + 1].rank > best.rank {
                    best = current[j + 1];
                    end = (i + 1, j + 1);
                }
            }
            std::mem::swap(&mut previous, &mut current);
        }
        Alignment {
            query_start: best.start.0,
            query_end: end.0,
            family_start: best.start.1,
            family_end: end.1,
            score: best.rank.0,
            paired: best.rank.1,
            identical: best.rank.2,
        }
    }

    #[test]
    fn rolling_workspace_preserves_affine_paths_and_ties() {
        let mut scratch = Workspace::default();
        let sequences = [
            "",
            "AA",
            "DDD",
            "WW",
            "WWAWW",
            "WWWWWWAGGGGGGGWWWWW",
            "AWWWWSTRTQNFWWWWA",
            "DENQQEDDENQQEDDENQ",
            "MCPHIPNDWYVFPPTFVVVSS",
            "TTDEMCPHIPNDWYVFWWPPPFTDEACKKRVVVSS",
        ];
        let encoded: Vec<Vec<u8>> = sequences
            .into_iter()
            .map(|seq| seq.bytes().map(|aa| residue_code(aa).unwrap()).collect())
            .collect();
        for query in &encoded {
            for family in &encoded {
                assert_eq!(scratch.local(query, family), unpacked(query, family));
            }
        }
    }

    #[test]
    fn rank_only_reverse_matches_unpacked_scores_pairs_and_identity() {
        // Includes zero-score substitutions, ties, reset to a new locus,
        // different query and donor lengths, and room for affine gap paths.
        let peptides = [
            "", "A", "G", "DDD", "WW", "WWAWW", "WWWWWWAGGGGGGGWWWWW",
            "AWWWWSTRTQNFWWWWA", "DENQQEDDENQQEDDENQ",
            "MCPHIPNDWYVFPPTFVVVSS", "TTDEMCPHIPNDWYVFWWPPPFTDEACKKRVVVSS",
        ];
        let encoded: Vec<_> = peptides.iter().map(|seq| {
            seq.bytes().map(|aa| residue_code(aa).unwrap()).collect::<Vec<_>>()
        }).collect();
        let mut scratch = Workspace::default();
        for query in &encoded {
            let reversed: Vec<_> = query.iter().rev().copied().collect();
            for family in &encoded {
                let expected = Counts::from(unpacked(&reversed, family));
                assert_eq!(scratch.reversed_counts(query, family), expected);
                assert_eq!(Counts::from(scratch.reversed_local(query, family)), expected);
            }
        }
    }

    #[test]
    fn score_envelope_preserves_affine_paths_counts_and_ties() {
        let peptides = [
            "", "A", "G", "AWAWAW", "AWAWAWAWAW", "WWWWWWGGGGGGGWWWWWW",
            "MCPHIPNDWYVFPPTFVVVSS", "MCPHIPNDWYVGICPTFVVVSS",
            "CWWWWCMPHIPNDWYVFPPTFVVVSSCAQ", "STNQPRMCPHIPNDWYVFPPTFVVVSSALMD",
        ];
        let encoded: Vec<Vec<_>> = peptides.iter().map(|sequence| {
            sequence.bytes().map(|aa| residue_code(aa).unwrap()).collect()
        }).collect();
        let mut scratch = Workspace::default();
        let mut used_envelope = 0;
        for query in &encoded {
            for family in &encoded {
                let expected = unpacked(query, family);
                for lower in [0, expected.score / 2, expected.score] {
                    let (got, cells) = scratch.local_bounded(query, family, lower);
                    assert_eq!(got, expected);
                    used_envelope += usize::from(cells < query.len() * family.len());
                }
            }
        }
        assert!(used_envelope > encoded.len());
        let query = &encoded[6];
        let expected = unpacked(query, query);
        let (_, cells) = scratch.local_bounded(query, query, expected.score);
        assert_eq!(cells, query.len());
    }
}
