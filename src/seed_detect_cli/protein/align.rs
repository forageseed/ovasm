//! Local alignment of a translated candidate to one observed family representative.

use crate::panel::BLOSUM62;

const GAP_OPEN: i32 = 11;
const GAP_EXTEND: i32 = 1;
const SCORE_SHIFT: u32 = 32;
const PAIRED_SHIFT: u32 = 16;
const COUNT_MASK: i64 = u16::MAX as i64;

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
        self.rank += (i64::from(substitution) << SCORE_SHIFT)
            + (1 << PAIRED_SHIFT)
            + i64::from(identical);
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

#[derive(Default)]
pub(super) struct Workspace {
    row: Vec<Score>,
    vertical: Vec<Score>,
}

impl Workspace {
    pub(super) fn local(&mut self, query: &[u8], family: &[u8]) -> Alignment {
        self.align(query.iter().copied(), family)
    }

    pub(super) fn reversed_local(&mut self, query: &[u8], family: &[u8]) -> Alignment {
        self.align(query.iter().rev().copied(), family)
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
        Alignment {
            query_start: best.query_start as usize,
            query_end: end.0,
            family_start: best.family_start as usize,
            family_end: end.1,
            score: best.value(),
            paired: ((best.rank >> PAIRED_SHIFT) & COUNT_MASK) as usize,
            identical: (best.rank & COUNT_MASK) as usize,
        }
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
}
