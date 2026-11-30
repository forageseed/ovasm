//! Local alignment of a translated candidate to one observed family representative.

use crate::panel::BLOSUM62;

const GAP_OPEN: i32 = 11;
const GAP_EXTEND: i32 = 1;

#[derive(Clone, Copy, Default)]
struct Score {
    value: i32,
    query_start: usize,
    family_start: usize,
    paired: usize,
    identical: usize,
}

impl Score {
    fn weighted(self, delta: i32) -> Self {
        Self { value: self.value + delta, ..self }
    }

    fn extended(mut self, query: u8, family: u8, query_pos: usize, family_pos: usize) -> Self {
        if self.value == 0 {
            self.query_start = query_pos;
            self.family_start = family_pos;
        }
        self.value += i32::from(BLOSUM62[query as usize][family as usize]);
        self.paired += 1;
        self.identical += usize::from(query == family);
        self
    }

    fn rank(self) -> (i32, usize, usize) {
        (self.value, self.paired, self.identical)
    }
}

#[derive(Default)]
pub(super) struct Alignment {
    pub(super) query_start: usize,
    pub(super) query_end: usize,
    pub(super) family_start: usize,
    pub(super) family_end: usize,
    pub(super) score: i32,
    pub(super) paired: usize,
    pub(super) identical: usize,
}

pub(super) fn local(query: &[u8], family: &[u8]) -> Alignment {
    let mut previous = vec![Score::default(); family.len() + 1];
    let mut current = previous.clone();
    let mut vertical = previous.clone();
    let mut best = Score::default();
    let mut end = (0, 0);
    for (query_pos, &query_aa) in query.iter().enumerate() {
        let mut horizontal = Score::default();
        for (family_pos, &family_aa) in family.iter().enumerate() {
            let column = family_pos + 1;
            let diagonal = previous[family_pos].extended(query_aa, family_aa, query_pos, family_pos);
            horizontal = [current[family_pos].weighted(-GAP_OPEN), horizontal.weighted(-GAP_EXTEND)]
                .into_iter().max_by_key(|entry| entry.rank()).unwrap();
            vertical[column] = [previous[column].weighted(-GAP_OPEN), vertical[column].weighted(-GAP_EXTEND)]
                .into_iter().max_by_key(|entry| entry.rank()).unwrap();
            let cell = [diagonal, horizontal, vertical[column]]
                .into_iter().max_by_key(|entry| entry.rank()).unwrap();
            current[column] = if cell.value > 0 { cell } else { Score::default() };
            if current[column].rank() > best.rank() {
                best = current[column];
                end = (query_pos + 1, column);
            }
        }
        std::mem::swap(&mut previous, &mut current);
    }
    Alignment {
        query_start: best.query_start,
        query_end: end.0,
        family_start: best.family_start,
        family_end: end.1,
        score: best.value,
        paired: best.paired,
        identical: best.identical,
    }
}
