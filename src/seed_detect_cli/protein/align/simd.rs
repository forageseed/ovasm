//! Exact affine Smith-Waterman over independent anti-diagonal cells.

use std::cell::RefCell;
use std::ops::Range;
use std::sync::OnceLock;

use super::{Alignment, BLOSUM62, GAP_EXTEND, GAP_OPEN, RESIDUE_REWARD};

const PAD: usize = 8;
const COORD_BITS: u32 = 12;
const COORD_MASK: i32 = (1 << COORD_BITS) - 1;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Backend(Kind);

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Kind {
    #[default]
    Scalar,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    Avx2,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    Sse2,
    #[cfg(target_arch = "aarch64")]
    Neon,
}

impl Backend {
    pub(super) fn detect() -> Self {
        static SELECTED: OnceLock<Backend> = OnceLock::new();
        *SELECTED.get_or_init(|| {
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            {
                if std::arch::is_x86_feature_detected!("avx2") {
                    return Self(Kind::Avx2);
                }
                if std::arch::is_x86_feature_detected!("sse2") {
                    return Self(Kind::Sse2);
                }
            }
            #[cfg(target_arch = "aarch64")]
            if std::arch::is_aarch64_feature_detected!("neon") {
                return Self(Kind::Neon);
            }
            Self(Kind::Scalar)
        })
    }

    pub(super) fn name(self) -> &'static str {
        match self.0 {
            Kind::Scalar => "scalar",
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            Kind::Avx2 => "avx2",
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            Kind::Sse2 => "sse2",
            #[cfg(target_arch = "aarch64")]
            Kind::Neon => "neon",
        }
    }

    pub(super) fn align<const TRACE: bool>(
        self, query: &[u8], family: &[u8], reversed: bool, rows: Option<&[Range<usize>]>, cells: usize,
    ) -> Option<Alignment> {
        if self.0 == Kind::Scalar || cells < 12_000 || cells < 8 * (query.len() + family.len()) {
            return None;
        }
        self.run::<TRACE>(query, family, reversed, rows)
    }

    fn run<const TRACE: bool>(
        self, query: &[u8], family: &[u8], reversed: bool, rows: Option<&[Range<usize>]>,
    ) -> Option<Alignment> {
        if query.is_empty() || family.is_empty() {
            return Some(Alignment::default());
        }
        let encoding = Encoding::new(query, family)?;
        if self.0 == Kind::Scalar {
            return None;
        }
        SCRATCH.with(|scratch| {
            let mut scratch = scratch.borrow_mut();
            scratch.prepare::<TRACE>(query, family, reversed, encoding);
            // Backends are constructed by runtime feature detection or by the
            // unit tests after checking the exact feature they exercise.
            unsafe {
                match self.0 {
                    Kind::Scalar => None,
                    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
                    Kind::Avx2 => Some(avx2::matrix::<TRACE>(&mut scratch, query.len(), family.len(), rows, encoding)),
                    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
                    Kind::Sse2 => Some(sse2::matrix::<TRACE>(&mut scratch, query.len(), family.len(), rows, encoding)),
                    #[cfg(target_arch = "aarch64")]
                    Kind::Neon => Some(neon::matrix::<TRACE>(&mut scratch, query.len(), family.len(), rows, encoding)),
                }
            }
        })
    }
}

#[derive(Clone, Copy)]
struct Encoding {
    base: i32,
    unit: i32,
}

impl Encoding {
    fn new(query: &[u8], family: &[u8]) -> Option<Self> {
        if query.len() > (1 << (31 - COORD_BITS)) || family.len() > (1 << COORD_BITS) {
            return None;
        }
        // The paired and identical counts cannot exceed the shorter axis.
        // Mixed radix preserves (score, paired, identical) ordering in an i32.
        let base = (query.len().min(family.len()) + 1) as i64;
        let unit = base * base;
        let upper_score = |seq: &[u8]| seq.iter().map(|&aa| i64::from(RESIDUE_REWARD[aa as usize])).sum::<i64>();
        let upper = upper_score(query).min(upper_score(family));
        ((upper + 1) * unit - 1 <= i64::from(i32::MAX)).then_some(Self { base: base as i32, unit: unit as i32 })
    }

    fn result(self, rank: i32, start: i32, end: i32) -> Alignment {
        let counts = rank % self.unit;
        Alignment {
            score: rank / self.unit,
            paired: (counts / self.base) as usize,
            identical: (counts % self.base) as usize,
            query_start: (start >> COORD_BITS) as usize,
            family_start: (start & COORD_MASK) as usize,
            query_end: ((end >> COORD_BITS) + 1) as usize,
            family_end: ((end & COORD_MASK) + 1) as usize,
        }
    }
}

#[derive(Default)]
struct Diagonal {
    h: Vec<i32>,
    e: Vec<i32>,
    f: Vec<i32>,
    hs: Vec<i32>,
    es: Vec<i32>,
    fs: Vec<i32>,
}

impl Diagonal {
    fn prepare<const TRACE: bool>(&mut self, len: usize) {
        for state in [&mut self.h, &mut self.e, &mut self.f] {
            state.resize(len, 0);
            state.fill(0);
        }
        if TRACE {
            for state in [&mut self.hs, &mut self.es, &mut self.fs] {
                state.resize(len, 0);
                state.fill(0);
            }
        }
    }

    fn fence(&mut self, index: usize) {
        self.h[index] = 0;
        self.e[index] = 0;
        self.f[index] = 0;
    }
}

#[derive(Default)]
struct Scratch {
    diagonals: [Diagonal; 3],
    query: Vec<i32>,
    family: Vec<i32>,
    weighted_pairs: Vec<i32>,
}

thread_local! {
    static SCRATCH: RefCell<Scratch> = RefCell::new(Scratch::default());
}

impl Scratch {
    fn prepare<const TRACE: bool>(&mut self, query: &[u8], family: &[u8], reversed: bool, encoding: Encoding) {
        for diagonal in &mut self.diagonals {
            diagonal.prepare::<TRACE>(query.len() + PAD + 2);
        }
        self.query.clear();
        if reversed {
            self.query.extend(query.iter().rev().map(|&aa| i32::from(aa) << 5));
        } else {
            self.query.extend(query.iter().map(|&aa| i32::from(aa) << 5));
        }
        self.query.resize(query.len() + PAD, 0);
        self.family.clear();
        self.family.extend(family.iter().rev().map(|&aa| i32::from(aa)));
        self.family.resize(family.len() + PAD, 0);
        self.weighted_pairs.resize(20 * 32, 0);
        for (aa, row) in BLOSUM62.iter().enumerate() {
            for (bb, &substitution) in row.iter().enumerate() {
                self.weighted_pairs[(aa << 5) | bb] =
                    i32::from(substitution) * encoding.unit + encoding.base + i32::from(aa == bb);
            }
        }
    }
}

// Each lane indexes a query residue. On anti-diagonal d the family index is
// d - query_index. H/E/F at d-1 and H at d-2 are the only dependencies.
// Ranges produced by the score envelope are monotone, so each active
// anti-diagonal is contiguous and moves either fence at most one position.
macro_rules! wavefront {
    ($feature:literal, $lanes:literal, $groups:literal) => {
        #[target_feature(enable = $feature)]
        pub(super) unsafe fn matrix<const TRACE: bool>(
            work: &mut Scratch, query_len: usize, family_len: usize, rows: Option<&[Range<usize>]>,
            encoding: Encoding,
        ) -> Alignment {
            // All slices have one full vector of padding. Segment fences
            // supply inactive predecessor ranks and the tail mask clears
            // padding before these states can be read by another diagonal.
            unsafe {
                let zero = set(0);
                let positive = set(encoding.unit - 1);
                let open = set(encoding.unit * GAP_OPEN);
                let extend = set(encoding.unit * GAP_EXTEND);
                let lanes: [i32; $lanes] = std::array::from_fn(|i| i as i32);
                let lane = load(lanes.as_ptr());
                let offsets: [i32; $lanes] = std::array::from_fn(|i| ((1 << COORD_BITS) - 1) * i as i32);
                let offsets = load(offsets.as_ptr());
                let (mut best, mut best_start, mut best_end) = (zero, zero, set(i32::MAX));
                let (mut begin, mut end) = (0, 0);
                for d in 0..query_len + family_len - 1 {
                    if let Some(ranges) = rows {
                        while begin < query_len && begin + ranges[begin].end <= d {
                            begin += 1;
                        }
                        while end < query_len && end + ranges[end].start <= d {
                            end += 1;
                        }
                    } else {
                        begin = (d + 1).saturating_sub(family_len);
                        end = query_len.min(d + 1);
                    }
                    {
                        let [current, previous, older] = &mut work.diagonals;
                        current.fence(begin);
                        current.fence(end + 1);
                        let mut i = begin;
                        while i < end {
                            for _ in 0..$groups {
                                if i >= end {
                                    break;
                                }
                                let valid = greater(set((end - i) as i32), lane);
                                let q = load(work.query.as_ptr().add(i));
                                let f = load(work.family.as_ptr().add(family_len - 1 + i - d));
                                let delta = gather(work.weighted_pairs.as_ptr(), or(q, f));

                                let diagonal = load(older.h.as_ptr().add(i));
                                let pair = add(diagonal, delta);
                                let open_e = sub(load(previous.h.as_ptr().add(i + 1)), open);
                                let ext_e = sub(load(previous.e.as_ptr().add(i + 1)), extend);
                                let open_f = sub(load(previous.h.as_ptr().add(i)), open);
                                let ext_f = sub(load(previous.f.as_ptr().add(i)), extend);
                                let e = maximum(open_e, ext_e);
                                let f = maximum(open_f, ext_f);
                                let pe = maximum(pair, e);
                                let h = maximum(pe, f);
                                let active = and(greater(h, positive), valid);
                                let kept = and(h, active);
                                store(current.e.as_mut_ptr().add(i + 1), and(e, valid));
                                store(current.f.as_mut_ptr().add(i + 1), and(f, valid));
                                store(current.h.as_mut_ptr().add(i + 1), kept);
                                if TRACE {
                                    let pos = add(set(((i << COORD_BITS) | (d - i)) as i32), offsets);
                                    let pair_start = select(equal(diagonal, zero), pos, load(older.hs.as_ptr().add(i)));
                                    let e_start = select(greater(open_e, ext_e),
                                        load(previous.hs.as_ptr().add(i + 1)), load(previous.es.as_ptr().add(i + 1)));
                                    let f_start = select(greater(open_f, ext_f),
                                        load(previous.hs.as_ptr().add(i)), load(previous.fs.as_ptr().add(i)));
                                    let pe_start = select(greater(pair, e), pair_start, e_start);
                                    let start = select(greater(pe, f), pe_start, f_start);
                                    store(current.es.as_mut_ptr().add(i + 1), and(e_start, valid));
                                    store(current.fs.as_mut_ptr().add(i + 1), and(f_start, valid));
                                    store(current.hs.as_mut_ptr().add(i + 1), and(start, active));
                                    // A score tie must choose the same earliest row-major endpoint
                                    // as the scalar traversal, even though diagonals visit it later.
                                    let better = and(active, or(greater(kept, best),
                                        and(equal(kept, best), greater(best_end, pos))));
                                    best_start = select(better, start, best_start);
                                    best_end = select(better, pos, best_end);
                                    best = select(better, kept, best);
                                } else {
                                    best = maximum(best, kept);
                                }
                                i += $lanes;
                            }
                        }
                    }
                    work.diagonals.rotate_right(1);
                }
                let (mut ranks, mut starts, mut ends) = ([0; $lanes], [0; $lanes], [0; $lanes]);
                store(ranks.as_mut_ptr(), best);
                if TRACE {
                    store(starts.as_mut_ptr(), best_start);
                    store(ends.as_mut_ptr(), best_end);
                }
                let mut winner = 0;
                for i in 1..$lanes {
                    if ranks[i] > ranks[winner] || (ranks[i] == ranks[winner] && ends[i] < ends[winner]) {
                        winner = i;
                    }
                }
                if ranks[winner] == 0 {
                    Alignment::default()
                } else {
                    encoding.result(ranks[winner], starts[winner], ends[winner])
                }
            }
        }
    };
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
mod avx2 {
    use super::*;
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    type V = __m256i;
    use _mm256_add_epi32 as add;
    use _mm256_and_si256 as and;
    use _mm256_blendv_epi8 as blend;
    use _mm256_cmpeq_epi32 as equal;
    use _mm256_cmpgt_epi32 as greater;
    use _mm256_max_epi32 as maximum;
    use _mm256_or_si256 as or;
    use _mm256_set1_epi32 as set;
    use _mm256_sub_epi32 as sub;

    #[inline(always)]
    unsafe fn load(p: *const i32) -> V { unsafe { _mm256_loadu_si256(p.cast()) } }
    #[inline(always)]
    unsafe fn store(p: *mut i32, v: V) { unsafe { _mm256_storeu_si256(p.cast(), v) } }
    #[inline(always)]
    unsafe fn select(mask: V, yes: V, no: V) -> V { unsafe { blend(no, yes, mask) } }
    #[inline(always)]
    unsafe fn gather(table: *const i32, indices: V) -> V { unsafe { _mm256_i32gather_epi32::<4>(table, indices) } }

    wavefront!("avx2", 8, 1);
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
mod sse2 {
    use super::*;
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    type V = __m128i;
    use _mm_add_epi32 as add;
    use _mm_and_si128 as and;
    use _mm_cmpeq_epi32 as equal;
    use _mm_cmpgt_epi32 as greater;
    use _mm_or_si128 as or;
    use _mm_set1_epi32 as set;
    use _mm_sub_epi32 as sub;

    #[inline(always)]
    unsafe fn load(p: *const i32) -> V { unsafe { _mm_loadu_si128(p.cast()) } }
    #[inline(always)]
    unsafe fn store(p: *mut i32, v: V) { unsafe { _mm_storeu_si128(p.cast(), v) } }

    #[inline(always)]
    unsafe fn select(mask: V, yes: V, no: V) -> V {
        unsafe { or(and(mask, yes), _mm_andnot_si128(mask, no)) }
    }
    #[inline(always)]
    unsafe fn maximum(a: V, b: V) -> V { unsafe { select(greater(a, b), a, b) } }
    #[inline(always)]
    unsafe fn gather(table: *const i32, indices: V) -> V {
        let mut ids = [0i32; 4];
        unsafe {
            store(ids.as_mut_ptr(), indices);
            _mm_setr_epi32(*table.add(ids[0] as usize), *table.add(ids[1] as usize),
                           *table.add(ids[2] as usize), *table.add(ids[3] as usize))
        }
    }

    wavefront!("sse2", 4, 2);
}

#[cfg(target_arch = "aarch64")]
mod neon {
    use super::*;
    use std::arch::aarch64::*;

    type V = int32x4_t;
    use vaddq_s32 as add;
    use vandq_s32 as and;
    use vdupq_n_s32 as set;
    use vmaxq_s32 as maximum;
    use vorrq_s32 as or;
    use vsubq_s32 as sub;

    #[inline(always)]
    unsafe fn load(p: *const i32) -> V { unsafe { vld1q_s32(p) } }
    #[inline(always)]
    unsafe fn store(p: *mut i32, v: V) { unsafe { vst1q_s32(p, v) } }

    #[inline(always)]
    unsafe fn greater(a: V, b: V) -> V { unsafe { vreinterpretq_s32_u32(vcgtq_s32(a, b)) } }
    #[inline(always)]
    unsafe fn equal(a: V, b: V) -> V { unsafe { vreinterpretq_s32_u32(vceqq_s32(a, b)) } }
    #[inline(always)]
    unsafe fn select(mask: V, yes: V, no: V) -> V { unsafe { vbslq_s32(vreinterpretq_u32_s32(mask), yes, no) } }
    #[inline(always)]
    unsafe fn gather(table: *const i32, indices: V) -> V {
        let mut ids = [0i32; 4];
        unsafe {
            store(ids.as_mut_ptr(), indices);
            let values = ids.map(|i| *table.add(i as usize));
            load(values.as_ptr())
        }
    }

    wavefront!("neon", 4, 2);
}

#[cfg(test)]
mod tests {
    use super::*;
    use super::super::{envelope, Counts, Workspace};

    fn supported_backends() -> Vec<Backend> {
        let mut available = Vec::new();
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if std::arch::is_x86_feature_detected!("avx2") {
                available.push(Backend(Kind::Avx2));
            }
            if std::arch::is_x86_feature_detected!("sse2") {
                available.push(Backend(Kind::Sse2));
            }
        }
        #[cfg(target_arch = "aarch64")]
        if std::arch::is_aarch64_feature_detected!("neon") {
            available.push(Backend(Kind::Neon));
        }
        available
    }

    #[test]
    fn vector_score_trace_and_reverse_counts_equal_scalar() {
        let mut seed = 91u64;
        let mut random = |n: usize| (0..n).map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as u8 % 20
        }).collect::<Vec<_>>();
        let lengths = [0, 1, 2, 3, 4, 7, 8, 9, 15, 16, 17, 27, 31, 37, 59, 131];
        let mut scalar = Workspace::default();
        for backend in supported_backends() {
            for (i, &len) in lengths.iter().enumerate() {
                for &other in &lengths {
                    let query = random(len);
                    let mut family = random(other);
                    if i % 3 == 0 {
                        for (a, b) in family.iter_mut().zip(query.iter()).step_by(2) { *a = *b; }
                    }
                    let expected = scalar.local(&query, &family);
                    assert_eq!(backend.run::<true>(&query, &family, false, None).unwrap(), expected,
                               "{backend:?} {len} {other}");
                    let reverse = backend.run::<false>(&query, &family, true, None).unwrap();
                    assert_eq!(Counts::from(reverse), scalar.reversed_counts(&query, &family));
                    if let Some((rows, _)) = envelope(&query, &family, expected.score) {
                        assert_eq!(backend.run::<true>(&query, &family, false, Some(&rows)).unwrap(), expected);
                    }
                }
            }
            // Exact ties across diagonals and layers with long gap runs.
            let query = [vec![18; 22], vec![1; 19], vec![18; 22], vec![2; 13], vec![18; 25]].concat();
            let family = [vec![18; 22], vec![0; 9], vec![18; 25]].concat();
            assert_eq!(backend.run::<true>(&query, &family, false, None).unwrap(), scalar.local(&query, &family));
        }
    }

    #[test]
    fn packed_rank_capacity_has_scalar_fallback() {
        let large = vec![18; 4096];
        let backend = Backend::detect();
        assert!(Encoding::new(&large, &large).is_none());
        assert!(backend.align::<true>(&large, &large, false, None, large.len() * large.len()).is_none());
    }
}
