//! Stage 4 (S4.2): self-correction of noisy organelle long reads (`ovasm assemble correct`).
//!
//! Organelle reads are hundreds to thousands of times deeper than the genome they come from, so
//! even at 85-93% read identity every true k-mer of a small k is seen many times while error
//! k-mers are mostly seen once. Solid k-mers (above the valley after the error peak of the count
//! histogram) form a de Bruijn graph of the organelle. Each read is corrected against it:
//!
//! - maximal runs of consecutive solid k-mers in the read are anchors;
//! - between two anchors the graph is searched for paths from the last k-mer of one to the first
//!   of the next whose length is close to the read's distance between them; the path closest to
//!   the read segment (edit distance) replaces it; an unbridged gap keeps the read's bases;
//! - read ends outside the first and last anchor are trimmed (nothing vouches for them).
//!
//! Rounds with increasing k (e.g. 17, then 25 on the corrected reads) resolve more repeats as the
//! reads get cleaner. Only counts >= 2 are stored: a Bloom filter absorbs first sightings.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{bail, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;

use crate::recruit::{peak_rss_mb, read_batches, Rec};

#[derive(Clone, Copy)]
pub struct CorrectParams {
    pub k: usize,
    /// Solid-count threshold; `None` picks the valley after the error peak.
    pub min_count: Option<u32>,
    /// Allowed relative length difference between a bridging path and the read gap.
    pub length_tolerance: f64,
    /// Longest read gap (bp) searched for a bridge.
    pub max_gap: usize,
    /// Search budget (graph steps) per gap.
    pub max_steps: usize,
    pub keep_ends: bool,
    /// A k-mer counts as solid only if its count reaches this fraction of its best sibling
    /// (same k-mer with a different first or last base): systematic errors such as homopolymer
    /// length calls recur in many reads but stay a minority beside the true k-mer.
    pub relative: f64,
    /// Auto threshold: at least this fraction of the solid k-mers' peak count. Systematic
    /// errors recur in many reads and pass the histogram valley in later rounds.
    pub peak_fraction: f64,
    /// Judge each read against a threshold from its own k-mer depth (high-error self-correction):
    /// a stretch at a fifth of the organelle's depth has no k-mer at the global threshold and was
    /// trimmed away whole (Nipponbare CLR: 76 kb at 24-88x beside 283x elsewhere).
    pub local_depth: bool,
    /// High-error long reads (PacBio CLR; `assemble correct --high-error`, set only by
    /// `ovasm run ont` when it detects them): the solid peak comes from the knee-guarded
    /// histogram scan (`valley_and_peak_hist`), anchors pulled back for a bridge stop at the
    /// previous bridge, anchored bases are not counted twice, and the bridge search visits each
    /// (k-mer, depth) state at most `BRIDGE_MAX_STATE_VISITS` times. Off: as before the CLR
    /// changes (`valley_and_peak_exact`, unbounded search).
    pub high_error: bool,
}

/// With `CorrectParams::high_error`: visits of one (k-mer, depth) state in a bridge search;
/// keeps bubbles while bounding the repeat/homopolymer blowup of noisy reads.
const BRIDGE_MAX_STATE_VISITS: u8 = 2;

/// Depth tiers below the global solid threshold: tier `t` uses `min_count >> t`. Two halvings
/// reach the organelle stretches a bait finds late (Nipponbare CLR: a fifth of the depth); a
/// nuclear read in the pool (1-2% of it) stays below and is trimmed, as without tiers. Four
/// halvings let those reads through correction into the bait (round-2 precision 0.89 -> 0.62).
const LOCAL_MAX_TIER: u8 = 2;
/// No tier's solid threshold goes under this count.
const LOCAL_MIN_SOLID: u32 = 6;

/// A read's depth tier: 0 when its k-mers' 90th-percentile count reaches half the solid peak,
/// else the halvings that bring the threshold down to its depth (at most `LOCAL_MAX_TIER`).
fn local_tier(seq: &[u8], counts: &FxHashMap<u64, u32>, k: usize, solid_peak: u32) -> u8 {
    let mut c: Vec<u32> = forward_kmers(seq, k)
        .into_iter()
        .map(|(_, v)| counts.get(&canon(v, k)).copied().unwrap_or(1))
        .collect();
    if c.is_empty() || solid_peak == 0 {
        return 0;
    }
    let i = (c.len() * 9 / 10).min(c.len() - 1);
    let p90 = *c.select_nth_unstable(i).1 as f64;
    let mut s = 2.0 * p90 / solid_peak as f64;
    let mut t = 0u8;
    while s < 1.0 && t < LOCAL_MAX_TIER {
        s *= 2.0;
        t += 1;
    }
    t
}

/// Solid and weak k-mer sets at threshold `min_count` (weak: a third of it, at least 2).
fn solid_sets(
    counts: &FxHashMap<u64, u32>,
    k: usize,
    min_count: u32,
    relative: f64,
) -> (FxHashSet<u64>, FxHashSet<u64>) {
    let weak = (min_count / 3).max(2);
    let entries: Vec<(u64, bool, bool)> = counts
        .par_iter()
        .filter(|&(_, &c)| c >= weak.min(min_count))
        .filter_map(|(&v, &c)| {
            let is_weak = c >= weak && trusted(counts, v, k, weak, relative);
            let is_solid = if weak <= min_count {
                is_weak && c >= min_count
            } else {
                c >= min_count && trusted(counts, v, k, min_count, relative)
            };
            (is_solid || is_weak).then_some((v, is_solid, is_weak))
        })
        .collect();
    let mut solid_set = FxHashSet::default();
    let mut weak_set = FxHashSet::default();
    solid_set.reserve(entries.len());
    weak_set.reserve(entries.len());
    for (v, is_solid, is_weak) in entries {
        if is_solid {
            solid_set.insert(v);
        }
        if is_weak {
            weak_set.insert(v);
        }
    }
    (solid_set, weak_set)
}

#[inline]
fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

const BASES: [u8; 4] = *b"ACGT";

/// Lookup table reversing and complementing four 2-bit bases in a byte.
const RC_BYTE: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut b = 0usize;
    while b < 256 {
        let b0 = ((b >> 6) & 3) ^ 3;
        let b1 = ((b >> 4) & 3) ^ 3;
        let b2 = ((b >> 2) & 3) ^ 3;
        let b3 = (b & 3) ^ 3;
        t[b] = ((b3 << 6) | (b2 << 4) | (b1 << 2) | b0) as u8;
        b += 1;
    }
    t
};

/// Reverse complement of a 2-bit packed k-mer.
#[inline]
fn rc_kmer(v: u64, k: usize) -> u64 {
    if k == 0 {
        return 0;
    }
    let n_bytes = (2 * k + 7) / 8;
    let mut r = 0u64;
    for i in 0..n_bytes {
        let byte = ((v >> (8 * i)) & 0xff) as usize;
        r |= (RC_BYTE[byte] as u64) << (56 - 8 * i);
    }
    r >> (64 - 2 * k)
}

#[inline]
fn canon(v: u64, k: usize) -> u64 {
    v.min(rc_kmer(v, k))
}

/// Forward 2-bit k-mers of a read with their start positions (windows with non-ACGT skipped).
fn forward_kmers(seq: &[u8], k: usize) -> Vec<(usize, u64)> {
    let mask = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let mut out = Vec::with_capacity(seq.len());
    let (mut v, mut valid) = (0u64, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        match code(b) {
            Some(c) => {
                v = ((v << 2) | c) & mask;
                valid += 1;
                if valid >= k {
                    out.push((i + 1 - k, v));
                }
            }
            None => valid = 0,
        }
    }
    out
}

#[inline]
fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Bloom filter holding k-mers seen at least once.
pub(crate) struct Bloom {
    bits: Vec<u64>,
    mask: u64,
}

impl Bloom {
    pub(crate) fn new(log2_bits: u32) -> Self {
        Self {
            bits: vec![0; 1 << (log2_bits - 6)],
            mask: (1u64 << log2_bits) - 1,
        }
    }

    /// Insert; returns whether the k-mer was (probably) present before.
    pub(crate) fn insert(&mut self, x: u64) -> bool {
        let h = mix64(x);
        let mut present = true;
        for i in 0..3 {
            let bit = (h.rotate_left(21 * i) ^ (h >> 7)) & self.mask;
            let (w, b) = ((bit >> 6) as usize, bit & 63);
            if self.bits[w] >> b & 1 == 0 {
                present = false;
                self.bits[w] |= 1 << b;
            }
        }
        present
    }
}

/// Solid-count threshold: the first local minimum of the count histogram (from 2 up), the
/// valley between the error peak and the organelle peak.
/// Most buckets of the k-mer count histogram (`solid_peak`); a count above it goes to one overflow
/// bucket, from which no peak is taken.
pub(crate) const HIST_MAX: usize = 1 << 22;

/// The valley after the error k-mers and the solid peak of `counts`, the histogram one bucket per
/// count up to the largest. With a 10,001-bucket histogram every count above 10,000 went to its
/// last bucket, and deep short reads of `run hybrid` (Nipponbare, single-copy mitochondrial
/// k-mers at ~1,877x, the plastid's far above) piled up there: the solid peak came out as 10,000,
/// the minimum count about 3,000, and the mitochondrion's own k-mers were all left out (code
/// audit 11-15; hybrid mitochondrion 66% of the gold, 276 substitutions).
pub(crate) fn valley_and_peak(counts: &FxHashMap<u64, u32>, high_error: bool) -> (u32, u32) {
    let top = counts.values().copied().max().unwrap_or(0) as usize;
    let len = top.min(HIST_MAX) + 2;
    let mut hist = vec![0u64; len];
    for &c in counts.values() {
        hist[(c as usize).min(len - 1)] += 1;
    }
    if high_error {
        valley_and_peak_hist(&hist)
    } else {
        valley_and_peak_exact(&hist)
    }
}

/// `valley_and_peak` of every read type but high-error long reads: the first valley and the
/// count with the most k-mers within +-10% of it.
fn valley_and_peak_exact(hist: &[u64]) -> (u32, u32) {
    let len = hist.len();
    let low = valley(hist);
    // The peak is the count with the most k-mers within +-10% of it, not the tallest single bucket:
    // at ~1,877x the single-copy k-mers spread over hundreds of buckets, a few hundred each, while
    // the error tail of real short reads runs to counts of 4-40 at thousands a bucket, and a wiggle
    // there could pass for the valley and then for the peak (review by Gemini, 11-15).
    let mut below = vec![0u64; len + 1];
    for c in 0..len {
        below[c + 1] = below[c] + hist[c];
    }
    let mass = |c: usize| {
        let (lo, hi) = (c - c / 10, (c + c / 10).min(len - 2));
        below[hi + 1] - below[lo]
    };
    let solid_peak = (low as usize..len - 1).max_by_key(|&c| (mass(c), hist[c])).unwrap_or(0) as u32;
    (low, solid_peak)
}

/// Valley and solid peak directly from a k-mer count histogram (last bucket `hist[len - 1]` is
/// the overflow bucket, excluded from peak evaluation).
pub(crate) fn valley_and_peak_hist(hist: &[u64]) -> (u32, u32) {
    let len = hist.len();
    if len < 2 {
        return (3, 0);
    }
    let low = valley(hist);
    // The peak is the count with the most k-mers within +-10% of it, not the tallest single bucket:
    // at ~1,877x the single-copy k-mers spread over hundreds of buckets, a few hundred each, while
    // the error tail of real short reads runs to counts of 4-40 at thousands a bucket, and a wiggle
    // there could pass for the valley and then for the peak (review by Gemini, 11-15).
    let mut below = vec![0u64; len + 1];
    for c in 0..len {
        below[c + 1] = below[c] + hist[c];
    }
    if (low as usize) + 1 >= len {
        return (low, 0);
    }
    let avg = |c: usize| -> f64 {
        let (lo, hi) = (c - c / 10, (c + c / 10).min(len - 2));
        (below[hi + 1] - below[lo]) as f64 / (hi - lo + 1) as f64
    };
    let mass_norm = |c: usize| -> f64 { avg(c) * (0.2 * c as f64).max(1.0) };
    // Bound how far `m_low` may advance down a decaying tail so it cannot discard most
    // non-error k-mers and lock onto a minor high-copy repeat bump or noisy tail wiggle.
    let rem_low = below[len - 1] - below[low as usize];
    let max_m_low = (low as usize).saturating_mul(4).min(len - 2);
    let mut m_low = low as usize;
    while m_low + 1 < max_m_low
        && hist[m_low] > 0
        && avg(m_low + 1) <= avg(m_low)
        && (below[len - 1] - below[m_low + 1]).saturating_mul(5) >= rem_low
    {
        m_low += 1;
    }
    let peak_cand = ((m_low + 1)..(len - 1)).max_by(|&a, &b| {
        mass_norm(a)
            .total_cmp(&mass_norm(b))
            .then_with(|| hist[a].cmp(&hist[b]))
    });
    if let Some(pc) = peak_cand {
        if avg(pc) > avg(m_low) * 1.05
            && mass_norm(pc) > mass_norm(low as usize)
            && mass_norm(pc) > mass_norm(m_low)
        {
            return (m_low as u32, pc as u32);
        }
    }
    let solid_peak = (low as usize..len - 1)
        .max_by(|&a, &b| {
            mass_norm(a)
                .total_cmp(&mass_norm(b))
                .then_with(|| hist[a].cmp(&hist[b]))
        })
        .unwrap_or(0) as u32;
    // Monotone-decay knee fallback: when `low >= 20` and the histogram only shows a minor wiggle
    // near `low` (`solid_peak <= low + max(low/4, 4)`), find the slope knee where 3-bin smoothed
    // mass stops decaying faster than 8% per step.
    if low >= 20 && solid_peak <= low + (low / 4).max(4) {
        let s = |x: usize| -> u128 { (hist[x - 1] + hist[x] + hist[x + 1]) as u128 };
        let end = (low as usize).saturating_sub(1).min(len.saturating_sub(2));
        if let Some(knee) = (6..end).find(|&c| {
            hist[c] > 0 && s(c) * 100 >= s(c - 1) * 92 && s(c + 1) * 100 >= s(c) * 92
        }) {
            let knee_peak = (knee..len - 1)
                .max_by(|&a, &b| {
                    mass_norm(a)
                        .total_cmp(&mass_norm(b))
                        .then_with(|| hist[a].cmp(&hist[b]))
                })
                .unwrap_or(0) as u32;
            return (knee as u32, knee_peak);
        }
    }
    (low, solid_peak)
}

fn valley(hist: &[u64]) -> u32 {
    for c in 3..hist.len().saturating_sub(1) {
        if hist[c] <= hist[c - 1] && hist[c] < hist[c + 1] {
            return c as u32;
        }
    }
    3
}

/// Count of `v` if it passes both the absolute threshold and the relative one against its
/// siblings (first or last base changed); `None` otherwise.
fn trusted(counts: &FxHashMap<u64, u32>, v: u64, k: usize, min: u32, relative: f64) -> bool {
    let c = match counts.get(&canon(v, k)) {
        Some(&c) if c >= min => c,
        _ => return false,
    };
    if relative <= 0.0 {
        return true;
    }
    let shift = 2 * (k - 1);
    let mut best = c;
    for b in 0..4u64 {
        let last = (v & !3) | b;
        let first = (v & !(3 << shift)) | (b << shift);
        for s in [last, first] {
            if s != v {
                if let Some(&n) = counts.get(&canon(s, k)) {
                    best = best.max(n);
                }
            }
        }
    }
    c as f64 >= relative * best as f64
}

/// Bounded depth-first search from `from` to `to` in the solid graph for paths of `lo..=hi`
/// steps; successors agreeing with the read's next base are tried first. Returns the spelled
/// bases (one per step) of up to `max_paths` paths.
#[allow(clippy::too_many_arguments)]
fn bridges(
    solid: &FxHashSet<u64>,
    k: usize,
    from: u64,
    to: u64,
    lo: usize,
    hi: usize,
    read_gap: &[u8],
    max_steps: usize,
    mut visited: Option<&mut FxHashMap<(u64, u16), u8>>,
) -> Vec<Vec<u8>> {
    let mask = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    if let Some(v) = visited.as_deref_mut() {
        v.clear();
    }
    let mut out = Vec::new();
    let mut steps = 0usize;
    // stack of (k-mer, depth, next successor index to try); path holds spelled bases
    let mut stack: Vec<(u64, usize, u8)> = vec![(from, 0, 0)];
    let mut path: Vec<u8> = Vec::new();
    while let Some(top) = stack.last_mut() {
        let (v, depth, tried) = *top;
        if tried == 4 || depth >= hi {
            stack.pop();
            path.pop();
            continue;
        }
        top.2 += 1;
        // try the read's base first, then the others in a fixed order
        let want = read_gap.get(depth).and_then(|&b| code(b)).unwrap_or(0);
        let c = (want + tried as u64) % 4;
        let next = ((v << 2) | c) & mask;
        if !solid.contains(&canon(next, k)) {
            continue;
        }
        steps += 1;
        if steps > max_steps || out.len() >= 8 {
            break;
        }
        if next == to && depth + 1 >= lo {
            path.push(BASES[c as usize]);
            out.push(path.clone());
            path.pop();
        }
        // A state at depth `hi` is popped unexpanded, so it is not pushed. High-error reads allow
        // `BRIDGE_MAX_STATE_VISITS` visits per (k-mer, depth) state.
        if depth + 1 < hi {
            if let Some(v) = visited.as_deref_mut() {
                let depth_key = u16::try_from(depth + 1).unwrap_or(u16::MAX);
                let visits = v.entry((next, depth_key)).or_insert(0);
                if *visits >= BRIDGE_MAX_STATE_VISITS {
                    continue;
                }
                *visits += 1;
            }
            path.push(BASES[c as usize]);
            stack.push((next, depth + 1, 0));
        }
    }
    out
}

/// Levenshtein distance (two rows).
fn edit_distance(a: &[u8], b: &[u8]) -> usize {
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut cur = vec![0; b.len() + 1];
    for i in 1..=a.len() {
        cur[0] = i;
        for j in 1..=b.len() {
            let sub = prev[j - 1] + usize::from(a[i - 1] != b[j - 1]);
            cur[j] = sub.min(prev[j] + 1).min(cur[j - 1] + 1);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

#[derive(Default, Clone, Copy, Serialize)]
pub struct ReadStats {
    pub bases_in: u64,
    pub bases_out: u64,
    pub anchored_bases: u64,
    pub gaps: u64,
    pub gaps_bridged: u64,
    pub trimmed_bases: u64,
}

impl std::ops::AddAssign for ReadStats {
    fn add_assign(&mut self, o: Self) {
        self.bases_in += o.bases_in;
        self.bases_out += o.bases_out;
        self.anchored_bases += o.anchored_bases;
        self.gaps += o.gaps;
        self.gaps_bridged += o.gaps_bridged;
        self.trimmed_bases += o.trimmed_bases;
    }
}

/// Correct one read; `None` when it has no solid anchor at all.
fn correct_read(
    seq: &[u8],
    solid_set: &FxHashSet<u64>,
    weak_set: &FxHashSet<u64>,
    min_count: u32,
    p: &CorrectParams,
) -> (Option<Vec<u8>>, ReadStats) {
    // a true k-mer can fall below the solid threshold by chance; a path may pass weak ones
    let weak = (min_count / 3).max(2);
    let k = p.k;
    let mut st = ReadStats {
        bases_in: seq.len() as u64,
        ..Default::default()
    };
    let km = forward_kmers(seq, k);
    // maximal runs of consecutive solid k-mers: (first index, last index) into `km`
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for (i, &(pos, v)) in km.iter().enumerate() {
        if !solid_set.contains(&canon(v, k)) {
            continue;
        }
        match runs.last_mut() {
            Some(r) if km[r.1].0 + 1 == pos && r.1 + 1 == i => r.1 = i,
            _ => runs.push((i, i)),
        }
    }
    if runs.is_empty() {
        st.trimmed_bases = seq.len() as u64;
        return (None, st);
    }
    let (first_pos, last_end) = (km[runs[0].0].0, km[runs[runs.len() - 1].1].0 + k);
    let mut out: Vec<u8> = Vec::with_capacity(seq.len());
    if p.keep_ends {
        out.extend_from_slice(&seq[..first_pos]);
    } else {
        st.trimmed_bases += first_pos as u64;
    }
    // first anchor in full
    out.extend_from_slice(&seq[first_pos..km[runs[0].1].0 + k]);
    st.anchored_bases += (km[runs[0].1].0 + k - first_pos) as u64;
    let mut visited: Option<FxHashMap<(u64, u16), u8>> = p.high_error.then(FxHashMap::default);
    // first k-mer index anchor A may be pulled back to: high-error reads stop at the k-mer the
    // previous bridge ended on; otherwise anchor A's own first k-mer, as before
    let mut floor_idx = runs[0].0;
    for w in runs.windows(2) {
        let (a, b) = (w[0], w[1]);
        let (apos, _) = km[a.1];
        let (bpos, _) = km[b.0];
        let (bend, _) = km[b.1];
        st.gaps += 1;
        // The k-mers at an anchor's edge can be solid errors (a homopolymer deletion yields the
        // same wrong k-mer in many reads), leaving no path between the anchors: retry with the
        // anchors pulled back so the bridge also replaces their edge.
        let mut bridged: Option<(usize, usize, Vec<u8>)> = None;
        let mut tried: Vec<(usize, usize, u32)> = Vec::new();
        let attempts = [
            (0, 0, min_count),
            (3, 0, min_count),
            (0, 3, min_count),
            (3, 3, min_count),
            (8, 8, min_count),
            (k, k, min_count),
            (0, 0, weak),
            (3, 3, weak),
        ];
        for (sa, sb, min) in attempts {
            let (sa, sb) = (sa.min(a.1.saturating_sub(floor_idx)), sb.min(b.1 - b.0));
            if tried.contains(&(sa, sb, min)) {
                continue;
            }
            tried.push((sa, sb, min));
            let active_set = if min == min_count { solid_set } else { weak_set };
            let (ia, ib) = (a.1 - sa, b.0 + sb);
            let (pa, va) = km[ia];
            let (pb, vb) = km[ib];
            let dist = pb - pa;
            if dist > p.max_gap {
                continue;
            }
            let gap = &seq[pa + k..pb + k];
            // short gaps: a few clustered indels shift the length by more than a fraction
            let slack = ((dist as f64 * p.length_tolerance).ceil() as usize).max(8);
            let cands = bridges(
                active_set,
                k,
                va,
                vb,
                dist.saturating_sub(slack).max(1),
                dist + slack,
                gap,
                p.max_steps,
                visited.as_mut(),
            );
            if let Some(best) = cands.into_iter().min_by_key(|c| edit_distance(c, gap)) {
                bridged = Some((ia, ib, best));
                break;
            }
        }
        match &bridged {
            Some((ia, ib, best)) => {
                // drop the part of anchor A after k-mer `ia`, already written
                out.truncate(out.len() - (apos - km[*ia].0));
                out.extend_from_slice(best);
                out.extend_from_slice(&seq[km[*ib].0 + k..bend + k]);
                st.gaps_bridged += 1;
            }
            None => {
                out.extend_from_slice(&seq[apos + k..bpos + k]);
                out.extend_from_slice(&seq[bpos + k..bend + k]);
            }
        }
        floor_idx = match bridged {
            Some((_, ib, _)) if p.high_error => ib,
            _ => b.0,
        };
        st.anchored_bases += if p.high_error {
            (bend + k).saturating_sub(bpos.max(apos + k))
        } else {
            bend + k - bpos
        } as u64;
    }
    if p.keep_ends {
        out.extend_from_slice(&seq[last_end..]);
    } else {
        st.trimmed_bases += (seq.len() - last_end) as u64;
    }
    st.bases_out = out.len() as u64;
    (Some(out), st)
}

#[derive(Serialize)]
pub struct RoundReport {
    pub k: usize,
    pub distinct_kmers_ge2: usize,
    pub min_count: u32,
    pub min_count_auto: bool,
    pub solid_kmers: usize,
    /// Count with the most solid k-mers (the organelle's k-mer depth).
    pub solid_peak: u32,
    /// Solid k-mers came from short reads.
    pub hybrid: bool,
    pub reads_in: u64,
    pub reads_out: u64,
    pub stats: ReadStats,
    pub seconds: f64,
    /// With local depth: (solid threshold, reads) of each tier below the global one.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub local_tiers: Vec<(u32, u64)>,
}

#[derive(Serialize)]
pub struct CorrectReport {
    pub chemistry: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub r10: Option<crate::r10_correct::R10Report>,
    pub rounds: Vec<RoundReport>,
    pub output: String,
    pub elapsed_seconds: f64,
    pub peak_rss_mb: Option<f64>,
}

fn load(inputs: &[PathBuf]) -> Result<Vec<Rec>> {
    let (rx, reader) = read_batches(inputs);
    let mut reads = Vec::new();
    for batch in rx {
        reads.extend(batch);
    }
    reader.join().expect("reader thread panicked")?;
    Ok(reads)
}

/// Canonical k-mers seen at least twice in `reads` (a Bloom filter absorbs first sightings).
fn count_kmers(reads: &[Rec], k: usize) -> FxHashMap<u64, u32> {
    let mut bloom = Bloom::new(30);
    let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
    for chunk in reads.chunks(4096) {
        let kms: Vec<Vec<u64>> = chunk
            .par_iter()
            .map(|r| {
                forward_kmers(&r.seq, k)
                    .into_iter()
                    .map(|(_, v)| canon(v, k))
                    .collect()
            })
            .collect();
        for v in kms.into_iter().flatten() {
            if let Some(c) = counts.get_mut(&v) {
                *c += 1;
            } else if bloom.insert(v) {
                counts.insert(v, 2);
            }
        }
    }
    counts
}

/// One correction round. Solid k-mers come from `short` reads when given (hybrid correction:
/// accurate reads with an unrelated error profile), otherwise from the long reads themselves.
fn round(
    reads: Vec<Rec>,
    short: Option<&[Rec]>,
    p: &CorrectParams,
) -> Result<(Vec<Rec>, RoundReport)> {
    let t0 = Instant::now();
    let k = p.k;
    let counts = count_kmers(short.unwrap_or(&reads), k);
    let (low, solid_peak) = valley_and_peak(&counts, p.high_error);
    let min_count = p
        .min_count
        .unwrap_or_else(|| low.max((p.peak_fraction * solid_peak as f64) as u32));
    let distinct = counts.len();
    let solid_kmers = counts.values().filter(|&&c| c >= min_count).count();
    let tiers: Vec<u8> = if p.local_depth && short.is_none() {
        reads.par_iter().map(|r| local_tier(&r.seq, &counts, k, solid_peak)).collect()
    } else {
        Vec::new()
    };
    let tier_min = |t: u8| {
        if t == 0 {
            min_count
        } else {
            (min_count >> t).max(LOCAL_MIN_SOLID).min(min_count)
        }
    };
    let mut local_tiers: Vec<(u32, u64)> = Vec::new();
    let mut sets: Vec<(u32, FxHashSet<u64>, FxHashSet<u64>)> = Vec::new();
    for t in 0..=tiers.iter().copied().max().unwrap_or(0) {
        let n = tiers.iter().filter(|&&x| x == t).count() as u64;
        let mc = tier_min(t);
        if t > 0 {
            local_tiers.push((mc, n));
        }
        let (s, w) = if t == 0 || n > 0 {
            solid_sets(&counts, k, mc, p.relative)
        } else {
            (FxHashSet::default(), FxHashSet::default())
        };
        sets.push((mc, s, w));
    }
    drop(counts);
    let results: Vec<(Option<Vec<u8>>, ReadStats)> = reads
        .par_iter()
        .enumerate()
        .map(|(i, r)| {
            let (mc, s, w) = &sets[tiers.get(i).copied().unwrap_or(0) as usize];
            correct_read(&r.seq, s, w, *mc, p)
        })
        .collect();
    let mut stats = ReadStats::default();
    let reads_in = reads.len() as u64;
    let mut out = Vec::with_capacity(reads.len());
    for (r, (seq, s)) in reads.into_iter().zip(results) {
        stats += s;
        if let Some(seq) = seq.filter(|s| s.len() >= 2 * k) {
            out.push(Rec {
                id: r.id,
                seq,
                qual: None,
            });
        }
    }
    let report = RoundReport {
        k,
        distinct_kmers_ge2: distinct,
        min_count,
        min_count_auto: p.min_count.is_none(),
        solid_kmers,
        solid_peak,
        hybrid: short.is_some(),
        reads_in,
        reads_out: out.len() as u64,
        stats,
        seconds: t0.elapsed().as_secs_f64(),
        local_tiers,
    };
    Ok((out, report))
}

/// Correct `inputs` in rounds of k `ks`: against the short reads' solid k-mers when
/// `short_inputs` are given (hybrid), else against the reads' own. After hybrid rounds, `self_ks`
/// rounds use the reads' own k-mers: where the short reads leave a stretch uncovered (their
/// recruitment missed it; Nipponbare 5.2-6.3 kb had no Illumina read at 864x elsewhere) the long
/// reads keep their raw errors and the assembly breaks there. Stretches the hybrid rounds
/// corrected are already consistent across reads and stay as they are.
pub fn run(
    inputs: Vec<PathBuf>,
    short_inputs: Vec<PathBuf>,
    ks: &[usize],
    self_ks: &[usize],
    base: CorrectParams,
    out_fasta: &Path,
    out_json: &Path,
) -> Result<CorrectReport> {
    run_with_chemistry(
        inputs,
        short_inputs,
        ks,
        self_ks,
        base,
        crate::r10_correct::OntChemistry::Auto,
        out_fasta,
        out_json,
    )
}

#[allow(clippy::too_many_arguments)]
pub fn run_with_chemistry(
    inputs: Vec<PathBuf>,
    short_inputs: Vec<PathBuf>,
    ks: &[usize],
    self_ks: &[usize],
    base: CorrectParams,
    chemistry: crate::r10_correct::OntChemistry,
    out_fasta: &Path,
    out_json: &Path,
) -> Result<CorrectReport> {
    if ks.is_empty() || ks.iter().chain(self_ks).any(|&k| !(11..=31).contains(&k)) {
        bail!("each --k and --self-k must be in 11..=31");
    }
    let t0 = Instant::now();
    let mut reads = load(&inputs)?;
    let (chemistry_used, r10_report, rounds) = if short_inputs.is_empty() {
        let profile = crate::r10_correct::detect_chemistry(&reads, chemistry);
        if profile.use_r10 {
            eprintln!("[ovasm] correct: {}", profile.reason);
            let (out_reads, compat_rounds, r10_rep) = crate::r10_correct::run_r10(reads, profile)?;
            reads = out_reads;
            ("r10", Some(r10_rep), compat_rounds)
        } else {
            if chemistry == crate::r10_correct::OntChemistry::Auto && !reads.is_empty() {
                eprintln!("[ovasm] correct: {}", profile.reason);
            }
            let mut rounds = Vec::new();
            for &k in ks {
                let (next, rep) = round(reads, None, &CorrectParams { k, ..base })?;
                eprintln!(
                    "[ovasm] correct k={}: solid >= {} ({} k-mers, peak {}); {} -> {} reads; {:.1}% anchored, {}/{} gaps bridged, {:.1}% trimmed; {:.1}s",
                    k, rep.min_count, rep.solid_kmers, rep.solid_peak, rep.reads_in, rep.reads_out,
                    100.0 * rep.stats.anchored_bases as f64 / rep.stats.bases_in.max(1) as f64,
                    rep.stats.gaps_bridged, rep.stats.gaps,
                    100.0 * rep.stats.trimmed_bases as f64 / rep.stats.bases_in.max(1) as f64,
                    rep.seconds
                );
                rounds.push(rep);
                reads = next;
            }
            ("legacy", None, rounds)
        }
    } else {
        let short = Some(load(&short_inputs)?);
        let mut rounds = Vec::new();
        let plan: Vec<(usize, Option<&[Rec]>)> = ks
            .iter()
            .map(|&k| (k, short.as_deref()))
            .chain(
                self_ks
                    .iter()
                    .filter(|_| short.is_some())
                    .map(|&k| (k, None)),
            )
            .collect();
        for (k, solid_from) in plan {
            let (next, rep) = round(reads, solid_from, &CorrectParams { k, ..base })?;
            eprintln!(
                "[ovasm] correct k={}{}: solid >= {} ({} k-mers, peak {}); {} -> {} reads; {:.1}% anchored, {}/{} gaps bridged, {:.1}% trimmed; {:.1}s",
                k, if rep.hybrid { " (hybrid)" } else { "" }, rep.min_count, rep.solid_kmers, rep.solid_peak, rep.reads_in, rep.reads_out,
                100.0 * rep.stats.anchored_bases as f64 / rep.stats.bases_in.max(1) as f64,
                rep.stats.gaps_bridged, rep.stats.gaps,
                100.0 * rep.stats.trimmed_bases as f64 / rep.stats.bases_in.max(1) as f64,
                rep.seconds
            );
            rounds.push(rep);
            reads = next;
        }
        ("legacy", None, rounds)
    };
    if let Some(dir) = out_fasta.parent() {
        std::fs::create_dir_all(dir)?;
    }
    let mut w = BufWriter::new(File::create(out_fasta)?);
    for r in &reads {
        w.write_all(b">")?;
        w.write_all(&r.id)?;
        w.write_all(b"\n")?;
        w.write_all(&r.seq)?;
        w.write_all(b"\n")?;
    }
    w.flush()?;
    let report = CorrectReport {
        chemistry: chemistry_used,
        r10: r10_report,
        rounds,
        output: out_fasta.display().to_string(),
        elapsed_seconds: t0.elapsed().as_secs_f64(),
        peak_rss_mb: peak_rss_mb(),
    };
    std::fs::write(out_json, serde_json::to_string_pretty(&report)?)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seq(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed;
        (0..n)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                BASES[(s >> 62) as usize]
            })
            .collect()
    }

    /// Copy `truth` with substitutions, insertions and deletions at `rate` (deterministic).
    fn noisy(truth: &[u8], rate: f64, seed: u64) -> Vec<u8> {
        let mut s = seed;
        let mut rnd = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut out = Vec::with_capacity(truth.len());
        for &b in truth {
            let x = rnd();
            if x < rate / 3.0 {
                out.push(BASES[((rnd() * 4.0) as usize).min(3)]); // substitution (maybe same)
            } else if x < 2.0 * rate / 3.0 {
                out.push(b);
                out.push(BASES[((rnd() * 4.0) as usize).min(3)]); // insertion
            } else if x < rate {
                // deletion
            } else {
                out.push(b);
            }
        }
        out
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        crate::evidence::revcomp(s)
    }

    fn naive_rc_kmer(mut v: u64, k: usize) -> u64 {
        let mut r = 0u64;
        for _ in 0..k {
            r = (r << 2) | (3 - (v & 3));
            v >>= 2;
        }
        r
    }

    #[test]
    fn rc_and_canonical_kmers_agree_with_sequence() {
        let s = b"ACGTTGCAAGGCTTAGC";
        let k = s.len();
        let (_, f) = forward_kmers(s, k)[0];
        let (_, r) = forward_kmers(&revcomp(s), k)[0];
        assert_eq!(rc_kmer(f, k), r);
        assert_eq!(canon(f, k), canon(r, k));
        let long = seq(200, 12345);
        for k_len in 1..=32 {
            for &(_, v) in forward_kmers(&long, k_len).iter().take(20) {
                assert_eq!(rc_kmer(v, k_len), naive_rc_kmer(v, k_len), "k={k_len}");
            }
        }
    }

    #[test]
    fn trusted_is_strand_invariant_for_canonical_counts() {
        let g = seq(400, 77);
        let k = 15usize;
        let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
        for (i, (_, v)) in forward_kmers(&g, k).into_iter().enumerate() {
            let c = canon(v, k);
            let cnt = 20 + ((i * 73) % 80) as u32;
            counts.insert(c, cnt);
            // add an occasional sibling k-mer
            let sib = canon(v ^ 1, k);
            counts.entry(sib).or_insert(((i * 19) % 120) as u32);
        }
        for &(_, v) in &forward_kmers(&g, k) {
            let c = canon(v, k);
            for rel in [0.0, 0.25, 0.5] {
                for min in [10, 50] {
                    assert_eq!(
                        trusted(&counts, v, k, min, rel),
                        trusted(&counts, c, k, min, rel),
                        "rel={rel} min={min}"
                    );
                }
            }
        }
    }

    #[test]
    fn valley_and_peak_does_not_lock_onto_step_jumps_on_monotone_decay() {
        let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
        let mut key = 0u64;
        for c in 2..=150u32 {
            let n = (200_000.0 / (c as f64).powf(1.3)).round() as u32;
            for _ in 0..n.max(5) {
                counts.insert(key, c);
                key += 1;
            }
        }
        let (low, peak) = valley_and_peak(&counts, true);
        assert!(low <= 10, "low={low} should not advance onto a step-jump trap");
        assert!(
            ![29, 30, 39, 40, 69, 70, 89, 90].contains(&peak),
            "peak={peak} locked onto a c/10 integer step jump"
        );
    }

    #[test]
    fn valley_and_peak_does_not_chase_tiny_high_copy_repeat_bump_after_tail() {
        let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
        let mut key = 0u64;
        // Steep tail with local min at c=67, decaying past c=160, followed by a tiny 1%-mass bump at c=220.
        for c in 2..=165u32 {
            let n = if c == 67 {
                1_500
            } else if c == 68 {
                1_550
            } else {
                (16_000_000.0 / (c as f64).powf(2.2)).round().max(110.0) as u32
            };
            for _ in 0..n {
                counts.insert(key, c);
                key += 1;
            }
        }
        for c in 166..=260u32 {
            let dist = (c as i32 - 220).abs() as f64;
            let n = (130.0 - 0.8 * dist).max(30.0).round() as u32;
            for _ in 0..n {
                counts.insert(key, c);
                key += 1;
            }
        }
        let (low, peak) = valley_and_peak(&counts, true);
        assert!(low <= 80, "low={low} slid past true signal onto repeat bump");
        assert!(peak < 150, "peak={peak} locked onto tiny high-copy repeat bump");
    }

    #[test]
    fn valley_and_peak_rejects_flat_tail_wiggle_noise() {
        let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
        let mut key = 0u64;
        for c in 2..=520u32 {
            let mut n = (40_000_000.0 / (c as f64).powf(2.3)).round().max(15.0) as u32;
            if c == 88 {
                n = 3_400;
            } else if c == 89 {
                n = 3_450;
            } else if c == 484 {
                n += 2;
            }
            for _ in 0..n {
                counts.insert(key, c);
                key += 1;
            }
        }
        let (low, peak) = valley_and_peak(&counts, true);
        assert!(low <= 100, "low={low} slid onto flat tail wiggle");
        assert!(peak <= 100, "peak={peak} locked onto flat tail wiggle");
    }

    #[test]
    fn valley_and_peak_skips_noisy_error_slope_to_find_true_clr_peak() {
        let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
        let mut key = 0u64;
        // Decaying noisy error tail up to c=90 with a local wiggle at c=60.
        for c in 2..=90u32 {
            let n = if c == 61 {
                1_600
            } else {
                (180_000 / (c * c / 4 + 1)).max(40)
            };
            for _ in 0..n {
                counts.insert(key, c);
                key += 1;
            }
        }
        // True organelle peak around c=260.
        for i in 0..35_000u32 {
            counts.insert(key, 235 + (i * 7919) % 51);
            key += 1;
        }
        let (low, peak) = valley_and_peak(&counts, true);
        assert!(low > 60 && low < 235, "low={low} should clear error wiggle");
        assert!((235..=285).contains(&peak), "peak={peak} should hit true CLR peak");
        // switch off (every read type but high-error long reads): the first valley, at the
        // wiggle (60), and the +-10% mass peak, as before
        let (low, peak) = valley_and_peak(&counts, false);
        assert_eq!(low, 60);
        assert!((260..=261).contains(&peak), "exact peak={peak}");
    }

    #[test]
    fn valley_and_peak_monotone_decay_knee_triggers_and_preserves_guards() {
        // Case 1: Steep error slope (c=2..=15) -> gentle plateau/shoulder (c=16..=68) -> noise valley
        // at low=60 where solid_peak <= low + max(low/4, 4); must fall back to the decay knee (~16-25).
        let mut hist = vec![0u64; 80];
        for c in 2..=70usize {
            hist[c] = if c <= 14 {
                (1_500_000.0 / (c as f64).powf(2.6)).round() as u64
            } else {
                (2_800.0 * 0.985_f64.powi(c as i32 - 14)).round() as u64
            };
        }
        hist[60] = 1_100;
        hist[61] = 1_120;
        let (low_k, peak_k) = valley_and_peak_hist(&hist);
        assert!(
            (13..=25).contains(&low_k),
            "knee fallback should cut error slope around c=13..25 instead of low=60: low={low_k}, peak={peak_k}"
        );
        assert!(peak_k >= low_k, "knee_peak={peak_k} must be >= low={low_k}");

        // Case 2: low < 20 guard must NOT trigger knee fallback.
        let mut hist_lo = vec![0u64; 40];
        for c in 2..=30usize {
            hist_lo[c] = (50_000.0 * 0.96_f64.powi(c as i32)).round() as u64;
        }
        hist_lo[12] = hist_lo[13].saturating_sub(50);
        let (low_12, _) = valley_and_peak_hist(&hist_lo);
        assert_eq!(low_12, 12, "low < 20 must not trigger knee fallback");

        // Case 3: True valley followed by a higher prominent peak (solid_peak > low + max(low/4, 4))
        // must keep low and peak unchanged.
        let mut hist_pk = vec![0u64; 140];
        for c in 2..=120usize {
            hist_pk[c] = if c < 25 {
                (10_000.0 / (c as f64).powf(1.5)).round() as u64
            } else {
                150 + ((c - 25) * 4) as u64
            };
        }
        hist_pk[25] = 70;
        for c in 80..=110usize {
            hist_pk[c] = 1_500;
        }
        let (low_pk, peak_pk) = valley_and_peak_hist(&hist_pk);
        assert_eq!(low_pk, 25, "true valley with distinct high peak must remain unchanged");
        assert!((80..=110).contains(&peak_pk), "true prominent peak={peak_pk} must remain unchanged");
    }

    #[test]
    fn correct_read_pullback_respects_prior_bridge_and_caps_anchored_bases() {
        let truth = seq(120, 999);
        let k = 15usize;
        let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let mut solid_set = FxHashSet::default();
        for (_, v) in forward_kmers(&truth, k) {
            solid_set.insert(canon(v, k));
        }
        let mut read = truth.clone();
        read[30] = flip(read[30]);
        read[42] = flip(read[42]);
        read[59] = flip(read[59]);
        read[70] = flip(read[70]);
        let rkm = forward_kmers(&read, k);
        for &(pos, v) in &rkm {
            if (40..=42).contains(&pos) || (45..=48).contains(&pos) {
                solid_set.insert(canon(v, k));
            }
        }
        let weak_set = solid_set.clone();
        let p = CorrectParams {
            k,
            min_count: Some(10),
            length_tolerance: 0.25,
            max_gap: 100,
            max_steps: 5000,
            keep_ends: false,
            relative: 0.0,
            peak_fraction: 0.3,
            local_depth: false,
            high_error: true,
        };
        let (out, st) = correct_read(&read, &solid_set, &weak_set, 10, &p);
        assert_eq!(out.unwrap(), truth);
        assert_eq!(st.gaps_bridged, 2);
        assert!(st.anchored_bases <= st.bases_in, "{} <= {}", st.anchored_bases, st.bases_in);

        let mut clean_solid = FxHashSet::default();
        for (_, v) in forward_kmers(&truth, k) {
            clean_solid.insert(canon(v, k));
        }
        let (_, missing_v) = forward_kmers(&truth, k)[50];
        clean_solid.remove(&canon(missing_v, k));
        let (out2, st2) = correct_read(&truth, &clean_solid, &clean_solid, 10, &p);
        assert_eq!(out2.unwrap(), truth);
        assert!(st2.anchored_bases <= st2.bases_in, "{} <= {}", st2.anchored_bases, st2.bases_in);
    }

    /// Deep short reads: 50,000 single-copy k-mers at 1,700-2,050x, 20,000 plastid ones at
    /// 18,000-25,000x and errors at 1-3: the solid peak is the single-copy one, not an overflow.
    #[test]
    fn the_solid_peak_of_deep_reads_is_not_an_overflow_bucket() {
        let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
        let mut key = 0u64;
        for i in 0..50_000u32 {
            counts.insert(key, 1_700 + (i * 7919) % 351);
            key += 1;
        }
        for i in 0..20_000u32 {
            counts.insert(key, 18_000 + (i * 104_729) % 7_001);
            key += 1;
        }
        for i in 0..200_000u32 {
            counts.insert(key, 1 + i % 3);
            key += 1;
        }
        for high_error in [false, true] {
            let (low, peak) = valley_and_peak(&counts, high_error);
            assert!(low >= 4 && low < 1_700, "valley {low}");
            assert!((1_700..=2_050).contains(&peak), "solid peak {peak}");
        }
        // an error tail of 4-40 at ~3,000 a bucket, with a wiggle (7 above 6): the valley may land
        // in it, the peak must not
        for c in 4..=40u32 {
            let n = if c == 7 { 3_100 } else { 3_000 - 20 * c };
            for _ in 0..n {
                counts.insert(key, c);
                key += 1;
            }
        }
        for high_error in [false, true] {
            let (_, peak) = valley_and_peak(&counts, high_error);
            assert!((1_700..=2_050).contains(&peak), "solid peak with an error tail {peak}");
        }
    }

    #[test]
    fn valley_is_the_first_local_minimum() {
        let hist = [0, 0, 900, 300, 40, 12, 20, 60, 90, 70];
        assert_eq!(valley(&hist), 5);
    }

    /// Edit distance of `q` against the best-matching substring of `t` (free gaps at both ends of t).
    fn semi_global(q: &[u8], t: &[u8]) -> usize {
        let mut prev = vec![0usize; t.len() + 1];
        let mut cur = vec![0usize; t.len() + 1];
        for i in 1..=q.len() {
            cur[0] = i;
            for j in 1..=t.len() {
                let sub = prev[j - 1] + usize::from(q[i - 1] != t[j - 1]);
                cur[j] = sub.min(prev[j] + 1).min(cur[j - 1] + 1);
            }
            std::mem::swap(&mut prev, &mut cur);
        }
        *prev.iter().min().unwrap()
    }

    #[test]
    fn noisy_reads_come_back_close_to_the_truth() {
        // 8 kb circular genome, 250 reads of 3 kb at 10% error (subs + indels) on both strands.
        let g = seq(8000, 5);
        let circ = [g.clone(), g[..3000].to_vec()].concat();
        let mut reads = Vec::new();
        let mut truths = Vec::new();
        for i in 0..250u64 {
            let st = ((i * 997) % 8000) as usize;
            let truth = circ[st..st + 3000].to_vec();
            let mut r = noisy(&truth, 0.10, 100 + i);
            let mut t = truth;
            if i % 2 == 1 {
                r = revcomp(&r);
                t = revcomp(&t);
            }
            reads.push(Rec {
                id: format!("r{i}").into_bytes(),
                seq: r,
                qual: None,
            });
            truths.push(t);
        }
        let identity = |pairs: &[(Vec<u8>, Vec<u8>)]| {
            let (err, len) = pairs.iter().fold((0usize, 0usize), |(e, l), (q, t)| {
                (e + semi_global(q, t), l + q.len())
            });
            1.0 - err as f64 / len as f64
        };
        let before: Vec<(Vec<u8>, Vec<u8>)> = reads
            .iter()
            .zip(&truths)
            .map(|(r, t)| (r.seq.clone(), t.clone()))
            .collect();
        let p = CorrectParams {
            k: 15,
            min_count: None,
            length_tolerance: 0.15,
            max_gap: 1500,
            max_steps: 20_000,
            keep_ends: false,
            relative: 0.0,
            peak_fraction: 0.3,
            local_depth: false,
            high_error: false,
        };
        let (out, rep) = round(reads, None, &p).unwrap();
        assert!(rep.stats.gaps_bridged as f64 >= 0.99 * rep.stats.gaps as f64);
        let truth_of: FxHashMap<Vec<u8>, Vec<u8>> = (0..250)
            .map(|i| (format!("r{i}").into_bytes(), truths[i].clone()))
            .collect();
        let after: Vec<(Vec<u8>, Vec<u8>)> = out
            .iter()
            .map(|r| (r.seq.clone(), truth_of[&r.id].clone()))
            .collect();
        let (b, a) = (identity(&before), identity(&after));
        eprintln!("identity {b:.4} -> {a:.5}");
        assert!(b < 0.92, "reads start noisy: {b:.4}");
        assert!(a > 0.999, "corrected identity {a:.5} (from {b:.4})");
        assert!(
            out.len() >= 245,
            "almost every read survives: {}",
            out.len()
        );
    }
}
