//! Single-pass organelle read recruitment with iterative baiting, NUMT flagging and
//! deterministic depth-targeted downsampling.

use std::fs::File;
use std::hash::Hasher;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet, FxHasher};
use serde::Serialize;

use crate::bait::BaitSet;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
/// Profiling build: nanoseconds summed over threads.
pub static PROF_DELTA_NS: AtomicU64 = AtomicU64::new(0);
pub static PROF_CLASSIFY_NS: AtomicU64 = AtomicU64::new(0);
pub static PROF_READER_WORK_NS: AtomicU64 = AtomicU64::new(0);
pub static PROF_READER_SEND_NS: AtomicU64 = AtomicU64::new(0);
pub static PROF_PARSE_NS: AtomicU64 = AtomicU64::new(0);
/// Of the scan's serial part: read pairs offered (`MateReach`), and target reads counted,
/// sampled and written.
pub static PROF_MATE_NS: AtomicU64 = AtomicU64::new(0);
pub static PROF_TARGET_NS: AtomicU64 = AtomicU64::new(0);
/// Replay passes by the cached call of a read: reads, bases, kept without reclassifying, and the
/// change check's nanoseconds (classes: Other bound 0, Other bound > 0, single-target organelle
/// without a flank, other organelle, NUMT candidate, tandem).
pub static PROF_CLASS: [[AtomicU64; 4]; 6] = [const { [const { AtomicU64::new(0) }; 4] }; 6];
fn prof_take(a: &AtomicU64) -> f64 { a.swap(0, Relaxed) as f64 / 1e9 }
/// `OVASM_PROFILE` set: each recruitment pass reports where its time went.
pub fn profiling() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("OVASM_PROFILE").is_some())
}
use crate::kmer::{CanonicalKmers, PackedKmers};
use crate::seedfree::{DepthGate, ReadDepth};

#[derive(Debug, Clone, Serialize)]
pub struct ClassifyParams {
    /// Minimum fraction of the read spanned by organelle-like blocks to call it organellar.
    /// Blocks bridge gaps up to `block_gap`, so sequencing errors (ONT) and seed/sample SNVs
    /// (short reads) do not break coverage, while NUMT flanks (kilobases of nuclear DNA) do.
    pub min_cover: f64,
    /// Minimum fraction of the read's k-mers that hit the bait set.
    pub min_hit_frac: f64,
    /// A read below `min_cover` but holding a contiguous organelle-like block at least this
    /// long is flagged as a NUMT/NUPT candidate (organelle segment with non-organelle flanks).
    pub numt_min_block: usize,
    /// Hits closer than this many bases still extend the same block (tolerates SNPs/indels).
    pub block_gap: usize,
    /// A read the bait covers whose own k-mers are mostly repeats of one another (a smaller share
    /// distinct) is a tandem array, not organelle sequence, and is not recruited
    /// (`HIFI_MIN_DISTINCT`); 0 recruits it.
    pub min_distinct: f64,
}

/// `ClassifyParams::min_distinct` for HiFi reads. Once a satellite's unit is in a target's bait,
/// every read of its arrays is covered: Medicago truncatula A17's mitochondrion recruited 115,110
/// reads in its second pass, nine tenths of them a nuclear tandem repeat at about its own depth
/// (21-mers of a read 6-16% distinct; organelle reads near 100%), and assembling them took 365 GB.
/// A read across two tandem copies of an organelle segment is still about two thirds distinct.
pub const HIFI_MIN_DISTINCT: f64 = 0.5;

/// What tells an organelle's own tandem array from a satellite: copies across the genome. A
/// k-mer of an array is as deep in the library as the array has copies times the depth of its
/// molecule, and occurs in a read as often as the read holds copies. Over a read across the
/// whole array the two counts cancel to the molecule's depth (over part of it, the share of the
/// array the read holds divides it), so a read of an organelle's array is about as deep, per copy
/// it holds, as its target (`DepthGate::copy_depth`, the median over the read's sampled k-mer
/// positions, over the target's core depth: its copy ratio). A satellite has more copies than a
/// read holds, its reads a higher ratio.
///
/// One read does not tell: a satellite whose copies are alike within a read and differ between
/// reads (a higher-order repeat) has reads at 1-20 times its target (Coccinella septempunctata,
/// PMAT2 benchmark: 685 satellite reads the mitochondrion's bait covered, at 2.2-3.9 times its
/// 298x between the quartiles). The target's tandem reads together do: an organelle's are reads
/// of its arrays, most across or along much of one, their median ratio about 1 (Sarcophaga
/// caerulescens: 0.87 over 86 reads); a satellite's are reads of its many copies (Coccinella's
/// 2.98, then 13.5 over 5,798 reads once its bait covered more of it). So a target takes its
/// tandem reads only while their median ratio is at most `TANDEM_MEDIAN_FOLD` (the median read
/// holding half an array's copies) and, at its core depth, they stand for no more sequence than
/// its genome (`TANDEM_GENOME_SHARE`); and then only reads of ratio at most `HIGH_COPY_FOLD`, the
/// ceiling extension puts on a read's depth. It is decided after each pass from the tandem reads
/// that pass judged, for the next pass and the final outputs.
/// Sarcophaga caerulescens: its control region holds a 2.9 kb array of a 455 bp unit beside
/// 3.3 kb of a 230 bp one; 86 of the 615 reads over it were tandem, the reads into the array's
/// exit went unrecruited and the 21.2 kb mitochondrion stayed a linear 18.3 kb. The sketch exists
/// from the second pass on: the first rejects tandem reads, the second judges them, the third
/// recruits them.
pub struct TandemCheck<'a> {
    pub gate: &'a DepthGate,
    /// Each target's core depth; `None`: its tandem reads are not judged.
    pub core: Vec<Option<f64>>,
    /// Targets that take their tandem reads.
    pub admitted: Vec<bool>,
}

/// Highest median copy ratio of a target's tandem reads for it to take them (see `TandemCheck`).
pub const TANDEM_MEDIAN_FOLD: f64 = 2.0;
/// Most of its genome a target's tandem reads may stand for (see `TandemCheck`).
pub const TANDEM_GENOME_SHARE: f64 = 1.0;

impl TandemCheck<'_> {
    /// The read's copy ratio for target `t`; infinite when the sketch cannot judge it.
    fn ratio(&self, seq: &[u8], t: usize) -> Option<f64> {
        let core = self.core.get(t).copied().flatten()?;
        Some(match self.gate.copy_depth(seq) {
            Some(d) if core > 0.0 => d / core,
            _ => f64::INFINITY,
        })
    }

    fn admits(&self, t: usize) -> bool {
        self.admitted.get(t).copied().unwrap_or(false)
    }
}

/// Whether a target takes its tandem reads (see `TandemCheck`): their copy ratios' median is at
/// most `TANDEM_MEDIAN_FOLD` and their `bases` at its `core` depth stand for no more than
/// `TANDEM_GENOME_SHARE` of its `genome`.
fn tandem_admitted(ratios: &mut [f32], bases: u64, core: Option<f64>, genome: Option<u64>) -> bool {
    if ratios.is_empty() {
        return false;
    }
    ratios.sort_by(f32::total_cmp);
    let median = ratios[ratios.len() / 2] as f64;
    match (core, genome) {
        (Some(d), Some(g)) if d > 0.0 => {
            median <= TANDEM_MEDIAN_FOLD && bases as f64 / d <= TANDEM_GENOME_SHARE * g as f64
        }
        _ => false,
    }
}

/// Share of a read's k-mers that are distinct, over an eighth of them chosen by hash (a repeated
/// k-mer is chosen every time); 1 for a read too short to judge.
fn distinct_share_iter(keys: impl Iterator<Item = u64>) -> f64 {
    let mut seen = FxHashSet::default();
    let mut n = 0usize;
    for kmer in keys {
        if kmer.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 61 != 0 {
            continue;
        }
        n += 1;
        seen.insert(kmer);
    }
    if n < 20 {
        1.0
    } else {
        seen.len() as f64 / n as f64
    }
}

pub fn distinct_share(seq: &[u8], k: usize) -> f64 {
    distinct_share_iter(CanonicalKmers::new(seq, k).map(|(_, km)| km))
}

fn distinct_share_packed(packed: &[u8], len: usize, k: usize) -> f64 {
    distinct_share_iter(PackedKmers::new(packed, len, k))
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Call {
    /// Bitmask of targets: several bits when the read fits them equally well (e.g. a short
    /// read inside an MTPT identical in both genomes); it then belongs to each assembly.
    Organelle(u8),
    NumtCandidate(usize),
    Other,
    /// Covered, but a tandem array (`ClassifyParams::min_distinct`) the depth sketch did not
    /// clear or its target does not admit (`TandemCheck`): not recruited, and judged again in
    /// every pass with a check.
    Tandem,
    /// A tandem array that cleared and its target admits: recruited as `Organelle`, and judged
    /// again in every pass with a check.
    TandemArray(u8),
}

#[derive(Debug, Clone, Copy, Default)]
pub struct ReadScore {
    pub cover_frac: f64,
    pub hit_frac: f64,
    pub longest_block: usize,
    /// Covered, but a tandem array (`ClassifyParams::min_distinct`): called `Tandem`.
    pub tandem: bool,
    /// A tandem array the check judged (`TandemCheck`): its target and copy ratio.
    pub judged: Option<(usize, f32)>,
    /// The best target's gap-bridged coverage in bases, the most of any target (`still_other`).
    pub cover: usize,
    /// Bitmask of targets holding an exclusive (`mask == 1 << t`) block of at least
    /// `numt_min_block` bases: identifies trans-MTPT mitochondrial junction reads even when the
    /// shared plastid insertion gives the plastid target slightly greater total coverage.
    pub exclusive_flank_mask: u8,
    pub trans_mtpt_mask: u8,
}

/// Bait hits of one read, per target.
struct TargetHits {
    /// Bait k-mers hit.
    hits: [usize; 8],
    /// Summed length of gap-bridged blocks: the coverage used for the organelle call.
    block_cover: [usize; 8],
    longest: [usize; 8],
    /// Longest gap-bridged block of k-mers belonging exclusively to target `t` (`mask == 1 << t`).
    exclusive_longest: [usize; 8],
    /// k-mers in the read.
    total: usize,
}

fn target_hits_with_scan(
    bait: &BaitSet,
    block_gap: usize,
    mut intervals: Option<&mut Vec<Vec<(usize, usize)>>>,
    scan: impl FnOnce(&mut dyn FnMut(usize, u8)),
) -> TargetHits {
    let n = bait.targets.len();
    let k = bait.k;
    let mut h = TargetHits {
        hits: [0; 8],
        block_cover: [0; 8],
        longest: [0; 8],
        exclusive_longest: [0; 8],
        total: 0,
    };
    let mut last_end = [0usize; 8];
    let mut block_start = [0usize; 8];
    let mut excl_seen = [false; 8];
    let mut excl_start = [0usize; 8];
    let mut excl_end = [0usize; 8];
    scan(&mut |pos, mask| {
        h.total += 1;
        if mask == 0 {
            return;
        }
        let end = pos + k;
        if mask.is_power_of_two() {
            let t = mask.trailing_zeros() as usize;
            if t < n {
                if !excl_seen[t] {
                    excl_seen[t] = true;
                    excl_start[t] = pos;
                } else if pos > excl_end[t] + block_gap {
                    h.exclusive_longest[t] = h.exclusive_longest[t].max(excl_end[t] - excl_start[t]);
                    excl_start[t] = pos;
                }
                excl_end[t] = excl_end[t].max(end);
            }
        }
        for t in 0..n {
            if mask & (1 << t) == 0 {
                continue;
            }
            if h.hits[t] == 0 {
                block_start[t] = pos;
            } else if pos > last_end[t] + block_gap {
                let len = last_end[t] - block_start[t];
                h.block_cover[t] += len;
                h.longest[t] = h.longest[t].max(len);
                if let Some(iv) = intervals.as_deref_mut() {
                    iv[t].push((block_start[t], last_end[t]));
                }
                block_start[t] = pos;
            }
            last_end[t] = last_end[t].max(end);
            h.hits[t] += 1;
        }
    });
    for t in 0..n {
        if h.hits[t] > 0 {
            let len = last_end[t] - block_start[t];
            h.block_cover[t] += len;
            h.longest[t] = h.longest[t].max(len);
            if let Some(iv) = intervals.as_deref_mut() {
                iv[t].push((block_start[t], last_end[t]));
            }
        }
        if excl_seen[t] {
            h.exclusive_longest[t] = h.exclusive_longest[t].max(excl_end[t] - excl_start[t]);
        }
    }
    h
}

fn target_hits(seq: &[u8], bait: &BaitSet, block_gap: usize) -> TargetHits {
    target_hits_with_scan(bait, block_gap, None, |f| bait.scan_masks(seq, f))
}

fn target_hits_packed(packed: &[u8], len: usize, bait: &BaitSet, block_gap: usize) -> TargetHits {
    // Only the k-mers the bait holds are reported (`BaitSet::scan_hits_packed_until`): the others
    // change nothing but the count of the read's k-mers, and a packed read has one at each of its
    // positions.
    let mut hits = target_hits_with_scan(bait, block_gap, None, |f| {
        bait.scan_hits_packed_until(packed, len, |pos, mask| {
            f(pos, mask);
            std::ops::ControlFlow::Continue(())
        })
    });
    hits.total = (len + 1).saturating_sub(bait.k);
    hits
}

/// What a bait change can add to a read's coverage, for `still_other`: `None` when no k-mer of the
/// read changed, else an upper bound on how much any target's gap-bridged coverage
/// (`TargetHits::block_cover`) can grow. A target's new hits are its old ones plus some of the
/// changed k-mers. Coverage only grows as hits are added, and the changed k-mers' own blocks
/// (bridged as `target_hits` bridges) add at most their length plus one bridged gap of at most
/// `block_gap` on each side to a target's blocks: hence their length plus `2 * block_gap` a block.
#[cfg(test)]
fn added_cover(seq: &[u8], delta: &BaitSet, block_gap: usize) -> Option<usize> {
    let k = delta.k;
    let (mut any, mut start, mut last_end, mut cover, mut blocks) = (false, 0, 0, 0, 0);
    delta.scan_masks(seq, |pos, mask| {
        if mask == 0 {
            return;
        }
        if !any {
            any = true;
            start = pos;
        } else if pos > last_end + block_gap {
            cover += last_end - start;
            blocks += 1;
            start = pos;
        }
        last_end = last_end.max(pos + k);
    });
    any.then(|| cover + (last_end - start) + 2 * block_gap * (blocks + 1))
}

/// A read last called `Other` with at most `bound` coverage by any target stays `Other` when even
/// `bound + added` reaches neither the organelle call's `min_cover` nor a NUMT candidate's block
/// (a block is never longer than the coverage): then the new bound, and the read is not
/// reclassified. `u16::MAX` stands for an unknown bound (coverage past 65,535 bp).
///
/// Bait extension reclassified reads holding any changed k-mer, and the k-mers of a repeat
/// reach most reads of a library: on Eleocharis quinqueflora HiFi two of sixteen replayed passes
/// reclassified 2.25 M of 2.25 M reads, at 160-175 s each, for a few organelle reads.
#[cfg(test)]
fn still_other(call: Call, bound: u16, added: usize, len: usize, p: &ClassifyParams) -> Option<u16> {
    if call != Call::Other || bound == u16::MAX {
        return None;
    }
    let new = bound as usize + added;
    let below = new < p.numt_min_block && (new as f64) < p.min_cover * len as f64;
    (below && new < u16::MAX as usize).then_some(new as u16)
}

/// Combined single-pass `delta.any_key` + block-aware coverage bound over either packed or unpacked
/// `Call::Other` reads, exiting early once `numt_min_block`, `min_cover`, or `u16::MAX` can be crossed.
fn delta_still_other_with_scan(
    bound: u16,
    len: usize,
    p: &ClassifyParams,
    k: usize,
    scan: impl FnOnce(&mut dyn FnMut(usize, u8) -> std::ops::ControlFlow<()>),
) -> Option<u16> {
    if bound == u16::MAX {
        return None;
    }
    let block_gap = p.block_gap;
    let b = bound as usize;
    let mut any = false;
    let mut exceeded = false;
    if b == 0 {
        let (mut start, mut last_end, mut cover, mut max_block) = (0usize, 0usize, 0usize, 0usize);
        scan(&mut |pos, mask| {
            if mask == 0 {
                return std::ops::ControlFlow::Continue(());
            }
            if !any {
                any = true;
                start = pos;
            } else if pos > last_end + block_gap {
                let blk = last_end - start;
                cover += blk;
                max_block = max_block.max(blk);
                start = pos;
            }
            last_end = last_end.max(pos + k);
            let cur_blk = last_end - start;
            let cur_total = cover + cur_blk;
            let cur_max = max_block.max(cur_blk);
            if cur_max >= p.numt_min_block
                || (cur_total as f64) >= p.min_cover * len as f64
                || cur_total >= u16::MAX as usize
            {
                exceeded = true;
                std::ops::ControlFlow::Break(())
            } else {
                std::ops::ControlFlow::Continue(())
            }
        });
        if exceeded {
            None
        } else if !any {
            Some(0)
        } else {
            let cur_blk = last_end - start;
            let cur_total = cover + cur_blk;
            let cur_max = max_block.max(cur_blk);
            (cur_max < p.numt_min_block
                && (cur_total as f64) < p.min_cover * len as f64
                && cur_total < u16::MAX as usize)
                .then_some(cur_total as u16)
        }
    } else {
        let (mut start, mut last_end, mut cover, mut blocks) = (0usize, 0usize, 0usize, 0usize);
        scan(&mut |pos, mask| {
            if mask == 0 {
                return std::ops::ControlFlow::Continue(());
            }
            if !any {
                any = true;
                start = pos;
            } else if pos > last_end + block_gap {
                cover += last_end - start;
                blocks += 1;
                start = pos;
            }
            last_end = last_end.max(pos + k);
            let cur_total = b + cover + (last_end - start) + 2 * block_gap * (blocks + 1);
            if cur_total >= p.numt_min_block
                || (cur_total as f64) >= p.min_cover * len as f64
                || cur_total >= u16::MAX as usize
            {
                exceeded = true;
                std::ops::ControlFlow::Break(())
            } else {
                std::ops::ControlFlow::Continue(())
            }
        });
        if exceeded {
            None
        } else if !any {
            Some(bound)
        } else {
            let cur_total = b + cover + (last_end - start) + 2 * block_gap * (blocks + 1);
            (cur_total < p.numt_min_block
                && (cur_total as f64) < p.min_cover * len as f64
                && cur_total < u16::MAX as usize)
                .then_some(cur_total as u16)
        }
    }
}

fn delta_still_other_packed(
    packed: &[u8],
    len: usize,
    delta: &BaitSet,
    bound: u16,
    p: &ClassifyParams,
) -> Option<u16> {
    delta_still_other_with_scan(bound, len, p, delta.k, |f| {
        delta.scan_hits_packed_until(packed, len, f)
    })
}

fn delta_still_other_seq(
    seq: &[u8],
    delta: &BaitSet,
    bound: u16,
    p: &ClassifyParams,
) -> Option<u16> {
    delta_still_other_with_scan(bound, seq.len(), p, delta.k, |f| {
        delta.scan_masks_until(CanonicalKmers::new(seq, delta.k), f)
    })
}

/// Score a read against every target and decide what it is.
pub fn classify(seq: &[u8], bait: &BaitSet, p: &ClassifyParams) -> (Call, ReadScore) {
    classify_with(seq, bait, p, None)
}

/// Once recruitment stops, a long match to one target's established bait can
/// support assembly even when the read's median depth is outside the band
/// that allowed the target to grow.
fn matches_established_target(seq: &[u8], bait: &BaitSet, p: &ClassifyParams, target: usize) -> bool {
    let bit = 1 << target;
    let (call, score) = classify(seq, bait, p);
    matches!(call, Call::Organelle(mask) if mask == bit)
        && score.cover_frac >= p.min_cover
        && score.hit_frac >= 0.65
        && score.longest_block as f64 >= 0.6 * seq.len() as f64
        && (bait.targets.len() == 1 || score.exclusive_flank_mask & bit != 0)
}

/// `classify`, a tandem read recruited when `tandem` clears it.
pub(crate) fn classify_with_blocks(
    seq: &[u8],
    bait: &BaitSet,
    p: &ClassifyParams,
) -> ((Call, ReadScore), Vec<Vec<(usize, usize)>>) {
    let mut intervals = vec![Vec::new(); bait.targets.len()];
    let hits = target_hits_with_scan(bait, p.block_gap, Some(&mut intervals), |f| bait.scan_masks(seq, f));
    let res = classify_from_hits(
        hits,
        seq.len(),
        bait,
        p,
        || p.min_distinct > 0.0 && distinct_share(seq, bait.k) < p.min_distinct,
        None,
        |_| None,
    );
    (res, intervals)
}

pub fn classify_with(
    seq: &[u8],
    bait: &BaitSet,
    p: &ClassifyParams,
    tandem: Option<&TandemCheck>,
) -> (Call, ReadScore) {
    let hits = target_hits(seq, bait, p.block_gap);
    classify_from_hits(
        hits,
        seq.len(),
        bait,
        p,
        || p.min_distinct > 0.0 && distinct_share(seq, bait.k) < p.min_distinct,
        tandem,
        |best| tandem.and_then(|c| c.ratio(seq, best).map(|r| (c, r))),
    )
}

fn classify_with_entry(
    entry: &crate::replay::Entry,
    slot: &std::cell::OnceCell<Vec<u8>>,
    bait: &BaitSet,
    p: &ClassifyParams,
    tandem: Option<&TandemCheck>,
) -> (Call, ReadScore) {
    let Some(packed) = &entry.packed else {
        return classify_with(&entry.rec.seq, bait, p, tandem);
    };
    let hits = target_hits_packed(packed, entry.len, bait, p.block_gap);
    classify_from_hits(
        hits,
        entry.len,
        bait,
        p,
        || p.min_distinct > 0.0 && distinct_share_packed(packed, entry.len, bait.k) < p.min_distinct,
        tandem,
        |best| tandem.and_then(|c| c.ratio(entry.seq_or(slot), best).map(|r| (c, r))),
    )
}

fn classify_from_hits<'a>(
    TargetHits {
        hits,
        block_cover,
        longest,
        exclusive_longest,
        total,
    }: TargetHits,
    seq_len: usize,
    bait: &BaitSet,
    p: &ClassifyParams,
    is_tandem: impl FnOnce() -> bool,
    tandem: Option<&'a TandemCheck>,
    tandem_ratio: impl FnOnce(usize) -> Option<(&'a TandemCheck<'a>, f64)>,
) -> (Call, ReadScore) {
    let n = bait.targets.len();

    // Gap-bridged coverage can tie (short reads inside MTPTs cover both genomes fully once
    // SNVs are bridged); exact k-mer hits then separate the true source from the donor copy.
    let key = |t: usize| (block_cover[t], hits[t]);
    let best = (0..n).max_by_key(|&t| key(t)).unwrap_or(0);
    // CLR uses wide gaps and low hit fractions to detect its primary target. A block
    // bridged under those rules is not independent evidence for a second target or
    // its frontier. Keep exact ties and ordinary partial calls in high-error mode.
    let exclusive_flank_mask: u8 = if !bait.high_error && n > 1 && p.numt_min_block < usize::MAX {
        (0..n)
            .filter(|&t| exclusive_longest[t] >= p.numt_min_block)
            .fold(0, |m, t| m | (1 << t))
    } else {
        0
    };
    let mut tied: u8 = (0..n)
        .filter(|&t| key(t) == key(best))
        .fold(0, |m, t| m | (1 << t));
    let mut trans_mtpt_mask: u8 = 0;
    // A long mitochondrial read crossing a recent plastid insertion (MTPT, e.g. Alnus glutinosa
    // 7.2 kb and 17.3 kb stretches at 92-99.3% identity) can have slightly more plastid block
    // coverage than mitochondrial coverage while its bait is still walking the insertion, yet
    // carries a >= numt_min_block stretch of mitochondrial-exclusive flank that no plastid read
    // can possess. Once `t` already covers `min_cover` of the read, include `t` in the call.
    if exclusive_flank_mask != 0 && total > 0 && seq_len > 0 {
        for t in 0..n {
            if tied & (1 << t) == 0
                && exclusive_flank_mask & (1 << t) != 0
                && (block_cover[t] as f64 / seq_len as f64) >= bait.cover_of(t, p.min_cover)
                && (hits[t] as f64 / total as f64) >= p.min_hit_frac
            {
                tied |= 1 << t;
                trans_mtpt_mask |= 1 << t;
            }
        }
    }
    if n == 0 || total == 0 || hits[best] == 0 {
        return (Call::Other, ReadScore::default());
    }
    let mut score = ReadScore {
        cover_frac: block_cover[best] as f64 / seq_len as f64,
        hit_frac: hits[best] as f64 / total as f64,
        longest_block: longest[best],
        tandem: false,
        judged: None,
        cover: block_cover[best],
        exclusive_flank_mask,
        trans_mtpt_mask,
    };
    // A target in the tie joins the call only where its own cover is met (`Target::min_cover`):
    // a read half on a mitochondrion at a lowered cover and on a plastid alike goes to the
    // mitochondrion alone, even where the tie put the plastid first. Where no target has its own
    // cover this is the best's verdict for the whole tie (a tie is the same coverage), so
    // `eligible` is `tied` or empty, as before.
    let best_ok = (block_cover[best] as f64 / seq_len as f64) >= bait.cover_of(best, p.min_cover);
    let eligible: u8 = (0..n)
        .filter(|&t| {
            tied & (1 << t) != 0
                && (block_cover[t] as f64 / seq_len as f64) >= bait.cover_of(t, p.min_cover)
                && (best_ok || key(t) == key(best))
        })
        .fold(0, |m, t| m | (1 << t));
    let lead = if eligible & (1 << best) != 0 || eligible == 0 { best } else { eligible.trailing_zeros() as usize };
    let call = if eligible != 0 && score.hit_frac >= p.min_hit_frac {
        let _ = tandem;
        if is_tandem() {
            let ratio = tandem_ratio(lead);
            score.judged = ratio.map(|(_, r)| (lead, r as f32));
            match ratio {
                Some((c, r)) if c.admits(lead) && r <= HIGH_COPY_FOLD => Call::TandemArray(eligible),
                _ => {
                    score.tandem = true;
                    Call::Tandem
                }
            }
        } else {
            Call::Organelle(eligible)
        }
    } else if score.longest_block >= p.numt_min_block {
        Call::NumtCandidate(best)
    } else {
        Call::Other
    };
    (call, score)
}

#[derive(Clone)]
pub struct Rec {
    pub id: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct TargetCounts {
    pub reads: u64,
    pub bases: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct IterationStats {
    pub iteration: usize,
    pub seconds: f64,
    pub reads_scanned: u64,
    pub bases_scanned: u64,
    pub bait_kmers: usize,
    pub recruited: Vec<TargetCounts>,
    pub numt_candidates: TargetCounts,
    /// Reads written to more than one target (tied fit, e.g. identical MTPT/NUPT).
    pub multi_target_reads: u64,
    /// k-mers added to each target's bait set after this pass (iterative baiting).
    pub bait_kmers_added: Vec<usize>,
    /// Of `extended_from_reads`, mates of the target's reads (`MateReach`).
    pub extended_from_mates: Vec<u64>,
    /// Reads each target's bait was extended from after this pass: only reads not used in an
    /// earlier pass, subsampled to `extend_depth`.
    pub extended_from_reads: Vec<u64>,
    /// Targets no longer extended: their recruited reads grew by less than `saturation`.
    pub saturated: Vec<bool>,
    /// Partially matching, organelle-deep reads each target's bait was bootstrapped from after
    /// this pass (`--bootstrap`, see `bootstrap_candidates`).
    pub bootstrapped_from_reads: Vec<u64>,
    /// Reads left out of each target's extension by the depth gate (`extend_gate`).
    pub extension_gated_out: Vec<u64>,
    /// Organelle-like reads left out of each target's extension for being shallower than
    /// `EXTEND_CORE_FLOOR` of its core depth (`extend_gate`).
    pub extension_shallow_out: Vec<u64>,
    /// And for being deeper than `HIGH_COPY_FOLD` times its core depth: a high-copy repeat.
    pub extension_deep_out: Vec<u64>,
    /// Partial reads at each target's edges that its grown bait came to cover by `min_cover`
    /// within the pass, and extended it again (`FRONTIER_STEPS`); the next pass recruits them.
    pub frontier_reads: Vec<u64>,
    /// Steps of that within-pass extension.
    pub frontier_steps: Vec<u64>,
    /// Reads of this pass's extension (and its frontier) the gate turned down as a whole but took
    /// by the sequence they add, the k-mers the bait lacked (`extends`).
    pub extension_new_part: Vec<u64>,
    /// Reads the bait covered but that are tandem arrays (`ClassifyParams::min_distinct`), not
    /// recruited; among the reads this pass classified (a replayed pass reclassifies only those
    /// the bait's changes touch).
    pub tandem_reads: u64,
    /// Tandem reads of each target the check judged (`TandemCheck`), their median copy ratio,
    /// and whether the target takes them after this pass (in the next and the final outputs).
    pub tandem_judged: Vec<TargetCounts>,
    pub tandem_median_ratio: Vec<Option<f64>>,
    pub tandem_admitted: Vec<bool>,
    /// Sketch depth of each target's reads of this pass (`target_depth` of a sample of
    /// `DEPTH_SAMPLE`), when the depth sketch exists.
    pub read_depth: Vec<Option<f64>>,
    /// The same for the reads new to the target in this pass.
    pub fresh_read_depth: Vec<Option<f64>>,
    /// Recruited bases over the read depth: the genome size the target's reads stand for.
    pub implied_size: Vec<Option<u64>>,
}

/// Counts of one pass; its recruited reads went to the pass files (see `scan`).
struct ScanResult {
    recruited: Vec<TargetCounts>,
    /// Recruited reads not yet used to extend the target (`used` in `run`).
    fresh: Vec<TargetCounts>,
    /// Depth samples of each target's reads: all of them, and the fresh ones.
    all_sample: Vec<Sample>,
    fresh_sample: Vec<Sample>,
    /// Each extending target's NUMT candidates that this pass classified anew: the partial reads
    /// at the edges its bait last grew to (`FRONTIER_STEPS`).
    frontier: Vec<Sample<FRONTIER_READS>>,
    /// Mates of each target's reads that would extend it (`MateReach`).
    mates: Vec<Sample<MATE_READS>>,
    /// A partial target candidate was observed, including unchanged cached calls.
    partial_candidates: Vec<bool>,
    trans_mtpt_fresh: Vec<u64>,
    /// Accepted short reads partially explained by gap-bridged bait, per target.
    accepted_partial: Vec<AcceptedPartialAudit>,
    numt: TargetCounts,
    reads: u64,
    bases: u64,
    multi_target: u64,
    reclassified: u64,
    /// Reads classified in this pass that the bait covered but are tandem arrays.
    tandem: u64,
    /// Tandem reads of each target the check judged in this pass (`TandemCheck`), and their
    /// copy ratios.
    tandem_judged: Vec<TargetCounts>,
    tandem_ratios: Vec<Vec<f32>>,
    /// Distinct original target-exclusive seed k-mers over every recruited read, when the pass
    /// collected them (`Writes::anchors`). The depth sample alone undercounts breadth.
    anchor_kmers: Option<Vec<FxHashSet<u64>>>,
    /// Pre-written `source_candidates/mt-pt-shared-reads.fastq` count during `final_output_pass`.
    mt_pt_shared_count: Option<u64>,
}

/// Reads per depth estimate. A median of 2,000 read depths is within a few percent, and the
/// sample costs one pass's memory for about 2,000 reads per target.
const DEPTH_SAMPLE: usize = 2000;

/// Count all partially covered accepted reads, retaining at most 100 deterministic examples.
#[derive(Default)]
struct AcceptedPartialAudit {
    total: u64,
    samples: Vec<(u64, Vec<u8>, Vec<u8>)>,
    bound: Option<u64>,
}
impl AcceptedPartialAudit {
    fn offer(&mut self, key: u64, id: &[u8], seq: &[u8]) {
        self.total += 1;
        if self.bound.is_some_and(|bound| key > bound) { return; }
        self.samples.push((key, id.to_vec(), seq.to_vec()));
        if self.samples.len() >= 200 {
            self.samples.sort_unstable();
            self.samples.truncate(100);
            self.bound = self.samples.last().map(|(key, _, _)| *key);
        }
    }
}

/// Most frontier reads a pass keeps per target (`ScanResult::frontier`): about 150 Mb of HiFi
/// reads, a few hundred at each of dozens of edges; a deep target's are a uniform subsample.
const FRONTIER_READS: usize = 10_000;

/// The `N` reads with the smallest name hashes among those offered: the same reads whatever the
/// input order, in memory for 2 x `N` reads at most.
#[derive(Default)]
struct Sample<const N: usize = DEPTH_SAMPLE> {
    kept: Vec<(u64, Vec<u8>)>,
    /// Hashes from here on cannot be among the smallest any more.
    bound: Option<u64>,
}

impl<const N: usize> Sample<N> {
    fn wants(&self, key: u64) -> bool {
        !self.bound.is_some_and(|b| key >= b)
    }

    fn offer(&mut self, key: u64, seq: &[u8]) {
        if !self.wants(key) {
            return;
        }
        self.kept.push((key, seq.to_vec()));
        if self.kept.len() == 2 * N {
            self.kept.select_nth_unstable_by_key(N, |&(k, _)| k);
            self.bound = Some(self.kept[N].0);
            self.kept.truncate(N);
        }
    }

    /// The sampled reads, smallest hash first.
    fn reads(&self) -> Vec<&[u8]> {
        let mut kept: Vec<&(u64, Vec<u8>)> = self.kept.iter().collect();
        kept.sort_unstable_by_key(|&&(k, _)| k);
        kept.truncate(N);
        kept.into_iter().map(|(_, s)| s.as_slice()).collect()
    }
}

/// Sketch depth of the sampled reads (`target_depth`) and how many had one; `bases` are those of
/// all the reads the sample was drawn from.
fn sample_depth(gate: &DepthGate, sample: &Sample, bases: u64) -> (Option<f64>, usize) {
    let mut reads: Vec<(f64, usize)> = sample
        .reads()
        .into_par_iter()
        .filter_map(|s| gate.median_depth(s).map(|d| (d, s.len())))
        .collect();
    if reads.is_empty() {
        return (None, 0);
    }
    let n = reads.len();
    let sampled: usize = reads.iter().map(|r| r.1).sum();
    let scale = (bases as f64 / sampled.max(1) as f64).max(1.0);
    (Some(target_depth(&mut reads, gate.organelle_min_depth, scale)), n)
}

/// Reads this many times deeper than a target's own are a high-copy repeat, not the target: its
/// depth leaves them out (`target_depth`), and so does its extension (`run`).
const HIGH_COPY_FOLD: f64 = 10.0;

/// With the gate, a target that gained at least this share of the reads it gained the pass before
/// is still extending along its edges, not saturating, however small that is beside what it has:
/// a pass extends the bait by about a tenth of a read length past each edge, so a large genome
/// grows by about as many reads every pass. The Lophophora williamsii mitochondrion (2.2 Mb by
/// whole-library HiMT) gained 250-330 reads a pass and the 5% rule stopped it at pass 23, at
/// 418 kb. A target converging gains less every pass: on the four benchmark libraries every other
/// target stopped at the same pass with this rule as without it.
const STEADY_GROWTH: f64 = 0.5;

/// Whether one measure of a target has settled over a pass: it grew by less than `saturation`
/// of what it had and, with the gate, by less than `STEADY_GROWTH` of its growth the pass before.
fn settled(now: u64, previous: u64, last_growth: u64, saturation: f64, gated: bool) -> bool {
    let grown = now.saturating_sub(previous);
    let steady = gated && grown > 0 && grown as f64 >= STEADY_GROWTH * last_growth as f64;
    previous > 0 && (grown as f64) < saturation * previous as f64 && !steady
}

/// A small percentage read increase can still extend a k-mer-gated short-read bait. Only
/// apply fractional saturation once the preceding extension added no bait k-mers.
fn can_stop_after_read_saturation(
    recount: bool,
    reads_settled: bool,
    size_settled: bool,
    kmer_gate: bool,
    previous_bait_gain: Option<usize>,
) -> bool {
    !recount && reads_settled && size_settled
        && (!kmer_gate || previous_bait_gain == Some(0))
}

/// Whether the genome a gated target's reads stand for has settled over a pass: `settled`, and
/// grown by less than a read length (`read_len`, its reads' mean). Growth falls by half or more
/// from one pass to the next when edges meet or reach the end of a linear piece, and a genome
/// still growing by more than a read is still extending at its other edges: the Lophophora
/// williamsii mitochondrion gained 1,917 reads in a pass and 833 (3.6%) in the next, under half,
/// while its genome grew by 65 kb (eight of its 8.1 kb reads), and recruitment stopped there with
/// 358 kb of the whole-library graph never recruited. Every other target of the benchmark pilots
/// settled having grown by at most 7.4 kb.
fn genome_settled(
    now: u64,
    previous: u64,
    last_growth: u64,
    saturation: f64,
    read_len: u64,
) -> bool {
    let grown = now.saturating_sub(previous);
    settled(now, previous, last_growth, saturation, true) && grown < read_len
}

/// Fewest reads a target's extension is subsampled to. A distant seed recruits only a few of the
/// reads at each place in the first passes, so its reads' depth over the genome they stand for
/// overstates how deep they cover any place: the Schoenoplectus lacustris plastid (5,355x, seed
/// containment 0.061) recruited 289 reads in its first pass, extension took 9 of them and 4-34 a
/// pass after, and the plastid stopped at 9 kb (0.2.1, extending from every read: 169 kb).
const MIN_EXTEND_READS: f64 = 5000.0;

/// Share of a target's reads its extension takes: down to `extend_depth` over the genome they
/// stand for, but not below `MIN_EXTEND_READS` reads.
fn extension_fraction(reads: u64, bases: u64, genome: f64, extend_depth: f64) -> f64 {
    let depth = bases as f64 / genome;
    if depth <= extend_depth {
        return 1.0;
    }
    (extend_depth / depth)
        .max(MIN_EXTEND_READS / reads.max(1) as f64)
        .min(1.0)
}

/// Most steps of within-pass extension from a target's frontier reads (`ScanResult::frontier`).
/// A read joins a target only when its bait covers 80% of it, so one pass moves an edge by a tenth
/// of a read length or so and a large mitochondrion takes a pass, a full scan of the input, for
/// every step: Lophophora williamsii's (2.2 Mb) stood at 1.1 Mb after 60 passes. The pass's
/// partial reads at the edges reach most of a read length past them; reclassified against the
/// grown bait, those it covers by 80% are what the next pass would recruit, and the bait grows
/// from them again under the same rules, until no more qualify.
const FRONTIER_STEPS: usize = 10;

/// A target's depth from its reads' (sketch depth, length), a uniform sample of reads holding
/// `1 / scale` of their bases: their median, unless that is more than `HIGH_COPY_FOLD` times the
/// depth most of the target's sequence has and the reads that deep are a repeat, which is then
/// taken.
/// A read stands for its length over its depth, so the reads of a high-copy repeat stand for
/// almost none: the first pass of the Lophophora williamsii plastid recruited 2,899 reads, most of
/// them a repeat at ~700,000x beside the plastid's own at ~440x; their median gave a 24 bp
/// "genome", extension took one read in 3,000 (none) and the output kept one read of 3,199 bp.
/// The sequence's depth is the span-weighted median of the organelle-deep reads (from
/// `organelle_min`), not of all: shallow reads stand for much sequence each. A mitochondrion with
/// plastid-deep reads among its own keeps its median (Medicago polymorpha: 3,212x, its sequence at
/// 1,045x), as does a plastid with its inverted repeat.
/// Reads that deep are a repeat when they stand for less sequence than one of them: N reads at
/// depth d hold the sequence N x length / d, and a genome is longer than its reads. The span-
/// weighted median weighs a read by the sequence it stands for, so a few shallow reads of other
/// sequence outweigh the target's own when it is far deeper: the first pass of the Linaria
/// vulgaris plastid recruited 50,679 reads from a 44-plastid seed library, 47,818 of them along the
/// plastid at thousands x and ~2,800 others at ~169x, which stood for more sequence; its depth was
/// taken as 169x, its reads stood for 3.9 Mb and the size cap stopped it after one pass, missing
/// the part of its large single-copy region the seeds did not reach (Oatk's plastid covered 0.87).
/// Those deep reads stood for over 100 kb, the plastid, not a repeat.
fn target_depth(reads: &mut [(f64, usize)], organelle_min: f64, scale: f64) -> f64 {
    reads.sort_by(|a, b| a.0.total_cmp(&b.0));
    let median = reads[reads.len() / 2].0;
    let deep: Vec<(f64, f64)> = reads
        .iter()
        .filter(|r| r.0 > 0.0 && r.0 >= organelle_min)
        .map(|&(d, len)| (d, len as f64 / d))
        .collect();
    let total: f64 = deep.iter().map(|r| r.1).sum();
    let mut acc = 0.0;
    let genome_span = scale * total;
    for &(d, span) in &deep {
        acc += span;
        if 2.0 * acc >= total {
            return if median > HIGH_COPY_FOLD * d
                && is_repeat(reads, HIGH_COPY_FOLD * d, scale, genome_span)
            {
                d
            } else {
                median
            };
        }
    }
    median
}


/// Whether the sampled reads deeper than `deep` (sorted by depth), scaled by `scale` to all the
/// reads, stand for less sequence than their median length (or, inside a >= 1 Mb genome such as
/// Larix sibirica's 11.7 Mb mitochondrion, under 50 kb and 3.5 read lengths while Linaria's > 100 kb
/// plastid stays intact): a repeat, not a genome.
fn is_repeat(reads: &[(f64, usize)], deep: f64, scale: f64, genome_span: f64) -> bool {
    let high: Vec<&(f64, usize)> = reads.iter().filter(|r| r.0 > deep).collect();
    if high.is_empty() {
        return false;
    }
    let span: f64 = scale * high.iter().map(|r| r.1 as f64 / r.0).sum::<f64>();
    let mut lens: Vec<usize> = high.iter().map(|r| r.1).collect();
    lens.sort_unstable();
    let med_len = lens[lens.len() / 2] as f64;
    span < med_len || (genome_span >= 1_000_000.0 && span < 50_000.0 && span < 3.5 * med_len)
}

/// Which of a target's recruited reads a pass writes to its pass file.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Keep {
    /// None: the target no longer extends.
    Nothing,
    /// Active recount target streaming directly from the replay cache (skips pass file writes, keeps frontier).
    CacheRecount,
    /// The reads new to it, the only ones extension reads.
    Fresh,
    /// All of them (a bootstrapped target recounts all its reads every pass).
    All,
}

/// A target's recruited reads of the current pass, in input order.
pub(crate) fn pre_downsample_path(out_dir: &Path, target: &str) -> PathBuf {
    out_dir.join(format!("pre-downsample-{target}.fastq"))
}

/// The pass file of `target` in a recruitment folder (`pass_path`), for the run's cleanup.
pub(crate) fn pass_path_of(out_dir: &Path, target: &str) -> PathBuf {
    pass_path(out_dir, target)
}

fn pass_path(out_dir: &Path, target: &str) -> PathBuf {
    out_dir.join(format!(".pass.{target}.fastq"))
}

/// Every record of a FASTQ written by `write_rec`, in order. A pass that recruited nothing
/// leaves an empty file, which the parser rejects, so it is read as no records.
pub(crate) fn for_each_rec(path: &Path, mut f: impl FnMut(Rec)) -> Result<()> {
    if std::fs::metadata(path)
        .with_context(|| format!("cannot read {}", path.display()))?
        .len()
        == 0
    {
        return Ok(());
    }
    if crate::methylation::is_bam_path(path) {
        return crate::methylation::for_each_bam_rec(path, f);
    }
    let mut parser = needletail::parse_fastx_file(path)
        .with_context(|| format!("cannot read {}", path.display()))?;
    while let Some(record) = parser.next() {
        let record = record.with_context(|| format!("malformed record in {}", path.display()))?;
        f(Rec {
            id: record.id().to_vec(),
            seq: record.seq().into_owned(),
            qual: record.qual().map(<[u8]>::to_vec),
        });
    }
    Ok(())
}

/// Bases per batch. Batching by bases, not reads, keeps the work per batch the same for 150 bp
/// short reads and 15 kb long reads: 2,048 short reads were too little work to spread over 32
/// threads (8 threads classified faster than 32).
pub const BATCH_BASES: usize = 8 << 20;

/// Stream reads from all inputs in batches.
///
/// A gzip stream only decompresses serially, which bounds a pass over short reads (one reader
/// ran at `zcat` speed), so each input file gets its own reader thread: paired files decompress
/// in parallel. Their batches are merged round-robin (one batch of each open file in turn), so
/// the order depends only on the inputs and every result stays reproducible.
pub fn read_batches(inputs: &[PathBuf]) -> ReadBatches {
    read_batches_with_bam_quality(inputs, true)
}

/// Sequence-only consumers can skip the exact quality stream of a cached BAM.
pub(crate) fn read_batches_bam_sequences(inputs: &[PathBuf]) -> ReadBatches {
    read_batches_with_bam_quality(inputs, false)
}

type ReadBatches = (
    crossbeam_channel::Receiver<Vec<Rec>>,
    std::thread::JoinHandle<Result<()>>,
);

fn read_batches_with_bam_quality(inputs: &[PathBuf], bam_quality: bool) -> ReadBatches {
    let (tx, rx) = crossbeam_channel::bounded::<Vec<Rec>>(8);
    let paths = inputs.to_vec();
    let merger = std::thread::spawn(move || -> Result<()> {
        let files: Vec<_> = paths
            .into_iter()
            .map(|path| {
                let (ftx, frx) = crossbeam_channel::bounded::<Vec<Rec>>(4);
                (frx, std::thread::spawn(move || read_file(&path, &ftx, bam_quality)))
            })
            .collect();
        let mut open = vec![true; files.len()];
        while open.iter().any(|&o| o) {
            for (i, (frx, _)) in files.iter().enumerate() {
                if !open[i] {
                    continue;
                }
                match frx.recv() {
                    Ok(batch) => {
                        if tx.send(batch).is_err() {
                            // the consumer stopped; dropping the channels stops the readers
                            return Ok(());
                        }
                    }
                    Err(_) => open[i] = false,
                }
            }
        }
        for (_, h) in files {
            h.join().expect("reader thread panicked")?;
        }
        Ok(())
    });
    (rx, merger)
}

/// Longest read `adapter_start` looks at: Illumina reads are at most 2x300 bp; long reads carry no
/// read-through adapter (their adapters are cut by the instrument), so they are never touched.
const ADAPTER_READ_MAX: usize = 600;
/// The start of the adapter both mates of an Illumina pair read on into once the insert is shorter
/// than the read: TruSeq's (its common part on both mates) and Nextera's mosaic end. Oat
/// SAMEA111508749 (Nextera, 2x151): 32% of its reads carried the mosaic end, 4% within their first 25
/// bases; its organelle k-mers at k 77 and up were cut short by the adapter's, and no k gave its
/// plastid (136 kb at 180x) a graph of more than 9.8 kb.
const ADAPTERS: [&[u8]; 2] = [b"AGATCGGAAGAGC", b"CTGTCTCTTATACACATCT"];
/// Fewest bases of an adapter's start at a read's end that cut it there: at 10 bases a chance match
/// is about one read in 500,000 (4^10 / 2 adapters), a few hundred bases of a library.
const ADAPTER_TAIL_MIN: usize = 10;
/// A read cut shorter than this is left out: shorter than the bait's k-mers (k 21), it could neither
/// be recruited nor counted.
pub(crate) const ADAPTER_KEEP_MIN: usize = 21;

/// Where adapter read-through starts in a short read (`ADAPTERS`): the first whole adapter start, or
/// at least `ADAPTER_TAIL_MIN` bases of one at the read's end. `None` for a clean or a long read.
pub(crate) fn adapter_start(seq: &[u8]) -> Option<usize> {
    if seq.len() > ADAPTER_READ_MAX {
        return None;
    }
    let mut cut: Option<usize> = None;
    for a in ADAPTERS {
        let found = seq.windows(a.len()).position(|w| w.eq_ignore_ascii_case(a)).or_else(|| {
            (ADAPTER_TAIL_MIN..a.len().min(seq.len() + 1))
                .rev()
                .find(|&l| seq[seq.len() - l..].eq_ignore_ascii_case(&a[..l]))
                .map(|l| seq.len() - l)
        });
        if let Some(p) = found {
            cut = Some(cut.map_or(p, |c| c.min(p)));
        }
    }
    cut
}

/// The input files whose adapter counts were reported (once each).
static ADAPTER_REPORTED: std::sync::Mutex<Vec<PathBuf>> = std::sync::Mutex::new(Vec::new());

/// Bytes inflated ahead of the parser (`open_fastx`): chunks of `INFLATE_CHUNK`, at most
/// `INFLATE_AHEAD` waiting.
const INFLATE_CHUNK: usize = 4 << 20;
const INFLATE_AHEAD: usize = 4;

/// The inflated bytes of a gzip input, from the thread that inflates them (`open_fastx`).
struct Inflated {
    rx: crossbeam_channel::Receiver<std::io::Result<Vec<u8>>>,
    buf: Vec<u8>,
    pos: usize,
}

impl std::io::Read for Inflated {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        while self.pos == self.buf.len() {
            match self.rx.recv() {
                Ok(Ok(chunk)) => {
                    self.buf = chunk;
                    self.pos = 0;
                }
                Ok(Err(e)) => return Err(e),
                Err(_) => return Ok(0),
            }
        }
        let n = out.len().min(self.buf.len() - self.pos);
        out[..n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// The FASTA/FASTQ parser of one input file, as `needletail::parse_fastx_file` gives it, but a
/// gzip file is inflated on a thread of its own and the parser reads the inflated bytes: the
/// reader thread spent about 60% of its time inflating (Carex distans, gdb samples of
/// freeze-1124-v4), and the input passes of the protein seeds, the depth sketch and the final
/// outputs wait on that one thread. The parser sees the same bytes, so the records are the same.
fn open_fastx(path: &Path) -> Result<Box<dyn needletail::FastxReader>> {
    use std::io::{Read, Seek};
    let mut file = File::open(path)?;
    let mut magic = [0u8; 2];
    let mut got = 0;
    while got < 2 {
        match file.read(&mut magic[got..]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e.into()),
        }
    }
    file.seek(std::io::SeekFrom::Start(0))?;
    if got < 2 || magic != [0x1f, 0x8b] {
        return Ok(needletail::parse_fastx_reader(file)?);
    }
    let (tx, rx) = crossbeam_channel::bounded::<std::io::Result<Vec<u8>>>(INFLATE_AHEAD);
    std::thread::spawn(move || {
        let mut gz = flate2::read::MultiGzDecoder::new(std::io::BufReader::with_capacity(1 << 20, file));
        loop {
            let mut chunk = vec![0u8; INFLATE_CHUNK];
            let (mut filled, mut end, mut failed) = (0, false, None);
            while filled < chunk.len() {
                match gz.read(&mut chunk[filled..]) {
                    Ok(0) => {
                        end = true;
                        break;
                    }
                    Ok(n) => filled += n,
                    Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                    Err(e) => {
                        failed = Some(e);
                        break;
                    }
                }
            }
            if filled > 0 {
                chunk.truncate(filled);
                if tx.send(Ok(chunk)).is_err() {
                    return;
                }
            }
            if let Some(e) = failed {
                let _ = tx.send(Err(e));
                return;
            }
            if end {
                return;
            }
        }
    });
    Ok(needletail::parse_fastx_reader(Inflated { rx, buf: Vec::new(), pos: 0 })?)
}

/// Read one FASTA/FASTQ(.gz) file into batches of about `BATCH_BASES` bases; short reads lose any
/// adapter read-through (`adapter_start`).
fn read_file(
    path: &Path,
    tx: &crossbeam_channel::Sender<Vec<Rec>>,
    bam_quality: bool,
) -> Result<()> {
    if crate::methylation::is_bam_path(path) {
        return crate::methylation::stream_bam_file(path, BATCH_BASES, tx, bam_quality);
    }
    let mut parser = open_fastx(path)
        .with_context(|| format!("cannot read {}", path.display()))?;
    let (mut batch, mut bases) = (Vec::new(), 0usize);
    let (mut reads, mut cut, mut dropped) = (0u64, 0u64, 0u64);
    let mut tp = Instant::now();
    while let Some(record) = parser.next() {
        let record = record.with_context(|| format!("malformed record in {}", path.display()))?;
        bases += record.num_bases();
        reads += 1;
        let mut seq = record.seq().into_owned();
        let mut qual = record.qual().map(<[u8]>::to_vec);
        if let Some(c) = adapter_start(&seq) {
            if c < ADAPTER_KEEP_MIN {
                dropped += 1;
                continue;
            }
            cut += 1;
            seq.truncate(c);
            if let Some(q) = qual.as_mut() {
                q.truncate(c);
            }
        }
        batch.push(Rec { id: record.id().to_vec(), seq, qual });
        if bases >= BATCH_BASES {
            PROF_PARSE_NS.fetch_add(tp.elapsed().as_nanos() as u64, Relaxed);
            let ts = Instant::now();
            if tx.send(std::mem::take(&mut batch)).is_err() {
                return Ok(());
            }
            PROF_READER_SEND_NS.fetch_add(ts.elapsed().as_nanos() as u64, Relaxed);
            tp = Instant::now();
            bases = 0;
        }
    }
    if !batch.is_empty() {
        let _ = tx.send(batch);
    }
    if cut + dropped > 0 {
        let mut seen = ADAPTER_REPORTED.lock().unwrap_or_else(|e| e.into_inner());
        if !seen.iter().any(|p| p == path) {
            seen.push(path.to_path_buf());
            eprintln!(
                "[ovasm] reads: adapter read-through cut from {} of {} reads of {} ({:.1}% touched), {} left out shorter than {} bp",
                cut,
                reads,
                path.display(),
                100.0 * (cut + dropped) as f64 / reads.max(1) as f64,
                dropped,
                ADAPTER_KEEP_MIN
            );
        }
    }
    Ok(())
}

/// What a pass writes besides its counts and depth samples.
struct Writes<'a> {
    out_dir: &'a Path,
    numt_path: &'a Path,
    /// Reads already used to extend each target: the others are fresh.
    used: &'a [FxHashSet<u64>],
    /// `None`: every recruited read and every NUMT candidate, as a pass whose files may be the
    /// last. A replayed pass is never the last (one original-input pass follows for the
    /// qualities), so it writes per target only what extension reads, and no NUMT candidates:
    /// the cache gives those when a bootstrap needs them. A deep plastid saturates early and
    /// its gigabases are then no longer rewritten every pass, nor are the NUMT candidates
    /// (Nipponbare: 3 Gb a pass).
    keep: Option<&'a [Keep]>,
    /// Read pairs (`MateReach`): the mates of each target's reads that the k-mer gate takes.
    mates: Option<&'a MateReach<'a>>,
    /// Bitmask of `plastid` targets.
    pt_targets_mask: u8,
    /// Original seed bait whose target-exclusive k-mers are counted over every recruited read
    /// (`ScanResult::anchor_kmers`); only while the recruit growth guard is active.
    anchors: Option<&'a BaitSet>,
}

/// Most mates of a target's reads a pass keeps for its extension (`MateReach`), a uniform
/// sample by name: about 75 Mb of 150 bp reads.
const MATE_READS: usize = 500_000;
/// Steps of extension from mates in a pass, and the bait k-mers a mate shares with the bait to
/// extend it in a step: 25 bp of overlap, not a lone k-mer of a short repeat elsewhere.
const MATE_STEPS: usize = 10;
const MATE_MIN_SHARED: usize = 5;

/// Short read pairs (`RecruitConfig::kmer_gate` with `mates_together`): a read the bait does not
/// cover whose mate the target recruited extends it when the k-mers it would add stand at the
/// target's depth (`mate_extends`). A read joins a target only when the bait covers `min_cover`
/// of it, so extension from reads moves an edge by about a fifth of a read a pass, and the k-mer
/// frontier walk keeps only what rejoins the bait: Nipponbare SRR25241092 (2 x 150 bp, insert
/// ~350 bp, mitochondrion ~900x) stopped at 52.8% of its 376 kb in 86 gaps, at normal depth and
/// GC. The mate of a read at an edge lies up to an insert length past it.
struct MateReach<'a> {
    /// Pair keys (`pair_key`) of the reads each target has recruited.
    pairs: &'a [FxHashSet<u64>],
    table: &'a crate::frontier::KmerCounts,
    /// Each extending target's k-mer depth (None: not extending) and gate floor.
    depth: &'a [Option<f64>],
    floor: &'a [Option<f64>],
}

impl MateReach<'_> {
    /// The targets (a bitmask) whose recruited reads hold `rec`'s mate and that `rec` would
    /// extend (`mate_extends`). Run beside the classification, in parallel: probing every read
    /// of the library on the scan's serial thread took ZM4 45-49 s of its 150-165 s passes.
    fn matches<'s>(&self, id: &[u8], seq: impl Fn() -> &'s [u8], bait: &BaitSet) -> u8 {
        let (mut key, mut mask) = (None, 0u8);
        for t in 0..self.pairs.len() {
            let Some(d) = self.depth[t] else { continue };
            if self.pairs[t].is_empty() {
                continue;
            }
            let k = *key.get_or_insert_with(|| pair_key(id));
            if !self.pairs[t].contains(&k) {
                continue;
            }
            let floor = self.floor[t].unwrap_or(KMER_GATE_FLOOR * d);
            if mate_extends(self.table, bait, t, seq(), d, floor) {
                mask |= 1 << t;
            }
        }
        mask
    }

    /// Offer `rec`, a read left `Other`, to the targets of `mask` (`matches`), in scan order.
    fn take(mask: u8, rec: &Rec, out: &mut [Sample<MATE_READS>]) {
        if mask == 0 {
            return;
        }
        let key = name_key(&rec.id);
        for (t, sample) in out.iter_mut().enumerate() {
            if mask & (1 << t) != 0 {
                sample.offer(key, &rec.seq);
            }
        }
    }
}

/// The key a pair's two mates share: that of the first word of the name without a /1 or /2.
fn pair_key(id: &[u8]) -> u64 {
    name_key(sample_name(id, true))
}

#[derive(Default)]
struct ScanPolicies<'a> {
    admission: Option<&'a mut crate::read_admission::Admission>,
    exclusions: Option<&'a mut crate::read_admission::Exclusions>,
    pass: Option<usize>,
    candidate_bits: Option<std::sync::Arc<Vec<u8>>>,
    use_cached_quals: bool,
}

/// What a streaming run (no input cache) remembers of each read between passes so that its passes
/// apply the same incremental rule as the cache's: a read no new bait k-mer touches keeps its call
/// (`scan`'s `changed`). Per read 5 bytes: the call (2), its coverage bound (2) and the exclusive
/// flank mask (1); the reads themselves are not kept.
#[derive(Default)]
pub struct StreamMeta {
    chunks: Vec<MetaChunk>,
    len: usize,
}

/// Reads per chunk: a chunk is allocated whole, so growing the memory never copies what is held
/// (a vector doubling at 300 M reads would peak at several GB above its content).
const META_CHUNK: usize = 1 << 20;

struct MetaChunk {
    calls: Vec<u16>,
    bounds: Vec<u16>,
    extras: Vec<u8>,
}

fn call_code(c: Call) -> u16 {
    match c {
        Call::Other => 0,
        Call::Tandem => 1,
        Call::Organelle(m) => 0x100 | u16::from(m),
        Call::TandemArray(m) => 0x200 | u16::from(m),
        Call::NumtCandidate(t) => {
            debug_assert!(t < 256);
            0x300 | t as u16
        }
    }
}

fn call_from_code(c: u16) -> Call {
    match c >> 8 {
        0 if c == 0 => Call::Other,
        0 => Call::Tandem,
        1 => Call::Organelle((c & 0xff) as u8),
        2 => Call::TandemArray((c & 0xff) as u8),
        _ => Call::NumtCandidate((c & 0xff) as usize),
    }
}

impl StreamMeta {
    pub fn len(&self) -> usize {
        self.len
    }
    /// Forget every read: the next pass judges them all again (as with a cache whose calls were cleared).
    pub fn clear(&mut self) {
        self.chunks.clear();
        self.len = 0;
    }
    fn get(&self, rid: usize) -> (Call, u16, u8) {
        let c = &self.chunks[rid / META_CHUNK];
        let i = rid % META_CHUNK;
        (call_from_code(c.calls[i]), c.bounds[i], c.extras[i])
    }
    fn push(&mut self, call: Call, bound: u16, extra: u8) {
        if self.len % META_CHUNK == 0 {
            self.chunks.push(MetaChunk {
                calls: Vec::with_capacity(META_CHUNK),
                bounds: Vec::with_capacity(META_CHUNK),
                extras: Vec::with_capacity(META_CHUNK),
            });
        }
        let c = self.chunks.last_mut().unwrap();
        c.calls.push(call_code(call));
        c.bounds.push(bound);
        c.extras.push(extra);
        self.len += 1;
    }
    /// A read's call and bound as this pass decided them; its flank mask only when it was
    /// reclassified (`extra`).
    fn set(&mut self, rid: usize, call: Call, bound: u16, extra: Option<u8>) {
        let c = &mut self.chunks[rid / META_CHUNK];
        let i = rid % META_CHUNK;
        c.calls[i] = call_code(call);
        c.bounds[i] = bound;
        if let Some(e) = extra {
            c.extras[i] = e;
        }
    }
}

/// After a target's cover is lowered every read is judged again at the new cover: a pass keeps
/// the call of a read no new bait k-mer touches, and that call was made at the old cover. The
/// cache's calls and a streaming run's `StreamMeta` alike must go, or the two paths recruit
/// differently.
fn forget_calls(replay: Option<&mut crate::replay::Replay>, meta: Option<&mut StreamMeta>) {
    if let Some(r) = replay {
        r.calls.clear();
        r.cover_bounds.clear();
        r.extra_partial.clear();
    }
    if let Some(m) = meta {
        m.clear();
    }
}

/// The calls of the last pass, from the cache or from a streaming run's memory.
#[derive(Clone, Copy)]
enum Prev<'a> {
    Cache(&'a [Call], &'a [u16], &'a [u8]),
    Stream(&'a StreamMeta),
}

impl Prev<'_> {
    fn call_bound(&self, rid: usize) -> (Call, u16) {
        match self {
            Prev::Cache(c, b, _) => (c[rid], b[rid]),
            Prev::Stream(m) => {
                let (c, b, _) = m.get(rid);
                (c, b)
            }
        }
    }
    fn extra(&self, rid: usize) -> u8 {
        match self {
            Prev::Cache(_, _, e) => e.get(rid).copied().unwrap_or(0),
            Prev::Stream(m) => m.get(rid).2,
        }
    }
}

enum BatchSource {
    Full(crossbeam_channel::Receiver<Vec<crate::replay::Entry>>),
    Selected(crossbeam_channel::Receiver<crate::replay::SelectedBatch>),
}

/// One pass over the inputs. Recruited reads are written, in input order, to each target's
/// pass file and NUMT candidates to `numt_path`, not kept: a plastid at 20,000x recruits
/// gigabases (Col-0 HiFi: 3.2 Gb, 14 GB of memory when held), more than a laptop has.
fn scan(
    inputs: &[PathBuf],
    bait: &BaitSet,
    p: &ClassifyParams,
    w: &Writes,
    mut replay: Option<&mut crate::replay::Replay>,
    mut meta: Option<&mut StreamMeta>,
    delta: Option<&BaitSet>,
    final_outputs: bool,
    restore_qualities: bool,
    gate_sketch: Option<&mut crate::seedfree::GateSketch>,
    gpu: Option<&mut crate::gpu::Gpu>,
    tandem: Option<&TandemCheck>,
    mut policies: ScanPolicies<'_>,
) -> Result<ScanResult> {
    let (out_dir, numt_path) = (w.out_dir, w.numt_path);
    // a read left out of every target stays so only while no target's cover can be reached
    // (`still_other`): the lowest of them
    let skip_owned = ClassifyParams { min_cover: bait.lowest_cover(p.min_cover), ..p.clone() };
    let skip_p = &skip_owned;
    let read_from_cache = replay.as_ref().is_some_and(|r| r.ready);
    let incremental = replay.as_ref().is_some_and(|r| !r.calls.is_empty());
    // a pass that keeps the calls of the reads no new bait k-mer touches: from the cache, or from a
    // streaming run's `StreamMeta` (the reads then come from the input files all the same)
    let per_read_incremental = incremental || meta.as_ref().is_some_and(|m| m.len() > 0);
    let storing = !read_from_cache && replay.is_some();
    let use_cached_quals = policies.use_cached_quals
        && final_outputs
        && read_from_cache
        && replay.as_ref().is_some_and(|r| r.has_qual_cache());
    let reading_cache = if final_outputs {
        read_from_cache && (!restore_qualities || use_cached_quals)
    } else {
        read_from_cache
    };
    let candidate_bits = policies.candidate_bits.take();
    let use_selected = !final_outputs
        && incremental
        && reading_cache
        && candidate_bits.is_some()
        && w.mates.is_none()
        && policies.admission.is_none()
        && policies.exclusions.is_none()
        && gate_sketch.is_none()
        && !storing;
    if let Some(plan) = &mut policies.admission {
        plan.begin_scan();
    }
    if let Some(plan) = &mut policies.exclusions {
        plan.begin_scan();
    }
    // the change check of a replay pass, on the GPU while it works (else on the CPU, same answer)
    let mut gpu = gpu.filter(|_| incremental && !final_outputs);
    if let Some(d) = delta {
        if let Some(Err(e)) = gpu.as_mut().map(|g| g.set_delta(d)) {
            eprintln!("[ovasm] recruit: GPU change check stopped ({e:#}); checking on the CPU");
            gpu = None;
        }
    }
    let mut t_gpu = 0f64;
    // the depth gate's sketch, counted on its own thread from the k-mers the workers sample
    let sampling = gate_sketch.as_ref().map(|s| s.sampling());
    let sketcher = gate_sketch.map(|s| {
        let (tx, rx) = crossbeam_channel::bounded::<(Vec<Vec<u64>>, u64)>(4);
        let mut owned = std::mem::take(s);
        let thread = std::thread::spawn(move || {
            for (reads, bases) in rx {
                owned.add(reads, bases);
            }
            owned
        });
        (s, tx, thread)
    });
    let (batch_src, reader) = if use_selected {
        let (rx, reader) = replay
            .as_ref()
            .unwrap()
            .batches_lazy_selected(candidate_bits.unwrap());
        (BatchSource::Selected(rx), reader)
    } else if use_cached_quals {
        if incremental
            && w.mates.is_none()
            && policies.admission.is_none()
            && policies.exclusions.is_none()
            && sketcher.is_none()
            && !storing
        {
            let (rx, reader) = replay.as_ref().unwrap().batches_with_quals_selected();
            (BatchSource::Selected(rx), reader)
        } else {
            let (rx, reader) = replay.as_ref().unwrap().batches_with_quals();
            (BatchSource::Full(rx), reader)
        }
    } else if reading_cache {
        let (rx, reader) = replay.as_ref().unwrap().batches_lazy();
        (BatchSource::Full(rx), reader)
    } else {
        let (rx, reader) = crate::replay::source_batches(inputs);
        (BatchSource::Full(rx), reader)
    };
    let mut writers = bait
        .targets
        .iter()
        .map(|t| {
            Ok(BufWriter::with_capacity(
                1 << 20,
                File::create(pass_path(out_dir, &t.name))?,
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut numt_w = BufWriter::with_capacity(1 << 20, File::create(numt_path)?);
    let expected_input = if final_outputs && !reading_cache {
        replay.as_ref().map(|cache| cache.batches_lazy())
    } else {
        None
    };
    let mut mt_pt_shared = if final_outputs {
        let mt = bait.targets.iter().position(|t| t.name == "mitochondrion");
        let pt = bait.targets.iter().position(|t| t.name == "plastid");
        if let (Some(mt), Some(pt)) = (mt, pt) {
            let dir = out_dir.join("source_candidates");
            std::fs::create_dir_all(&dir)?;
            Some((
                mt,
                pt,
                BufWriter::with_capacity(1 << 20, File::create(dir.join("mt-pt-shared-reads.fastq"))?),
                0u64,
            ))
        } else {
            None
        }
    } else {
        None
    };
    let n_targets = bait.targets.len();
    let other_deltas: Vec<Option<std::borrow::Cow<'_, BaitSet>>> = if per_read_incremental
        && !final_outputs
        && p.numt_min_block < usize::MAX
        && n_targets > 1
    {
        delta.map_or_else(Vec::new, |d| {
            (0..n_targets).map(|t| {
                let own = 1u8 << t;
                if d.changed_targets & !own == 0 {
                    None
                } else if d.changed_targets & own == 0 {
                    // The whole delta already contains only competing targets.
                    Some(std::borrow::Cow::Borrowed(d))
                } else {
                    Some(std::borrow::Cow::Owned(d.filter_targets(!own)))
                }
            }).collect()
        })
    } else {
        Vec::new()
    };
    let mut out = ScanResult {
        recruited: vec![TargetCounts::default(); n_targets],
        fresh: vec![TargetCounts::default(); n_targets],
        all_sample: (0..n_targets).map(|_| Sample::default()).collect(),
        fresh_sample: (0..n_targets).map(|_| Sample::default()).collect(),
        frontier: (0..n_targets).map(|_| Sample::default()).collect(),
        mates: (0..n_targets).map(|_| Sample::default()).collect(),
        partial_candidates: vec![false; n_targets],
        trans_mtpt_fresh: vec![0; n_targets],
        accepted_partial: (0..n_targets).map(|_| AcceptedPartialAudit::default()).collect(),
        numt: TargetCounts::default(),
        reads: 0,
        bases: 0,
        multi_target: 0,
        reclassified: 0,
        tandem: 0,
        tandem_judged: vec![TargetCounts::default(); n_targets],
        tandem_ratios: vec![Vec::new(); n_targets],
        anchor_kmers: w.anchors.map(|_| vec![FxHashSet::default(); n_targets]),
        mt_pt_shared_count: None,
    };
    let (mut t_wait, mut t_par, mut t_serial, mut t_check, mut n_batches) = (0f64, 0f64, 0f64, 0f64, 0u64);
    let scan_start = Instant::now();
    let profile_reads = profiling();
    let _ = (prof_take(&PROF_DELTA_NS), prof_take(&PROF_CLASSIFY_NS), prof_take(&PROF_READER_WORK_NS), prof_take(&PROF_READER_SEND_NS), prof_take(&PROF_PARSE_NS), prof_take(&PROF_MATE_NS), prof_take(&PROF_TARGET_NS));
    loop {
        let tw = Instant::now();
        let (skipped_reads, skipped_bases, rids, batch): (u64, u64, Vec<usize>, Vec<crate::replay::Entry>) =
            match &batch_src {
                BatchSource::Full(rx) => {
                    let Ok(b) = rx.recv() else { break };
                    (0, 0, Vec::new(), b)
                }
                BatchSource::Selected(rx) => {
                    let Ok(sb) = rx.recv() else { break };
                    let mut rids = Vec::with_capacity(sb.items.len());
                    let mut entries = Vec::with_capacity(sb.items.len());
                    for (rid, entry) in sb.items {
                        rids.push(rid);
                        entries.push(entry);
                    }
                    (sb.skipped_reads, sb.skipped_bases, rids, entries)
                }
            };
        t_wait += tw.elapsed().as_secs_f64();
        n_batches += 1;
        let tc = Instant::now();
        if let Some((expected, _)) = &expected_input {
            let cached = expected
                .recv()
                .context("original input has more batches than its recruitment cache")?;
            anyhow::ensure!(
                cached.len() == batch.len()
                    && cached
                        .par_iter()
                        .zip(&batch)
                        .all(|(a, b)| a.rec.id == b.rec.id && a.matches_seq(&b.rec.seq)),
                "original identifiers or sequences changed during recruitment replay"
            );
        }
        t_check += tc.elapsed().as_secs_f64();
        let offset = out.reads as usize;
        let batch_bases = batch.iter().map(|r| r.len as u64).sum::<u64>();
        out.reads += skipped_reads + batch.len() as u64;
        out.bases += skipped_bases + batch_bases;
        if batch.is_empty() {
            continue;
        }
        let previous: Option<Prev> = if incremental {
            let cache = replay.as_ref().unwrap();
            if rids.is_empty() {
                anyhow::ensure!(
                    offset + batch.len() <= cache.calls.len(),
                    "input has more records than the recruitment cache"
                );
            }
            Some(Prev::Cache(
                &cache.calls[..],
                &cache.cover_bounds[..],
                &cache.extra_partial[..],
            ))
        } else if per_read_incremental {
            let m = meta.as_deref().unwrap();
            anyhow::ensure!(
                offset + batch.len() <= m.len(),
                "input has more records than the first pass read"
            );
            Some(Prev::Stream(m))
        } else {
            None
        };
        let tpar = Instant::now();
        if let (Some((k, threshold)), Some((_, tx, _))) = (sampling, sketcher.as_ref()) {
            let reads = batch
                .par_iter()
                .map(|r| {
                    let slot = std::cell::OnceCell::new();
                    crate::seedfree::GateSketch::sample(k, threshold, r.seq_or(&slot))
                })
                .collect();
            tx.send((reads, batch_bases)).context("depth sketch thread stopped")?;
        }
        let tg = Instant::now();
        let on_gpu = match gpu.as_mut().map(|g| g.changed(&batch)) {
            Some(Ok(v)) => Some(v),
            Some(Err(e)) => {
                eprintln!("[ovasm] recruit: GPU change check stopped ({e:#}); checking on the CPU");
                gpu = None;
                None
            }
            None => None,
        };
        t_gpu += tg.elapsed().as_secs_f64();
        // the first pass encodes the batch for the cache while it classifies it
        let (encoded, calls) = rayon::join(
            || storing.then(|| crate::replay::Replay::encode(&batch)),
            || -> Vec<((Call, bool, bool, u16, Option<(usize, f32)>, u8, u8), u8)> {
                batch
                    .par_iter()
                    .enumerate()
                    .map(|(i, rec)| {
                      let slot = std::cell::OnceCell::new();
                      let result = (|| {
                        let seq = || rec.seq_or(&slot);
                        let classified = || {
                            let tcl = profile_reads.then(Instant::now);
                            let (call, score) = classify_with_entry(rec, &slot, bait, p, tandem);
                            if let Some(tcl) = tcl {
                                PROF_CLASSIFY_NS.fetch_add(tcl.elapsed().as_nanos() as u64, Relaxed);
                            }
                            let bound = u16::try_from(score.cover).unwrap_or(u16::MAX);
                            (call, true, score.tandem, bound, score.judged, score.exclusive_flank_mask, score.trans_mtpt_mask)
                        };
                        let Some(previous) = previous else {
                            return classified();
                        };
                        let rid = if rids.is_empty() { offset + i } else { rids[i] };
                        let (call, bound) = previous.call_bound(rid);
                        let cached_extra = previous.extra(rid);
                        if final_outputs {
                            // the final outputs take tandem reads as last decided
                            let call = match (call, tandem) {
                                (Call::TandemArray(mask), Some(c))
                                    if !(0..8).any(|t| mask & (1 << t) != 0 && c.admits(t)) =>
                                {
                                    Call::Tandem
                                }
                                _ => call,
                            };
                            return (call, false, false, bound, None, 0, 0);
                        }
                        let delta = delta.expect("replay has change set");
                        let td = profile_reads.then(Instant::now);
                        // a tandem read is judged again whenever there is a check
                        let judged = matches!(call, Call::Tandem | Call::TandemArray(_)) && tandem.is_some();
                        let kept = if !judged && delta.len() == 0 {
                            Some(bound)
                        } else if !judged
                            && p.numt_min_block < usize::MAX
                            && cached_extra == 0
                            && matches!(call, Call::Organelle(mask) if mask.is_power_of_two())
                        {
                            // Single-target Organelle(mask) with no unmasked exclusive flank can
                            // only lose its best-target lead or form a trans-target tie if another
                            // target gained a k-mer present on this read.
                            let t = match call {
                                Call::Organelle(mask) => mask.trailing_zeros() as usize,
                                _ => unreachable!(),
                            };
                            let other_hit = match other_deltas.get(t).and_then(Option::as_deref) {
                                Some(other_d) if other_d.len() > 0 => match &rec.packed {
                                    Some(packed) => other_d.any_key_packed(packed, rec.len),
                                    None => other_d.any_key(CanonicalKmers::new(&rec.rec.seq, other_d.k).map(|(_, key)| key)),
                                },
                                _ => false,
                            };
                            if !other_hit { Some(bound) } else { None }
                        } else if !judged && call == Call::Other && bound != u16::MAX {
                            match (on_gpu.as_ref().and_then(|v| v[i]), &rec.packed) {
                                (Some(false), _) => Some(bound),
                                (Some(true), _) => delta_still_other_seq(seq(), delta, bound, skip_p),
                                (None, Some(packed)) => delta_still_other_packed(packed, rec.len, delta, bound, skip_p),
                                (None, None) => delta_still_other_seq(&rec.rec.seq, delta, bound, skip_p),
                            }
                        } else {
                            let changed = match (on_gpu.as_ref().and_then(|v| v[i]), &rec.packed) {
                                (Some(changed), _) => changed,
                                (None, Some(packed)) => delta.any_key_packed(packed, rec.len),
                                (None, None) => delta.any_key(CanonicalKmers::new(&rec.rec.seq, bait.k).map(|(_, key)| key)),
                            };
                            if !changed && !judged {
                                Some(bound)
                            } else {
                                None
                            }
                        };
                        if let Some(td) = td {
                            let ns = td.elapsed().as_nanos() as u64;
                            PROF_DELTA_NS.fetch_add(ns, Relaxed);
                            let cls = match call {
                                Call::Other if bound == 0 => 0,
                                Call::Other => 1,
                                Call::Organelle(m) if m.is_power_of_two() && cached_extra == 0 => 2,
                                Call::Organelle(_) => 3,
                                Call::NumtCandidate(_) => 4,
                                _ => 5,
                            };
                            PROF_CLASS[cls][0].fetch_add(1, Relaxed);
                            PROF_CLASS[cls][1].fetch_add(rec.len as u64, Relaxed);
                            PROF_CLASS[cls][2].fetch_add(u64::from(kept.is_some()), Relaxed);
                            PROF_CLASS[cls][3].fetch_add(ns, Relaxed);
                        }
                        match kept {
                            Some(bound) => (call, false, false, bound, None, 0, 0),
                            None => classified(),
                        }
                      })();
                      // read pairs (`MateReach::matches`) for every read: the serial part may
                      // still turn a call to `Other` (source exclusions), and takes the mask then
                      let tm = profile_reads.then(Instant::now);
                      let mates = w.mates.map_or(0, |m| m.matches(&rec.rec.id, || rec.seq_or(&slot), bait));
                      if let Some(tm) = tm {
                          PROF_MATE_NS.fetch_add(tm.elapsed().as_nanos() as u64, Relaxed);
                      }
                      (result, mates)
                    })
                    .collect()
            },
        );
        if let Some(encoded) = encoded {
            replay.as_mut().expect("storing into the cache").write(encoded)?;
        }
        t_par += tpar.elapsed().as_secs_f64();
        let tser = Instant::now();
        let non_pt = !w.pt_targets_mask;
        for (i, (((call, changed, tandem, bound, judged, excl_flank, trans_co), mates), mut entry)) in calls.into_iter().zip(batch).enumerate() {
            let rid = if rids.is_empty() { offset + i } else { rids[i] };
            out.reclassified += u64::from(changed);
            out.tandem += u64::from(tandem);
            if let Some((t, r)) = judged {
                out.tandem_judged[t].reads += 1;
                out.tandem_judged[t].bases += entry.len as u64;
                out.tandem_ratios[t].push(r);
            }
            let cached_extra = if incremental {
                replay
                    .as_ref()
                    .and_then(|c| c.extra_partial.get(rid).copied())
                    .unwrap_or(0)
            } else if per_read_incremental {
                meta.as_deref().map_or(0, |m| m.get(rid).2)
            } else {
                0
            };
            let extra_byte = if changed {
                match call {
                    Call::Organelle(mask) if n_targets > 1 && p.numt_min_block < usize::MAX => {
                        excl_flank & !mask & non_pt
                    }
                    _ => 0,
                }
            } else {
                cached_extra & non_pt
            };
            if let Some(cache) = replay.as_mut() {
                if incremental {
                    cache.calls[rid] = call;
                    cache.cover_bounds[rid] = bound;
                    if !final_outputs && changed && cache.extra_partial.len() > rid {
                        cache.extra_partial[rid] = extra_byte;
                    }
                } else {
                    cache.calls.push(call);
                    cache.cover_bounds.push(bound);
                    cache.extra_partial.push(extra_byte);
                }
            } else if let Some(m) = meta.as_deref_mut() {
                if per_read_incremental {
                    m.set(rid, call, bound, (!final_outputs && changed).then_some(extra_byte));
                } else {
                    m.push(call, bound, extra_byte);
                }
            }
            // Cache the ordinary classifier result. Apply the source constraint
            // before any target counts, samples, output or extension input.
            let original_input = !reading_cache || use_cached_quals;
            let excluded = if let Some(plan) = &mut policies.exclusions {
                entry.ensure_seq();
                plan.observe(&entry.rec, call, original_input, policies.pass)?
            } else {
                0
            };
            // a tandem read its target admits is recruited like an organelle read: the same
            // source constraint holds for it
            let call = match call {
                Call::Organelle(mask) => {
                    let allowed = mask & !excluded;
                    if allowed == 0 { Call::Other } else { Call::Organelle(allowed) }
                }
                Call::TandemArray(mask) => {
                    let allowed = mask & !excluded;
                    if allowed == 0 { Call::Other } else { Call::TandemArray(allowed) }
                }
                call => call,
            };
            if let Some(plan) = &mut policies.admission {
                entry.ensure_seq();
                plan.observe(&entry.rec, call, original_input);
            }
            if call == Call::Other {
                if w.mates.is_some() && mates != 0 {
                    entry.ensure_seq();
                    MateReach::take(mates, &entry.rec, &mut out.mates);
                }
            }
            if matches!(call, Call::Other | Call::Tandem) {
                continue;
            }
            let len = entry.len as u64;
            let tt = profile_reads.then(Instant::now);
            match call {
                Call::Organelle(mask) | Call::TandemArray(mask) => {
                    if mask.count_ones() > 1 {
                        out.multi_target += 1;
                    }
                    let key = name_key(&entry.rec.id);
                    if let (Call::Organelle(_), Some((mt, pt, sw, sc))) = (call, mt_pt_shared.as_mut()) {
                        if mask & (1 << *mt) != 0 && mask & (1 << *pt) != 0 {
                            entry.ensure_seq();
                            write_rec(sw, &entry.rec)?;
                            *sc += 1;
                        }
                    }
                    for t in (0..8).filter(|t| mask & (1 << t) != 0) {
                        // Bound is exact for accepted short reads (cached replay retains the
                        // accepted call's coverage). No extra full-input scan is needed.
                        if p.numt_min_block == usize::MAX && entry.len <= 1000
                            && (!incremental || final_outputs)
                            && usize::from(bound) < entry.len {
                            entry.ensure_seq();
                            out.accepted_partial[t].offer(key, &entry.rec.id, &entry.rec.seq);
                        }
                        let fresh = !w.used[t].contains(&key);
                        let write = match w.keep.map(|k| k[t]) {
                            None | Some(Keep::All) => true,
                            Some(Keep::Fresh) => fresh,
                            Some(Keep::Nothing | Keep::CacheRecount) => false,
                        };
                        if write {
                            entry.ensure_seq();
                            write_rec(&mut writers[t], &entry.rec)?;
                        }
                        out.recruited[t].reads += 1;
                        out.recruited[t].bases += len;
                        if out.all_sample[t].wants(key) {
                            entry.ensure_seq();
                            out.all_sample[t].offer(key, &entry.rec.seq);
                        }
                        if let (Some(a), Some(seen)) = (w.anchors, out.anchor_kmers.as_mut()) {
                            let bit = 1u8 << t;
                            if let Some(packed) = &entry.packed {
                                seen[t].extend(PackedKmers::new(packed, entry.len, a.k)
                                    .filter(|&km| a.get(km) == bit));
                            } else {
                                entry.ensure_seq();
                                seen[t].extend(CanonicalKmers::new(&entry.rec.seq, a.k)
                                    .map(|(_, km)| km).filter(|&km| a.get(km) == bit));
                            }
                        }
                        if fresh {
                            out.fresh[t].reads += 1;
                            out.fresh[t].bases += len;
                            if out.fresh_sample[t].wants(key) {
                                entry.ensure_seq();
                                out.fresh_sample[t].offer(key, &entry.rec.seq);
                            }
                        }
                    }
                    // If another target `t` (e.g. mitochondrion) holds a >= numt_min_block
                    // exclusive flank on a read currently claimed by `mask` (e.g. plastid across
                    // an unwalked MTPT), also offer the read to `t`'s frontier and partial pool.
                    if changed {
                        for t in (0..n_targets).filter(|t| (trans_co & mask & !excluded) & (1 << t) != 0) {
                            out.trans_mtpt_fresh[t] += 1;
                        }
                    }
                    let extra = (if changed { excl_flank & !mask } else { cached_extra }) & non_pt & !excluded;
                    if extra != 0 {
                        if w.keep.is_none() {
                            entry.ensure_seq();
                            write_rec(&mut numt_w, &entry.rec)?;
                        }
                        for t in (0..n_targets).filter(|t| extra & (1 << t) != 0) {
                            out.partial_candidates[t] = true;
                            if changed {
                                out.trans_mtpt_fresh[t] += 1;
                                if w.keep.map_or(true, |k| k[t] != Keep::Nothing) && out.frontier[t].wants(key) {
                                    entry.ensure_seq();
                                    out.frontier[t].offer(key, &entry.rec.seq);
                                }
                            }
                        }
                    }
                }
                Call::NumtCandidate(t) => {
                    if w.keep.is_none() {
                        entry.ensure_seq();
                        write_rec(&mut numt_w, &entry.rec)?;
                    }
                    out.numt.reads += 1;
                    out.numt.bases += len;
                    let cand_mask = ((1u8 << t) | (excl_flank & non_pt)) & !excluded;
                    let key = name_key(&entry.rec.id);
                    for u in (0..8).filter(|u| cand_mask & (1 << u) != 0) {
                        out.partial_candidates[u] = true;
                        if changed && w.keep.map_or(true, |k| k[u] != Keep::Nothing) && out.frontier[u].wants(key) {
                            entry.ensure_seq();
                            out.frontier[u].offer(key, &entry.rec.seq);
                        }
                    }
                }
                Call::Other | Call::Tandem => {}
            }
            if let Some(tt) = tt {
                PROF_TARGET_NS.fetch_add(tt.elapsed().as_nanos() as u64, Relaxed);
            }
        }
        t_serial += tser.elapsed().as_secs_f64();
    }
    let t_loop = scan_start.elapsed().as_secs_f64();
    reader.join().expect("reader thread panicked")?;
    if let Some(m) = meta.as_deref().filter(|_| per_read_incremental) {
        anyhow::ensure!(
            out.reads as usize == m.len(),
            "the input has {} records, the first pass read {}",
            out.reads,
            m.len()
        );
    }
    if let Some((expected, reader)) = expected_input {
        anyhow::ensure!(
            expected.recv().is_err(),
            "original input has fewer batches than its recruitment cache"
        );
        reader.join().expect("cache reader panicked")?;
    }
    if let Some((s, tx, thread)) = sketcher {
        drop(tx);
        *s = thread.join().expect("depth sketch thread panicked");
    }
    if let Some(cache) = replay {
        if !read_from_cache {
            cache.finish()?;
        }
        if !final_outputs {
            cache.reclassified_reads.push(out.reclassified);
        }
    }
    for w in &mut writers {
        w.flush()?;
    }
    numt_w.flush()?;
    if let Some((_, _, mut sw, sc)) = mt_pt_shared {
        sw.flush()?;
        out.mt_pt_shared_count = Some(sc);
    }
    if let Some(plan) = policies.admission {
        plan.finish_scan()?;
    }
    if let Some(plan) = policies.exclusions {
        plan.finish_scan()?;
    }
    if profiling() { eprintln!(
        "[ovasm] profile scan kind={} delta_kmers={} batches={} reads={} reclassified={} wall={:.1}s wait={:.1}s check={:.1}s gpu={:.1}s par={:.1}s serial={:.1}s | thread-summed delta={:.1}s classify={:.1}s | reader work={:.1}s send_blocked={:.1}s gz_parse={:.1}s | serial mates={:.1}s targets={:.1}s",
        if final_outputs { if reading_cache { "final-cache" } else { "final" } } else if incremental { "replay" } else if read_from_cache { "cache-init" } else { "source" },
        delta.map_or(0, BaitSet::len), n_batches, out.reads, out.reclassified, scan_start.elapsed().as_secs_f64(), t_wait, t_check, t_gpu, t_par, t_serial,
        prof_take(&PROF_DELTA_NS), prof_take(&PROF_CLASSIFY_NS),
        prof_take(&PROF_READER_WORK_NS), prof_take(&PROF_READER_SEND_NS), prof_take(&PROF_PARSE_NS),
        prof_take(&PROF_MATE_NS), prof_take(&PROF_TARGET_NS)
    ); }
    if profiling() && incremental && !final_outputs {
        let names = ["other_b0", "other_b>0", "org_single", "org_multi/flank", "numt", "tandem"];
        let parts: Vec<String> = names.iter().enumerate().map(|(i, n)| {
            let v: Vec<u64> = PROF_CLASS[i].iter().map(|a| a.swap(0, Relaxed)).collect();
            format!("{n}: reads={} Mb={:.0} kept={} check={:.1}s", v[0], v[1] as f64 / 1e6, v[2], v[3] as f64 / 1e9)
        }).collect();
        eprintln!("[ovasm] profile scan classes | {}", parts.join(" | "));
    }
    let _ = t_loop;
    Ok(out)
}

/// 64-bit key of a read name (splitmix64 over FxHash).
fn name_key(id: &[u8]) -> u64 {
    let mut h = FxHasher::default();
    h.write(id);
    let mut z = h.finish();
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Uniform in [0, 1) from the read name and a salt; identical for identical inputs.
/// Salt of the subsample used for bait extension (independent of the output downsampling).
const EXTEND_SALT: u64 = 0xB417_E87E;

/// Downsample mates by the first name token without an optional terminal /1 or /2.
pub(crate) fn sample_name(id: &[u8], mates_together: bool) -> &[u8] {
    if mates_together {
        let name = id.split(|b| b.is_ascii_whitespace()).next().unwrap_or(id);
        if name.len() > 2 {
            name.strip_suffix(b"/1").or_else(|| name.strip_suffix(b"/2")).unwrap_or(name)
        } else {
            name
        }
    } else {
        id
    }
}

pub fn unit_hash(id: &[u8], salt: u64) -> f64 {
    let mut h = FxHasher::default();
    h.write(id);
    let mut z = h.finish() ^ salt.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    // splitmix64 finaliser: FxHash alone is not uniform enough for sampling.
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    (z >> 11) as f64 / (1u64 << 53) as f64
}

pub(crate) fn write_rec(w: &mut impl Write, r: &Rec) -> Result<()> {
    w.write_all(b"@")?;
    w.write_all(&r.id)?;
    w.write_all(b"\n")?;
    w.write_all(&r.seq)?;
    w.write_all(b"\n+\n")?;
    match &r.qual {
        Some(q) => w.write_all(q)?,
        // FASTA input: emit a neutral quality so every output is valid FASTQ.
        None => w.write_all(&vec![b'I'; r.seq.len()])?,
    }
    w.write_all(b"\n")?;
    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum RecruitmentState {
    Converged,
    Unresolved,
    Truncated,
}

impl RecruitmentState {
    fn from_stop(
        reason: &str,
        pass_budget_exhausted: bool,
        closure_observed: bool,
        bootstrap_budget_exhausted: bool,
    ) -> Self {
        match reason {
            "iteration_limit" | "single_pass" | "size_cap" => Self::Truncated,
            "bootstrap_limit" if bootstrap_budget_exhausted => Self::Truncated,
            "bait_complete" if pass_budget_exhausted => Self::Truncated,
            "bait_complete" if closure_observed => Self::Converged,
            _ => Self::Unresolved,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct TargetOutput {
    pub name: String,
    pub recruited_reads: u64,
    pub recruited_bases: u64,
    /// Breadth on original target-exclusive seeds in the pre-cap read sample.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub seed_anchor_kmers: Option<usize>,
    pub seed_length: u64,
    /// recruited bases / seed length; approximate when seeds come from a related species.
    pub estimated_depth: f64,
    /// Median sketch depth of the recruited reads (with the depth sketch): the organelle's
    /// read depth, whatever the seeds.
    pub read_depth: Option<f64>,
    /// Recruited bases / read depth: the genome size the reads stand for.
    pub implied_size: Option<u64>,
    /// Why the target stopped extending: seeded_from_reads, saturated (grew by less than
    /// --saturation), bait_complete (extension added nothing), size_cap (stood for more than
    /// `size_cap`), iteration_limit (still growing when the passes ran out) or single_pass.
    pub stop_reason: &'static str,
    /// Closure of the observed bait under the configured eligibility rules, before FASTQ
    /// downsampling. Unresolved or truncated runs have no such closure evidence.
    pub recruitment_state: RecruitmentState,
    /// True exactly when recruitment_state is converged.
    pub converged: bool,
    /// The k-mer gate's depth of the target in reads (`kmer_read_depth`), with the k-mer gate.
    pub kmer_read_depth: Option<f64>,
    /// Which bait k-mers the k-mer gate's depth was measured on: "all_bait_kmers", or
    /// "own_bait_kmers" when it stood at another target's depth (`resolve_shared_depths`).
    pub kmer_depth_from: Option<String>,
    /// The depth `max_read_depth` judged the target by (`cap_read_depth`): "sketch",
    /// "kmer_under_cap" (not downsampled), "kmer" (no sketch) or none (no cap asked).
    pub cap_depth_from: Option<&'static str>,
    pub sampling_fraction: f64,
    /// The rule that set `sampling_fraction` below 1: target_depth, max_read_depth or max_bases.
    pub sampled_by: Option<&'static str>,
    pub kept_reads: u64,
    pub kept_bases: u64,
    pub output: String,
}

#[derive(Debug, Clone, Serialize)]
pub(crate) struct InitialSeedReads {
    pub target: String,
    pub path: String,
    pub min_record_support: u32,
    #[serde(skip)]
    pub(crate) shallow_evidence: Option<PathBuf>,
    pub solid_kmers: usize,
    pub added_target_kmers: usize,
    pub added_union_kmers: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct RecruitReport {
    pub tool: &'static str,
    pub version: &'static str,
    pub k: usize,
    pub params: ClassifyParams,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub input_replay: Option<crate::replay::ReplayStats>,
    pub iterations_requested: usize,
    /// Passes actually run: iteration stops early once no target's bait grows.
    pub iterations_run: usize,
    pub extend_min_count: u32,
    /// Internal automatic HiFi policy; false preserves the configured hard support floor.
    pub auto_shallow_edge_support: bool,
    pub extend_depth: f64,
    pub saturation: f64,
    pub target_depth: Option<f64>,
    pub max_read_depth: Option<f64>,
    pub max_bases: Option<u64>,
    pub salt: u64,
    pub inputs: Vec<String>,
    pub targets: Vec<crate::bait::Target>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(crate) initial_seed_reads: Vec<InitialSeedReads>,
    pub iterations: Vec<IterationStats>,
    pub outputs: Vec<TargetOutput>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) read_admission: Option<crate::read_admission::Report>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) read_source_exclusions: Option<crate::read_admission::ExclusionReport>,
    pub numt_candidates: u64,
    pub numt_output: String,
    pub source_candidates: serde_json::Value,
    pub bootstrap: bool,
    pub extend_gate: bool,
    /// Depth sketch of the bootstrap or extension gate, when one was built.
    pub bootstrap_nuclear_peak_depth: Option<u32>,
    pub bootstrap_organelle_min_depth: Option<f64>,
    pub depth_gate: Option<crate::seedfree::GateReport>,
    /// Each target's core depth (see `EXTEND_CORE_FLOOR`), once set.
    pub core_depth: Vec<Option<f64>>,
    /// The depth from which a k-mer counted as deep when each target last extended
    /// (`extension_deep`), with the extension gate.
    pub extension_deep_depth: Vec<Option<f64>>,
    /// With the k-mer gate: each target's frontier walks on the gate's table, one after each
    /// pass but the last from the first on (`kmer_frontier`) while the target grows.
    pub kmer_frontier: Vec<Vec<crate::frontier::Extension>>,
    /// What a caller should know about the result: a doubtful depth gate, a target stopped by
    /// `size_cap`, or one still growing when the passes ran out.
    pub warnings: Vec<String>,
    /// Lengths of the reads recruited (the targets' sampled reads): median, shortest, longest
    /// and how many were measured; null without reads.
    pub read_length: serde_json::Value,
    pub elapsed_seconds: f64,
    pub cpu_seconds: Option<f64>,
    pub stage_peak_rss_mb: Option<f64>,
    pub peak_rss_mb: Option<f64>,
    pub stages: Vec<crate::metrics::StageRecord>,
}

pub struct RecruitConfig {
    /// Check accelerated bait growth before committing extension, independently of depth gates.
    pub bait_growth_guard: bool,
    /// Optional new directory for lossless, process-local input replay.
    pub replay_dir: Option<PathBuf>,
    pub inputs: Vec<PathBuf>,
    pub params: ClassifyParams,
    pub iterations: usize,
    pub extend_min_count: u32,
    /// Internal automatic HiFi policy; false preserves the configured hard support floor.
    pub auto_shallow_edge_support: bool,
    /// Depth the new reads of a target are subsampled to before counting bait k-mers.
    pub extend_depth: f64,
    /// A target whose recruited reads grow by less than this fraction stops being extended.
    pub saturation: f64,
    pub target_depth: Option<f64>,
    pub salt: u64,
    pub out_dir: PathBuf,
    /// Bootstrap a target whose seed is too distant to recruit its reads (see
    /// `bootstrap_candidates`). Long reads only: the depth gate needs whole-read depth profiles.
    pub bootstrap: bool,
    /// Extend a target's bait only from reads that are organelle-deep along their whole length
    /// (`find discover`'s test). Iterative extension follows any read the bait covers by
    /// `min_cover`; one bad seed sequence then walks into the nucleus pass after pass. In the
    /// Carex holdout library, extension to the fixed point added 75,858 reads to the plastid,
    /// 3% of them organelle-like; the 1,141 reads it added to the Buddleja mitochondrion were
    /// 100% organelle-like. Long reads only.
    ///
    /// The gate also keeps out reads much shallower than the target's own (`EXTEND_CORE_FLOOR`)
    /// or far deeper (`HIGH_COPY_FOLD`), and stops a target whose reads stand for more sequence
    /// than any such genome has (`size_cap`).
    pub extend_gate: bool,
    /// Downsample each target's output to about this read depth: the median sketch depth of
    /// its reads for long reads (the depth sketch judges whole long reads), the k-mer gate's
    /// depth of the target as a read depth for short reads (`kmer_read_depth`).
    pub max_read_depth: Option<f64>,
    /// Downsample each target's output to about this many bases at most.
    pub max_bases: Option<u64>,
    /// Downsample by the first word of each read's name, which a pair's mates share, so mates
    /// are kept or left out together (`sample_name`). Reconstruction closes circles with read
    /// pairs: sampled by whole names, ZM4's plastid at 11.6% kept both mates of 1.3% of its pairs,
    /// and of 21 pairs across its join one was left.
    pub mates_together: bool,
    /// Short reads: count the library's k-mers once (count-min, after the first pass) and let a
    /// read extend a target only when the k-mers it would add are at the target's depth
    /// (`kmer_extends`). Iterative extension follows any read the bait covers by `min_cover`,
    /// and from a NUMT's edge into the nucleus: WL354's mitochondrion grew from 0.72 M to 54 M
    /// reads in 20 passes, CRR1151719's to 104 M, and assembly ran out of memory or time.
    pub kmer_gate: bool,
    /// The depth gate's organelle threshold over the nuclear peak (None: 3, `discover`'s).
    pub gate_fold: Option<f64>,
    /// The depth gate's nuclear peak, given instead of judged (`DepthGate::set_nuclear_depth`).
    pub nuclear_depth: Option<u32>,
    /// The nuclear genome's collapsed size: the gate's nuclear peak is the input's bases over it.
    pub genome_size: Option<u64>,
    /// A bait that already is the individual's own sequence, a panel of its species
    /// (`pan reconstruct`): with the k-mer gate a read extends a target only from a long exact
    /// overlap with it (`KMER_GATE_ANCHOR`) from the second pass on, once the bait holds the
    /// individual's own sequence at the panel's edges (from the first, rice SAMEA115396710's
    /// mitochondrion, the panel without it, gained 6,140, 383 and 211 k-mers in its first three
    /// passes against 9,641, 10,797 and 14,440, and its recall fell from 0.94 to 0.84), and a
    /// target stops once its
    /// bait has grown by this share of what it started with (`growth_bound` stop). The panel
    /// holds nearly all of the individual; what it lacks is found at its edges, not by passes of
    /// open-ended extension, which took rice SAMEA115396710's mitochondrion through 13 passes of
    /// its 64.7 M reads (each 2-6 min) from 1.57 to 2.32 M reads, and oat SAMEA111508749's
    /// first pass's extension 962,196 k-mers into the nucleus.
    pub growth_bound: Option<f64>,
    /// Pre-built `DepthGate` from an earlier stage (`protein_seed::run_with_gate`) to avoid
    /// re-sketching and re-scanning the library.
    pub precomputed_gate: Option<DepthGate>,
    /// Pre-built sequence cache (`Replay::build_with_gate_sketch`) shared from an earlier stage.
    pub prebuilt_replay: Option<crate::replay::Replay>,
    /// Restore original input Phred qualities in a final input pass when caching.
    pub restore_qualities: bool,
}

/// Counters of the k-mer gate's table: 2^31 of 16 bits, 4 GiB (4 MiB in tests).
const KMER_GATE_SLOTS_LOG2: u32 = if cfg!(test) { 21 } else { 31 };
/// A read extends a target when the median count of the k-mers it would add is from this share
/// of the target's own k-mer depth up to `KMER_GATE_CEILING` times it: the nucleus is far
/// shallower than an organelle, a plastid far deeper than a mitochondrion.
const KMER_GATE_FLOOR: f64 = 0.25;
const KMER_GATE_CEILING: f64 = 10.0;
/// The gate's floor is raised to the valley below a target's depth, but no higher than this share
/// of it (`kmer_gate_floor`).
const KMER_GATE_FLOOR_MAX: f64 = 0.5;

/// The k-mer gate's floor for a target at k-mer depth `depth`, from the counts of the library's
/// distinct k-mers (`KmerCounts::sampled`): the least dense depth, per unit of log depth, between
/// the nucleus (`assemble::sequence_depth` of them all) and `KMER_GATE_FLOOR_MAX` times the target,
/// and no lower than `KMER_GATE_FLOOR` times it. Below a target the library holds the nucleus and
/// its repeats, whose k-mers grow fewer the more copies they have; the target's own k-mers stand
/// around its depth. Where the two meet, fewer k-mers stand than on either side, and a read whose
/// new k-mers stand below that is more likely the nucleus's. A fixed quarter of the target's depth
/// let the nucleus in when that depth was right: rice SAMEA115396709's mitochondrion at 224 (its
/// plastid-derived stretches no longer counted) had a floor of 56, about six nuclear copies, and
/// its pan reconstruction took 1.75 M reads (0.83 M at a floor of 121), whose graph broke into
/// 2,618 unitigs; the mitochondrion's recall fell from 0.77 to 0.02.
fn kmer_gate_floor(counts: &mut [u32], depth: f64) -> f64 {
    let low = KMER_GATE_FLOOR * depth;
    let nuclear = kmer_library_nuclear_depth(counts);
    let solid: Vec<u32> = counts.iter().copied().filter(|&c| c >= 3).collect();
    let high = KMER_GATE_FLOOR_MAX * depth;
    if solid.is_empty() || nuclear <= 0.0 || nuclear >= high {
        return low;
    }
    // 5% bins of log depth from the nucleus to the cap
    const BIN: f64 = 1.05;
    let n = ((high / nuclear).ln() / BIN.ln()).floor() as usize;
    if n < 2 {
        return low;
    }
    let mut hist = vec![0u64; n];
    for &c in &solid {
        let x = f64::from(c);
        if x > nuclear && x <= high {
            let i = ((x / nuclear).ln() / BIN.ln()) as usize;
            if i < n {
                hist[i] += 1;
            }
        }
    }
    // k-mers per count in each bin: a bin narrower than one count holds none of them, and an
    // empty bin is no valley (`assemble::sequence_depth`)
    let at = |i: usize| nuclear * BIN.powi(i as i32);
    let density: Vec<Option<f64>> = (0..n)
        .map(|i| {
            let counts = at(i + 1).ceil() - at(i).ceil();
            (counts >= 1.0).then(|| hist[i] as f64 / counts)
        })
        .collect();
    // the valley is the least dense bin above the nucleus; where several are (an empty gap
    // between the nucleus and the target), the middle of them in log depth
    let Some(min) = density[1..].iter().flatten().copied().min_by(f64::total_cmp) else {
        return low;
    };
    let first = (1..n).find(|&i| density[i] == Some(min)).unwrap();
    let last = (1..n).rev().find(|&i| density[i] == Some(min)).unwrap();
    at((first + last) / 2).max(low)
}
/// Fewer new k-mers than this: the read adds nothing to judge, and extends.
const KMER_GATE_MIN_NEW: usize = 5;

/// Most new k-mers the k-mer gate's frontier walk takes for a target without a `size_cap`.
const KMER_FRONTIER_BUDGET: u64 = 20_000_000;

/// A target's frontier walk takes at most this many times the last walk's ends a pass, and a pass
/// whose bait has more marks the bait as grown into the nucleus (its reads' extension is bounded
/// from then on: `STOPPED_WALK_MAX_READ_GROWTH`). Closing an organelle leaves fewer ends a pass (WL354's mitochondrion 1,595,
/// 1,024, 890); ends that multiply are the bait growing into the nucleus, whose repeat families
/// of tens to hundreds of copies sit in the walk's depth band and rejoin the copies the bait
/// already holds, so their walks count as bridges (CRR2683883's mitochondrion 1,698, 3,719,
/// 11,395, 65,796 and 47 M reads; JN-L's 6,552, 13,189, 48,996 and 12.4 Gb of 40 Gb).
const KMER_FRONTIER_MAX_END_GROWTH: f64 = 1.25;

/// When a frontier walk's ends grow past `KMER_FRONTIER_MAX_END_GROWTH`, the ends whose next
/// k-mer stands above this many times the target's depth are held back, and of the rest the walk
/// takes those nearest the target's depth (`frontier::Params::deep_end`, `max_ends`). An
/// organelle's own repeats stand at two or three times its depth; where the bait meets a nuclear
/// repeat family, the next k-mer holds the family's copies beside the organelle's. Stopped whole,
/// JN-L's mitochondrion walk (ends 5,975 to 28,445 at pass 3) never walked again.
const KMER_FRONTIER_DEEP_END: f64 = 3.0;

/// Once a target's frontier walk has had more ends than it takes, its extension from reads stops at a pass
/// whose recruited reads grow by more than this factor, the walk's own bound on its ends: the walk
/// stopped because the bait was reaching into the nucleus, and the reads past that are its repeat
/// families. JN-L's mitochondrion, its walk stopped at pass 3, went on gaining 80-230,000 bait
/// k-mers a pass, under 1.5 times the last gain each time (`runaway_bait_gain`), and grew from 0.97
/// to 20.1 million reads (3 Gb, a genome of 4 Mb at its depth, of 379 kb) over 20 passes, 8% of
/// the reads it kept its own. Gaps closed by the reads' own edges grow a target by a few percent a
/// pass (rice SAMEA115396710, its walk stopped at pass 4, settled at pass 12).
const STOPPED_WALK_MAX_READ_GROWTH: f64 = KMER_FRONTIER_MAX_END_GROWTH;

/// The frontier walk of the k-mer gate (`RecruitConfig::kmer_gate`): once the library's k-mers are
/// counted, each target's bait is walked on the counts at its depth (`frontier::extend_from_kmers`)
/// and the walked sequence joins the bait. Extension alone moves a bait's edge by about a fifth of
/// a read a pass and stops when a pass grows the reads by under `saturation`: WL354's
/// mitochondrion stopped after six passes holding reads of 88 kb of each of the two ZM4 HiFi
/// circles (161 and 146 kb), with 33 and 40 stretches over 500 bp missing. The walk needs no
/// read to be covered first; the gate's depth band keeps it out of the nucleus and the plastid.
/// The walk, and the k-mers it added to the target.
fn kmer_frontier(
    table: &crate::frontier::KmerCounts,
    bait: &mut BaitSet,
    t: usize,
    depth: f64,
    floor: Option<f64>,
    max_ends: usize,
) -> (crate::frontier::Extension, usize) {
    let known = bait.target_kmers(t);
    let budget = size_cap(&bait.targets[t].name).unwrap_or(KMER_FRONTIER_BUDGET) as usize;
    let p = walk_params(depth, floor, max_ends);
    let ext = crate::frontier::extend_from_kmers(table, &known, depth, budget, &p);
    drop(known);
    let added = ext.sequences.iter().map(|s| bait.add_sequence_counted(t, s)).sum();
    (ext, added)
}

/// The share of a target's depth `shallow_bridges` walks down to, and the most new k-mers it
/// walks from one end: a gap of the target's own sequence read thin is a few hundred bases.
const BRIDGE_FLOOR: f64 = 0.15;
const BRIDGE_MAX_PER_END: usize = 2_000;

/// One target alone (an animal's or a fungus's mitochondrion): the ends the k-mer frontier walk
/// left are walked once more down to `BRIDGE_FLOOR` of its depth, keeping only the paths that
/// rejoin the target's own k-mers (`frontier::extend_from_kmers`, bridges only), each end at most
/// `BRIDGE_MAX_PER_END` new k-mers. Short reads leave some stretches of an organelle read far
/// below its depth, and the gate's floor stops the walk on both sides of them: Lepiota venenata
/// (DNBSEQ 2x150, NCBI PP933241.1, 51,173 bp): two stretches of G+C 0.15-0.16, 101 and 123 bp,
/// read 82-90x against 353x, below the floor (k-mer depth 125 of 293), and the molecule came out
/// in two pieces. A walk that leaves the organelle's sequence and comes back to it on both sides
/// within a few hundred bases holds the organelle's sequence between; the nucleus, read at its
/// own depth far below the floor, gives no such path back.
fn shallow_bridges(
    table: &crate::frontier::KmerCounts,
    bait: &mut BaitSet,
    t: usize,
    depth: f64,
    max_ends: usize,
) -> (crate::frontier::Extension, usize) {
    let known = bait.target_kmers(t);
    let budget = size_cap(&bait.targets[t].name).unwrap_or(KMER_FRONTIER_BUDGET) as usize;
    let p = crate::frontier::Params {
        floor: BRIDGE_FLOOR,
        max_per_end: BRIDGE_MAX_PER_END,
        max_ends,
        ..crate::frontier::Params::default()
    };
    let ext = crate::frontier::extend_from_kmers(table, &known, depth, budget, &p);
    drop(known);
    let added = ext.sequences.iter().map(|s| bait.add_sequence_counted(t, s)).sum();
    (ext, added)
}

/// The library's nuclear k-mer depth: the depth of its sampled k-mers counted at least three
/// times (`kmer_gate_floor`, `run_plastid_shallow_bridges`). Sorts `counts`.
fn kmer_library_nuclear_depth(counts: &mut [u32]) -> f64 {
    counts.sort_unstable();
    let solid: Vec<u32> = counts.iter().copied().filter(|&c| c >= 3).collect();
    if solid.is_empty() { 0.0 } else { crate::assemble::sequence_depth(&solid) }
}

/// A plastid is walked again for its AT-rich spacers (`run_plastid_shallow_bridges`) only at a
/// k-mer depth of at least this and `PLASTID_BRIDGE_NUC_FOLD` times the nucleus. The spacers of a
/// deep plastid (ZM4 11,200x, JN-L 14,200x, rice 4,400x at k 21) fall to a few per cent of its
/// depth where Illumina's GC bias thins AT runs, under the walk's band (`walk_params`), and the
/// plastid broke there into pieces (ZM4 10 pieces of 0.987); at 1,200x a k-mer at 2% of the depth
/// is still seen 24 times, while below it the same share is within the error tail.
const PLASTID_BRIDGE_MIN_DEPTH: f64 = 1_200.0;
/// ... and at least this many times the nuclear k-mer depth, so that its lowered floor (at least
/// `PLASTID_BRIDGE_NUC_FLOOR` nuclear copies) stays above any low-copy nuclear repeat.
const PLASTID_BRIDGE_NUC_FOLD: f64 = 20.0;
/// The two bridge walks: (share of the depth, nuclear copies, absolute floor, highest G+C share).
/// The first reaches AT spacers (at most 7 of 21 bases G or C, below any plastid gene's GC) down
/// to 2% of the depth; the second, moderately AT stretches (9 of 21) down to 8%. Each walk only
/// keeps the bridges that rejoin the plastid's own k-mers (`frontier::Params`, `known`).
const PLASTID_BRIDGES: [(f64, f64, f64, f64); 2] = [(0.02, 8.0, 30.0, 7.0 / 21.0 + 1e-9), (0.08, 10.0, 50.0, 9.0 / 21.0 + 1e-9)];
/// Most new k-mers a bridge walk takes from one end.
const PLASTID_BRIDGE_MAX_PER_END: usize = 2_000;

/// Walks a deep plastid's ends again below its band for AT-rich bridges (`PLASTID_BRIDGES`):
/// from agent/sr-win13-pt-agy 856f8fc (Antigravity), its normal-pass branch only. ZM4's plastid
/// went from 10 pieces (0.987) to one circle (0.9994).
fn run_plastid_shallow_bridges(table: &crate::frontier::KmerCounts, bait: &mut BaitSet, t: usize, d: f64, nuclear: f64, it: usize) -> usize {
    let mut added = 0;
    for (share, copies, abs, max_gc) in PLASTID_BRIDGES {
        let floor = (share * d).max(copies * nuclear).max(abs);
        let known = bait.target_kmers(t);
        let budget = size_cap(&bait.targets[t].name).unwrap_or(KMER_FRONTIER_BUDGET) as usize;
        let p = crate::frontier::Params {
            floor: floor / d,
            max_per_end: PLASTID_BRIDGE_MAX_PER_END,
            max_gc_frac: Some(max_gc),
            ..crate::frontier::Params::default()
        };
        let ext = crate::frontier::extend_from_kmers(table, &known, d, budget, &p);
        drop(known);
        let n: usize = ext.sequences.iter().map(|s| bait.add_sequence_counted(t, s)).sum();
        if n > 0 {
            added += n;
            eprintln!(
                "[ovasm] k-mer frontier {} pass {}: shallow AT bridges (floor {:.0}, gc<={:.0}%, nuclear {:.1}): {} ends, {} rejoined, {} new {}-mers ({} bp)",
                bait.targets[t].name, it + 1, ext.floor, max_gc * 100.0, nuclear, ext.ends, ext.joins, ext.new_kmers, bait.k, ext.unitig_bases
            );
        }
    }
    added
}

/// The frontier walk's band at a target's `depth`: the walk's own share of the depth, or the
/// gate's `floor` when that is higher.
fn walk_params(depth: f64, floor: Option<f64>, max_ends: usize) -> crate::frontier::Params {
    let walk = crate::frontier::Params::default();
    crate::frontier::Params {
        max_ends,
        floor: floor.map_or(walk.floor, |f| walk.floor.max(f / depth)),
        deep_end: KMER_FRONTIER_DEEP_END,
        ..walk
    }
}

/// The share of a read's length that must lie on the bait in one exact run, k-mer after k-mer,
/// for the read to extend it when the bait is the individual's own (`RecruitConfig::growth_bound`).
/// A read is recruited when the bait covers `min_cover` of it with blocks bridged over gaps of
/// `block_gap` and a fifth of its k-mers hit (`ClassifyParams`), so scattered fragments of nuclear
/// repeats the bait holds carry reads past its edge pass after pass. GetOrganelle extends only
/// from reads sharing a word of about two thirds of their length with those it holds: a repeat
/// shorter than that cannot carry a read past the edge, which still moves a third of a read.
const KMER_GATE_ANCHOR: f64 = 2.0 / 3.0;

/// The longest run of consecutive k-mers of `seq` that target `t`'s bait holds, in bases.
fn longest_anchor(bait: &BaitSet, t: usize, seq: &[u8]) -> usize {
    let bit = 1u8 << t;
    let (mut best, mut start, mut next) = (0usize, None::<usize>, 0usize);
    for (pos, km) in CanonicalKmers::new(seq, bait.k) {
        if bait.get(km) & bit == 0 {
            start = None;
            continue;
        }
        let s0 = match start {
            Some(s0) if pos == next => s0,
            _ => pos,
        };
        start = Some(s0);
        next = pos + 1;
        best = best.max(pos + bait.k - s0);
    }
    best
}

/// Whether a read may extend target `t` (`RecruitConfig::kmer_gate`): the k-mers it would add,
/// those the target's bait lacks, at the target's depth `depth` by the table's counts, and, when
/// `anchored`, the bait holding `KMER_GATE_ANCHOR` of the read in one exact run.
/// Reads of a pass's file whose extension calls are taken on the thread pool at once.
const EXTENSION_CHUNK: usize = 1024;

/// What a recruitment pass makes of one read of a target's pass file when extending the target:
/// taken before (`Used`), left out by the extension subsample, refused by the k-mer depth gate, or
/// gauged against the depth gate (`extends_with_anchor`); `Ungauged` without a gate.
#[derive(Clone, Copy, PartialEq)]
enum ExtensionCall {
    Used,
    Subsampled,
    KmerGated,
    Ungauged,
    Gauged(Gauge, bool),
}

fn kmer_extends(table: &crate::frontier::KmerCounts, bait: &BaitSet, t: usize, seq: &[u8], depth: f64, floor: f64, anchored: bool) -> bool {
    match new_kmer_median(table, bait, t, seq) {
        None => true,
        Some(m) => {
            (!anchored || longest_anchor(bait, t, seq) as f64 >= KMER_GATE_ANCHOR * seq.len() as f64)
                && m >= floor
                && m <= KMER_GATE_CEILING * depth
        }
    }
}

/// `kmer_extends` for the mate of a target's read (`MateReach`): one that adds fewer than
/// `KMER_GATE_MIN_NEW` k-mers adds nothing and is not taken.
fn mate_extends(table: &crate::frontier::KmerCounts, bait: &BaitSet, t: usize, seq: &[u8], depth: f64, floor: f64) -> bool {
    new_kmer_median(table, bait, t, seq).is_some_and(|m| m >= floor && m <= KMER_GATE_CEILING * depth)
}

/// The median count of the k-mers of `seq` that target `t`'s bait lacks; None for fewer than
/// `KMER_GATE_MIN_NEW` of them.
fn new_kmer_median(table: &crate::frontier::KmerCounts, bait: &BaitSet, t: usize, seq: &[u8]) -> Option<f64> {
    let bit = 1u8 << t;
    let mut new: Vec<u32> = CanonicalKmers::new(seq, bait.k)
        .filter(|&(_, km)| bait.get(km) & bit == 0)
        .map(|(_, km)| table.get(km))
        .collect();
    if new.len() < KMER_GATE_MIN_NEW {
        return None;
    }
    new.sort_unstable();
    Some(f64::from(new[new.len() / 2]))
}

/// Keep the k-mers new to a target's bait that stand at its depth in the k-mer gate's table
/// (`KMER_GATE_FLOOR` to `KMER_GATE_CEILING` times `depth`), each judged by its own count.
///
/// `kmer_extends` admits a read by the median count of the k-mers it would add, and
/// `new_from_reads` then keeps every k-mer seen `extend_min_count` times among the admitted
/// reads. At a deep target that count is no filter: a base error recurs in one read in a few
/// hundred and passes it at ~190x (rice mitochondria in a pan reconstruction gained 594,022
/// k-mers in their second pass against 112,585 in the first, more than the whole molecule,
/// and the growth guard stopped them). An error k-mer stands near zero in the whole read set's
/// table, a nuclear k-mer at the nuclear depth: both below the floor. No-op without a table or
/// a depth.
fn keep_at_target_depth(
    table: Option<&crate::frontier::KmerCounts>,
    depth: Option<f64>,
    floor: Option<f64>,
    kmers: &mut Vec<u64>,
) {
    if let (Some(table), Some(d)) = (table, depth) {
        let floor = floor.unwrap_or(KMER_GATE_FLOOR * d);
        kmers.retain(|&km| {
            let c = f64::from(table.get(km));
            c >= floor && c <= KMER_GATE_CEILING * d
        });
    }
}

/// A target's k-mer depth: where most of its sequence stands (`assemble::sequence_depth`), over the
/// distinct bait k-mers its sampled reads hold, each by its count in the table. It was the median
/// over reads of each read's median, which weighs sequence by its reads: a pan reference holds the
/// mitochondrion's plastid-derived stretches, the plastid's reads outnumber the mitochondrion's, and
/// rice SAMEA115396710's mitochondrion stood at 1,707 (its plastid at 1,946, the reconstruction's
/// own frontier walk at 220): its gate band let 1.9 M plastid reads in among 4.9 M.
///
/// `exclusive`: only the bait k-mers no other target holds (`resolve_shared_depths`).
fn kmer_depth(table: &crate::frontier::KmerCounts, bait: &BaitSet, t: usize, reads: &[&[u8]], exclusive: bool) -> Option<f64> {
    let bit = 1u8 << t;
    let mut seen: Vec<u64> = reads
        .par_iter()
        .flat_map_iter(|s| {
            CanonicalKmers::new(s, bait.k)
                .filter(|&(_, km)| if exclusive { bait.get(km) == bit } else { bait.get(km) & bit != 0 })
                .map(|(_, km)| km)
                .collect::<Vec<_>>()
        })
        .collect();
    seen.sort_unstable();
    seen.dedup();
    let mut counts: Vec<u32> = seen
        .par_iter()
        .map(|&km| (km, table.get(km)))
        .filter(|&(km, c)| c >= 3 && !crate::frontier::substitution_error(table, km, KMER_DEPTH_ERROR_FOLD))
        .map(|(_, c)| c)
        .collect();
    // on the exclusive k-mers alone, too few to stand for a target (an empty or noisy histogram):
    // the caller keeps the shared estimate
    if counts.is_empty() || (exclusive && counts.len() < MIN_EXCLUSIVE_KMERS) {
        return None;
    }
    counts.sort_unstable();
    Some(crate::assemble::sequence_depth(&counts)).filter(|&d| d > 0.0)
}

/// A target's k-mer depth (`kmer_depth`) leaves out the k-mers one substitution away from one
/// counted more than this many times as often (`frontier::substitution_error`). A many-species
/// seed library holds, beside the individual's own k-mers, its relatives' copies one substitution
/// away, and at the depth of thousands its base errors spell them several times each: JN-L's
/// plastid (19,559x in reads) held 46,723 bait k-mers counted 3-20 times against 53,316 at
/// 1,000-20,000, the depth taken was the errors' (9), the target was judged under its cap
/// (`cap_read_depth`) and kept 6.7 M reads, about 6,600x, and assembled 40 kb in 17 pieces of its
/// 149 kb. A copy at a twentieth of the other is no allele of an organelle at one depth.
const KMER_DEPTH_ERROR_FOLD: f64 = 20.0;

/// Two targets whose k-mer depths stand within this factor of each other are taken to be measured
/// on the same sequence (`resolve_shared_depths`). A mitochondrion and its plastid differ by 3-30
/// times in every library seen at full depth (rice 300-800x against 1,900-6,600x, Arabidopsis
/// 365x against 5,000x and more, oat 21x against 1,300x).
const SHARED_DEPTH_FOLD: f64 = 1.25;

/// Fewest exclusive bait k-mers (counted at least three times) a target's depth is measured
/// again on (`resolve_shared_depths`); with fewer it keeps its estimate.
const MIN_EXCLUSIVE_KMERS: usize = 1000;

/// Targets placed at one depth are measured again on the bait k-mers no other target holds.
/// A pan reference's mitochondrion holds its plastid-derived stretches (MTPTs), whose k-mers are
/// also the plastid's; where the mitochondrion is shallow its own k-mers are few and scattered
/// while those stand together at the plastid's depth, and that peak became the mitochondrion's:
/// rice SAMEA115396709 subsampled to 15x of mitochondrion had both targets at 52x, the gate band
/// admitted the plastid's reads as the mitochondrion's, and the "mitochondrion" assembled was
/// 98.7 kb of plastid and 14.5 kb of mitochondrion. `depths` are replaced only where the
/// exclusive k-mers give a depth; a target with no such k-mers keeps its own.
fn resolve_shared_depths(depths: &mut [Option<f64>], exclusive: impl Fn(usize) -> Option<f64>) -> Vec<usize> {
    let n = depths.len();
    let shared: Vec<usize> = (0..n)
        .filter(|&a| {
            (0..n).any(|b| {
                b != a
                    && matches!((depths[a], depths[b]), (Some(x), Some(y)) if x > 0.0 && y > 0.0 && x.max(y) <= SHARED_DEPTH_FOLD * x.min(y))
            })
        })
        .collect();
    let mut changed = Vec::new();
    for &a in &shared {
        if let Some(d) = exclusive(a).filter(|&d| d > 0.0) {
            if depths[a] != Some(d) {
                changed.push(a);
            }
            depths[a] = Some(d);
        }
    }
    changed
}

/// The read depth of a target whose k-mers of length `k` stand at `kmer_depth` in the k-mer gate's
/// table, from its recruited `reads` and `bases`: a read of length L holds L - k + 1 of them, so
/// the read depth is the k-mer depth times L / (L - k + 1). None for reads no longer than k.
///
/// Short reads had no depth cap but `max_bases`: the Nipponbare plastid went to assembly at about
/// 9,000x (k-mer depth 7,870 at k 21 in 150 bp reads, a billion bases kept), where an error
/// recurring in one read in a few thousand is seen by several reads, passes as solid, and branches
/// the graph (20 representative molecules for one circle).
/// The read depth the final downsampling to `max_read_depth` judges a target by, and where it
/// comes from: none ("kmer_under_cap", no downsampling) when the k-mer gate places the target
/// under the cap, else the depth sketch of its reads ("sketch"), or the k-mer gate's when there
/// is no sketch ("kmer"). A k-mer depth of zero or none counts as unknown. A mitochondrion whose
/// recruited reads are mostly its plastid-derived stretches is sketched at the plastid's depth:
/// oat SAMEA111508750's (2 x 251 bp, k-mer depth 21, about 23x in reads) at 1,271x beside its
/// plastid's 1,307x; the cap kept a fifth of its reads and it assembled 7.6 kb. A target over the
/// cap by its k-mers keeps the sketch: taking the k-mer depth there instead (rice
/// SAMEA115396710/715/717 mitochondria, sketched at 4.5-5.8 times their k-mer depth of 299-793x)
/// kept up to six times the reads, took 2-4 times as long and lowered SAMEA115396715's recall
/// from 0.970 to 0.924. Of 854 targets across the Arabidopsis 1001 Genomes runs, the rice and
/// Arabidopsis leave-one-out, oat, Nipponbare, ZM4 and JN-L, two change: oat SAMEA111508750's
/// mitochondrion and a simulated half-depth oat one.
fn cap_read_depth(sketch: Option<f64>, kmer: Option<f64>, max: f64) -> (Option<f64>, Option<&'static str>) {
    match (sketch, kmer.filter(|&k| k > 0.0)) {
        (_, Some(k)) if k <= max => (None, Some("kmer_under_cap")),
        (Some(r), _) => (Some(r), Some("sketch")),
        (None, Some(k)) => (Some(k), Some("kmer")),
        (None, None) => (None, None),
    }
}

/// Cap an observed `read_depth` by the target's established `core_depth` so mid-copy repeats
/// (< `HIGH_COPY_FOLD` above core) recruited in later passes cannot drift the target's depth
/// upward, raise leftover bootstrap floors out of single-copy range, or over-downsample true
/// organelle reads under `max_read_depth`.
fn bounded_read_depth(read: Option<f64>, core: Option<f64>) -> Option<f64> {
    match (read, core) {
        (Some(d), Some(c)) if c > 0.0 => Some(d.min(c)),
        (r, _) => r,
    }
}

fn kmer_read_depth(kmer_depth: f64, reads: u64, bases: u64, k: usize) -> Option<f64> {
    let len = bases as f64 / reads.max(1) as f64;
    (len > k as f64).then(|| kmer_depth * len / (len - k as f64 + 1.0))
}

/// A bootstrap read must not be this much shallower than the target's own reads (when the
/// target has some): a mitochondrial read carrying a plastid insertion is ~10-30x shallower
/// than plastid reads, so it cannot bootstrap the plastid, and the reverse needs the other
/// target to be complete (see `bootstrap_candidates`).
const BOOTSTRAP_DEPTH_FLOOR: f64 = 0.5;
/// Fewest own reads for a depth floor.
const BOOTSTRAP_DEPTH_MIN_READS: usize = 10;
/// A bootstrap read must not be covered this much by another target's bait.
const BOOTSTRAP_MAX_OTHER_COVER: f64 = 0.5;
/// Depth range, as shares of a target's read depth, of the deep partial candidates left beside a
/// target that has its genome which bootstrap it once more (see the bootstrap in `run`): a
/// multipartite mitochondrion's other circles are at its depth (Buxus sempervirens 1.05,
/// Bellardia viscosa 0.76, Euphorbia lathyris 0.71-0.90 by the published Oatk circles).
const LEFTOVER_DEPTH: (f64, f64) = (0.5, 2.0);
/// Fewest such leftovers for that bootstrap.
const LEFTOVER_MIN_READS: usize = 5;

/// Whether leftovers admitted at no less than `LEFTOVER_DEPTH.0` times the target's read depth
/// `own` would add more solid k-mers (`solid`, seen in two of them at least) than the genome their
/// `bases` stand for at that depth: reads at depth d cover at most bases / d of sequence, and up to
/// a read length (`longest`) more for each stretch they cover rather than a whole circle (its two
/// ends stand out by half a read each); leftovers grow from a gap of the bait on both its sides,
/// two stretches. More new sequence than that is not one genome at that
/// depth but many sparsely sampled ones, the high-copy repeats of the nucleus. Pseudognaphalium luteoalbum (mitochondrion ~242 kb at
/// ~1,786x): 5,620 leftovers, 44 Mb, stand for at most 50 kb at 893x and added 2,586,749 k-mers;
/// recruitment went from 71,227 to 774,926 reads over 7 hours. A second circle passes: the
/// Buxus sempervirens 89 kb circle at 1,434x beside 1,366x stands for about 187 kb.
fn leftovers_outgrow_their_depth(solid: usize, bases: usize, longest: usize, own: f64) -> bool {
    own > 0.0 && solid as f64 > bases as f64 / (LEFTOVER_DEPTH.0 * own) + 2.0 * longest as f64
}

/// Whether the sequence leftovers would add, judged by the library depth of its k-mers (`depths`,
/// those of its solid new k-mers the depth gate's sketch samples), is one genome at the target's
/// read depth `own`: its median within `LEFTOVER_DEPTH` of `own`, and its upper quartile below
/// `ONE_COPY_SPREAD` times the median, halfway to a second copy, so that three quarters of it
/// stand at one depth. One genome at depth d has its k-mers in a Poisson band around d (the
/// circles of a multipartite mitochondrion each at its own depth); leftovers drawn from many
/// sequences (nuclear repeats, a mitochondrial read's NUMT neighbours) spread over many depths.
/// The lower quartile is not judged: sequencing errors and variants seen in two leftovers sit at
/// a few x.
///
/// `leftovers_outgrow_their_depth` takes the leftovers to be all the reads of what they add, and
/// they need not be: a leftover is a read with a block of the bait, and a stretch of the genome
/// the bait reaches only through short repeats, beyond plastid insertions longer than a read, is
/// sampled only by those of its reads that hold such a block. Carex laevigata (protein seeds):
/// the mitochondrion stopped at 2,530 kb of 2,766 kb, the 200 kb between a 10 kb and a 25 kb
/// plastid insertion left out; its 853 leftovers (9.7 Mb) stood for at most 70 kb at 359x by
/// their bases but held 179,660 new k-mers, median 734x and upper quartile 830x beside a 718x
/// target. Held: the Pseudognaphalium luteoalbum leftovers that run away into the nucleus (135
/// reads, 54,302 new k-mers beside 1,146x, median 2,091x, upper quartile 7,201x; admitted,
/// recruitment went from 32,949 to 71,159 reads in five passes and kept growing), and the Acer
/// campestre second round (1,456 reads, 451,232 new k-mers beside 1,030x, median 516x, upper
/// quartile 1,620x; admitted, recruitment went from 103,415 to 234,283 reads in a pass). Too few
/// sampled k-mers (`MIN_DEPTH_SAMPLES`) judge nothing.
fn new_sequence_at_depth(depths: &mut [u32], own: f64) -> bool {
    if own <= 0.0 || depths.len() < MIN_DEPTH_SAMPLES {
        return false;
    }
    depths.sort_unstable();
    let q = |f: f64| depths[((depths.len() - 1) as f64 * f).round() as usize] as f64;
    let (mid, upper) = (q(0.5), q(0.75));
    (LEFTOVER_DEPTH.0 * own..=LEFTOVER_DEPTH.1 * own).contains(&mid) && upper <= ONE_COPY_SPREAD * mid
}

/// An extension that could add more sequence than the entire established
/// target needs a tighter depth band. Local extensions can still use the
/// ordinary band, which tolerates the depths of distinct mitochondrial circles.
fn established_leftovers_at_depth(
    depths: &mut [u32],
    own: f64,
    genomic_kmers: usize,
    established_bases: u64,
) -> bool {
    if !new_sequence_at_depth(depths, own) {
        return false;
    }
    if genomic_kmers as f64 * own <= established_bases as f64 {
        return true;
    }
    let (median, upper) = depth_mid_upper(depths);
    2 * u64::from(upper) <= 3 * u64::from(median)
}

/// Whether leftover `seq` stands at target `t`'s depth, the band `(lo, hi)`: judged by the
/// sequence it would add, its k-mers the bait lacks, where the sketch samples enough of them
/// (`LEFTOVER_NEW_MIN_SAMPLES`), else by the whole read. A leftover holds a block of the bait,
/// and that block is often a repeat the target shares with other sequence, deeper than either;
/// what the read adds is what must be at the target's depth. A read of another circle of a
/// multipartite mitochondrion adds sequence at that circle's depth; one from a NUMT adds
/// nuclear flank at the nuclear depth, one from a high-copy nuclear repeat adds sequence far
/// deeper. Judged as a batch, the Euphorbia lathyris leftovers (1,669 reads beside 707x) mixed
/// the 86 kb and 33 kb circles Oatk assembles (0.71-0.90 of the target's depth) with such
/// reads, their new k-mers at median 182x and upper quartile 655x, and all were held.
fn leftover_at_depth(
    g: &DepthGate,
    bait: &BaitSet,
    t: usize,
    seq: &[u8],
    deep: f64,
    (lo, hi): (f64, f64),
) -> bool {
    // A high median on the baited portion must not hide quieter new sequence
    // when ambiguous nuclear peaks call for the conservative bootstrap gate.
    let minimum = if g.report.single_copy_peak_depth.is_some() && deep >= g.organelle_min_depth {
        lo.max(deep)
    } else {
        lo
    };
    if g.k() == bait.k {
        let bit = 1u8 << t;
        let others = !bit;
        if let Some(new) = g
            .profile_of(seq, deep, |km| bait.get(km) & bit == 0)
            .filter(|p| p.sampled >= LEFTOVER_NEW_MIN_SAMPLES)
        {
            if (minimum..=hi).contains(&new.median) {
                return true;
            }
            if bait.targets.len() > 1 && new.median > hi {
                let unbaited_ok = g
                    .profile_of(seq, deep, |km| bait.get(km) == 0)
                    .filter(|p| p.sampled >= LEFTOVER_NEW_MIN_SAMPLES)
                    .is_some_and(|u| u.organelle_like && (minimum..=hi).contains(&u.median));
                if unbaited_ok
                    && g.profile_of(seq, deep, |km| bait.get(km) & others != 0)
                        .is_some_and(|o| o.sampled >= LEFTOVER_NEW_MIN_SAMPLES)
                    && g.profile_of(seq, deep, |km| bait.get(km) == bit)
                        .filter(|p| p.sampled >= LEFTOVER_NEW_MIN_SAMPLES)
                        .is_some_and(|own| own.organelle_like && (minimum..=hi).contains(&own.median))
                {
                    return true;
                }
            }
            return false;
        }
    }
    g.median_depth(seq).is_some_and(|d| (minimum..=hi).contains(&d))
}
/// Fewest sampled new k-mers `leftover_at_depth` judges a leftover's added sequence by (one in
/// 64 sampled: about 1 kb).
const LEFTOVER_NEW_MIN_SAMPLES: usize = 16;

/// Library depth below which a k-mer the leftovers add is taken for a recurrent read error, not
/// sequence of a genome: half the nuclear depth, the shallowest genomic sequence, and at least
/// `MIN_GENOMIC_DEPTH`. Leftovers of a circle hundreds of x deep repeat a read's systematic
/// errors (homopolymer lengths) in two reads or more, and those k-mers are "solid" new k-mers
/// at a few x in the library: Euphorbia lathyris, 1,661 leftovers of the 86 kb and 33 kb circles
/// beside 707x, 331,366 new k-mers at median 197x for about 119 kb of sequence. Leftovers are at
/// half the target's depth at least, three times the nuclear depth or more, far above this.
fn read_error_depth(g: &DepthGate) -> f64 {
    (g.nuclear_peak_depth as f64 / 2.0).max(MIN_GENOMIC_DEPTH)
}
/// See `read_error_depth`.
const MIN_GENOMIC_DEPTH: f64 = 3.0;

/// See `new_sequence_at_depth`: halfway between one copy and two.
const ONE_COPY_SPREAD: f64 = 1.85;
/// Fewest sampled k-mers `new_sequence_at_depth` judges by (the sketch samples one k-mer in 64:
/// about 2 kb of new sequence).
const MIN_DEPTH_SAMPLES: usize = 30;

/// The median and upper quartile of sorted `depths` (`new_sequence_at_depth`), for warnings.
fn depth_mid_upper(depths: &[u32]) -> (u32, u32) {
    let q = |f: f64| depths[((depths.len() - 1) as f64 * f).round() as usize];
    (q(0.5), q(0.75))
}
/// The only target the leftover bootstrap applies to. A plastid is one circle; what is left at its
/// depth beside it is nuclear repeat sequence (rDNA, satellites at thousands of copies), and
/// bootstrapping from it ran the Pseudognaphalium luteoalbum plastid away to the 1 Mb size cap
/// (535,449 reads, 1,735 pieces) where it had been one 153 kb circle.
const LEFTOVER_TARGET: &str = "mitochondrion";

/// With the extension gate, a read extends a target only from this share of the target's core
/// depth up: the median depth of its reads in the first pass that recruited `CORE_MIN_READS`.
/// The gate's own threshold is relative to the nuclear depth, and that estimate can fail: on
/// three of the four 2026-10-21 benchmark libraries (Carex echinata, Lophophora williamsii,
/// Medicago polymorpha) it came out at 2x, the threshold at 6x, and every nuclear read
/// passed. A plastid at thousands of x walking into mitochondrial reads (tens to hundreds of
/// x, through a shared MTPT) is kept out the same way.
pub const EXTEND_CORE_FLOOR: f64 = 0.25;
/// Fewest reads with a depth that set a target's core depth.
const CORE_MIN_READS: usize = 20;

/// How the extension gate takes a read, by its depth `profile`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Gauge {
    Extends,
    /// Not organelle-like (`DepthGate::profile`).
    Gated,
    /// Shallower than `EXTEND_CORE_FLOOR` of the target's core depth.
    Shallow,
    /// Deeper than `HIGH_COPY_FOLD` times it.
    Deep,
}

fn frontier_reason(gauge: Gauge) -> Option<crate::retained::FrontierReason> {
    use crate::retained::FrontierReason;
    match gauge {
        Gauge::Extends => None,
        Gauge::Gated => Some(FrontierReason::ReadDepthProfile),
        Gauge::Shallow => Some(FrontierReason::BelowTargetDepth),
        Gauge::Deep => Some(FrontierReason::AboveTargetDepth),
    }
}

fn gauge(d: Option<ReadDepth>, floor: Option<f64>, ceiling: Option<f64>) -> Gauge {
    match d {
        Some(d) if d.organelle_like => {
            if floor.is_some_and(|f| d.median < f) {
                Gauge::Shallow
            } else if ceiling.is_some_and(|c| d.median > c) {
                Gauge::Deep
            } else {
                Gauge::Extends
            }
        }
        _ => Gauge::Gated,
    }
}

/// Depth from which a sampled k-mer of a read counts as deep for extending a target with core
/// depth `core`: the gate's organelle threshold, three times the nuclear depth, or halfway
/// between the nuclear depth and the core depth (log scale) when that is lower, for a target
/// less than nine times as deep as the nucleus. A nuclear k-mer stays far below either, while a
/// target's own sequence a little shallower than the rest of it keeps clear of the threshold:
/// the Lophophora williamsii mitochondrion (core 104x, nucleus 22x, threshold 66x) has 236 kb
/// at its depth between two stretches at 66-90x; reads there kept a tenth of their k-mers below
/// 66x, the gate turned them down, and recruitment stopped on both sides of the 236 kb.
///
/// Nor above `EXTEND_NEAR_CORE` of the core depth, unless that is below the nuclear depth: for a
/// target less than 1.8 times as deep as the nucleus, halfway is too close to its own depth for
/// nine tenths of a read's k-mers to clear it. A nuclear read has about half of its k-mers above
/// the nuclear depth, far from nine tenths.
///
/// Use `extension_nuclear` unless both the copy-number spectrum and the measured target
/// support a lower single-copy peak. Even then, do not relax into the high nuclear band.
fn extension_deep(g: &DepthGate, core: Option<f64>) -> f64 {
    let organelle = g.organelle_min_depth;
    core.map_or(organelle, |c| {
        let target_low = EXTEND_NEAR_CORE * c;
        if let Some((single, high_band_edge)) = g.single_copy_for_extension(target_low) {
            return organelle.min((single * c).sqrt().max(high_band_edge).min(target_low));
        }
        let nuclear = if g.report.single_copy_peak_depth.is_some() {
            f64::from(g.nuclear_peak_depth)
        } else {
            extension_nuclear(g)
        };
        organelle.min((nuclear * c).sqrt()).min(target_low.max(nuclear))
    })
}

/// The nuclear depth extension measures a target against: the gate's nuclear peak, but the k-mer
/// peak where the peak of the reads' median depths is about twice it. A read's median stands at
/// two copies where most of the read is in repeats or in sequence a polyploid has twice:
/// Lespedeza davurica (allotetraploid, 60% repeats; HiFi 25% subsample, 34 Gb of a 1.26 Gb
/// genome, 27x) has its read medians at 56x and its k-mer peak at 28x, and the mitochondrion at
/// 72x stopped at 250 kb of 379 kb: halfway between 56x and 72x is 63x, too close to 72x for
/// nine tenths of a read's k-mers. In a heterozygous genome the k-mer peak can instead be the
/// half-depth peak, and for a target up to about 1.3 times as deep as the nucleus the threshold
/// then falls below the nuclear depth (read peak 40x, k-mer peak 20x, core 48x: 31x instead of
/// 40x), so single-copy nuclear reads can extend it; `nuclear_depth_doubt` warns, and
/// `--nuclear-depth` with the read peak keeps the nucleus out. The
/// gate's own threshold (bootstrapping, seedless reads) keeps the read peak; the nuclear depth
/// given (`--nuclear-depth`, `--genome-size`) is used as it is.
fn extension_nuclear(g: &DepthGate) -> f64 {
    let (reads, kmers) = (g.nuclear_peak_depth, g.report.kmer_peak_depth);
    let ratio = f64::from(reads) / f64::from(kmers.max(1));
    if g.report.nuclear_source == "reads"
        && kmers >= MIN_KMER_PEAK
        && (NUCLEAR_DOUBT_RATIO..=TWO_COPY_RATIO).contains(&ratio)
    {
        f64::from(kmers)
    } else {
        f64::from(reads)
    }
}

/// Upper end of the read peak over the k-mer peak taken for two copies (`extension_nuclear`).
const TWO_COPY_RATIO: f64 = 2.5;

/// Blind leftover bootstrap always uses the conservative gate for a supported high-ratio
/// spectrum. Preserve the existing behavior for ordinary and two-copy spectra.
fn leftover_bootstrap_deep(g: &DepthGate, own: f64) -> f64 {
    if g.report.single_copy_peak_depth.is_some() {
        g.organelle_min_depth
    } else {
        extension_deep(g, Some(own))
    }
}

/// Reads expected past a bait edge (a read joins when the bait covers `min_cover` of it, so it
/// reaches `1 - min_cover` of its length past the edge: `core * (1 - min_cover)` reads, Poisson)
/// under which three of them are not there at 95% of the edges (P(N >= 3) = 0.95 at 6.3).
const EDGE_READS_FOR_THREE: f64 = 6.3;

/// Reads expected past a bait edge under which two of them are not there at one edge in five
/// (P(N >= 2) = 0.8 at 2.99): the bait of a shallow target stops at such edges.
const EDGE_READS_FOR_TWO: f64 = 3.0;

/// Whether a target of core depth `core` has under `EDGE_READS_FOR_TWO` reads past an edge when a
/// read joins at `min_cover`.
fn too_few_reads_past_edge(core: f64, min_cover: f64) -> bool {
    core * (1.0 - min_cover) < EDGE_READS_FOR_TWO
}

/// The targets whose reads join at `SHALLOW_MIN_COVER` from the next pass: those not yet
/// saturated whose measured core depth gives `too_few_reads_past_edge`, when the HiFi automatic
/// policy is on and the depth gate took the nuclear depth from the low-depth k-mer ratio (the
/// library sits at the judged floor; "low-depth read peak" and "low-depth read boundary" are
/// other judgements this was not measured for). Once only: `done` is true after the first.
fn shallow_cover_targets(
    done: bool,
    auto_policy: bool,
    min_cover: f64,
    nuclear_source: Option<&str>,
    saturated: &[bool],
    core_depth: &[Option<f64>],
) -> Vec<usize> {
    if done || !auto_policy || min_cover <= SHALLOW_MIN_COVER || nuclear_source != Some("low-depth k-mer ratio") {
        return Vec::new();
    }
    (0..saturated.len())
        .filter(|&t| !saturated[t] && core_depth.get(t).copied().flatten().is_some_and(|c| too_few_reads_past_edge(c, min_cover)))
        .collect()
}

/// Passes from the first scanned at the lowered cover that are not judged for growth: the cover's
/// own gain takes two passes to come in, the bait of the first reaching the islands the reads of
/// the second join (Carex laevigata d1: 157 reads, then 429, then 942, then 1,314).
const RELAXED_FREE_PASSES: usize = 2;

/// Most a target's recruited bases may grow in a later pass at the lowered cover
/// (`RELAXED_FREE_PASSES`). Carex laevigata d1, whose 2,945 reads are the genome's, grew 1.39x at
/// most in a pass after the first two (1,314 reads after 942, 1,602 after 1,314, then under
/// 1.13x; the run's passes 12-13, a new stretch reached, 1.13x), Potentilla anserina 1.0-1.1x.
/// A pass that doubles is the bait leaving the genome. Rolled back by the existing rollback
/// (`AcceptedBait`); seen end to end on Carex d1 with a first guard that judged the pass after
/// the jump (2.2x there), which the run restored to its 429 reads.
const RELAXED_MAX_GROWTH: u64 = 2;

fn relaxed_overgrown(previous: u64, current: u64) -> bool {
    current > previous.saturating_mul(RELAXED_MAX_GROWTH)
}

/// The share of a read the bait must hold for it to join a shallow target in a library read to
/// the nucleus's floor (`EDGE_READS_FOR_TWO`): half of a read lies past the edge, 2.5 times as
/// many reads as at the usual 0.8. Carex laevigata at nuclear 1x (mitochondrion 12x, 2.77 Mb):
/// 1,325 of 3,004 mitochondrial reads joined and a third of the genome had none.
const SHALLOW_MIN_COVER: f64 = 0.5;

/// Reads a new k-mer needs to join a target's bait in extension: `extend_min_count`, but 2 under
/// the HiFi automatic policy (`auto_shallow_edge_support`) for a target whose measured core depth
/// gives fewer than `EDGE_READS_FOR_THREE` reads past an edge (under ~32x at min_cover 0.8). Two
/// distinct reads still (`solid_kmers_with` counts a k-mer once a read), so a read's own error
/// never joins. At three, extension stops wherever two reads reach past the edge: ld1 depth
/// ladder, Carex laevigata at nuclear 2x (mitochondrion 23x), 3,438 reads and recall 0.61 of the
/// 2.77 Mb at 3, 5,658 reads and 0.98 at 2; Potentilla anserina at nuclear 1x (8x), 0.70 to 0.85.
fn edge_min_count(cfg: &RecruitConfig, core: Option<f64>) -> u32 {
    edge_min_count_at(cfg, core, cfg.params.min_cover)
}

/// `edge_min_count` for a target whose reads join at `cover`.
fn edge_min_count_at(cfg: &RecruitConfig, core: Option<f64>, cover: f64) -> u32 {
    match core {
        Some(c) if cfg.auto_shallow_edge_support && c * (1.0 - cover) < EDGE_READS_FOR_THREE => {
            cfg.extend_min_count.min(2)
        }
        _ => cfg.extend_min_count,
    }
}

/// See `extension_deep`: three quarters of a target's core depth leaves nearly all k-mers of its
/// reads above the deep threshold (at 72x, 97% of Poisson counts are at least 54).
const EXTEND_NEAR_CORE: f64 = 0.75;

/// The extension gate on a read (deep k-mers from `deep`, `extension_deep`): on the whole of it,
/// and when that fails, on the sequence it would add to target `t`, its k-mers the bait lacks.
/// The bait holds the rest of the read already, and it may be the organelle's own repeat: the
/// Schoenoplectus lacustris plastid's inverted repeat holds tandem arrays, 30-40 times as deep
/// as the rest of it, between its outer part and the part that leads to the small single-copy
/// region; reads across them repeat k-mers and vary in depth along their length, the gate turned
/// down most of them (and 30% of the reads its second pass drew for extension), and the plastid
/// stopped there, a 165 kb molecule without its 10.8 kb SSC. Returns the verdict and whether it
/// was the added sequence that passed.
/// Targets `u != t` whose bait `extends` may mask out in its `own` fallback: only targets
/// strictly deeper than `t` (`du >= 2.0 * dt`, or non-plastid targets when depths are not yet
/// measured), preventing a deep `"plastid"` from stripping shallower `"mitochondrion"` flanks and
/// absorbing mitochondrial sequence into plastid bait.
fn strippable_others(bait: &BaitSet, t: usize, core_depth: &[Option<f64>]) -> u8 {
    (0..bait.targets.len())
        .filter(|&u| {
            u != t
                && match (
                    core_depth.get(t).copied().flatten(),
                    core_depth.get(u).copied().flatten(),
                ) {
                    (Some(dt), Some(du)) => du >= 2.0 * dt,
                    _ => bait.targets[t].name != "plastid",
                }
        })
        .fold(0u8, |m, u| m | (1u8 << u))
}

fn extends(
    g: &DepthGate,
    bait: &BaitSet,
    t: usize,
    seq: &[u8],
    deep: f64,
    (floor, ceiling): (Option<f64>, Option<f64>),
    strip_others: u8,
) -> (Gauge, bool) {
    let whole = gauge(g.profile_of(seq, deep, |_| true), floor, ceiling);
    if whole == Gauge::Extends || g.k() != bait.k {
        return (whole, false);
    }
    let bit = 1u8 << t;
    let new = gauge(g.profile_of(seq, deep, |km| bait.get(km) & bit == 0), floor, ceiling);
    if new == Gauge::Extends {
        return (Gauge::Extends, true);
    }
    if strip_others == 0 {
        return (whole, false);
    }
    // What another deeper target's bait holds stands at that target's depth, not this one's: an
    // insertion of the plastid in the mitochondrion (MTPT) is as deep as the plastid in the
    // library, thousands of x, and a mitochondrial read across it is no longer uniformly deep,
    // nor is the sequence it adds while the insertion is part of it. Judged without it, the
    // read is the target's own sequence and what no bait holds yet. Bellardia viscosa,
    // Convolvulus arvensis and Carex laevigata stopped on both sides of a 7.9 kb, 6.6 kb and
    // 10.4 kb stretch holding 2.9, 1.3 and 10.4 kb of plastid sequence, all three at the
    // mitochondrion's depth in the library and crossed by 84, 956 and 11 reads.
    let own = gauge(g.profile_of(seq, deep, |km| bait.get(km) & strip_others == 0), floor, ceiling);
    if own == Gauge::Extends {
        (Gauge::Extends, true)
    } else {
        (whole, false)
    }
}

/// When a fitted collapsed band overlaps the target's lower tail, only reads
/// backed by the original target-specific seed can use the single-copy gate.
/// Require a sampled original anchor and evidence on the read above the collapsed
/// mode after masking deeper targets; low-depth support alone is ambiguous.
/// Newly added bait is not evidence, and blind bootstrap does not use this path.
fn anchored_extension_deep(g: &DepthGate, core: Option<f64>) -> Option<f64> {
    let core = core?;
    g.copy_ratio()?.1?;
    if core <= g.collapsed_band_upper() || EXTEND_NEAR_CORE * core > g.collapsed_band_upper() {
        return None;
    }
    let single = f64::from(g.report.single_copy_peak_depth?);
    Some(g.organelle_min_depth.min((single * core).sqrt()))
}

fn extends_with_anchor(
    g: &DepthGate,
    bait: &BaitSet,
    t: usize,
    seq: &[u8],
    deep: f64,
    bounds: (Option<f64>, Option<f64>),
    strip_others: u8,
    anchored: Option<(&BaitSet, f64)>,
) -> (Gauge, bool) {
    let normal = extends(g, bait, t, seq, deep, bounds, strip_others);
    let Some((original, lower)) = anchored.filter(|_| normal.0 != Gauge::Extends) else {
        return normal;
    };
    let collapsed = f64::from(g.nuclear_peak_depth);
    let supports_target = |p: ReadDepth| p.sampled >= LEFTOVER_NEW_MIN_SAMPLES
        && p.median > collapsed && bounds.1.is_none_or(|hi| p.median <= hi);
    if original.k != g.k() {
        return normal;
    }
    let seed = g.profile_of(seq, collapsed, |km| original.get(km) == 1 << t);
    if !seed.is_some_and(|p| p.sampled >= LEFTOVER_NEW_MIN_SAMPLES && p.median >= lower)
        || !(seed.is_some_and(supports_target) || g.profile_of(seq, collapsed, |km| {
            bait.get(km) & strip_others == 0
        }).is_some_and(supports_target))
    {
        return normal;
    }
    extends(g, bait, t, seq, lower, bounds, strip_others)
}

/// Most sequence a target named for an organelle can stand for (recruited bases over read
/// depth) before its extension stops: four times the largest land-plant plastome (Pelargonium,
/// 242 kb), and nearly twice the largest mitochondrial genome (Silene conica, 11.3 Mb). The
/// unguarded Carex echinata plastid stood for tens of megabases of nuclear reads.
pub fn size_cap(name: &str) -> Option<u64> {
    match name {
        "plastid" => Some(1_000_000),
        "mitochondrion" => Some(20_000_000),
        _ => None,
    }
}

/// The size a target's reads stand for and its cap, when the size is over it.
fn over_size_cap(name: &str, implied_size: Option<u64>) -> Option<(u64, u64)> {
    let (size, cap) = (implied_size?, size_cap(name)?);
    (size > cap).then_some((size, cap))
}

/// NUMT candidates of the last pass that bootstrap target `t`.
///
/// A seed from distant species matches a read only at conserved genes: with the land-plant
/// SeedDB, 874 of 1,916 Ajuga mitochondrial HiFi reads held a >= 1 kb seed block but fewer than
/// 2% were recruited, so iterative baiting never started, and with the mitochondrion seeded
/// alone, plastid reads with MTPT-like blocks took its place. Those partial reads are the NUMT
/// candidates, where nuclear insertions also land; depth separates the two: a mitochondrial read
/// is deep along its whole length, a nuclear one only at its organellar block. On the three
/// frozen holdout samples, `find discover`'s organelle-like test passed 979 of 989 mitochondrial
/// candidates and 16 of 351 others. A candidate must also fit `t` better than any other target
/// and not be mostly covered by another target, and be at least `floor` deep; and it is only
/// used once every other target's bait has stopped growing, so their own reads are recruited,
/// not left as candidates.
fn bootstrap_candidate_eligible_key(
    id: &[u8],
    t: usize,
    used: &FxHashSet<u64>,
    exclusions: Option<&crate::read_admission::Exclusions>,
) -> Option<u64> {
    if exclusions.is_some_and(|plan| plan.mask(id) & (1 << t) != 0) {
        return None;
    }
    let key = name_key(id);
    (!used.contains(&key)).then_some(key)
}

fn bootstrap_candidate_matches(
    seq: &[u8],
    hits_opt: Option<TargetHits>,
    floor: f64,
    t: usize,
    bait: &BaitSet,
    p: &ClassifyParams,
    gate: &DepthGate,
    deep: Option<f64>,
) -> bool {
    let n = bait.targets.len();
    let h = hits_opt.unwrap_or_else(|| target_hits(seq, bait, p.block_gap));
    let fit = |u: usize| (h.block_cover[u], h.hits[u]);
    let len = seq.len() as f64;
    // Trans-MTPT bridge: when `t` is the mitochondrion (`deep.is_some()`, established target,
    // plastid already complete) and the read carries a >= numt_min_block mitochondrial-exclusive
    // flank, plastid coverage on the MTPT part does not disqualify the read, provided its
    // non-plastid sequence (`bait & others == 0`) is uniformly organelle-deep above `floor`.
    let is_plastid = |u: usize| bait.targets[u].name == "plastid";
    let trans_mtpt = n > 1
        && deep.is_some()
        && bait.targets[t].name == LEFTOVER_TARGET
        && h.exclusive_longest[t] >= p.numt_min_block
        && (0..n).any(|u| u != t && is_plastid(u) && h.block_cover[u] > 0);
    !(h.longest[t] < p.numt_min_block
        || (0..n).any(|u| u != t && !(trans_mtpt && is_plastid(u)) && fit(u) >= fit(t))
        || (0..n).any(|u| u != t && !(trans_mtpt && is_plastid(u)) && h.block_cover[u] as f64 >= BOOTSTRAP_MAX_OTHER_COVER * len)
        || !deep.map_or_else(
            || gate.organelle_like(seq),
            |d| {
                if trans_mtpt {
                    let unbaited_ok = gate
                        .profile_of(seq, d, |km| bait.get(km) == 0)
                        .filter(|prof| prof.sampled >= LEFTOVER_NEW_MIN_SAMPLES)
                        .is_some_and(|prof| prof.organelle_like && prof.median >= floor);
                    unbaited_ok
                        && gate.profile_of(seq, d, |km| bait.get(km) == (1 << t))
                            .is_some_and(|prof| prof.organelle_like && prof.median >= floor)
                } else {
                    gate.profile_of(seq, d, |_| true).is_some_and(|prof| prof.organelle_like)
                        && gate.profile_of(seq, d, |km| bait.get(km) & (1 << t) == 0)
                            .is_some_and(|prof| prof.organelle_like)
                }
            },
        )
        || (!trans_mtpt && gate.median_depth(seq).unwrap_or(0.0) < floor))
}

fn bootstrap_candidates(
    numt_path: &Path,
    floor: f64,
    t: usize,
    bait: &BaitSet,
    p: &ClassifyParams,
    gate: &DepthGate,
    used: &FxHashSet<u64>,
    deep: Option<f64>,
    exclusions: Option<&crate::read_admission::Exclusions>,
) -> Result<(Vec<Vec<u8>>, Vec<u64>)> {
    let (mut picked, mut keys) = (Vec::new(), Vec::new());
    let mut chunk: Vec<(Vec<u8>, u64)> = Vec::with_capacity(EXTENSION_CHUNK);
    let mut flush = |chunk: &mut Vec<(Vec<u8>, u64)>| {
        if chunk.is_empty() {
            return;
        }
        let keep: Vec<bool> = chunk
            .par_iter()
            .map(|(seq, _)| bootstrap_candidate_matches(seq, None, floor, t, bait, p, gate, deep))
            .collect();
        for ((seq, key), ok) in chunk.drain(..).zip(keep) {
            if ok {
                keys.push(key);
                picked.push(seq);
            }
        }
    };
    for_each_rec(numt_path, |r| {
        let Some(key) = bootstrap_candidate_eligible_key(&r.id, t, used, exclusions) else {
            return;
        };
        chunk.push((r.seq, key));
        if chunk.len() == EXTENSION_CHUNK {
            flush(&mut chunk);
        }
    })?;
    flush(&mut chunk);
    Ok((picked, keys))
}

fn bootstrap_candidates_from_cache(
    cache: &crate::replay::Replay,
    floor: f64,
    t: usize,
    bait: &BaitSet,
    p: &ClassifyParams,
    gate: &DepthGate,
    used: &FxHashSet<u64>,
    deep: Option<f64>,
    exclusions: Option<&crate::read_admission::Exclusions>,
) -> Result<(Vec<Vec<u8>>, Vec<u64>)> {
    let (mut picked, mut keys) = (Vec::new(), Vec::new());
    let has_extra = !cache.extra_partial.is_empty();
    let n = bait.targets.len();
    // Only the reads the calls below can take are read from the cache, in its order: the others
    // were skipped one by one after every batch of the whole library had been copied out of it
    // (a pass's worth of reading for a few thousand partial candidates).
    let organelle_too = n > 1 && p.numt_min_block < usize::MAX;
    let wanted = cache.select_calls(|call, extra| {
        if has_extra {
            matches!(call, Call::NumtCandidate(_)) || extra != 0
        } else {
            matches!(call, Call::NumtCandidate(_)) || (organelle_too && matches!(call, Call::Organelle(_)))
        }
    });
    let (rx, reader) = cache.batches_lazy_selected(wanted);
    for batch in rx {
        let matched: Vec<Option<(Vec<u8>, u64)>> = batch
            .items
            .par_iter()
            .map(|(idx, entry)| {
                let idx = *idx;
                let call = cache.calls[idx];
                if has_extra {
                    let is_numt = matches!(call, Call::NumtCandidate(_))
                        || cache.extra_partial.get(idx).copied().unwrap_or(0) != 0;
                    if !is_numt {
                        return None;
                    }
                    let key = bootstrap_candidate_eligible_key(&entry.rec.id, t, used, exclusions)?;
                    let slot = std::cell::OnceCell::new();
                    let seq = entry.seq_or(&slot);
                    bootstrap_candidate_matches(seq, None, floor, t, bait, p, gate, deep)
                        .then(|| (seq.to_vec(), key))
                } else {
                    match call {
                        Call::NumtCandidate(_) => {
                            let key = bootstrap_candidate_eligible_key(&entry.rec.id, t, used, exclusions)?;
                            let slot = std::cell::OnceCell::new();
                            let seq = entry.seq_or(&slot);
                            bootstrap_candidate_matches(seq, None, floor, t, bait, p, gate, deep)
                                .then(|| (seq.to_vec(), key))
                        }
                        Call::Organelle(mask) if n > 1 && p.numt_min_block < usize::MAX => {
                            let key = bootstrap_candidate_eligible_key(&entry.rec.id, t, used, exclusions)?;
                            let slot = std::cell::OnceCell::new();
                            let seq = entry.seq_or(&slot);
                            let h = target_hits(seq, bait, p.block_gap);
                            let extra = (0..n).any(|u| mask & (1 << u) == 0 && h.exclusive_longest[u] >= p.numt_min_block);
                            (extra && bootstrap_candidate_matches(seq, Some(h), floor, t, bait, p, gate, deep))
                                .then(|| (seq.to_vec(), key))
                        }
                        _ => None,
                    }
                }
            })
            .collect();
        for item in matched.into_iter().flatten() {
            picked.push(item.0);
            keys.push(item.1);
        }
    }
    reader.join().expect("cache reader panicked")?;
    Ok((picked, keys))
}


/// Identical sequences and their reverse complements are a single observation.
fn unique_bootstrap_sequences(reads: &[Vec<u8>]) -> Vec<&[u8]> {
    let mut seen = FxHashSet::default();
    reads.iter().filter_map(|seq| {
        let mut forward = FxHasher::default();
        let mut reverse = FxHasher::default();
        for &b in seq { forward.write_u8(b.to_ascii_uppercase()); }
        for &b in seq.iter().rev() {
            reverse.write_u8(match b.to_ascii_uppercase() {
                b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N',
            });
        }
        seen.insert(forward.finish().min(reverse.finish())).then_some(seq.as_slice())
    }).collect()
}

/// Additional edge k-mers only from independently observed reads at a validated
/// shallow mitochondrial circle's depth. Reads have already passed extension gates.
fn shallow_edge_kmers(
    bait: &BaitSet, t: usize, reads: &[&[u8]], gate: &DepthGate,
    depth: f64, min_cover: f64, min_count: u32,
) -> Vec<u64> {
    let support = ((depth * (1.0 - min_cover)).floor() as u32).max(2);
    if support >= min_count { return Vec::new(); }
    let mut seen = FxHashSet::default();
    let eligible: Vec<&[u8]> = reads.iter().copied().filter(|s| {
        let Some(d) = gate.median_depth(s) else { return false };
        if d <= gate.nuclear_peak_depth as f64
            || !(0.8 * depth..=1.25 * depth).contains(&d) {
            return false;
        }
        // A sequence in either orientation is one observation, even under
        // multiple IDs. A hash collision conservatively removes support.
        let mut forward = FxHasher::default();
        let mut reverse = FxHasher::default();
        for &b in *s { forward.write_u8(b.to_ascii_uppercase()); }
        for &b in s.iter().rev() {
            reverse.write_u8(match b.to_ascii_uppercase() {
                b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N',
            });
        }
        seen.insert(forward.finish().min(reverse.finish()))
    }).collect();
    bait.new_from_reads(t, eligible, support)
}

/// The depth sketch: from the recruitment cache when there is one, which saves its two passes
/// over the original input (each a full decompression).
fn build_gate(
    cfg: &mut RecruitConfig,
    replay: Option<&crate::replay::Replay>,
    sketch: Option<crate::seedfree::GateSketch>,
    warnings: &mut Vec<String>,
) -> Result<DepthGate> {
    let bam_meth_active = crate::methylation::bam_ingest_filter_active()
        && cfg.inputs.iter().any(|p| crate::methylation::is_bam_path(p));
    let mut gate = if let Some(pre) = cfg.precomputed_gate.take() {
        pre
    } else if bam_meth_active {
        // When BAM methylation pre-filtering is active without a precomputed gate (e.g. --seeds
        // or standalone `find recruit`), suspend the filter while sketching so depleted nuclear
        // reads do not collapse `nuclear_peak_depth` (e.g. 21x -> 3x).
        let _suspend = crate::methylation::suspend_bam_ingest_filter();
        DepthGate::long_reads(&cfg.inputs)?
    } else {
        match (replay.filter(|r| r.ready), sketch) {
            (Some(cache), Some(s)) => {
                DepthGate::long_reads_from_sketch(s, || cache.sequences(), "first pass and recruitment cache")?
            }
            (None, Some(s)) => {
                DepthGate::long_reads_from_sketch(s, || read_batches_bam_sequences(&cfg.inputs), "first pass and inputs")?
            }
            (Some(cache), None) => DepthGate::long_reads_from(|| cache.sequences(), "recruitment cache")?,
            (None, None) => DepthGate::long_reads(&cfg.inputs)?,
        }
    };
    if let Some(f) = cfg.gate_fold {
        gate.set_depth_fold(f);
    }
    let given = given_nuclear_depth(cfg, gate.report.sketch_bases);
    if let Some((depth, source)) = given {
        gate.set_nuclear_depth(depth, source);
    }
    eprintln!(
        "[ovasm] depth gate: nuclear peak {}x, organelle threshold {:.0}x (sketch depth), from the {} in {:.0}s",
        gate.nuclear_peak_depth,
        gate.organelle_min_depth,
        gate.report.source,
        gate.report.seconds
    );
    // the nuclear peak stands for no nuclear genome: the organelle threshold is doubtful
    if given.is_none() && gate.report.peak_window_bases < crate::seedfree::MIN_NUCLEAR_GENOME {
        warnings.push(format!(
            "the depth sketch's nuclear peak ({}x) stands for {:.1} Mb of sequence, too little \
             for a nuclear genome: the library may be too shallow for the nucleus to show, and \
             the organelle threshold ({:.0}x) is doubtful",
            gate.nuclear_peak_depth,
            gate.report.peak_window_bases as f64 / 1e6,
            gate.organelle_min_depth
        ));
    }
    Ok(gate)
}

/// The nuclear depth given for the gate: `--nuclear-depth`, or the sketched bases over
/// `--genome-size` (all of them: the gate's sketch reads the whole input).
fn given_nuclear_depth(cfg: &RecruitConfig, sketch_bases: u64) -> Option<(u32, &'static str)> {
    match (cfg.nuclear_depth, cfg.genome_size) {
        (Some(d), _) => Some((d, "given")),
        (None, Some(g)) => Some((((sketch_bases as f64 / g as f64).round() as u32).max(1), "genome size")),
        (None, None) => None,
    }
}

/// The gate's two nuclear depths disagree by about twice or more: the read-median peak over the
/// k-mer peak is a heterozygous genome's k-mers at half depth (the read peak right), or a
/// repeat-rich or polyploid genome's reads at two copies (the k-mer peak right); a depth given
/// so far from the k-mer peak may be in the wrong unit. Judged from the reads, it matters only
/// for a target whose core is under the organelle threshold.
const NUCLEAR_DOUBT_RATIO: f64 = 1.7;
/// A k-mer peak below this is the sketch's error spike, not the nucleus: 13 of 29 Darwin Tree
/// of Life HiFi libraries have it at 2x (Carex echinata: read peak 61x).
const MIN_KMER_PEAK: u32 = 10;

fn nuclear_depth_doubt(r: &crate::seedfree::GateReport, core: &[Option<f64>]) -> Option<String> {
    let (nuclear, kmer) = (f64::from(r.nuclear_peak_depth), f64::from(r.kmer_peak_depth));
    if r.kmer_peak_depth < MIN_KMER_PEAK || (nuclear / kmer).max(kmer / nuclear) < NUCLEAR_DOUBT_RATIO
    {
        return None;
    }
    let under = core.iter().flatten().filter(|&&c| c < r.organelle_min_depth).count();
    if let Some(single) = r.single_copy_peak_depth {
        return (under > 0).then(|| format!(
            "the depth gate retained the collapsed nuclear peak ({nuclear}x) and global              threshold ({:.0}x); the low peak ({single}x) is only an extension candidate when the              peaks fit a copy-number multiple and the target depth band is separate", r.organelle_min_depth,
        ));
    }
    Some(match r.nuclear_source {
        "reads" if under == 0 => return None,
        "reads" => format!(
            "the depth gate's nuclear peak from read medians ({nuclear}x) is {:.1} times the \
             k-mer peak ({kmer}x), and {under} target(s) are under the organelle threshold \
             ({:.0}x): right for a heterozygous genome, but a repeat-rich or polyploid genome's \
             reads can peak at two copies; {}; --genome-size (the collapsed assembly's length: \
             all subgenomes of an allopolyploid, one set of an autopolyploid) or \
             --nuclear-depth sets the nuclear depth for both",
            nuclear / kmer,
            r.organelle_min_depth,
            if (NUCLEAR_DOUBT_RATIO..=TWO_COPY_RATIO).contains(&(nuclear / kmer)) {
                "extension measured the targets against the k-mer peak, the gate's own \
                 threshold (bootstrapping) kept the read peak"
            } else if nuclear < kmer {
                "both kept the read peak (the k-mer peak above it is no half-depth peak)"
            } else {
                "both kept the read peak (too far from twice the k-mer peak to take it for two \
                 copies)"
            }
        ),
        _ => format!(
            "the nuclear depth {nuclear}x ({}) is {:.1} times off the k-mer peak ({kmer}x): \
             --genome-size is the collapsed assembly's length (all subgenomes of an \
             allopolyploid, one set of an autopolyploid), not the 2C or a single subgenome",
            r.nuclear_source,
            (nuclear / kmer).max(kmer / nuclear)
        ),
    })
}

/// The NUMT candidates of the last pass, from the cache: a replayed pass does not write them.
/// Uses cached `extra_partial` in O(1) when available, falling back to Rayon batch classification
/// only when `extra_partial` is empty.
fn numt_from_cache(cache: &crate::replay::Replay, bait: &BaitSet, p: &ClassifyParams, path: &Path) -> Result<()> {
    let mut w = BufWriter::with_capacity(1 << 20, File::create(path)?);
    if !cache.extra_partial.is_empty() {
        let (rx, reader) = cache.batches_lazy();
        let mut i = 0usize;
        for mut entry in rx.into_iter().flatten() {
            let write_it = matches!(cache.calls[i], Call::NumtCandidate(_))
                || cache.extra_partial.get(i).copied().unwrap_or(0) != 0;
            if write_it {
                entry.ensure_seq();
                write_rec(&mut w, &entry.rec)?;
            }
            i += 1;
        }
        reader.join().expect("cache reader panicked")?;
    } else {
        let (rx, reader) = cache.batches();
        let mut i = 0usize;
        for mut batch in rx {
            let first = i;
            i += batch.len();
            let flags: Vec<bool> = batch
                .par_iter()
                .enumerate()
                .map(|(j, entry)| match cache.calls[first + j] {
                    Call::NumtCandidate(_) => true,
                    Call::Organelle(mask) if bait.targets.len() > 1 && p.numt_min_block < usize::MAX => {
                        let h = target_hits(&entry.rec.seq, bait, p.block_gap);
                        (0..bait.targets.len())
                            .any(|t| mask & (1 << t) == 0 && h.exclusive_longest[t] >= p.numt_min_block)
                    }
                    _ => false,
                })
                .collect();
            for (entry, keep) in batch.iter_mut().zip(flags) {
                if keep {
                    entry.ensure_seq();
                    write_rec(&mut w, &entry.rec)?;
                }
            }
        }
        reader.join().expect("cache reader panicked")?;
    }
    w.flush()?;
    Ok(())
}

/// Returns the plastid bitmask if `t` is `"mitochondrion"` and a `"plastid"` target has
/// `core_depth[pt] >= 5.0 * core_depth[mt]`, so plastid-owned k-mers cannot bleed into
/// mitochondrial bait unless verified by `mt`-exclusive sequence.
fn pt_kmer_guard(bait: &BaitSet, t: usize, core_depth: &[Option<f64>]) -> Option<u8> {
    if bait.targets[t].name != LEFTOVER_TARGET {
        return None;
    }
    let d_mt = core_depth[t]?;
    let mut pt_mask = 0u8;
    for (u, target) in bait.targets.iter().enumerate() {
        if u != t && target.name == "plastid" && core_depth[u].is_some_and(|d_pt| d_pt >= 5.0 * d_mt) {
            pt_mask |= 1u8 << u;
        }
    }
    (pt_mask != 0).then_some(pt_mask)
}

/// The read depths of the mitochondrion's own sequence while `pt_kmer_guard` holds (`pt_mask`):
/// `LEFTOVER_DEPTH` times its core depth, kept below half the shallowest guarded plastid's depth.
/// The guard holds only for a plastid at five times the mitochondrion or more, so the band
/// never reaches a read of the plastid itself, nor a read inside an insertion identical to it
/// (the plastid's reads add their depth to every k-mer the two share).
fn mt_depth_band(core_depth: &[Option<f64>], t: usize, pt_mask: u8) -> Option<(f64, f64)> {
    let d_mt = core_depth.get(t).copied().flatten()?;
    let d_pt = (0..core_depth.len())
        .filter(|&u| pt_mask & (1u8 << u) != 0)
        .filter_map(|u| core_depth[u])
        .fold(f64::INFINITY, f64::min);
    let hi = (LEFTOVER_DEPTH.1 * d_mt).min(0.5 * d_pt);
    let lo = LEFTOVER_DEPTH.0 * d_mt;
    (lo < hi).then_some((lo, hi))
}

/// Minimum length (bp) of `t`-exclusive blocks required on BOTH sides of a plastid-only block
/// to certify an embedded MTPT read over a one-sided chimeric ligation (`mt + pt`).
const BRACKETED_MT_FLANK_MIN: usize = 300;
/// Minimum length (bp) of plastid-only (`mask & pt_mask == mask`) sequence inside a read to count
/// as the bracketed MTPT span tested by `has_bracketed_mt_flanks`.
const BRACKETED_PT_MIN_SPAN: usize = 200;

#[path = "mtpt_bridge.rs"]
mod mtpt_bridge;

/// Bitmask of targets named `"plastid"` in `bait`.
fn plastid_targets_mask(bait: &BaitSet) -> u8 {
    bait.targets
        .iter()
        .enumerate()
        .filter(|(_, target)| target.name == "plastid")
        .fold(0u8, |m, (u, _)| m | (1u8 << u))
}

/// Minimum supported sampled k-mers (`d >= 2`) required on an unbaited mitochondrial-depth
/// flank in `has_bracketed_mt_flanks` so short gaps/errors cannot spoof an embedded MTPT flank.
const BRACKETED_UNBAITED_MIN_SUPPORTED: usize = 3;

/// Whether `seq` carries gap-bridged `t`-exclusive (`mask == 1 << t`) blocks of at least
/// `min_flank` bases on BOTH sides surrounding a plastid-only (`mask != 0 && mask & pt_mask == mask`)
/// span — OR a `t`-exclusive block on one side and an unbaited (`mask == 0`, `>= min_flank` bp)
/// block uniformly within `mt_depth` on the other side, distinguishing a genuine embedded MTPT
/// extending into unbaited mitochondrial sequence from a one-sided library chimera (`mt + pt`).
fn has_bracketed_mt_flanks(
    seq: &[u8],
    bait: &BaitSet,
    t: usize,
    pt_mask: u8,
    block_gap: usize,
    min_flank: usize,
    mt_depth: Option<(&DepthGate, (f64, f64))>,
) -> bool {
    let bit = 1u8 << t;
    let k = bait.k;
    let mut mt_blocks: Vec<(usize, usize)> = Vec::new();
    let mut unbaited_blocks: Vec<(usize, usize)> = Vec::new();
    let mut mt_cur: Option<(usize, usize)> = None;
    let mut unbaited_cur: Option<(usize, usize)> = None;
    let mut pt_cur: Option<(usize, usize)> = None;
    let mut pt_span: Option<(usize, usize)> = None;
    let push_block = |blocks: &mut Vec<(usize, usize)>, cur: &mut Option<(usize, usize)>, pos: usize, end: usize| {
        match cur {
            Some((_, e)) if pos <= *e + block_gap => *e = end,
            Some((s, e)) => {
                if *e - *s >= min_flank {
                    blocks.push((*s, *e));
                }
                *cur = Some((pos, end));
            }
            None => *cur = Some((pos, end)),
        }
    };
    let push_pt = |span: &mut Option<(usize, usize)>, s: usize, e: usize| {
        if e - s >= BRACKETED_PT_MIN_SPAN {
            *span = Some(match *span {
                Some((ps, pe)) => (ps.min(s), pe.max(e)),
                None => (s, e),
            });
        }
    };
    bait.scan_masks(seq, |pos, mask| {
        let end = pos + k;
        if mask == bit {
            push_block(&mut mt_blocks, &mut mt_cur, pos, end);
        } else if mask == 0 {
            push_block(&mut unbaited_blocks, &mut unbaited_cur, pos, end);
        } else if (mask & pt_mask) == mask {
            match &mut pt_cur {
                Some((_, e)) if pos <= *e + block_gap => *e = end,
                Some((s, e)) => {
                    push_pt(&mut pt_span, *s, *e);
                    pt_cur = Some((pos, end));
                }
                None => pt_cur = Some((pos, end)),
            }
        }
    });
    if let Some((s, e)) = mt_cur {
        if e - s >= min_flank {
            mt_blocks.push((s, e));
        }
    }
    if let Some((s, e)) = unbaited_cur {
        if e - s >= min_flank {
            unbaited_blocks.push((s, e));
        }
    }
    if let Some((s, e)) = pt_cur {
        push_pt(&mut pt_span, s, e);
    }
    let Some((pt_start, pt_end)) = pt_span else {
        return false;
    };
    let has_left = mt_blocks.iter().any(|&(s, _)| s + min_flank <= pt_start);
    let has_right = mt_blocks.iter().any(|&(_, e)| e >= pt_end + min_flank);
    if has_left && has_right {
        return true;
    }
    let is_mt_depth_unbaited = |s: usize, e: usize| -> bool {
        mt_depth.is_some_and(|(gate, (lo, hi))| {
            gate.k() == k
                && gate.slice_in_depth_band(&seq[s..e], lo, hi, BRACKETED_UNBAITED_MIN_SUPPORTED)
        })
    };
    if has_left
        && unbaited_blocks.iter().any(|&(s, e)| {
            e >= pt_end + min_flank && s >= pt_end.saturating_sub(k) && is_mt_depth_unbaited(s, e)
        })
    {
        return true;
    }
    has_right
        && unbaited_blocks.iter().any(|&(s, e)| {
            s + min_flank <= pt_start && e <= pt_start + k && is_mt_depth_unbaited(s, e)
        })
}

/// Collect canonical k-mers straddling adjacent `(mt-exclusive >= numt_min_block, plastid)`
/// transition boundaries on `seq`. Reads from the same real MTPT insertion share these exact
/// junction k-mers, whereas random one-sided chimeras from distinct mt loci do not.
fn mtpt_junction_kmers(
    seq: &[u8],
    bait: &BaitSet,
    t: usize,
    pt_mask: u8,
    p: &ClassifyParams,
) -> Vec<u64> {
    let bit = 1u8 << t;
    let k = bait.k;
    let min_excl = if p.numt_min_block < usize::MAX {
        p.numt_min_block
    } else {
        1
    };
    let mut mt_blocks: Vec<(usize, usize)> = Vec::new();
    let mut pt_blocks: Vec<(usize, usize)> = Vec::new();
    let mut mt_cur: Option<(usize, usize)> = None;
    let mut pt_cur: Option<(usize, usize)> = None;
    let flush_mt = |blocks: &mut Vec<(usize, usize)>, cur: &mut Option<(usize, usize)>| {
        if let Some((s, e)) = cur.take() {
            if e - s >= min_excl {
                blocks.push((s, e));
            }
        }
    };
    let flush_pt = |blocks: &mut Vec<(usize, usize)>, cur: &mut Option<(usize, usize)>| {
        if let Some((s, e)) = cur.take() {
            if e - s >= BRACKETED_PT_MIN_SPAN {
                blocks.push((s, e));
            }
        }
    };
    bait.scan_masks(seq, |pos, mask| {
        let end = pos + k;
        if mask == bit {
            flush_pt(&mut pt_blocks, &mut pt_cur);
            match &mut mt_cur {
                Some((_, e)) if pos <= *e + p.block_gap => *e = end,
                Some(_) => {
                    flush_mt(&mut mt_blocks, &mut mt_cur);
                    mt_cur = Some((pos, end));
                }
                None => mt_cur = Some((pos, end)),
            }
        } else if (mask & pt_mask) != 0 {
            flush_mt(&mut mt_blocks, &mut mt_cur);
            match &mut pt_cur {
                Some((_, e)) if pos <= *e + p.block_gap => *e = end,
                Some(_) => {
                    flush_pt(&mut pt_blocks, &mut pt_cur);
                    pt_cur = Some((pos, end));
                }
                None => pt_cur = Some((pos, end)),
            }
        }
    });
    flush_mt(&mut mt_blocks, &mut mt_cur);
    flush_pt(&mut pt_blocks, &mut pt_cur);

    let max_gap = 2 * p.block_gap + k;
    let mut out = Vec::new();
    let mut add_window = |lo: usize, hi: usize| {
        if hi > lo {
            let slice_end = (hi - 1 + k).min(seq.len());
            if slice_end >= lo + k {
                for (_, km) in CanonicalKmers::new(&seq[lo..slice_end], k) {
                    out.push(km);
                }
            }
        }
    };
    for &(ms, me) in &mt_blocks {
        for &(ps, pe) in &pt_blocks {
            if ms < ps && ps <= me + max_gap {
                add_window(me.min(ps).saturating_sub(k - 1), ps);
            } else if pe < me && ms <= pe + max_gap {
                add_window(pe.saturating_sub(k - 1), pe.max(ms));
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Mask marking reads in `reads` that both carry an adjacent `(mt-exclusive, plastid)` transition
/// and share at least one boundary-straddling junction k-mer with `>= min_count` reads in `reads`.
fn concordant_mtpt_junction_mask(
    bait: &BaitSet,
    t: usize,
    p: &ClassifyParams,
    pt_mask: u8,
    reads: &[&[u8]],
    min_count: u32,
) -> Vec<bool> {
    let per_read: Vec<Vec<u64>> = reads
        .par_iter()
        .map(|s| mtpt_junction_kmers(s, bait, t, pt_mask, p))
        .collect();
    let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
    for jks in &per_read {
        for &km in jks {
            *counts.entry(km).or_insert(0) += 1;
        }
    }
    per_read
        .into_iter()
        .map(|jks| jks.into_iter().any(|km| counts.get(&km).copied().unwrap_or(0) >= min_count))
        .collect()
}

fn concordant_mtpt_junction_reads<'a>(
    bait: &BaitSet,
    t: usize,
    p: &ClassifyParams,
    pt_mask: u8,
    reads: &[&'a [u8]],
    min_count: u32,
) -> Vec<&'a [u8]> {
    let keep = concordant_mtpt_junction_mask(bait, t, p, pt_mask, reads, min_count);
    reads
        .iter()
        .copied()
        .zip(keep)
        .filter_map(|(s, k)| k.then_some(s))
        .collect()
}

/// Whether `seq` is a clean trans-MTPT read (`mt | pt` covers >= `min_cover`, holds a
/// `>= numt_min_block` `mt`-exclusive flank, passes distinctness, and has a junction boundary).
fn is_clean_trans_mtpt_candidate(
    seq: &[u8],
    bait: &BaitSet,
    t: usize,
    pt_mask: u8,
    p: &ClassifyParams,
) -> bool {
    !clean_trans_mtpt_junctions(seq, bait, t, pt_mask, p).is_empty()
}

fn clean_trans_mtpt_junctions(
    seq: &[u8],
    bait: &BaitSet,
    t: usize,
    pt_mask: u8,
    p: &ClassifyParams,
) -> Vec<u64> {
    if seq.is_empty() {
        return Vec::new();
    }
    let bit = 1u8 << t;
    let combined_mask = bit | pt_mask;
    let k = bait.k;
    let min_excl = if p.numt_min_block < usize::MAX {
        p.numt_min_block
    } else {
        1
    };
    let mut total = 0usize;
    let mut hits = 0usize;
    let mut has_pt = false;
    let mut comb_cur: Option<(usize, usize)> = None;
    let mut comb_cover = 0usize;
    let mut excl_cur: Option<(usize, usize)> = None;
    let mut excl_longest = 0usize;
    bait.scan_masks(seq, |pos, mask| {
        total += 1;
        let end = pos + k;
        if (mask & pt_mask) != 0 {
            has_pt = true;
        }
        if (mask & combined_mask) != 0 {
            hits += 1;
            match &mut comb_cur {
                Some((_, e)) if pos <= *e + p.block_gap => *e = end,
                Some((s, e)) => {
                    comb_cover += *e - *s;
                    comb_cur = Some((pos, end));
                }
                None => comb_cur = Some((pos, end)),
            }
        }
        if mask == bit {
            match &mut excl_cur {
                Some((_, e)) if pos <= *e + p.block_gap => *e = end,
                Some((s, e)) => {
                    excl_longest = excl_longest.max(*e - *s);
                    excl_cur = Some((pos, end));
                }
                None => excl_cur = Some((pos, end)),
            }
        }
    });
    if let Some((s, e)) = comb_cur {
        comb_cover += e - s;
    }
    if let Some((s, e)) = excl_cur {
        excl_longest = excl_longest.max(e - s);
    }
    if total > 0 && has_pt && excl_longest >= min_excl
        && (comb_cover as f64 / seq.len() as f64) >= p.min_cover
        && (hits as f64 / total as f64) >= p.min_hit_frac
        && (p.min_distinct <= 0.0 || distinct_share(seq, bait.k) >= p.min_distinct)
    {
        mtpt_junction_kmers(seq, bait, t, pt_mask, p)
    } else {
        Vec::new()
    }
}

/// Insert all canonical k-mers from `reads` appearing in at least `min_count` reads into `out`.
fn insert_solid_kmers(
    k: usize,
    reads: Vec<&[u8]>,
    min_count: u32,
    counting: crate::bait::SolidCounting,
    out: &mut FxHashSet<u64>,
) {
    if reads.len() < min_count as usize {
        return;
    }
    if min_count <= 1 {
        for s in reads {
            for (_, km) in CanonicalKmers::new(s, k) {
                out.insert(km);
            }
        }
    } else {
        out.extend(crate::bait::solid_kmers_with(k, reads, min_count, 0.1, counting));
    }
}

/// Block adding `pt_mask`-owned k-mers to `kmers` unless certified either by:
/// - `allow_bracketed = Some(min_br)`: at least `min_br` reads in `reads` carrying `t`-exclusive
///   sequence (`>= 300 bp`) bracketing BOTH sides of a plastid-only block (embedded MTPTs); or
/// - `min_bridge_count = Some(min_count)`: at least `min_count` reads in `reads` carrying verified
///   `t`-exclusive sequence (`exclusive_longest[t] >= numt_min_block`); or
/// - `at_mt_depth = Some((gate, band, min_count))`: at least `min_count` reads whose median sketch
///   depth lies in `band` (`mt_depth_band`), the mitochondrion's own depth. A k-mer the bait shares
///   with the plastid but that only reads at the mitochondrion's depth carry is the
///   mitochondrion's: the plastid's reads would stand at five times that or more. Without it the
///   guard stopped extension inside the mitochondrion wherever plastid-shared k-mers lay longer
///   than a read (0ad61bb): Rubus caesius lost 22.5 kb and both circles (423,345 -> 400,850 bp),
///   Euphorbia lathyris 37 kb, their reads left at about 400x in the NUMT candidates.
/// Batch-size-aware minimum count of verified `t`-exclusive bridging reads required to admit
/// plastid-shared MTPT k-mers in `extend` and `frontier`. Scales as ~20% of target depth
/// (clamped to `[extend_min_count, 50]`), capped at ~5% of the active read batch (`>= max(extend_min_count, 6)`)
/// so small Pass-1 batches (e.g. 195 reads on Potentilla sterilis) are not starved by a 40-read
/// ceiling while random 1-5x library chimeras remain blocked.
fn mtpt_bridge_min_count(
    reads_len: usize,
    core_depth: Option<f64>,
    extend_depth: f64,
    extend_min_count: u32,
) -> u32 {
    let eff_mt = core_depth.unwrap_or(0.0).min(extend_depth);
    let depth_req = ((0.20 * eff_mt).round() as u32).clamp(extend_min_count, 50);
    let floor = extend_min_count.max(6);
    let batch_cap = ((reads_len as f64 * 0.05).round() as u32).max(floor);
    depth_req.min(batch_cap).max(floor)
}

fn filter_pt_owned_kmers(
    bait: &BaitSet,
    t: usize,
    p: &ClassifyParams,
    pt_mask: u8,
    reads: &[&[u8]],
    min_bridge_count: Option<u32>,
    allow_bracketed: Option<u32>,
    at_mt_depth: Option<(&DepthGate, (f64, f64), u32)>,
    kmers: &mut Vec<u64>,
) {
    if !kmers.iter().any(|&km| bait.get(km) & pt_mask != 0) {
        return;
    }
    let min_excl = if p.numt_min_block < usize::MAX {
        p.numt_min_block
    } else {
        1
    };
    let mut allowed_pt: FxHashSet<u64> = FxHashSet::default();
    if let Some(bracket_min) = allow_bracketed {
        let mt_depth = at_mt_depth.map(|(g, band, _)| (g, band));
        let bracketed: Vec<&[u8]> = reads
            .par_iter()
            .copied()
            .filter(|s| {
                has_bracketed_mt_flanks(s, bait, t, pt_mask, p.block_gap, BRACKETED_MT_FLANK_MIN, mt_depth)
            })
            .collect();
        insert_solid_kmers(bait.k, bracketed, bracket_min, bait.solid_counting(false), &mut allowed_pt);
    }
    if let Some(min_count) = min_bridge_count {
        let _ = min_excl;
        let verified = concordant_mtpt_junction_reads(bait, t, p, pt_mask, reads, min_count);
        insert_solid_kmers(bait.k, verified, min_count, bait.solid_counting(false), &mut allowed_pt);
    }
    if let Some((gate, (lo, hi), min_count)) = at_mt_depth {
        if gate.k() == bait.k {
            let at_depth: Vec<&[u8]> = reads
                .par_iter()
                .copied()
                .filter(|s| {
                    gate.pt_kmers_at_mt_depth(s, lo, hi, |km| bait.get(km) & pt_mask != 0)
                })
                .collect();
            insert_solid_kmers(bait.k, at_depth, min_count, bait.solid_counting(false), &mut allowed_pt);
        }
    }
    if allowed_pt.is_empty() {
        kmers.retain(|&km| bait.get(km) & pt_mask == 0);
    } else {
        kmers.retain(|&km| (bait.get(km) & pt_mask == 0) || allowed_pt.contains(&km));
    }
}

/// Depths of one pass's targets (`None` without the depth sketch).
struct PassDepths {
    read: Vec<Option<f64>>,
    fresh: Vec<Option<f64>>,
    /// Reads of the target that had a depth.
    measured: Vec<usize>,
    implied_size: Vec<Option<u64>>,
}

fn pass_depths(gate: Option<&DepthGate>, res: &ScanResult) -> PassDepths {
    let n = res.recruited.len();
    let mut d = PassDepths {
        read: vec![None; n],
        fresh: vec![None; n],
        measured: vec![0; n],
        implied_size: vec![None; n],
    };
    if let Some(g) = gate {
        for t in 0..n {
            (d.read[t], d.measured[t]) = sample_depth(g, &res.all_sample[t], res.recruited[t].bases);
            d.fresh[t] = sample_depth(g, &res.fresh_sample[t], res.fresh[t].bases).0;
            d.implied_size[t] = d.read[t]
                .filter(|&x| x > 0.0)
                .map(|x| (res.recruited[t].bases as f64 / x) as u64);
        }
    }
    d
}

/// An abrupt rise in recruited bases needs commensurate growth in independent
/// anchor breadth. Allow ordinary growth (up to fourfold) without that test.
pub(crate) const MAX_RECRUIT_BASE_GROWTH: u64 = 4;

pub(crate) fn excessive_recruit_growth(previous: u64, current: u64) -> bool {
    current > previous.saturating_mul(MAX_RECRUIT_BASE_GROWTH)
}

pub(crate) fn anchor_growth_supports(previous: u64, current: u64, old: usize, new: usize) -> bool {
    new > old && (old == 0 || current as f64 / previous.max(1) as f64
        <= MAX_RECRUIT_BASE_GROWTH as f64 * new as f64 / old as f64)
}

/// Breadth on the *original* bait, not depth or hits on words added since.
/// Repeated copies of the same seed word do not increase it. Compare the
/// same bounded, deterministic read-name sample used by the depth estimator.
pub(crate) fn anchor_breadth(anchors: &BaitSet, target: usize, sample: &[&[u8]]) -> usize {
    let bit = 1u8 << target;
    sample.par_iter().fold(FxHashSet::default, |mut seen, seq| {
        seen.extend(CanonicalKmers::new(seq, anchors.k)
            .map(|(_, km)| km).filter(|&km| anchors.get(km) == bit));
        seen
    }).reduce(FxHashSet::default, |mut a, b| { a.extend(b); a }).len()
}

/// Original-anchor breadth of a pass's recruited reads: exact over all of them when the pass
/// collected it, or from the depth sample when that sample holds every read. A capped sample
/// (`DEPTH_SAMPLE`) undercounts breadth, so it is no evidence against growth (`None`).
fn observed_anchor_breadth(res: &ScanResult, anchors: &BaitSet, t: usize) -> Option<usize> {
    if let Some(seen) = &res.anchor_kmers {
        return Some(seen[t].len());
    }
    (res.recruited[t].reads <= DEPTH_SAMPLE as u64)
        .then(|| anchor_breadth(anchors, t, &res.all_sample[t].reads()))
}

/// The recruit growth guard and its rollback are part of the polyploid depth policy: they apply
/// only when the depth gate resolved a low single-copy peak (`single_copy_peak_depth`). Without
/// one, recruitment is unchanged, since ordinary first-round expansions often exceed fourfold
/// (Euphaedusa cox1 seed, short reads: 0.28 -> 2.56 Mb with the seed already covered).
pub(crate) fn growth_guard_active(gate: Option<&DepthGate>) -> bool {
    gate.is_some_and(|g| g.report.single_copy_peak_depth.is_some())
}

struct AcceptedBait {
    bait: BaitSet,
    tandem_core: Vec<Option<f64>>,
    tandem_admit: Vec<bool>,
    core_depth: Vec<Option<f64>>,
}

/// Stop before committing a rapidly expanding k-mer-gated bait. This is a
/// recruitment guard, not a determination of the sequence's physical origin.
fn runaway_bait_gain(previous: Option<usize>, gain: usize, bait_target_kmers: usize) -> bool {
    let floor = 20_000usize.max(bait_target_kmers / 20);
    previous.is_some_and(|p| gain >= floor && gain as f64 > 1.5 * p as f64)
}

/// `runaway_bait_gain`, unless the pass's frontier walk had fewer ends than the last one
/// (`closing`). A bait growing into the nucleus opens more ends a pass as its repeat families
/// rejoin each other (JN-L's 6,552, 13,189, 48,996: `KMER_FRONTIER_MAX_END_GROWTH`), while an
/// organelle whose gaps are being bridged has fewer: PMAT2 benchmark, Lepiota venenata
/// SRR30015126 (DNBSEQ reads, fungal seed library, mitochondrion of 51 kb), ends 420, 342, 337
/// and bait gains 1,699, 7,156, 22,084 (21,897 of them bridges of the walk) once walks crossed
/// palindromes; the gain alone stopped extension at pass 3 with the molecule in 8 pieces.
fn runaway_growth(previous: Option<usize>, gain: usize, bait_target_kmers: usize, closing: bool) -> bool {
    !closing && runaway_bait_gain(previous, gain, bait_target_kmers)
}

/// The share of a pass's bait gain the growth guards weigh (`runaway_growth`, `runaway_bait_gain`):
/// all of it (`added`) but the frontier walk's (`walked`), plus the `new` k-mers about to join.
/// With bridges only, every piece the walk keeps leads back to the bait at both ends: it closes a
/// gap, and the gaps a bait holds bound it. A walk growing into the nucleus multiplies its ends,
/// which its own rule bounds (`KMER_FRONTIER_MAX_END_GROWTH`), and the reads' extension is bounded
/// from then on (`walk_stopped`). Counted as growth, the walk's gap filling stopped ZM4's
/// mitochondrion (`run short`) at its first pass: the walk bridged 4,408 of 5,762 ends, 186,208
/// k-mers against the 103,784 its bait held at its depth (its HiFi circles ~307 kb), and it ended in
/// 8 pieces where, walking on, it had reached one.
fn reads_gain(added: usize, walked: usize, new: usize) -> usize {
    added.saturating_sub(walked).saturating_add(new)
}

/// What read pairs may add to a target in a pass whatever its own extension added: a few gaps'
/// worth of k-mers. Bounded by the pass's own extension alone, mates closed nothing once the
/// frontier walk had closed most gaps in a pass of its own: ZM4's mitochondrion (`run short`),
/// its walk bridging 4,408 of 5,762 ends at pass 1, extended its bait by 1,332 k-mers at pass 2,
/// and its mates' first step, 1,454 k-mers in pieces that closed ends (1,603 to 1,565), was
/// refused; the 466 and 400 bp gaps on either side of its 28 kb u5 stayed open and the
/// molecule broke there (3 pieces, coverage 0.765, against 1 piece, 0.999, on main). From
/// agent/sr-win-agy 99c0d82 (its `mate_cap` floor).
const MATE_MIN_ALLOWANCE: usize = 2_500;

/// The k-mers read pairs may add to a target in a pass whose own extension added `own`.
fn mate_cap(own: usize) -> usize {
    own.max(MATE_MIN_ALLOWANCE)
}

/// The gain a pass's bait gain is weighed against (`runaway_bait_gain`): the last pass's (`last`),
/// or in the first pass, which has none, the k-mers the bait held at the target's depth when the
/// k-mer gate's table was counted (`present`). What the individual holds that its bait lacks is
/// a share of what the bait already holds of it at its depth; a first pass gaining more than that
/// half again is taking the nucleus's repeats, which a genome of 11 Gb under 1x holds at an
/// organelle's depth in their tens of copies. Without it the first pass had no bound: oat
/// SAMEA111508749's mitochondrion (Illumina, k-mer depth 38, floor 10) gained 962,196 k-mers
/// from 232,326 reads in its first pass and ended with 3.7 M reads. Nipponbare's (`run short`,
/// a quarter of its reads) gained 113,206 against 130,237 at its depth.
fn previous_gain(last: Option<usize>, present: Option<usize>) -> Option<usize> {
    last.or(present)
}

/// Whether a target whose frontier walk stopped for good grew its recruited reads from `before`
/// to `now` by more than `STOPPED_WALK_MAX_READ_GROWTH` in a pass.
fn stopped_walk_overgrown(walk_stopped: bool, before: u64, now: u64) -> bool {
    walk_stopped && before > 0 && now as f64 > STOPPED_WALK_MAX_READ_GROWTH * before as f64
}

fn has_unbaited_kmer(bait: &BaitSet, target: usize, seq: &[u8]) -> bool {
    let bit = 1u8 << target;
    CanonicalKmers::new(seq, bait.k).any(|(_, km)| bait.get(km) & bit == 0)
}

pub fn run(bait: BaitSet, cfg: RecruitConfig) -> Result<RecruitReport> {
    run_with_options(bait, cfg, false, None, None)
}

pub(crate) fn run_with_options(
    bait: BaitSet, cfg: RecruitConfig, audit_frontier: bool,
    admission_manifest: Option<&Path>,
    exclusion_manifest: Option<&Path>,
) -> Result<RecruitReport> {
    run_with_options_and_gate(bait, cfg, audit_frontier, admission_manifest, exclusion_manifest, false, None, Vec::new())
        .map(|(r, _)| r)
}

/// In-memory evidence for the assembly consumer; not part of `recruit.json`.
#[derive(Default)]
pub(crate) struct RecruitmentEvidence {
    pub gate: Option<DepthGate>,
    pub plastid_bait: crate::graph_end_addback::Words,
}

pub(crate) fn run_with_options_and_gate(
    mut bait: BaitSet, mut cfg: RecruitConfig, audit_frontier: bool,
    admission_manifest: Option<&Path>,
    exclusion_manifest: Option<&Path>,
    retain_assembly_pools: bool,
    report_anchors: Option<&BaitSet>,
    initial_seed_reads: Vec<InitialSeedReads>,
) -> Result<(RecruitReport, RecruitmentEvidence)> {
    use crate::retained::{FrontierAudit, FrontierReason};

    let start = Instant::now();
    let overall_guard = crate::metrics::StageGuard::start("recruit");
    let mut stages: Vec<crate::metrics::StageRecord> = Vec::new();
    let mut admission = admission_manifest
        .map(|path| crate::read_admission::Admission::load(path, &bait))
        .transpose()?;
    let mut exclusions = exclusion_manifest
        .map(|path| crate::read_admission::Exclusions::load(path, &bait))
        .transpose()?;
    if let (Some(positive), Some(negative)) = (&admission, &exclusions) {
        positive.check_exclusions(negative)?;
    }
    std::fs::create_dir_all(&cfg.out_dir)?;
    let mut iterations = Vec::new();
    let mut replay = if let Some(r) = cfg.prebuilt_replay.take() {
        Some(r)
    } else {
        cfg.replay_dir
            .as_deref()
            .map(crate::replay::Replay::new)
            .transpose()?
    };
    let prebuilt_replay_used = replay.as_ref().is_some_and(|r| r.prebuilt);
    let restore_qualities = cfg.restore_qualities || admission.is_some() || exclusions.is_some();
    // Without a cache the passes read the input files, and remember the calls (`StreamMeta`) to
    // apply the cache's rule for the reads a bait change does not touch
    let mut stream_meta: Option<StreamMeta> = (replay.is_none() && cfg.iterations > 1).then(StreamMeta::default);
    if replay.is_some() || stream_meta.is_some() {
        bait.track_changes();
    }
    let mut result: Option<ScanResult> = None;
    let anchors = (cfg.iterations > 1).then(|| bait.snapshot());
    let mut accepted_bait: Option<AcceptedBait> = None;
    let mut growth_rollback = false;
    let input_metadata = if replay.is_some() && restore_qualities {
        cfg.inputs
            .iter()
            .map(|path| {
                let meta = std::fs::metadata(path)?;
                Ok((meta.len(), meta.modified()?))
            })
            .collect::<Result<Vec<_>>>()?
    } else {
        Vec::new()
    };
    let n_targets = bait.targets.len();
    let mut frontier_audit = audit_frontier.then(|| FrontierAudit::new(n_targets));
    let numt_path = cfg.out_dir.join("numt_candidates.fastq");
    // Reads already used to extend each target's bait: later passes count only new reads, so a
    // deep, already complete target (a plastid at 20,000x) is not re-counted every pass.
    // (64-bit hashes of the read names: millions of names, 8 bytes each instead of a string.)
    let mut used: Vec<FxHashSet<u64>> = vec![FxHashSet::default(); n_targets];
    // pair keys of each target's recruited reads, for the mates they bring (`MateReach`)
    let mate_reach = cfg.kmer_gate && cfg.mates_together;
    let mut mate_pairs: Vec<FxHashSet<u64>> = vec![FxHashSet::default(); n_targets];
    // targets whose mates stopped for good (rapid bait growth): their reads still extend them
    let mut mates_stopped = vec![false; n_targets];
    // A target seeded from reads of the sample holds its whole genome already: extending it
    // only adds passes over the input (each a full decompression) for nothing.
    let mut saturated: Vec<bool> = bait.targets.iter().map(|t| t.from_reads).collect();
    // Why each target no longer extends, once it does not.
    let mut stopped: Vec<Option<&'static str>> = bait
        .targets
        .iter()
        .map(|t| t.from_reads.then_some("seeded_from_reads"))
        .collect();
    let plant_mitochondrial_band = cfg.precomputed_gate.as_ref()
        .and_then(|g| g.report.plant_mitochondrial_band)
        .filter(|_| cfg.extend_gate);
    let mito_band = |target: &str| {
        plant_mitochondrial_band.filter(|_| target == LEFTOVER_TARGET)
    };
    if plant_mitochondrial_band.is_some() {
        for (t, target) in bait.targets.iter_mut().enumerate() {
            if target.name == LEFTOVER_TARGET {
                target.min_cover = Some(0.60);
            } else {
                saturated[t] = true;
                stopped[t] = Some("single_pass");
            }
        }
    }
    let mut previous = vec![0u64; n_targets];
    // What each target's bait started with and has grown by (`RecruitConfig::growth_bound`).
    let start_kmers: Vec<usize> = if cfg.growth_bound.is_some() {
        (0..n_targets).map(|t| bait.target_kmers(t).len()).collect()
    } else {
        vec![0; n_targets]
    };
    let mut grown = vec![0usize; n_targets];
    // Reads each target gained in the last pass (`STEADY_GROWTH`).
    let mut last_growth = vec![0u64; n_targets];
    // The same for the genome each target's reads stand for (with the depth sketch).
    let mut previous_size = vec![0u64; n_targets];
    let mut last_size_growth = vec![0u64; n_targets];
    // Depth sketch, built after the first pass when the gate or the downsampling needs it, or
    // the first time a target needs bootstrapping.
    let mut gate: Option<DepthGate> = None;
    let wants_gate = cfg.extend_gate || cfg.max_read_depth.is_some();
    // The gate's first sketch pass, counted during the first pass over the inputs instead of in
    // a pass of its own (129-181 s for the two passes on 13-15 GB of DToL HiFi): whenever a gate
    // may be built, by the condition after the first pass or by a bootstrap.
    let bam_meth_active = crate::methylation::bam_ingest_filter_active()
        && cfg.inputs.iter().any(|p| crate::methylation::is_bam_path(p));
    let mut gate_sketch = (cfg.precomputed_gate.is_none()
        && !bam_meth_active
        && (wants_gate || cfg.bootstrap)
        && (cfg.iterations.max(1) > 1 || cfg.max_read_depth.is_some()))
    .then(crate::seedfree::GateSketch::default);
    let mut core_depth: Vec<Option<f64>> = bait.targets.iter()
        .map(|t| mito_band(&t.name).map(|band| band.core))
        .collect();
    // Ceiling on `core_depth` across established-leftover bootstraps: allows a genuinely
    // shallower subgenome to lower `core_depth`, never upward repeat drift.
    let mut core_cap: Vec<Option<f64>> = vec![None; n_targets];
    // the last core depth each target had, for `TandemCheck`: a bootstrap forgets core_depth
    // until the reads it then recruits are measured, but a satellite is as deep as before
    let mut tandem_core: Vec<Option<f64>> = vec![None; n_targets];
    // targets whose cleared tandem reads the next pass recruits (`TandemCheck`)
    let mut tandem_admit: Vec<bool> = vec![false; n_targets];
    let mut warnings: Vec<String> = Vec::new();
    let mut boot_used: Vec<FxHashSet<u64>> = vec![FxHashSet::default(); n_targets];
    // Targets whose leftover candidates have been judged (the bootstrap in the pass loop).
    let mut leftovers_judged = vec![false; n_targets];
    // At most two successful established-mitochondrion bootstrap rounds; a retry
    // requires subsequent growth in recruited reads and always excludes used reads.
    let mut leftover_rounds = vec![0u8; n_targets];
    let mut leftover_boot_reads = vec![0u64; n_targets];
    let mut leftover_boot_count = vec![0usize; n_targets];
    let mut leftover_boot_bases = vec![0usize; n_targets];
    let mut leftover_boot_gain = vec![0usize; n_targets];
    let mut shallow_leftover_depth: Vec<Option<f64>> = vec![None; n_targets];
    // `edge_min_count` under `extend_min_count` for the target: logged once
    let mut edge_lowered = vec![false; n_targets];
    // the targets whose reads join at `SHALLOW_MIN_COVER` from the next pass, and the pass the
    // first scan at that cover was made (`shallow_cover_targets`)
    let mut relax_pending: Option<Vec<usize>> = None;
    let mut relaxed_since: Option<usize> = None;
    // the k-mer gate's table and each target's k-mer depth, from after the first pass
    let mut kmer_table: Option<crate::frontier::KmerCounts> = None;
    let mut kmer_target_depth: Vec<Option<f64>> = vec![None; n_targets];
    let mut kmer_depth_from: Vec<Option<String>> = vec![None; n_targets];
    // and each one's floor (`kmer_gate_floor`)
    let mut kmer_floor: Vec<Option<f64>> = vec![None; n_targets];
    // and the bait k-mers at its depth when the table was counted, the first pass's bound on its
    // gain (`previous_gain`)
    let mut kmer_present: Vec<Option<usize>> = vec![None; n_targets];
    // the library's nuclear k-mer depth (`kmer_library_nuclear_depth`)
    let mut kmer_nuclear_depth: f64 = 0.0;
    let mut gpu =(crate::gpu::requested() && replay.is_some() && cfg.iterations > 1)
        .then(|| match crate::gpu::Gpu::open() {
            Ok(g) => {
                eprintln!("[ovasm] recruit: replay passes check changed k-mers on the GPU (OVASM_GPU=1)");
                Some(g)
            }
            Err(e) => {
                eprintln!("[ovasm] recruit: OVASM_GPU=1 but no GPU ({e:#}); checking on the CPU");
                None
            }
        })
        .flatten();
    let mut kmer_walks: Vec<Vec<crate::frontier::Extension>> = vec![Vec::new(); n_targets];
    // each target's last frontier walk's ends, and whether its walks stopped for good
    // (`KMER_FRONTIER_MAX_END_GROWTH`)
    let mut walk_ends: Vec<Option<usize>> = vec![None; n_targets];
    let mut walk_stopped = vec![false; n_targets];
    // Extension remembers processed names, so a withheld read may not be tested again.
    let mut extension_subsampled = vec![false; n_targets];
    let mut frontier_withheld = vec![false; n_targets];
    let mut bootstrap_budget_exhausted = vec![false; n_targets];
    // Reads a pass whose bait did not change must look at again: every read but an `Other` of
    // 1 kb or more that no target covers (a tandem read is judged again, `scan`); the others keep
    // their calls.
    let mut always_check: Vec<u8> = Vec::new();
    for it in 0..cfg.iterations.max(1) {
        let t0 = Instant::now();
        // The cover lowered at the end of the last pass takes effect here, before any state of this
        // pass reads the cache's calls: with none left, every read is judged again at the new
        // cover (`incremental` below is false), the cache itself being kept.
        if let Some(targets) = relax_pending.take() {
            for t in targets {
                bait.targets[t].min_cover = Some(SHALLOW_MIN_COVER);
                warnings.push(format!(
                    "{}: from pass {} its reads join at {SHALLOW_MIN_COVER}: too few reads past an edge at {} (library at the nuclear floor)",
                    bait.targets[t].name, it + 1, cfg.params.min_cover
                ));
            }
            relaxed_since = Some(it);
            forget_calls(replay.as_mut(), stream_meta.as_mut());
        }
        let bait_kmers = bait.len();
        bait.prepare_lookup();
        let incremental = replay.as_ref().is_some_and(|r| !r.calls.is_empty());
        let stream_recount_from_cache = incremental
            && frontier_audit.is_none()
            && !mate_reach
            && exclusions.is_none()
            && admission.is_none();
        // A relaxed threshold discards calls before this point. Rollback separately rescans
        // the earlier bait in full. Here the packed grid only rejects words absent from the
        // exact delta; reads that could cross the threshold still see the whole current bait.
        let delta = (incremental || stream_meta.as_ref().is_some_and(|m| m.len() > 0))
            .then(|| bait.take_changes_with_large_grid());
        let candidate_bits: Option<std::sync::Arc<Vec<u8>>> = if it > 0
            && replay.as_ref().is_some_and(|r| r.ready && !r.calls.is_empty())
            && !mate_reach
            && exclusions.is_none()
            && admission.is_none()
        {
            // only a pass whose bait did not change skips reads: a changed k-mer can change any
            // read that holds it, and only reading the read tells whether it does
            match delta.as_ref() {
                Some(d) if d.len() == 0 && !always_check.is_empty() => {
                    Some(std::sync::Arc::new(always_check.clone()))
                }
                _ => None,
            }
        } else {
            None
        };
        let keep: Vec<Keep> = (0..n_targets)
            .map(|t| {
                if saturated[t] {
                    Keep::Nothing
                } else if !boot_used[t].is_empty() {
                    if stream_recount_from_cache { Keep::CacheRecount } else { Keep::All }
                } else {
                    Keep::Fresh
                }
            })
            .collect();
        let tandem = gate.as_ref().filter(|_| cfg.params.min_distinct > 0.0).map(|g| TandemCheck {
            gate: g,
            core: tandem_core.clone(),
            admitted: tandem_admit.clone(),
        });
        let mate_depth: Vec<Option<f64>> = (0..n_targets)
            .map(|t| kmer_target_depth[t].filter(|_| !saturated[t]))
            .collect();
        let mates = kmer_table.as_ref().filter(|_| mate_reach).map(|table| MateReach {
            pairs: &mate_pairs,
            table,
            depth: &mate_depth,
            floor: &kmer_floor,
        });
        let pt_targets_mask: u8 = plastid_targets_mask(&bait);
        let scan_guard = crate::metrics::StageGuard::start(format!("pass_{}_scan", it + 1));
        let mut res = scan(
            &cfg.inputs,
            &bait,
            &cfg.params,
            &Writes {
                out_dir: &cfg.out_dir,
                numt_path: &numt_path,
                used: &used,
                keep: incremental.then_some(keep.as_slice()),
                mates: mates.as_ref(),
                pt_targets_mask,
                anchors: anchors.as_ref().filter(|_| growth_guard_active(gate.as_ref())),
            },
            replay.as_mut(),
            stream_meta.as_mut(),
            delta.as_ref(),
            false,
            restore_qualities,
            // only the first pass: without a cache every pass reads the inputs
            if it == 0 { gate_sketch.as_mut() } else { None },
            gpu.as_mut(),
            tandem.as_ref(),
            ScanPolicies {
                admission: admission.as_mut(),
                exclusions: exclusions.as_mut(),
                pass: Some(it + 1),
                candidate_bits,
                use_cached_quals: false,
            },
        )?;
        stages.push(scan_guard.finish());
        if let Some(cache) = replay.as_ref().filter(|r| !r.calls.is_empty()) {
            let lens = cache.read_lengths();
            let bit_bytes = cache.calls.len().div_ceil(8);
            if always_check.is_empty() && lens.len() == cache.calls.len() {
                let mut bits = vec![0u8; bit_bytes];
                for (rid, ((&call, &bound), &len)) in cache
                    .calls
                    .iter()
                    .zip(&cache.cover_bounds)
                    .zip(lens)
                    .enumerate()
                {
                    if call != Call::Other || bound > 0 || len < 1000 {
                        bits[rid >> 3] |= 1 << (rid & 7);
                    }
                }
                always_check = bits;
            } else if always_check.len() == bit_bytes {
                for (rid, (&call, &bound)) in cache
                    .calls
                    .iter()
                    .zip(&cache.cover_bounds)
                    .enumerate()
                {
                    if call != Call::Other || bound > 0 {
                        always_check[rid >> 3] |= 1 << (rid & 7);
                    }
                }
            }
        }

        // Inspect the trial before letting it change depth, seed the frontier, or
        // bootstrap another round. An enlarged bait is not independent evidence.
        let relaxed_prior = relaxed_since.is_some_and(|s| it >= s + RELAXED_FREE_PASSES);
        let guarded = accepted_bait.is_some() && (growth_guard_active(gate.as_ref()) || relaxed_prior);
        if let (Some(prior), Some(anchors), true) = (&result, &anchors, guarded) {
            let rejected: Vec<_> = (0..n_targets).filter_map(|t| {
                let (old, new) = (prior.recruited[t].bases, res.recruited[t].bases);
                // A target at the lowered cover: the pass before this one was already scanned at
                // it, so a pass that more than doubles its bases is the bait growing into the
                // nucleus, not the cover's one-time gain (`RELAXED_MAX_GROWTH`).
                if relaxed_prior && bait.targets[t].min_cover.is_some() && relaxed_overgrown(old, new) {
                    return Some(format!(
                        "{}: rejected pass {}: recruited bases {old} -> {new} exceed {RELAXED_MAX_GROWTH}x a pass at the lowered cover; retained the preceding pass",
                        bait.targets[t].name, it + 1,
                    ));
                }
                if !growth_guard_active(gate.as_ref()) || !excessive_recruit_growth(old, new) {
                    return None;
                }
                let (Some(a), Some(b)) = (
                    observed_anchor_breadth(prior, anchors, t),
                    observed_anchor_breadth(&res, anchors, t),
                ) else {
                    eprintln!("[ovasm] {}: pass {} recruited bases {old} -> {new}; original anchor breadth not observed on every read, growth not judged", bait.targets[t].name, it + 1);
                    return None;
                };
                eprintln!("[ovasm] {}: pass {} recruited bases {old} -> {new}, original anchor breadth {a} -> {b}", bait.targets[t].name, it + 1);
                (!anchor_growth_supports(old, new, a, b)).then(|| format!(
                    "{}: rejected pass {}: recruited bases {old} -> {new} exceed the {}x growth limit without matching original-anchor coverage ({a} -> {b}); retained the preceding pass",
                    bait.targets[t].name, it + 1, MAX_RECRUIT_BASE_GROWTH,
                ))
            }).collect();
            if !rejected.is_empty() {
                warnings.extend(rejected);
                eprintln!("[ovasm] recruit pass {} rejected; restoring previous bait and read assignments", it + 1);
                drop(res);
                let previous = accepted_bait.take().expect("previous pass snapshot");
                bait = previous.bait;
                core_depth = previous.core_depth;
                bait.prepare_lookup();
                let restored_tandem = gate.as_ref().filter(|_| cfg.params.min_distinct > 0.0)
                    .map(|g| TandemCheck { gate: g, core: previous.tandem_core, admitted: previous.tandem_admit });
                if let Some(plan) = &mut exclusions {
                    plan.discard_pass(it + 1);
                }
                let restored = scan(
                    &cfg.inputs, &bait, &cfg.params,
                    &Writes {
                        out_dir: &cfg.out_dir, numt_path: &numt_path, used: &used,
                        keep: None, mates: None, pt_targets_mask,
                        anchors: None,
                    },
                    None, None, None, false, true, None, None, restored_tandem.as_ref(),
                    ScanPolicies { admission: admission.as_mut(), exclusions: exclusions.as_mut(), pass: None, candidate_bits: None, use_cached_quals: false },
                )?;
                anyhow::ensure!(restored.reads == prior.reads && restored.bases == prior.bases
                    && restored.recruited.iter().zip(&prior.recruited).all(|(a, b)| a.reads == b.reads && a.bases == b.bases),
                    "recruitment rollback did not reproduce the preceding pass");
                result = Some(restored);
                stopped.fill(Some("recruit_growth_guard"));
                growth_rollback = true;
                break;
            }
        }

        if crate::recruit::profiling() {
            eprintln!("[ovasm] profile iteration {} pre-scan+scan {:.1}s", it + 1, t0.elapsed().as_secs_f64());
        }
        // this pass turned tandem reads away without a check to judge them by (the first pass,
        // before the depth sketch exists)
        let tandem_unjudged = tandem.is_none() && res.tandem > 0;
        let last = it + 1 == cfg.iterations.max(1);
        if gate.is_none() && wants_gate && (!last || cfg.max_read_depth.is_some()) {
            let gate_guard = crate::metrics::StageGuard::start("depth_gate");
            gate = Some(build_gate(&mut cfg, replay.as_ref(), gate_sketch.take(), &mut warnings)?);
            stages.push(gate_guard.finish());
        }
        // The rollback point exists only where the growth guard can use it.
        accepted_bait = (!last && anchors.is_some() && (growth_guard_active(gate.as_ref()) || relaxed_since.is_some())).then(|| AcceptedBait {
            bait: bait.snapshot(), tandem_core: tandem_core.clone(), tandem_admit: tandem_admit.clone(),
            core_depth: Vec::new(),
        });
        let mut depths = pass_depths(gate.as_ref(), &res);
        // bait k-mers each target's frontier walk added (`kmer_frontier`)
        let mut walked = vec![0usize; n_targets];
        // whose walk this pass had fewer ends than its last one (`runaway_growth`)
        let mut closing = vec![false; n_targets];
        if cfg.kmer_gate && kmer_table.is_none() && !last {
            let kmer_guard = crate::metrics::StageGuard::start("kmer_gate_table");
            let source = match replay.as_ref().filter(|r| r.ready) {
                Some(cache) => cache.sequences(),
                None => read_batches(&cfg.inputs),
            };
            let table = crate::frontier::KmerCounts::from_source(source, KMER_GATE_SLOTS_LOG2, bait.k)?;
            let mut library: Vec<u32> = table.sampled.iter().map(|&km| table.get(km)).collect();
            kmer_nuclear_depth = kmer_library_nuclear_depth(&mut library);
            for t in 0..n_targets {
                let reads = res.all_sample[t].reads();
                kmer_target_depth[t] = kmer_depth(&table, &bait, t, &reads, false);
            }
            let remeasured = resolve_shared_depths(&mut kmer_target_depth, |t| {
                kmer_depth(&table, &bait, t, &res.all_sample[t].reads(), true)
            });
            for t in 0..n_targets {
                kmer_depth_from[t] = kmer_target_depth[t].map(|_| {
                    if remeasured.contains(&t) { "own_bait_kmers" } else { "all_bait_kmers" }.to_string()
                });
            }
            if !remeasured.is_empty() {
                let names: Vec<&str> = remeasured.iter().map(|&t| bait.targets[t].name.as_str()).collect();
                eprintln!("[ovasm] k-mer gate: targets at one depth; {names:?} measured again on k-mers no other target holds");
                warnings.push(format!("k-mer gate: {names:?} stood at another target's depth; measured on their own k-mers"));
            }
            for t in 0..n_targets {
                kmer_floor[t] = kmer_target_depth[t].map(|d| kmer_gate_floor(&mut library, d));
                kmer_present[t] = kmer_target_depth[t].map(|d| {
                    let floor = kmer_floor[t].unwrap_or(KMER_GATE_FLOOR * d);
                    bait.target_kmers(t)
                        .par_iter()
                        .filter(|&&km| {
                            let c = f64::from(table.get(km));
                            c >= floor && c <= KMER_GATE_CEILING * d
                        })
                        .count()
                });
            }
            eprintln!(
                "[ovasm] k-mer gate: {} k-mers of {} reads counted in {:.0}s; target depths {:?}, floors {:?}, bait k-mers at depth {:?}",
                bait.k,
                table.reads,
                table.seconds,
                kmer_target_depth,
                kmer_floor.iter().map(|f| f.map(|x| x.round())).collect::<Vec<_>>(),
                kmer_present
            );
            kmer_table = Some(table);
            stages.push(kmer_guard.finish());
        }
        let ext_guard = crate::metrics::StageGuard::start(format!("pass_{}_extend", it + 1));
        // Every pass, not the first alone: from the second on the bait holds the individual's own
        // sequence, the walks rejoin it (`JOIN_RUN`) and their bridges are kept. On the seeds
        // alone, WL354's plastid walks crossed none of its breaks: a relative's seeds differ every
        // few dozen bases, and recruitment crept a few bases a pass over a 2 bp indel (512 reads
        // 20 bp before it, 39 at it, none across) until it counted as saturated.
        if let Some(table) = kmer_table.as_ref().filter(|_| !last) {
            for t in 0..n_targets {
                // Whole-library counts do not preserve the source of a word.
                // Keep depth estimation, but no autonomous walk for a target
                // whose new bait must respect per-original exclusions.
                if exclusions.as_ref().is_some_and(|plan| plan.protects(t)) {
                    continue;
                }
                let Some(d) = kmer_target_depth[t].filter(|_| !saturated[t]) else {
                    continue;
                };
                let max_ends = walk_ends[t].map_or(usize::MAX, |e| (e as f64 * KMER_FRONTIER_MAX_END_GROWTH) as usize);
                let (ext, n) = kmer_frontier(table, &mut bait, t, d, kmer_floor[t], max_ends);
                walked[t] = n;
                if ext.over_max_ends {
                    // the walk goes on from the ends nearest the target's depth, at most as many
                    // as before (`walk_ends` stays), and the reads' extension is bounded from now on
                    let first = !walk_stopped[t];
                    walk_stopped[t] = true;
                    let w = format!(
                        "{}: the k-mer frontier walk at pass {} had {} ends, more than {}x the {} it last walked (the bait was growing into nuclear repeats): it walked the {} nearest its depth and held back {}{}",
                        bait.targets[t].name,
                        it + 1,
                        ext.ends + ext.ends_held,
                        KMER_FRONTIER_MAX_END_GROWTH,
                        walk_ends[t].unwrap_or(0),
                        ext.ends,
                        ext.ends_held,
                        if first { "; its extension from reads is bounded from now on" } else { "" }
                    );
                    eprintln!("[ovasm] warning: {w}");
                    warnings.push(w);
                } else if ext.skipped.is_none() {
                    closing[t] = walk_ends[t].is_some_and(|e| ext.ends < e);
                    walk_ends[t] = Some(ext.ends);
                    if n_targets == 1 && ext.ends > 0 {
                        let (bridge, n) = shallow_bridges(table, &mut bait, t, d, max_ends);
                        if n > 0 {
                            walked[t] += n;
                            eprintln!(
                                "[ovasm] k-mer frontier {} pass {}: shallow bridges (floor {:.0}): {} ends, {} rejoined, {} new {}-mers ({} bp)",
                                bait.targets[t].name,
                                it + 1,
                                bridge.floor,
                                bridge.ends,
                                bridge.joins,
                                bridge.new_kmers,
                                bait.k,
                                bridge.unitig_bases
                            );
                        }
                    }
                    let nuclear = gate.as_ref().map_or(0.0, |g| f64::from(g.nuclear_peak_depth)).max(kmer_nuclear_depth);
                    if n_targets >= 2 && bait.targets[t].name == "plastid" && d >= PLASTID_BRIDGE_MIN_DEPTH && nuclear > 0.0 && d >= PLASTID_BRIDGE_NUC_FOLD * nuclear {
                        walked[t] += run_plastid_shallow_bridges(table, &mut bait, t, d, nuclear, it);
                    }
                }
                eprintln!(
                    "[ovasm] k-mer frontier {} pass {}: depth {d:.0}, {} ends, {} extended, {} new {}-mers in {} pieces ({} bp){}{}",
                    bait.targets[t].name,
                    it + 1,
                    ext.ends,
                    ext.ends_extended,
                    ext.new_kmers,
                    bait.k,
                    ext.unitigs,
                    ext.unitig_bases,
                    if ext.budget_reached { " (budget reached)" } else { "" },
                    ext.skipped.map(|s| format!(" (skipped: {s})")).unwrap_or_default()
                );
                kmer_walks[t].push(ext);
            }
        }
        for t in 0..n_targets {
            if core_depth[t].is_none() && depths.measured[t] >= CORE_MIN_READS {
                core_depth[t] = bounded_read_depth(depths.read[t], core_cap[t]);
            }
            if core_depth[t].is_some() {
                tandem_core[t] = core_depth[t];
            }
            let edge = edge_min_count_at(&cfg, core_depth[t], bait.cover_of(t, cfg.params.min_cover));
            if edge < cfg.extend_min_count && !edge_lowered[t] {
                edge_lowered[t] = true;
                eprintln!(
                    "[ovasm] {}: edge support {edge} (of {}) from pass {}: core depth {:.0}x gives fewer than {EDGE_READS_FOR_THREE} reads past an edge",
                    bait.targets[t].name, cfg.extend_min_count, it + 1, core_depth[t].unwrap_or(0.0)
                );
            }
        }
        // A target whose reads past an edge are too few for two of them to be there at four edges
        // in five (`EDGE_READS_FOR_TWO`), in a library read to the nucleus's floor: the bait
        // stops at its islands, since a read joins only when the bait holds `min_cover` of it.
        // From the next pass a read joins at `SHALLOW_MIN_COVER`, all reads judged again.
        let shallow = shallow_cover_targets(
            last || relax_pending.is_some() || relaxed_since.is_some(),
            cfg.auto_shallow_edge_support,
            cfg.params.min_cover,
            gate.as_ref().map(|g| g.report.nuclear_source),
            &saturated,
            &core_depth,
        );
        if !shallow.is_empty() {
            let names: Vec<String> = shallow.iter().map(|&t| format!("{} {:.0}x", bait.targets[t].name, core_depth[t].unwrap_or(0.0))).collect();
            eprintln!(
                "[ovasm] recruit: {} too shallow for two reads past an edge at min cover {}: its reads join at {SHALLOW_MIN_COVER} from pass {}",
                names.join(", "), cfg.params.min_cover, it + 2
            );
            relax_pending = Some(shallow);
        }
        if let Some(stable) = &mut accepted_bait {
            stable.core_depth.clone_from(&core_depth);
        }
        if let Some(g) = gate.as_ref().filter(|g| g.report.single_copy_peak_depth.is_some()) {
            eprintln!("[ovasm] recruit depth pass {}: read_peak={}x kmer_peak={}x low_peak={:?} ratio/fitted={:?} global={:.1}x target={:?} core={:?} measured={:?} near={:?} collapsed_upper={:.1}x separated={:?} extension={:?} anchored_extension={:?} core_floor={:?} high_copy_ceiling={:?}",
                it + 1, g.nuclear_peak_depth, g.report.kmer_peak_depth,
                g.report.single_copy_peak_depth, g.copy_ratio(), g.organelle_min_depth,
                depths.read, core_depth, depths.measured,
                core_depth.iter().map(|c| c.map(|d| EXTEND_NEAR_CORE * d)).collect::<Vec<_>>(),
                g.collapsed_band_upper(),
                core_depth.iter().map(|c| c.is_some_and(|d| g.single_copy_for_extension(EXTEND_NEAR_CORE * d).is_some())).collect::<Vec<_>>(),
                core_depth.iter().map(|&c| cfg.extend_gate.then(|| extension_deep(g, c))).collect::<Vec<_>>(),
                core_depth.iter().map(|&c| cfg.extend_gate.then(|| anchored_extension_deep(g, c)).flatten()).collect::<Vec<_>>(),
                core_depth.iter().map(|c| c.map(|d| EXTEND_CORE_FLOOR * d)).collect::<Vec<_>>(),
                core_depth.iter().map(|c| c.map(|d| HIGH_COPY_FOLD * d)).collect::<Vec<_>>());
        }
        if cfg.extend_gate && !last {
            for t in 0..n_targets {
                let Some((size, cap)) =
                    over_size_cap(&bait.targets[t].name, depths.implied_size[t])
                else {
                    continue;
                };
                if saturated[t] {
                    continue;
                }
                saturated[t] = true;
                stopped[t] = Some("size_cap");
                warnings.push(format!(
                    "{}: after pass {} its {} reads ({:.1} Mb at {:.0}x) stand for {:.1} Mb, more \
                     than any {} ({:.1} Mb); extension stopped there",
                    bait.targets[t].name,
                    it + 1,
                    res.recruited[t].reads,
                    res.recruited[t].bases as f64 / 1e6,
                    depths.read[t].unwrap_or(0.0),
                    size as f64 / 1e6,
                    bait.targets[t].name,
                    cap as f64 / 1e6
                ));
            }
        }
        let mut added = walked.clone();
        let mut extended_from = vec![0u64; n_targets];
        let mut mate_reads = vec![0u64; n_targets];
        let mut gated_out = vec![0u64; n_targets];
        let mut shallow_out = vec![0u64; n_targets];
        let mut deep_out = vec![0u64; n_targets];
        let mut frontier_reads = vec![0u64; n_targets];
        let mut frontier_steps = vec![0u64; n_targets];
        let mut new_part = vec![0u64; n_targets];
        if !last {
            for t in 0..n_targets {
                if saturated[t] {
                    continue;
                }
                // A bootstrapped target counts all its reads every pass: it grows from scattered
                // genes at mitochondrial depth, where a pass adds a handful of reads, too few for
                // a k-mer to reach `extend_min_count` among them alone (Alisma, ~14x: the bait
                // stalled at 258 of 316 reads, 55 of the rest partial candidates at its edges).
                // For the same reason it grows by a few percent a pass for many passes, so it
                // ends when its bait stops growing, not by `saturation`.
                let recount = !boot_used[t].is_empty();
                let now = res.recruited[t].reads;
                // A frontier walk that stopped (`KMER_FRONTIER_MAX_END_GROWTH`) says the walk would
                // follow nuclear repeats, not that the reads' own edges are nuclear: those still
                // close the target's gaps pass by pass. Rice SAMEA115396710's mitochondrion (150 bp
                // reads), its walk stopped at pass 4 and its reads settled by `saturation` at pass
                // 12, missed 20.6 kb of its 356 kb in 31 gaps of 0.3-3 kb that passes up to 20
                // fill (11x of recruited reads over them, against 192x).
                let reads_settled =
                    settled(now, previous[t], last_growth[t], cfg.saturation, cfg.extend_gate);
                // With the depth sketch, the genome the reads stand for must have settled too: a
                // target that took in many deep reads grows by a small share of its reads while
                // its genome still grows (Medicago polymorpha's mitochondrion: 31,212 reads at
                // ~6,500x in its second pass; at its sixth, +1,755 reads, 3.6%, its genome 131 to
                // 169 kb, and 61 kb of it never recruited), and by less than a read length
                // (`genome_settled`).
                let size = depths.implied_size[t].filter(|_| cfg.extend_gate);
                let read_len = res.recruited[t].bases / res.recruited[t].reads.max(1);
                let size_settled = size.map_or(true, |s| {
                    let (before, grew) = (previous_size[t], last_size_growth[t]);
                    genome_settled(s, before, grew, cfg.saturation, read_len)
                });
                // Short-read k-mer-gated extension can still discover new sequence even when
                // its read count grows by a small fraction of a deep target. Do not stop
                // before processing those fresh reads while the previous bait was growing.
                // The independent bait-growth guard and iteration limit still apply.
                let prior_bait_gain = iterations.last().map(|s: &IterationStats| s.bait_kmers_added[t]);
                let fresh_edge_pending = cfg.extend_gate
                    && !cfg.kmer_gate
                    && bait.targets.len() > 1
                    && prior_bait_gain.is_some_and(|g| g > 0)
                    && res.trans_mtpt_fresh[t] > 0;
                if !fresh_edge_pending && can_stop_after_read_saturation(recount, reads_settled, size_settled,
                    cfg.kmer_gate, prior_bait_gain) {
                    saturated[t] = true;
                    stopped[t] = Some("saturated");
                }
                if !saturated[t] && stopped_walk_overgrown(walk_stopped[t], previous[t], now) {
                    saturated[t] = true;
                    stopped[t] = Some("growing");
                    let w = format!(
                        "{}: extension stopped at pass {}: its frontier walk had more ends than it takes and its reads grew from {} to {}, more than {}x",
                        bait.targets[t].name,
                        it + 1,
                        previous[t],
                        now,
                        STOPPED_WALK_MAX_READ_GROWTH
                    );
                    eprintln!("[ovasm] warning: {w}");
                    warnings.push(w);
                }
                last_growth[t] = now.saturating_sub(previous[t]);
                previous[t] = now;
                if let Some(s) = size {
                    last_size_growth[t] = s.saturating_sub(previous_size[t]);
                    previous_size[t] = s;
                }
                if saturated[t] {
                    continue;
                }
                // New reads of this pass, from its file: their depth sets the subsample
                // fraction (at most `extend_depth`). The genome size is the one the target's reads
                // stand for when the depth sketch gives it, else the seed length: a multi-species
                // library's summed length (6.4 Mb of plastids) is no genome size, and the
                // Medicago polymorpha plastid (~10,000x) extended from 128,386 reads.
                let path = pass_path(&cfg.out_dir, &bait.targets[t].name);
                let considered = if recount {
                    &res.recruited[t]
                } else {
                    &res.fresh[t]
                };
                let genome = depths.implied_size[t]
                    .filter(|_| cfg.extend_gate)
                    .unwrap_or(bait.targets[t].seed_length)
                    .max(1) as f64;
                let fraction = extension_fraction(
                    considered.reads,
                    considered.bases,
                    genome,
                    cfg.extend_depth,
                );
                let extend_gate = gate.as_ref().filter(|_| cfg.extend_gate);
                let band = mito_band(&bait.targets[t].name);
                let floor = band.map(|d| d.low).or_else(|| core_depth[t].map(|c| EXTEND_CORE_FLOOR * c));
                let ceiling = band.map(|d| d.high).or_else(|| core_depth[t].map(|c| HIGH_COPY_FOLD * c));
                let bounds = (floor, ceiling);
                let strip_others = strippable_others(&bait, t, &core_depth);
                let anchored = extend_gate.filter(|_| band.is_none())
                    .and_then(|g| anchors.as_ref().zip(anchored_extension_deep(g, core_depth[t])));
                let gate_depth = extend_gate.map(|g| band.map_or_else(|| extension_deep(g, core_depth[t]), |d| d.low));
                let (mut fresh, mut picked) = (Vec::new(), Vec::<Vec<u8>>::new());
                // Each read's call (`ExtensionCall`) is a pure function of the read and this
                // pass's bait, gate and k-mer table, so a chunk of reads is called on the thread
                // pool; the calls are then taken in file order, as one read at a time before.
                let kmer_gauge = kmer_table.as_ref().zip(kmer_target_depth[t]);
                let kmer_anchored = cfg.growth_bound.is_some() && it > 0;
                let depth_gauge = extend_gate.zip(gate_depth);
                let (used_t, kmer_floor_t, bait_r) = (&used[t], kmer_floor[t], &bait);
                let call = |r: &Rec| -> ExtensionCall {
                    if !recount && used_t.contains(&name_key(&r.id)) {
                        return ExtensionCall::Used;
                    }
                    if fraction < 1.0 && unit_hash(&r.id, EXTEND_SALT) >= fraction {
                        return ExtensionCall::Subsampled;
                    }
                    if let Some((table, d)) = kmer_gauge {
                        if !kmer_extends(table, bait_r, t, &r.seq, d, kmer_floor_t.unwrap_or(KMER_GATE_FLOOR * d), kmer_anchored) {
                            return ExtensionCall::KmerGated;
                        }
                    }
                    match depth_gauge {
                        None => ExtensionCall::Ungauged,
                        Some((g, deep)) => {
                            let (verdict, by_new) =
                                extends_with_anchor(g, bait_r, t, &r.seq, deep, bounds, strip_others, anchored);
                            ExtensionCall::Gauged(verdict, by_new)
                        }
                    }
                };
                let mut take = |chunk: &mut Vec<Rec>| {
                    let calls: Vec<ExtensionCall> = chunk.par_iter().map(&call).collect();
                    for (r, c) in chunk.drain(..).zip(calls) {
                        if matches!(c, ExtensionCall::Used) {
                            continue;
                        }
                        let key = name_key(&r.id);
                        fresh.push(key);
                        if mate_reach {
                            mate_pairs[t].insert(pair_key(&r.id));
                        }
                        match c {
                            ExtensionCall::Used => unreachable!(),
                            ExtensionCall::Subsampled => {
                                extension_subsampled[t] = true;
                                if let Some(audit) = &mut frontier_audit {
                                    audit.record(t, it + 1, FrontierReason::ExtensionSubsampled, key, &r);
                                }
                            }
                            ExtensionCall::KmerGated => {
                                gated_out[t] += 1;
                                if (!frontier_withheld[t] || frontier_audit.is_some())
                                    && has_unbaited_kmer(&bait, t, &r.seq)
                                {
                                    frontier_withheld[t] = true;
                                    if let Some(audit) = &mut frontier_audit {
                                        audit.record(t, it + 1, FrontierReason::KmerDepthGate, key, &r);
                                    }
                                }
                            }
                            ExtensionCall::Ungauged => picked.push(r.seq),
                            ExtensionCall::Gauged(verdict, by_new) => {
                                if let Some(reason) = frontier_reason(verdict) {
                                    if (!frontier_withheld[t] || frontier_audit.is_some())
                                        && has_unbaited_kmer(&bait, t, &r.seq)
                                    {
                                        frontier_withheld[t] = true;
                                        if let Some(audit) = &mut frontier_audit {
                                            audit.record(t, it + 1, reason, key, &r);
                                        }
                                    }
                                }
                                match (verdict, by_new) {
                                    (Gauge::Extends, by_new) => {
                                        new_part[t] += u64::from(by_new);
                                        picked.push(r.seq);
                                    }
                                    (Gauge::Shallow, _) => shallow_out[t] += 1,
                                    (Gauge::Deep, _) => deep_out[t] += 1,
                                    (Gauge::Gated, _) => gated_out[t] += 1,
                                }
                            }
                        }
                    }
                };
                let mut chunk = Vec::with_capacity(EXTENSION_CHUNK);
                let mut skipped_subsample_keys: Vec<u64> = Vec::new();
                let mut skipped_subsample_any = false;
                if recount && stream_recount_from_cache {
                    let cache = replay.as_ref().expect("incremental cache");
                    let target_bit = 1u8 << t;
                    // the target's reads as the last pass called them, and no other read of the
                    // cache: its read set is taken from the calls, not collected again
                    let wanted = cache.select_calls(|call, _| {
                        matches!(call, Call::Organelle(mask) | Call::TandemArray(mask) if mask & target_bit != 0)
                    });
                    let (rx, reader) = cache.batches_lazy_selected(wanted);
                    for batch in rx {
                        for (_, mut entry) in batch.items {
                            if fraction < 1.0 && unit_hash(&entry.rec.id, EXTEND_SALT) >= fraction {
                                skipped_subsample_keys.push(name_key(&entry.rec.id));
                                skipped_subsample_any = true;
                                continue;
                            }
                            entry.ensure_seq();
                            chunk.push(entry.rec);
                            if chunk.len() == EXTENSION_CHUNK {
                                take(&mut chunk);
                            }
                        }
                    }
                    reader.join().expect("cache reader panicked")?;
                } else {
                    for_each_rec(&path, |r| {
                        chunk.push(r);
                        if chunk.len() == EXTENSION_CHUNK {
                            take(&mut chunk);
                        }
                    })?;
                }
                take(&mut chunk);
                drop(take);
                if skipped_subsample_any {
                    extension_subsampled[t] = true;
                }
                fresh.extend(skipped_subsample_keys);
                extended_from[t] = picked.len() as u64;
                let pt_guard = pt_kmer_guard(&bait, t, &core_depth);
                let run_guard = cfg.bait_growth_guard
                    || (kmer_target_depth[t].is_some() && kmer_table.is_some())
                    || (extend_gate.is_some() && shallow_leftover_depth[t].is_some());
                if run_guard || pt_guard.is_some() {
                    let reads: Vec<&[u8]> = picked.iter().map(Vec::as_slice).collect();
                    let mut new = bait.new_from_reads(t, reads.iter().copied(), edge_min_count_at(&cfg, core_depth[t], bait.cover_of(t, cfg.params.min_cover)));
                    if let (Some(g), Some(d)) = (extend_gate, shallow_leftover_depth[t]) {
                        new.extend(shallow_edge_kmers(&bait, t, &reads, g, d,
                            bait.cover_of(t, cfg.params.min_cover), cfg.extend_min_count));
                        new.sort_unstable();
                        new.dedup();
                    }
                    if let Some(pt_mask) = pt_guard {
                        let min_bridge = mtpt_bridge_min_count(reads.len(), core_depth[t], cfg.extend_depth, cfg.extend_min_count);
                        let at_mt_depth = gate.as_ref().zip(mt_depth_band(&core_depth, t, pt_mask))
                            .map(|(g, band)| (g, band, cfg.extend_min_count));
                        filter_pt_owned_kmers(&bait, t, &cfg.params, pt_mask, &reads, Some(min_bridge), Some(cfg.extend_min_count), at_mt_depth, &mut new);
                    }
                    if run_guard {
                        let before = new.len();
                        keep_at_target_depth(kmer_table.as_ref(), kmer_target_depth[t], kmer_floor[t], &mut new);
                        // With its walk stopped for good, the reads' new k-mers join only in pieces
                        // that leave the bait with no more ends, as the mates' do (`MateReach`): the
                        // walk stopped because its ends multiplied, and pieces that open more are the
                        // repeat families it stopped at.
                        if walk_stopped[t] {
                            if let (Some(table), Some(d)) = (kmer_table.as_ref(), kmer_target_depth[t]) {
                                let p = walk_params(d, kmer_floor[t], usize::MAX);
                                let mut known = bait.target_kmers(t);
                                new = crate::frontier::keep_closing_pieces(table, &mut known, &new, d, &p).0;
                            }
                        }
                        frontier_withheld[t] |= new.len() < before;
                        let last = iterations.last().map(|s: &IterationStats| s.bait_kmers_added[t]);
                        let previous = previous_gain(last, kmer_present[t]);
                        let gain = reads_gain(added[t], walked[t], new.len());
                        if runaway_growth(previous, gain, bait.target_kmer_count(t), closing[t]) {
                            saturated[t] = true;
                            stopped[t] = Some("growing");
                            let than = if last.is_some() { "the previous gain" } else { "the bait's k-mers at its depth" };
                            let w = format!(
                                "{}: extension stopped at pass {}: bait gain {} from reads exceeds 1.5 times {than} {:?}; rapid bait growth, sequence source unresolved",
                                bait.targets[t].name, it + 1, gain, previous
                            );
                            eprintln!("[ovasm] warning: {w}");
                            warnings.push(w);
                            continue;
                        }
                    }
                    added[t] += bait.add_kmers(t, &new);
                } else {
                    added[t] += bait.extend_from_reads(
                        t,
                        picked.iter().map(Vec::as_slice),
                        edge_min_count_at(&cfg, core_depth[t], bait.cover_of(t, cfg.params.min_cover)),
                    );
                }
                // The mates the k-mer gate took in this pass's scan (`MateReach`), step by step
                // from the bait's edges: a mate that shares `MATE_MIN_SHARED` k-mers with the bait
                // extends it without a gap, and the next step's mates reach past those, up to an
                // insert length a pass. A mate further out waits for a later step or pass. Taken
                // at once, the mates laid islands past the edges, two ends each, and the k-mer
                // frontier walk stopped for good (`KMER_FRONTIER_MAX_END_GROWTH`; Nipponbare at
                // 25%: 2,257 ends to 3,033 at pass 3). Only while the pass's own extension, from
                // reads and the frontier walk, still added to the target: its edges are still
                // moving. Past that, the mates the bait does not cover are not past an edge but
                // beside a closed molecule, at the nuclear insertions and chimeric pairs of its
                // reads; the Nipponbare plastid, a closed circle after four passes, kept taking
                // mates of high-copy nuclear sequence at its depth and 760,000 more reads.
                //
                // A step's new k-mers join in pieces, each only when it leaves the bait with no
                // more ends (`frontier::keep_closing_pieces`): a mate past an edge closes that end
                // and opens one at its own tip, and one that bridges a gap closes two, while mates
                // whose new k-mers sit in a nuclear repeat family at the target's depth (rDNA,
                // satellites) open its branches. Judged as a whole, every step of the whole
                // Nipponbare library opened more ends than it closed (1,754 to 2,527) and no mate
                // joined. Without it the mates of a closed plastid took such families
                // at its depth, its ends grew tenfold the next pass (ZM4 256 to 3,878, JN-L 1,075
                // to 3,481, Nipponbare 134 to 2,608), the walk stopped and its reads went from
                // 7.3 to 21 million (ZM4); the mitochondrion's walk stopped a pass early
                // (ZM4 2,184 to 3,402) and its reads went on growing past twenty passes.
                //
                // Mates follow the edges and do not lead them: they wait on a target whose
                // frontier walk stopped as its ends grew (`KMER_FRONTIER_MAX_END_GROWTH`), the
                // bait already reaching into the nucleus, and stop for good at a step that would
                // bring them past what the pass's own extension added. Pieces that close their
                // ends still lay a nuclear family down unit by unit (a tandem repeat closes on
                // itself): JN-L's mitochondrion, its walk stopped at pass 2, took 10-20,000 k-mers
                // a pass from mates and grew to 4.1 million reads by pass 9 (2.8 million without
                // them); its plastid's mates added 2,820 k-mers to the 86 of its own reads at
                // pass 3, and it grew from 17 to 24 million reads.
                if mate_reach && !saturated[t] && !mates_stopped[t] && !walk_stopped[t] && added[t] > 0 {
                    let own = added[t];
                    let cap = mate_cap(own);
                    let mut from_mates = 0usize;
                    let bit = 1u8 << t;
                    let ends_band = kmer_table.as_ref().zip(kmer_target_depth[t]).map(|(table, d)| (table, d, walk_params(d, kmer_floor[t], usize::MAX)));
                    let mut known = if ends_band.is_some() { bait.target_kmers(t) } else { FxHashSet::default() };
                    let ends_before = ends_band.as_ref().and_then(|(table, d, p)| crate::frontier::count_ends(table, &known, *d, p));
                    let (mut withheld, mut withheld_pieces) = (0usize, 0usize);
                    let mut pending: Vec<&[u8]> = res.mates[t]
                        .reads()
                        .into_iter()
                        .filter(|s| fraction >= 1.0 || unit_hash(s, EXTEND_SALT) < fraction)
                        .collect();
                    let mut steps: Vec<(usize, usize, usize)> = Vec::new();
                    let offered = pending.len();
                    for _ in 0..MATE_STEPS {
                        bait.prepare_lookup();
                        let (ready, rest): (Vec<&[u8]>, Vec<&[u8]>) = pending.into_par_iter().partition(|s| {
                            CanonicalKmers::new(s, bait.k).filter(|&(_, km)| bait.get(km) & bit != 0).nth(MATE_MIN_SHARED - 1).is_some()
                        });
                        pending = rest;
                        if ready.is_empty() {
                            break;
                        }
                        let mut new = bait.new_from_reads(t, ready.iter().copied(), edge_min_count_at(&cfg, core_depth[t], bait.cover_of(t, cfg.params.min_cover)));
                        keep_at_target_depth(kmer_table.as_ref(), kmer_target_depth[t], kmer_floor[t], &mut new);
                        if let Some((table, d, p)) = &ends_band {
                            let (kept, n, pieces) = crate::frontier::keep_closing_pieces(table, &mut known, &new, *d, p);
                            withheld += n;
                            withheld_pieces += pieces;
                            new = kept;
                        }
                        let previous = iterations.last().map(|s: &IterationStats| s.bait_kmers_added[t]);
                        // Mates past what the reads and the walk give stop for good, and the
                        // target goes on as it would without them: stopping the target itself
                        // left the whole Nipponbare library's mitochondrion at pass 4, where at a
                        // quarter of it the reads went on to pass 7.
                        let gain = reads_gain(added[t], walked[t], new.len());
                        if runaway_growth(previous, gain, bait.target_kmer_count(t), closing[t]) {
                            mates_stopped[t] = true;
                            let w = format!(
                                "{}: extension from read pairs stopped at pass {}: bait gain {} from reads exceeds 1.5 times the previous gain {:?}; rapid bait growth, sequence source unresolved; extension from reads goes on",
                                bait.targets[t].name, it + 1, gain, previous
                            );
                            eprintln!("[ovasm] warning: {w}");
                            warnings.push(w);
                            break;
                        }
                        if from_mates + new.len() > cap {
                            mates_stopped[t] = true;
                            let w = format!(
                                "{}: extension from read pairs stopped at pass {}: they would add {} k-mers to the {} of the pass's own extension; extension from reads goes on",
                                bait.targets[t].name, it + 1, from_mates + new.len(), own
                            );
                            eprintln!("[ovasm] warning: {w}");
                            warnings.push(w);
                            break;
                        }
                        let more = bait.add_kmers(t, &new);
                        from_mates += more;
                        steps.push((ready.len(), new.len(), more));
                        mate_reads[t] += ready.len() as u64;
                        added[t] += more;
                        if more == 0 {
                            break;
                        }
                    }
                    eprintln!(
                        "[ovasm] mates {} pass {}: {} taken by the gate, steps (ready, new, added) {:?}, ends {:?} to {:?}, {} k-mers in {} pieces withheld",
                        bait.targets[t].name,
                        it + 1,
                        offered,
                        steps,
                        ends_before,
                        ends_band.as_ref().and_then(|(table, d, p)| crate::frontier::count_ends(table, &known, *d, p)),
                        withheld,
                        withheld_pieces
                    );
                }
                if !frontier_withheld[t] {
                    frontier_withheld[t] = picked.iter().any(|seq| has_unbaited_kmer(&bait, t, seq));
                }
                if let Some(audit) = &mut frontier_audit {
                    let records = picked.iter().filter(|seq| has_unbaited_kmer(&bait, t, seq)).count();
                    audit.count(t, FrontierReason::UnbaitedAfterCommit, false, records as u64);
                }
                used[t].extend(fresh);
                // Within-pass extension from the partial reads at its edges (`FRONTIER_STEPS`),
                // gated as extension is.
                let Some(g) = extend_gate.filter(|_| added[t] > 0 || (pt_guard.is_some() && !res.frontier[t].reads().is_empty())) else {
                    continue;
                };
                let deep = gate_depth.expect("extension depth");
                let mut pending = res.frontier[t].reads();
                for _ in 0..FRONTIER_STEPS {
                    bait.prepare_lookup();
                    let covered: Vec<bool> = pending
                        .par_iter()
                        .map(|s| {
                            matches!(classify(s, &bait, &cfg.params).0,
                                Call::Organelle(mask) if mask & (1 << t) != 0)
                        })
                        .collect();
                    let (mut ready, mut rest) = (Vec::new(), Vec::new());
                    for (s, c) in pending.into_iter().zip(covered) {
                        if c {
                            ready.push(s);
                        } else {
                            rest.push(s);
                        }
                    }
                    if let Some(pt_mask) = pt_guard {
                        let mut trans_cands = Vec::new();
                        let mut non_trans = Vec::new();
                        for s in rest {
                            if is_clean_trans_mtpt_candidate(s, &bait, t, pt_mask, &cfg.params) {
                                trans_cands.push(s);
                            } else {
                                non_trans.push(s);
                            }
                        }
                        if !trans_cands.is_empty() {
                            let min_bridge = mtpt_bridge_min_count(
                                ready.len() + trans_cands.len(),
                                core_depth[t],
                                cfg.extend_depth,
                                cfg.extend_min_count,
                            );
                            let ok = concordant_mtpt_junction_mask(
                                &bait,
                                t,
                                &cfg.params,
                                pt_mask,
                                &trans_cands,
                                min_bridge,
                            );
                            for (s, pass) in trans_cands.into_iter().zip(ok) {
                                if pass {
                                    ready.push(s);
                                } else {
                                    non_trans.push(s);
                                }
                            }
                        }
                        rest = non_trans;
                    }
                    pending = rest;
                    let judged: Vec<(&[u8], Gauge, bool)> = ready
                        .into_par_iter()
                        .map(|s| {
                            let (verdict, by_new) = extends_with_anchor(g, &bait, t, s, deep, bounds, strip_others, anchored);
                            (s, verdict, by_new)
                        })
                        .collect();
                    let mut picked = Vec::new();
                    for (seq, verdict, by_new) in judged {
                        if verdict == Gauge::Extends {
                            new_part[t] += u64::from(by_new);
                            picked.push(seq);
                        } else if (!frontier_withheld[t] || frontier_audit.is_some())
                            && has_unbaited_kmer(&bait, t, seq)
                        {
                            frontier_withheld[t] = true;
                            if let (Some(audit), Some(reason)) = (&mut frontier_audit, frontier_reason(verdict)) {
                                audit.count(t, reason, true, 1);
                            }
                        }
                    }
                    if picked.is_empty() {
                        break;
                    }
                    frontier_reads[t] += picked.len() as u64;
                    frontier_steps[t] += 1;
                    let run_frontier_guard = cfg.bait_growth_guard
                        || (kmer_target_depth[t].is_some() && kmer_table.is_some())
                        || shallow_leftover_depth[t].is_some();
                    let more = if run_frontier_guard || pt_guard.is_some() {
                        let mut new = bait.new_from_reads(t, picked.iter().copied(), edge_min_count_at(&cfg, core_depth[t], bait.cover_of(t, cfg.params.min_cover)));
                        if let Some(d) = shallow_leftover_depth[t] {
                            new.extend(shallow_edge_kmers(&bait, t, &picked, g, d,
                                bait.cover_of(t, cfg.params.min_cover), cfg.extend_min_count));
                            new.sort_unstable();
                            new.dedup();
                        }
                        if let Some(pt_mask) = pt_guard {
                            let min_bridge = mtpt_bridge_min_count(picked.len(), core_depth[t], cfg.extend_depth, cfg.extend_min_count);
                            let at_mt_depth = mt_depth_band(&core_depth, t, pt_mask).map(|band| (g, band, cfg.extend_min_count));
                            filter_pt_owned_kmers(&bait, t, &cfg.params, pt_mask, &picked, Some(min_bridge), Some(cfg.extend_min_count), at_mt_depth, &mut new);
                        }
                        if run_frontier_guard {
                            keep_at_target_depth(kmer_table.as_ref(), kmer_target_depth[t], kmer_floor[t], &mut new);
                            let previous = previous_gain(
                                iterations.last().map(|s: &IterationStats| s.bait_kmers_added[t]),
                                kmer_present[t],
                            );
                            let gain = reads_gain(added[t], walked[t], new.len());
                            if runaway_bait_gain(previous, gain, bait.target_kmer_count(t)) {
                                saturated[t] = true;
                                stopped[t] = Some("growing");
                                let w = format!("{}: frontier extension stopped at pass {}: cumulative bait gain {} from reads; rapid bait growth, sequence source unresolved", bait.targets[t].name, it + 1, gain);
                                eprintln!("[ovasm] warning: {w}");
                                warnings.push(w);
                                break;
                            }
                        }
                        bait.add_kmers(t, &new)
                    } else {
                        bait.extend_from_reads(t, picked.iter().copied(), edge_min_count_at(&cfg, core_depth[t], bait.cover_of(t, cfg.params.min_cover)))
                    };
                    if !frontier_withheld[t] {
                        frontier_withheld[t] = picked.iter().any(|seq| has_unbaited_kmer(&bait, t, seq));
                    }
                    if let Some(audit) = &mut frontier_audit {
                        let records = picked.iter().filter(|seq| has_unbaited_kmer(&bait, t, seq)).count();
                        audit.count(t, FrontierReason::UnbaitedAfterCommit, true, records as u64);
                    }
                    added[t] += more;
                    if more == 0 {
                        break;
                    }
                }
            }
        }
        let mut bootstrapped = vec![0u64; n_targets];
        if cfg.bootstrap && !last && plant_mitochondrial_band.is_none() {
            for t in 0..n_targets {
                // complete: saturated, or its bait gained nothing from this pass
                let others_complete = (0..n_targets)
                    .filter(|&u| u != t)
                    .all(|u| saturated[u] || added[u] == 0);
                if bait.targets[t].from_reads
                    || added[t] > 0
                    || !others_complete
                    || (!boot_used[t].is_empty()
                        && !(cfg.auto_shallow_edge_support && (1..3).contains(&leftover_rounds[t])
                            && res.recruited[t].reads > leftover_boot_reads[t]))
                    || matches!(stopped[t], Some("size_cap" | "growing" | "bootstrap_limit"))
                {
                    continue;
                }
                if gate.is_none() {
                    gate = Some(build_gate(&mut cfg, replay.as_ref(), gate_sketch.take(), &mut warnings)?);
                    depths = pass_depths(gate.as_ref(), &res);
                }
                let g = gate.as_ref().expect("built above");
                let ref_depth = bounded_read_depth(depths.read[t], core_depth[t]);
                let floor = if depths.measured[t] >= BOOTSTRAP_DEPTH_MIN_READS {
                    BOOTSTRAP_DEPTH_FLOOR * ref_depth.unwrap_or(0.0)
                } else {
                    0.0
                };
                let pick_bootstrap = |deep_opt: Option<f64>| {
                    if incremental {
                        bootstrap_candidates_from_cache(
                            replay.as_ref().expect("a replayed pass"),
                            floor, t, &bait, &cfg.params, g, &boot_used[t], deep_opt, exclusions.as_ref(),
                        )
                    } else {
                        bootstrap_candidates(
                            &numt_path, floor, t, &bait, &cfg.params, g, &boot_used[t], deep_opt, exclusions.as_ref(),
                        )
                    }
                };
                let (picked, keys) = pick_bootstrap(None)?;
                if g.report.single_copy_peak_depth.is_some() {
                    eprintln!("[ovasm] recruit bootstrap pass {} {}: target={ref_depth:?} floor={floor:.1}x global={:.1}x established={:?} candidates={} recruited={} prior_bases={}",
                        it + 1, bait.targets[t].name, g.organelle_min_depth,
                        ref_depth.map(|own| (leftover_bootstrap_deep(g, own), LEFTOVER_DEPTH.0 * own, LEFTOVER_DEPTH.1 * own)),
                        picked.len(), res.recruited[t].reads, res.recruited[t].bases);
                }
                // A seed that failed is bootstrapped from all of them. One that recruits more
                // reads than are left as deep partial candidates has its genome already, and its
                // leftovers are other deep sequence (Antitrichia: 7 nuclear repeat reads beside
                // the complete 592-read mitochondrion, from which extension ran away into the
                // nucleus) or chromosomes of its own that no read joins to the rest: the other
                // circles of a multipartite mitochondrion hold seed genes but no read the bait
                // covers, so they never start (the Buxus sempervirens 89 kb circle with atp9,
                // nad2 and nad9 at 1,434x beside the rest at 1,366x; Bellardia viscosa, 75 kb;
                // Euphorbia lathyris, 41 and 86 kb). Leftovers at the target's own depth
                // (`LEFTOVER_DEPTH`) bootstrap it from `LEFTOVER_MIN_READS` of them, with at most
                // three rounds when the HiFi automatic policy permits and recruitment grows.
                let mut established_leftovers = false;
                let mut leftover_own = None;
                let (picked, keys) = if picked.len() as u64 > res.recruited[t].reads && boot_used[t].is_empty() {
                    (picked, keys)
                } else {
                    let Some(own) = ref_depth
                        .filter(|_| !leftovers_judged[t] && bait.targets[t].name == LEFTOVER_TARGET)
                    else {
                        continue;
                    };
                    leftovers_judged[t] = true;
                    established_leftovers = true;
                    leftover_own = Some(own);
                    // Do not use the candidate single-copy peak here: partial NUMT reads
                    // have no strong bait linkage and can overlap the target's depth range.
                    // For other spectra the existing shallow second-circle path is unchanged.
                    let deep = leftover_bootstrap_deep(g, own);
                    let (picked, keys) = if depths.measured[t] >= CORE_MIN_READS
                        && core_depth[t].is_some()
                        && own > g.nuclear_peak_depth as f64
                        && deep < g.organelle_min_depth
                    {
                        pick_bootstrap(Some(deep))?
                    } else {
                        (picked, keys)
                    };
                    let (lo, hi) = (LEFTOVER_DEPTH.0 * own, LEFTOVER_DEPTH.1 * own);
                    let (p, k): (Vec<Vec<u8>>, Vec<u64>) = picked
                        .into_iter()
                        .zip(keys)
                        .filter(|(s, _)| leftover_at_depth(g, &bait, t, s, deep, (lo, hi)))
                        .unzip();
                    if p.len() < LEFTOVER_MIN_READS {
                        continue;
                    }
                    if cfg.auto_shallow_edge_support && depths.measured[t] >= CORE_MIN_READS && core_depth[t].is_some() {
                        shallow_leftover_depth[t] = p.iter()
                            .filter_map(|s| g.median_depth(s))
                            .filter(|&d| d < g.organelle_min_depth && d > g.nuclear_peak_depth as f64)
                            .min_by(f64::total_cmp);
                        if let Some(d) = shallow_leftover_depth[t] {
                            warnings.push(format!(
                                "{}: validated shallow mitochondrial leftovers at {:.1}x; edge support {} (minimum 2), only reads within 0.8-1.25x that depth",
                                bait.targets[t].name, d,
                                cfg.extend_min_count.min(((d * (1.0 - bait.cover_of(t, cfg.params.min_cover))).floor() as u32).max(2)),
                            ));
                        }
                    }
                    (p, k)
                };
                if picked.is_empty() {
                    continue;
                }
                let picked_bases: usize = picked.iter().map(Vec::len).sum();
                let pt_guard = pt_kmer_guard(&bait, t, &core_depth);
                if established_leftovers && leftover_rounds[t] == 2 {
                    // A later retry is deliberately no larger than its predecessor and adds
                    // only independently supported k-mers. Keep candidates on rejection.
                    if picked.len() > leftover_boot_count[t] || picked_bases > leftover_boot_bases[t] {
                        saturated[t] = true;
                        stopped[t] = Some("bootstrap_limit");
                        bootstrap_budget_exhausted[t] = true;
                        warnings.push(format!("{}: third leftover retry held by candidate count or base budget; candidate origins remain unresolved", bait.targets[t].name));
                        continue;
                    }
                    let unique = unique_bootstrap_sequences(&picked);
                    let mut kmers = bait.new_from_reads(t, unique.iter().copied(), 2);
                    if let Some(pt_mask) = pt_guard {
                        filter_pt_owned_kmers(&bait, t, &cfg.params, pt_mask, &unique, None, None, None, &mut kmers);
                    }
                    if runaway_bait_gain(Some(leftover_boot_gain[t]), kmers.len(), bait.target_kmer_count(t)) {
                        saturated[t] = true;
                        stopped[t] = Some("bootstrap_limit");
                        bootstrap_budget_exhausted[t] = true;
                        warnings.push(format!("{}: third leftover retry held by bait growth budget; candidate origins remain unresolved", bait.targets[t].name));
                        continue;
                    }
                    if kmers.is_empty() {
                        saturated[t] = true;
                        stopped[t] = Some("bootstrap_limit");
                        warnings.push(format!("{}: third leftover retry held: insufficient independent sequence support; candidate origins remain unresolved", bait.targets[t].name));
                        continue;
                    }
                    added[t] += bait.add_kmers(t, &kmers);
                    warnings.push(format!("{}: third leftover retry included candidates without nuclear-origin certification; same-depth nuclear repeats may be included", bait.targets[t].name));
                } else {
                    let mut established_kmers: Option<Vec<u64>> = None;
                    if let Some(own) = leftover_own {
                        let picked_slices: Vec<&[u8]> = picked.iter().map(Vec::as_slice).collect();
                        let mut new_kmers = bait.new_from_reads(t, picked_slices.iter().copied(), 2);
                        if let Some(pt_mask) = pt_guard {
                            filter_pt_owned_kmers(&bait, t, &cfg.params, pt_mask, &picked_slices, None, None, None, &mut new_kmers);
                        }
                        let solid = new_kmers.len();
                        let longest = picked.iter().map(Vec::len).max().unwrap_or(0);
                        // More new sequence than the leftovers' bases stand for is still one
                        // genome when it stands at the target's depth in the library: a stretch
                        // the bait reaches only through short shared blocks, sampled by few of
                        // its reads (`new_sequence_at_depth`).
                        // (the gate counts k-mers of its own length; at another, nothing is judged)
                        let non_other_new: Vec<u64> = new_kmers
                            .iter()
                            .copied()
                            .filter(|&km| bait.get(km) & !(1u8 << t) == 0)
                            .collect();
                        let judged_kmers = if non_other_new.len() >= 64 * MIN_DEPTH_SAMPLES {
                            &non_other_new
                        } else {
                            &new_kmers
                        };
                        let sampled = if g.k() == bait.k { g.sampled_depths(judged_kmers) } else { Vec::new() };
                        let err_floor = read_error_depth(g);
                        let mut new_depths: Vec<u32> = sampled.iter().copied().filter(|&d| d as f64 >= err_floor).collect();
                        new_depths.sort_unstable();
                        // what the solid new k-mers hold beyond recurrent read errors
                        let genomic = if sampled.len() >= MIN_DEPTH_SAMPLES {
                            (solid as f64 * new_depths.len() as f64 / sampled.len() as f64).round() as usize
                        } else {
                            solid
                        };
                        if genomic < solid {
                            eprintln!(
                                "[ovasm] {}: leftover bootstrap round {}: {} of {} sampled new k-mers below {:.0}x left out as recurrent read errors",
                                bait.targets[t].name, leftover_rounds[t] + 1,
                                sampled.len() - new_depths.len(), sampled.len(), err_floor
                            );
                        }
                        let solid = genomic;
                        let outgrow = leftovers_outgrow_their_depth(solid, picked_bases, longest, own);
                        let at_depth = outgrow
                            && established_leftovers_at_depth(&mut new_depths, own, solid, res.recruited[t].bases);
                        if outgrow && at_depth {
                            let (mid, upper) = depth_mid_upper(&new_depths);
                            let w = format!(
                                "{}: leftover bootstrap round {}: its {} reads ({} bp) add {} new k-mers, more than their bases stand for, at the target's depth (median {}x, upper quartile {}x beside {:.0}x): sequence the bait reaches through short shared blocks",
                                bait.targets[t].name, leftover_rounds[t] + 1, picked.len(), picked_bases, solid,
                                mid, upper, own
                            );
                            eprintln!("[ovasm] {w}");
                            warnings.push(w);
                        }
                        if outgrow && !at_depth {
                            saturated[t] = true;
                            stopped[t] = Some("bootstrap_limit");
                            let spread = if new_depths.len() >= MIN_DEPTH_SAMPLES {
                                let (mid, upper) = depth_mid_upper(&new_depths);
                                format!("its new k-mers at median {mid}x, upper quartile {upper}x")
                            } else {
                                format!("{} of its new k-mers sampled", new_depths.len())
                            };
                            let w = format!(
                                "{}: leftover bootstrap round {} held: its {} reads ({} bp) stand for at most {:.0} bp at {:.0}x and would add {} new k-mers, {}; they are not one genome at the target's depth",
                                bait.targets[t].name,
                                leftover_rounds[t] + 1,
                                picked.len(),
                                picked_bases,
                                picked_bases as f64 / (LEFTOVER_DEPTH.0 * own) + 2.0 * longest as f64,
                                LEFTOVER_DEPTH.0 * own,
                                solid,
                                spread
                            );
                            eprintln!("[ovasm] warning: {w}");
                            warnings.push(w);
                            continue;
                        }
                        established_kmers = Some(new_kmers);
                    }
                    if let Some(kmers) = established_kmers {
                        added[t] += bait.add_kmers(t, &kmers);
                    } else if let Some(pt_mask) = pt_guard {
                        let picked_slices: Vec<&[u8]> = picked.iter().map(Vec::as_slice).collect();
                        let mut kmers = bait.new_from_reads(t, picked_slices.iter().copied(), 1);
                        filter_pt_owned_kmers(&bait, t, &cfg.params, pt_mask, &picked_slices, None, None, None, &mut kmers);
                        added[t] += bait.add_kmers(t, &kmers);
                    } else {
                        for seq in &picked {
                            added[t] += bait.add_sequence_counted(t, seq);
                        }
                    }
                }
                bootstrapped[t] = picked.len() as u64;
                if established_leftovers {
                    leftover_rounds[t] += 1;
                    leftover_boot_count[t] = picked.len();
                    leftover_boot_bases[t] = picked_bases;
                    leftover_boot_gain[t] = added[t];
                    leftover_boot_reads[t] = res.recruited[t].reads;
                    if leftover_rounds[t] < 3 {
                        leftovers_judged[t] = false;
                    }
                    eprintln!("[ovasm] {}: mitochondrial leftover bootstrap round {} of 3 used {} reads", bait.targets[t].name, leftover_rounds[t], picked.len());
                }
                boot_used[t].extend(keys);
                // its bait changed: extend it again from what the next pass recruits, and its
                // core depth is that of the reads it now recruits
                saturated[t] = false;
                stopped[t] = None;
                if established_leftovers {
                    core_cap[t] = bounded_read_depth(core_depth[t], core_cap[t]);
                }
                core_depth[t] = None;
            }
        }
        // Tandem reads that cleared are admitted, or no longer, for the next pass; a change needs
        // that pass, even where the target had settled.
        let mut tandem_changed = false;
        let mut tandem_median: Vec<Option<f64>> = vec![None; n_targets];
        for t in 0..n_targets {
            let mut ratios = std::mem::take(&mut res.tandem_ratios[t]);
            let admit = tandem_admitted(
                &mut ratios,
                res.tandem_judged[t].bases,
                tandem_core[t],
                depths.implied_size[t],
            );
            tandem_median[t] = (!ratios.is_empty()).then(|| ratios[ratios.len() / 2] as f64);
            if admit != tandem_admit[t] {
                tandem_admit[t] = admit;
                tandem_changed = true;
                if stopped[t] == Some("saturated") {
                    saturated[t] = false;
                    stopped[t] = None;
                }
                eprintln!(
                    "[ovasm] {}: {} {} tandem reads ({} bp, median copy ratio {:.2}) at {:.0}x against a {} bp genome",
                    bait.targets[t].name,
                    if admit { "taking" } else { "no longer taking" },
                    res.tandem_judged[t].reads,
                    res.tandem_judged[t].bases,
                    tandem_median[t].unwrap_or(f64::NAN),
                    tandem_core[t].unwrap_or(0.0),
                    depths.implied_size[t].unwrap_or(0)
                );
            }
        }
        // Emit bounded per-pass progress so a long WGS run exposes both growing bait and
        // the reason a target stopped before the final JSON report exists.
        let progress = bait.targets.iter().enumerate().map(|(t, target)| {
            format!("{}: reads={}, bait_added={}, {}", target.name, res.recruited[t].reads,
                added[t], stopped[t].unwrap_or("active"))
        }).collect::<Vec<_>>().join("; ");
        stages.push(ext_guard.finish());
        eprintln!("[ovasm] recruit pass {}/{} ({}): {}",
            it + 1, cfg.iterations.max(1), crate::run_log::elapsed(t0.elapsed().as_secs_f64()), progress);
        iterations.push(IterationStats {
            iteration: it + 1,
            seconds: t0.elapsed().as_secs_f64(),
            reads_scanned: res.reads,
            bases_scanned: res.bases,
            bait_kmers,
            recruited: res.recruited.clone(),
            numt_candidates: res.numt.clone(),
            multi_target_reads: res.multi_target,
            tandem_reads: res.tandem,
            tandem_judged: res.tandem_judged.clone(),
            tandem_median_ratio: tandem_median,
            tandem_admitted: tandem_admit.clone(),
            bait_kmers_added: added.clone(),
            extended_from_reads: extended_from,
            extended_from_mates: mate_reads,
            saturated: saturated.clone(),
            bootstrapped_from_reads: bootstrapped,
            extension_gated_out: gated_out,
            extension_shallow_out: shallow_out,
            extension_deep_out: deep_out,
            frontier_reads,
            frontier_steps,
            extension_new_part: new_part,
            read_depth: depths.read,
            fresh_read_depth: depths.fresh,
            implied_size: depths.implied_size,
        });
        result = Some(res);
        if let Some(bound) = cfg.growth_bound {
            for t in 0..n_targets {
                grown[t] += added[t];
                let cap = (bound * start_kmers[t] as f64) as usize;
                if !saturated[t] && grown[t] > cap {
                    saturated[t] = true;
                    stopped[t] = Some("growth_bound");
                    warnings.push(format!(
                        "{}: its bait grew by {} k-mers by pass {}, more than {:.0}% of the {} it \
                         started with; extension stopped there",
                        bait.targets[t].name,
                        grown[t],
                        it + 1,
                        100.0 * bound,
                        start_kmers[t]
                    ));
                    eprintln!("[ovasm] warning: {}", warnings.last().unwrap());
                }
            }
        }
        // Nothing new to bait with: this pass already used the final bait set (unless it changed
        // which tandem reads a target takes, or turned tandem reads away unjudged where the next
        // pass can judge them). Haliclona indistincta (ERR12666651, PMAT2 panel): the protein
        // seeds' bait was complete after the first pass, which rejects tandem reads before the
        // depth sketch exists, so the reads within its 6.5 kb array of a 986 bp unit (A x4, then
        // B, a 719 bp insert and B again) were never judged; its 11.3-13.4 kb fell to 14-20 reads
        // against 64, below the graph's minimum count, and the 24.9 kb mitochondrion came out
        // 19.2 kb linear.
        let judge_next = tandem_unjudged
            && gate.is_some()
            && cfg.params.min_distinct > 0.0
            && tandem_core.iter().any(Option::is_some);
        if !last && added.iter().all(|&a| a == 0) && !tandem_changed && !judge_next {
            break;
        }
    }
    // Targets still extending when the passes ran out had not converged.
    let ran_out = iterations.len() == cfg.iterations.max(1) && cfg.iterations > 1;
    for t in 0..n_targets {
        if stopped[t].is_some() {
            continue;
        }
        let grew = iterations.len() >= 2 && iterations[iterations.len() - 2].bait_kmers_added[t] > 0;
        stopped[t] = Some(if cfg.iterations <= 1 {
            "single_pass"
        } else if ran_out && grew {
            "iteration_limit"
        } else {
            "bait_complete"
        });
        if stopped[t] == Some("iteration_limit") {
            let n = iterations.len();
            let (a, b) = (
                iterations[n - 2].recruited[t].reads,
                iterations[n - 1].recruited[t].reads,
            );
            warnings.push(format!(
                "{}: still growing after the last of {} passes ({} reads, +{:.1}% in the last \
                 pass): it may be incomplete; more passes would extend it further \
                 (--iterations; `run --recruit-iterations`)",
                bait.targets[t].name,
                n,
                b,
                100.0 * b.saturating_sub(a) as f64 / a.max(1) as f64
            ));
        }
    }
    let mut res = result.expect("at least one iteration");
    // Emit final outputs after the final calls are known. Unless qualities must be restored
    // from original inputs (and cannot come from the in-memory compressed qual cache), stream
    // directly from the cache without another .fastq.gz pass.
    let need_final_pass = !growth_rollback
        && replay.is_some()
        && (iterations.len() > 1 || (restore_qualities && prebuilt_replay_used));
    let use_cached_quals = restore_qualities
        && admission.is_none()
        && exclusions.is_none()
        && replay.as_ref().is_some_and(|r| r.ready && r.has_qual_cache());
    let read_inputs_for_final = restore_qualities && !use_cached_quals;
    let final_output_input_passes = usize::from(need_final_pass && read_inputs_for_final);
    if need_final_pass {
        if read_inputs_for_final {
            for (path, &(size, modified)) in cfg.inputs.iter().zip(&input_metadata) {
                let meta = std::fs::metadata(path)?;
                anyhow::ensure!(
                    meta.len() == size && meta.modified()? == modified,
                    "original input metadata changed during recruitment replay: {}",
                    path.display()
                );
            }
        }
        let final_guard = crate::metrics::StageGuard::start("final_output_pass");
        let final_tandem = gate.as_ref().filter(|_| cfg.params.min_distinct > 0.0).map(|g| TandemCheck {
            gate: g,
            core: tandem_core.clone(),
            admitted: tandem_admit.clone(),
        });
        let final_res = scan(
            &cfg.inputs,
            &bait,
            &cfg.params,
            &Writes {
                out_dir: &cfg.out_dir,
                numt_path: &numt_path,
                used: &used,
                keep: None,
                mates: None,
                pt_targets_mask: plastid_targets_mask(&bait),
                anchors: None,
            },
            replay.as_mut(),
            None,
            None,
            true,
            restore_qualities,
            None,
            None,
            final_tandem.as_ref(),
            ScanPolicies {
                admission: admission.as_mut(),
                exclusions: exclusions.as_mut(),
                pass: None,
                candidate_bits: None,
                use_cached_quals,
            },
        )?;
        anyhow::ensure!(
            final_res.reads == res.reads && final_res.bases == res.bases,
            "original input changed during recruitment replay"
        );
        stages.push(final_guard.finish_with(serde_json::json!({
            "source": if use_cached_quals { "qual_cache" } else if restore_qualities { "inputs" } else { "cache" }
        })));
        res = final_res;
    }

    if let Some(plan) = exclusions.as_mut() {
        if let Some(t) = plan.guard_target() {
            let stage = crate::metrics::StageGuard::start("guard_host_flanks");
            let path = pass_path(&cfg.out_dir, &bait.targets[t].name);
            let added = plan.admit_guard_flanks(&cfg.inputs, &path, &numt_path)?;
            res.recruited[t].reads += added.reads;
            res.recruited[t].bases += added.bases;
            eprintln!("[ovasm] {}: guarded host flanks admitted {} original reads ({} bp) after baiting",
                bait.targets[t].name, added.reads, added.bases);
            stages.push(stage.finish());
        }
    }

    let source_cand_guard = crate::metrics::StageGuard::start("source_candidates");
    let shallow_partials = crate::ovseed_recruit::retain_shallow_partials(
        &initial_seed_reads, &numt_path, &bait, &cfg.params, gate.as_ref(),
        exclusions.as_ref(), admission.is_some(),
    )?;
    let mut source_candidates =
        crate::retained::recruitment(
            &cfg.out_dir, &numt_path, &bait, &cfg.params, frontier_audit.as_mut(), exclusions.as_ref(),
            res.mt_pt_shared_count,
        )?;
    stages.push(source_cand_guard.finish());
    // This is a bounded audit, not evidence of nuclear origin. The existing candidate pool
    // excludes reads shorter than numt_min_block, including all ordinary short reads.
    if cfg.params.numt_min_block == usize::MAX {
        let mut targets = Vec::new();
        for (t, audit) in res.accepted_partial.iter_mut().enumerate() {
            audit.samples.sort_unstable();
            audit.samples.truncate(100);
            let samples: Vec<_> = audit.samples.iter().map(|(_, id, seq)| {
                let blocks = crate::retained::blocks(seq, &bait, cfg.params.block_gap);
                let compatible = &blocks[t];
                let mut unexplained = Vec::new();
                let mut pos = 0;
                for &(start, end) in compatible {
                    if pos < start { unexplained.push((pos, start)); }
                    pos = pos.max(end);
                }
                if pos < seq.len() { unexplained.push((pos, seq.len())); }
                let covered: usize = compatible.iter().map(|(a,b)| b-a).sum();
                serde_json::json!({"read_id":String::from_utf8_lossy(id),"read_length":seq.len(),
                    "compatible_blocks":compatible,"unexplained_intervals":unexplained,
                    "gap_bridged_coverage_fraction":covered as f64 / seq.len() as f64,
                    "flank_origin":"unknown"})
            }).collect();
            targets.push(serde_json::json!({"target":bait.targets[t].name,"total":audit.total,
                "sampled":samples.len(),"truncated":audit.total > samples.len() as u64,
                "sampling":"lowest 100 read-name hashes, with name and sequence tie-break",
                "samples":samples}));
        }
        let audit = serde_json::json!({"scope":"recruited read records before downsampling, at most 1000 bp, with less than full gap-bridged bait coverage; no nuclear-origin certification",
            "counting":"records, including duplicate read names; tied target assignments are counted once per target and must not be summed across targets",
            "sampling_limitations":"name-hash selection can correlate mates and repeated names; samples are not independent molecules or a uniform sample of biological fragments",
            "short_read_limit":"reads over 1000 bp and fully gap-covered reads are not included; absence does not exclude NUMTs or NUPTs",
            "coordinates":"0-based half-open; gaps within block_gap may be bridged, not an alignment",
            "targets":targets});
        let path = cfg.out_dir.join("source_candidates/accepted-partial.json");
        std::fs::write(&path, serde_json::to_string_pretty(&audit)? + "\n")?;
        source_candidates["accepted_partial_audit"] = serde_json::json!({"path":path,"targets":audit["targets"]});
        std::fs::write(cfg.out_dir.join("source_candidates/summary.json"),
            serde_json::to_string_pretty(&source_candidates)? + "\n")?;
    }
    let final_depths = pass_depths(gate.as_ref(), &res);
    // Rescue whole reads just before downsampling, after the competing bait has
    // stopped growing. Do not use these reads to relax the plastid k-mer guard.
    if cfg.extend_gate && !cfg.kmer_gate && cfg.params.numt_min_block < usize::MAX
        && admission.is_none()
    {
        if let Some(mt) = bait.targets.iter().position(|t| t.name == LEFTOVER_TARGET) {
            if let (Some(pt), Some(gate)) = (pt_kmer_guard(&bait, mt, &core_depth), gate.as_ref()) {
                let mtpt_guard = crate::metrics::StageGuard::start("mtpt_bridge");
                let ceiling = 0.5 * core_depth.iter().enumerate().filter_map(|(i, &depth)| {
                    if pt & (1 << i) != 0 { depth } else { None }
                }).fold(f64::INFINITY, f64::min);
                let added = mtpt_bridge::admit(&bait, mt, pt, &cfg.params, &cfg.out_dir,
                    &numt_path, exclusions.as_ref(), |anchor| gate.slice_in_depth_band(anchor, 0.0, ceiling, 3))?;
                if added.reads > 0 {
                    eprintln!("[ovasm] mitochondrion: admitted {} MTPT bridge reads ({} bp) before downsampling",
                        added.reads, added.bases);
                    res.recruited[mt].reads += added.reads;
                    res.recruited[mt].bases += added.bases;
                }
                stages.push(mtpt_guard.finish());
            }
        }
    }
    // Final outputs from the last pass's files, downsampled to `target_depth`, `max_read_depth`
    // and `max_bases`, whichever keeps fewest.
    let downsample_guard = crate::metrics::StageGuard::start("downsample_outputs");
    let mut outputs = Vec::new();
    for (t, counts) in res.recruited.iter().enumerate() {
        let target = &bait.targets[t];
        let depth = if target.seed_length > 0 {
            counts.bases as f64 / target.seed_length as f64
        } else {
            0.0
        };
        let mut fraction = 1.0;
        let mut sampled_by = None;
        let mut cap = |f: f64, rule: &'static str| {
            if f < fraction {
                fraction = f;
                sampled_by = Some(rule);
            }
        };
        if let Some(d) = cfg.target_depth.filter(|&d| depth > d) {
            cap(d / depth, "target_depth");
        }
        let kmer_depth = kmer_target_depth[t].and_then(|d| kmer_read_depth(d, counts.reads, counts.bases, bait.k));
        let final_cap_read = bounded_read_depth(final_depths.read[t], core_depth[t]);
        let judged = cfg.max_read_depth.map(|max| cap_read_depth(final_cap_read, kmer_depth, max));
        if let (Some(max), Some((Some(d), _))) = (cfg.max_read_depth, judged) {
            if d > max {
                cap(max / d, "max_read_depth");
            }
        }
        if let Some(max) = cfg.max_bases.filter(|&m| counts.bases > m) {
            cap(max as f64 / counts.bases as f64, "max_bases");
        }
        let path = cfg.out_dir.join(format!("{}.fastq", target.name));
        let pass = pass_path(&cfg.out_dir, &target.name);
        let mut w = BufWriter::with_capacity(1 << 20, File::create(&path)?);
        let (mut kept_reads, mut kept_bases) = (0u64, 0u64);
        let mut outside_band = TargetCounts::default();
        let banded = mito_band(&target.name).zip(gate.as_ref());
        let sampled = |r: &Rec| {
            fraction >= 1.0 || unit_hash(sample_name(&r.id, cfg.mates_together), cfg.salt) < fraction
        };
        let within_depth = |r: &Rec| {
            banded.is_none_or(|(d, g)| g.median_depth(&r.seq).is_some_and(|dep| (d.low..=d.high).contains(&dep)))
        };
        let eligible = |r: &Rec| sampled(r) && within_depth(r);
        let mut failed = Ok(());
        for_each_rec(&pass, |r| {
            if failed.is_err() || !sampled(&r) { return; }
            if let Some((d, g)) = banded {
                let Some(depth) = g.median_depth(&r.seq) else { return };
                if !(d.low..=d.high).contains(&depth) {
                    if !(0.5 * d.low..=2.0 * d.high).contains(&depth)
                        || !matches_established_target(&r.seq, &bait, &cfg.params, t)
                    {
                        return;
                    }
                    outside_band.reads += 1;
                    outside_band.bases += r.seq.len() as u64;
                }
            }
            kept_reads += 1;
            kept_bases += r.seq.len() as u64;
            failed = write_rec(&mut w, &r);
        })?;
        failed?;
        if outside_band.reads != 0 {
            eprintln!("[ovasm] {}: retained {} strongly matching reads ({} bp) outside the extension depth band",
                target.name, outside_band.reads, outside_band.bases);
            source_candidates["assembly_reads_outside_extension_depth_band"] = serde_json::json!(outside_band);
        }
        let available = cfg.max_bases.unwrap_or(u64::MAX).saturating_sub(kept_bases);
        let added = if let Some(plan) = &mut admission {
            plan.append(t, &mut w, eligible, available)?
        } else if let Some(partials) = &shallow_partials {
            let admitted = partials.append(t, &mut w, eligible, available)?;
            res.numt.reads -= admitted.reads;
            res.numt.bases -= admitted.bases;
            if admitted.reads > 0 {
                source_candidates["ovseed_shallow_mitochondrion"] = serde_json::json!({
                    "read_evidence": numt_path.with_file_name("ovseed-shallow-mitochondrion.jsonl"),
                    "retained_reads": admitted.reads, "retained_bases": admitted.bases,
                });
            }
            admitted
        } else {
            TargetCounts::default()
        };
        kept_reads += added.reads;
        kept_bases += added.bases;
        w.flush()?;
        if retain_assembly_pools && matches!(target.name.as_str(), "mitochondrion" | "plastid") {
            std::fs::rename(&pass, pre_downsample_path(&cfg.out_dir, &target.name))?;
        } else {
            std::fs::remove_file(&pass)?;
        }
        let stop_reason = stopped[t].unwrap_or("bait_complete");
        // The last permitted scan skips extension. A budget stop with no previous bait gain
        // can still have the legacy bait_complete reason without observing a fixed point.
        let checked_walk = !cfg.kmer_gate
            || (!walk_stopped[t] && kmer_walks[t].last().is_some_and(|walk| {
                walk.skipped.is_none() && !walk.budget_reached
                    && walk.capped_ends == 0 && walk.tips_removed == 0
            }));
        let closure_observed = !ran_out && cfg.iterations > 1 && counts.reads > 0
            && !res.partial_candidates[t] && !extension_subsampled[t] && !frontier_withheld[t]
            && checked_walk;
        let recruitment_state = RecruitmentState::from_stop(
            stop_reason, ran_out, closure_observed, bootstrap_budget_exhausted[t],
        );
        outputs.push(TargetOutput {
            name: target.name.clone(),
            recruited_reads: counts.reads + added.reads,
            recruited_bases: counts.bases + added.bases,
            // Exact only when the depth sample holds every recruited read; otherwise unreported.
            seed_anchor_kmers: report_anchors.filter(|_| res.recruited[t].reads <= DEPTH_SAMPLE as u64)
                .map(|a| anchor_breadth(a, t, &res.all_sample[t].reads())),
            seed_length: target.seed_length,
            estimated_depth: if target.seed_length > 0 {
                (counts.bases + added.bases) as f64 / target.seed_length as f64
            } else {
                0.0
            },
            read_depth: final_depths.read[t],
            implied_size: final_depths.implied_size[t],
            stop_reason,
            recruitment_state,
            converged: recruitment_state == RecruitmentState::Converged,
            kmer_read_depth: kmer_depth,
            kmer_depth_from: kmer_depth_from[t].clone(),
            cap_depth_from: judged.and_then(|j| j.1),
            sampling_fraction: fraction,
            sampled_by,
            kept_reads,
            kept_bases,
            output: path.display().to_string(),
        });
    }
    stages.push(downsample_guard.finish());
    if let Some(w) = gate.as_ref().and_then(|g| nuclear_depth_doubt(&g.report, &core_depth)) {
        warnings.push(w);
    }
    for w in &warnings {
        eprintln!("[ovasm] recruit warning: {w}");
    }

    let read_length = {
        let mut lengths: Vec<usize> =
            (0..n_targets).flat_map(|t| res.all_sample[t].reads().iter().map(|r| r.len()).collect::<Vec<_>>()).collect();
        lengths.sort_unstable();
        match (lengths.first(), lengths.last()) {
            (Some(&lo), Some(&hi)) => serde_json::json!({"median": lengths[lengths.len() / 2], "shortest": lo,
                "longest": hi, "reads_measured": lengths.len()}),
            _ => serde_json::Value::Null,
        }
    };
    let overall = overall_guard.finish();
    let report = RecruitReport {
        tool: "ovasm find recruit",
        version: env!("CARGO_PKG_VERSION"),
        k: bait.k,
        params: cfg.params.clone(),
        input_replay: replay
            .as_ref()
            .map(|r| r.stats(iterations.len(), final_output_input_passes))
            .transpose()?,
        iterations_requested: cfg.iterations,
        iterations_run: iterations.len(),
        extend_min_count: cfg.extend_min_count,
        auto_shallow_edge_support: cfg.auto_shallow_edge_support,
        extend_depth: cfg.extend_depth,
        saturation: cfg.saturation,
        target_depth: cfg.target_depth,
        max_read_depth: cfg.max_read_depth,
        max_bases: cfg.max_bases,
        salt: cfg.salt,
        inputs: cfg.inputs.iter().map(|p| p.display().to_string()).collect(),
        targets: bait.targets.clone(),
        initial_seed_reads,
        iterations,
        outputs,
        read_admission: admission.map(|plan| plan.report()),
        read_source_exclusions: exclusions.map(|plan| plan.report(&bait, cfg.kmer_gate)),
        numt_candidates: res.numt.reads,
        numt_output: numt_path.display().to_string(),
        source_candidates,
        bootstrap: cfg.bootstrap,
        extend_gate: cfg.extend_gate,
        bootstrap_nuclear_peak_depth: gate.as_ref().map(|g| g.nuclear_peak_depth),
        bootstrap_organelle_min_depth: gate.as_ref().map(|g| g.organelle_min_depth),
        depth_gate: gate.as_ref().map(|g| g.report.clone()),
        extension_deep_depth: core_depth
            .iter()
            .map(|&c| {
                let g = gate.as_ref().filter(|_| cfg.extend_gate)?;
                Some(extension_deep(g, c))
            })
            .collect(),
        core_depth,
        kmer_frontier: kmer_walks,
        warnings,
        read_length,
        elapsed_seconds: start.elapsed().as_secs_f64(),
        cpu_seconds: overall.cpu_seconds,
        stage_peak_rss_mb: overall.stage_peak_rss_mb,
        peak_rss_mb: peak_rss_mb(),
        stages,
    };
    std::fs::write(
        cfg.out_dir.join("recruit.json"),
        serde_json::to_string_pretty(&report)?,
    )?;
    if let Some(cache) = replay {
        cache.remove()?;
    }
    let plastid_bait = if retain_assembly_pools && bait.k == crate::graph_end_addback::K {
        bait.targets.iter().position(|t| t.name == "plastid")
            .map(|pt| bait.target_kmers(pt)).unwrap_or_default()
    } else {
        FxHashSet::default()
    };
    Ok((report, RecruitmentEvidence { gate, plastid_bait }))
}

/// Peak resident memory in MiB.
pub fn peak_rss_mb() -> Option<f64> {
    crate::metrics::vm_hwm_mb()
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_target_with_few_reads_past_its_edges_is_judged_at_a_lower_cover() {
        // ld1 depth ladder, measured mitochondrial depths at nuclear 1x: Potentilla anserina 8x,
        // Carex laevigata 12x (both under two reads past an edge at 0.8), Acer campestre 21x,
        // Gnaphalium uliginosum 21x, Medicago arabica 38x (above it)
        for core in [8.0, 9.0, 12.0, 14.9] {
            assert!(too_few_reads_past_edge(core, 0.8), "{core}");
        }
        for core in [15.5, 21.0, 38.0, 250.0] {
            assert!(!too_few_reads_past_edge(core, 0.8), "{core}");
        }
        // a lowered cover leaves it: 12x at 0.5 has six reads past an edge, enough for the
        // support `edge_min_count` asks of a target at that depth
        assert!(!too_few_reads_past_edge(12.0, SHALLOW_MIN_COVER));
        assert!(SHALLOW_MIN_COVER < 0.8);
    }

    #[test]
    fn the_lowered_cover_takes_effect_at_the_next_pass_with_bootstrap_and_the_cache() {
        // A 30 kb genome read at 12x by 3 kb reads every 250 bp, seeded with 3.5 kb: the first
        // pass recruits too few reads to measure the target's depth, a later one measures it (the
        // trigger fires after the first pass), and the cache path's bootstrap and recount read the
        // calls of the pass the lowering was decided in.
        let genome = pseudo_random(30_000, 11);
        let circ = [genome.clone(), genome[..3_000].to_vec()].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-lowered-cover-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let mut data = String::new();
        for (i, st) in (0..genome.len()).step_by(250).enumerate() {
            data.push_str(&format!(">g{i}\n{}\n", std::str::from_utf8(&circ[st..st + 3_000]).unwrap()));
        }
        std::fs::write(&fa, data).unwrap();
        let mut bait = bait_from(&genome[..3_500], 21);
        bait.targets[0].seed_length = genome.len() as u64;
        let mut recruited = Vec::new();
        for cached in [false, true] {
            let mut cfg = test_config(&fa, dir.join(format!("out-{cached}")), 40, true);
            cfg.bootstrap = true;
            cfg.max_read_depth = Some(1e9);
            let mut g = DepthGate::long_reads(std::slice::from_ref(&fa)).unwrap();
            g.set_nuclear_depth(1, "low-depth k-mer ratio");
            cfg.precomputed_gate = Some(g);
            if cached {
                cfg.replay_dir = Some(dir.join("cache"));
            }
            let report = run(bait.clone(), cfg).unwrap();
            let lowered: Vec<_> = report.warnings.iter().filter(|w| w.contains("its reads join at")).collect();
            assert_eq!(lowered.len(), 1, "{cached}: {:?}", report.warnings);
            assert!(!lowered[0].contains("from pass 1 "), "decided after the first pass: {}", lowered[0]);
            assert!(report.outputs[0].recruited_reads > 20, "{cached}");
            recruited.push((
                report.outputs[0].recruited_reads,
                report.iterations.iter().map(|i| (i.recruited[0].reads, i.recruited[0].bases)).collect::<Vec<_>>(),
            ));
        }
        // the streaming passes judge every read again at the lowered cover, as the cached ones do
        assert_eq!(recruited[0], recruited[1], "streaming vs cached");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_lowered_cover_forgets_the_calls_of_the_cache_and_of_a_streaming_run() {
        let mut meta = StreamMeta::default();
        for i in 0..(META_CHUNK + 5) {
            meta.push(if i % 2 == 0 { Call::Other } else { Call::Organelle(1) }, 1800, 0);
        }
        assert_eq!(meta.len(), META_CHUNK + 5);
        forget_calls(None, Some(&mut meta));
        assert_eq!(meta.len(), 0);
        // refilled from the first read, as the first pass does
        meta.push(Call::Other, 7, 0);
        assert_eq!((meta.len(), meta.get(0).1), (1, 7));
        let dir = std::env::temp_dir().join(format!("ovasm-forget-calls-{}", std::process::id()));
        let mut cache = crate::replay::Replay::new(&dir).unwrap();
        cache.calls = vec![Call::Other; 3];
        cache.cover_bounds = vec![1800; 3];
        cache.extra_partial = vec![0; 3];
        forget_calls(Some(&mut cache), None);
        assert!(cache.calls.is_empty() && cache.cover_bounds.is_empty() && cache.extra_partial.is_empty());
    }

    #[test]
    fn a_read_left_out_and_untouched_is_judged_again_at_a_lowered_cover_in_the_cache_and_when_streaming() {
        use std::io::Write as _;
        let g = pseudo_random(4_000, 801);
        let mut recs: Vec<(String, Vec<u8>)> = Vec::new();
        // 60% on the bait, 40% of no target: `Other` at cover 0.8, a member at 0.5; no bait change
        // below ever touches a k-mer of these reads
        for i in 0..4u64 {
            recs.push((format!("half{i}"), [&g[100..700], pseudo_random(400, 900 + i).as_slice()].concat()));
        }
        // fully on the bait: a member at either cover
        for st in [0usize, 300, 600, 900] {
            recs.push((format!("full{st}"), g[st..st + 1_000].to_vec()));
        }
        for i in 0..6u64 {
            recs.push((format!("junk{i}"), pseudo_random(1_000, 5_000 + i)));
        }
        let dir = std::env::temp_dir().join(format!("ovasm-lowered-untouched-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let mut f = std::fs::File::create(&fa).unwrap();
        for (id, seq) in &recs {
            writeln!(f, ">{id}\n{}", std::str::from_utf8(seq).unwrap()).unwrap();
        }
        drop(f);
        let inputs = vec![fa.clone()];
        let p = test_config(&fa, dir.join("unused"), 5, false).params;
        let used = vec![FxHashSet::default()];
        let numt = dir.join("numt.fastq");
        let new_bait = || {
            let mut b = bait_from(&g[..2_500], 21);
            b.track_changes();
            b.prepare_lookup();
            b
        };
        let grow = |bait: &mut BaitSet, from: usize, to: usize| {
            bait.add_sequence(0, &g[from..to]);
            let delta = bait.take_changes();
            bait.prepare_lookup();
            delta
        };
        let pass = |bait: &BaitSet, replay: Option<&mut crate::replay::Replay>, meta: Option<&mut StreamMeta>, delta: Option<&BaitSet>| {
            scan(
                &inputs,
                bait,
                &p,
                &Writes { out_dir: &dir, numt_path: &numt, used: &used, keep: None, mates: None, pt_targets_mask: 0, anchors: None },
                replay, meta, delta, false, false, None, None, None,
                ScanPolicies::default(),
            )
            .unwrap()
        };
        let mut cache = crate::replay::Replay::new(&dir.join("cache")).unwrap();
        let mut meta = StreamMeta::default();
        let (mut bc, mut bs) = (new_bait(), new_bait());
        pass(&bc, Some(&mut cache), None, None);
        pass(&bs, None, Some(&mut meta), None);
        let call_of = |cache: &crate::replay::Replay, meta: &StreamMeta, i: usize| (cache.calls[i], meta.get(i).0);
        assert_eq!(call_of(&cache, &meta, 0), (Call::Other, Call::Other), "a half read is left out at cover 0.8");
        assert_eq!(call_of(&cache, &meta, 4), (Call::Organelle(1), Call::Organelle(1)));
        // pass 2: the bait grows elsewhere; the half reads are kept as they were
        let (dc, ds) = (grow(&mut bc, 2_500, 3_000), grow(&mut bs, 2_500, 3_000));
        pass(&bc, Some(&mut cache), None, Some(&dc));
        pass(&bs, None, Some(&mut meta), Some(&ds));
        assert_eq!(call_of(&cache, &meta, 0), (Call::Other, Call::Other));
        // the cover is lowered between pass 2 and pass 3, as `run` does at the start of a pass
        for b in [&mut bc, &mut bs] {
            b.targets[0].min_cover = Some(SHALLOW_MIN_COVER);
        }
        forget_calls(Some(&mut cache), Some(&mut meta));
        // the same loop's delta rule: a change set only while a pass has calls to keep
        let dc = (!cache.calls.is_empty()).then(|| grow(&mut bc, 3_000, 3_300));
        let ds = (meta.len() > 0).then(|| grow(&mut bs, 3_000, 3_300));
        if dc.is_none() {
            grow(&mut bc, 3_000, 3_300);
        }
        pass(&bc, Some(&mut cache), None, dc.as_ref());
        pass(&bs, None, Some(&mut meta), ds.as_ref());
        assert_eq!(cache.calls.len(), recs.len());
        assert_eq!(meta.len(), recs.len());
        for (i, (id, seq)) in recs.iter().enumerate() {
            let (c, m) = call_of(&cache, &meta, i);
            assert_eq!(c, m, "{id}: cache vs streaming after the cover was lowered");
            assert_eq!(c, classify_with(seq, &bs, &p, None).0, "{id}: vs a fresh classification at the lowered cover");
        }
        for i in 0..4 {
            assert_eq!(call_of(&cache, &meta, i), (Call::Organelle(1), Call::Organelle(1)), "half{i} joins at the lowered cover");
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn the_lowered_cover_fires_once_for_a_shallow_target_of_a_kmer_ratio_library() {
        let ratio = Some("low-depth k-mer ratio");
        let core = [Some(250.0), Some(12.0)];
        let open = [false, false];
        // the case: the mitochondrion (target 1) at 12x, the plastid at 250x
        assert_eq!(shallow_cover_targets(false, true, 0.8, ratio, &open, &core), vec![1]);
        // only the shallow target, whatever else is in the run
        assert_eq!(shallow_cover_targets(false, true, 0.8, ratio, &open, &[Some(8.0), Some(9.0)]), vec![0, 1]);
        // not on the last pass, nor once it has been decided (a pending or an applied lowering)
        assert!(shallow_cover_targets(true, true, 0.8, ratio, &open, &core).is_empty());
        // not without the HiFi automatic policy, nor at or under the lowered cover already
        assert!(shallow_cover_targets(false, false, 0.8, ratio, &open, &core).is_empty());
        assert!(shallow_cover_targets(false, true, SHALLOW_MIN_COVER, ratio, &open, &core).is_empty());
        // a saturated target, one whose depth is not measured yet, one at 16x or more
        assert!(shallow_cover_targets(false, true, 0.8, ratio, &[false, true], &core).is_empty());
        assert!(shallow_cover_targets(false, true, 0.8, ratio, &open, &[Some(250.0), None]).is_empty());
        assert!(shallow_cover_targets(false, true, 0.8, ratio, &open, &[Some(250.0), Some(16.0)]).is_empty());
    }

    #[test]
    fn a_depth_exception_requires_a_long_match_to_the_established_bait() {
        let mt = pseudo_random(4_000, 77);
        let pt = pseudo_random(4_000, 78);
        let other = pseudo_random(1_200, 79);
        let mut bait = bait_from(&mt, 21);
        let plastid = bait.target("plastid").unwrap();
        bait.add_sequence(plastid, &pt);
        bait.targets[0].min_cover = Some(0.60);
        let strong = [&mt[500..3_500], &other[..500]].concat();
        assert!(matches_established_target(&strong, &bait, &params(), 0));
        let partial = [&mt[500..2_700], &other[..1_100]].concat();
        assert_eq!(classify(&partial, &bait, &params()).0, Call::Organelle(1));
        assert!(!matches_established_target(&partial, &bait, &params(), 0));
        assert!(!matches_established_target(&pt, &bait, &params(), 0));
    }

    #[test]
    fn a_tied_target_joins_a_call_only_at_its_own_cover() {
        // an MTPT-like sequence held by both baits: a read half on it ties the two
        let genome = pseudo_random(2000, 7);
        let other = pseudo_random(2000, 8);
        let mut bait = bait_from(&genome, 15);
        let plastid = bait.target("plastid").unwrap();
        bait.add_sequence(plastid, &genome);
        let read = [&genome[100..440], &other[..260]].concat();
        // at the run's cover neither takes it
        assert!(!matches!(classify(&read, &bait, &params()).0, Call::Organelle(_)));
        // the mitochondrion lowered to 0.5: it takes the read, the plastid (0.8) does not
        bait.targets[0].min_cover = Some(SHALLOW_MIN_COVER);
        assert_eq!(classify(&read, &bait, &params()).0, Call::Organelle(1));
        // both lowered: the tie stands
        bait.targets[plastid].min_cover = Some(SHALLOW_MIN_COVER);
        assert_eq!(classify(&read, &bait, &params()).0, Call::Organelle(0b11));
        // a whole read ties them at the run's cover as before
        let mut bait = bait_from(&genome, 15);
        let plastid = bait.target("plastid").unwrap();
        bait.add_sequence(plastid, &genome);
        assert_eq!(classify(&genome[100..600], &bait, &params()).0, Call::Organelle(0b11));
    }

    #[test]
    fn a_library_with_its_nuclear_depth_in_the_reads_never_lowers_the_cover() {
        let core = [Some(8.0), Some(12.0)];
        let open = [false, false];
        for source in [
            Some("reads"),
            Some("given"),
            Some("genome size"),
            Some("kmers"),
            Some("low-depth read peak"),
            Some("low-depth read boundary"),
            None,
        ] {
            assert!(shallow_cover_targets(false, true, 0.8, source, &open, &core).is_empty(), "{source:?}");
        }
    }

    #[test]
    fn a_pass_at_the_lowered_cover_is_overgrown_past_twice_the_last_ones_bases() {
        // Carex laevigata d1 grew 1.2-1.4x a pass after the cover's own jump
        assert!(!relaxed_overgrown(9_800_000, 13_800_000));
        assert!(!relaxed_overgrown(100, 200));
        assert!(relaxed_overgrown(100, 201));
        assert!(relaxed_overgrown(0, 1));
    }

    #[test]
    fn a_targets_own_cover_joins_the_reads_the_run_cover_leaves() {
        let genome = pseudo_random(2000, 7);
        let other = pseudo_random(2000, 8);
        let mut bait = bait_from(&genome, 15);
        let second = bait.target("plastid").unwrap();
        let plastid = pseudo_random(2000, 9);
        bait.add_sequence(second, &plastid);
        // a read of which the mitochondrion's bait holds a little over half
        let read = [&genome[100..420], &other[..280]].concat();
        let (call, score) = classify(&read, &bait, &params());
        assert!(score.cover_frac > 0.5 && score.cover_frac < 0.6, "{}", score.cover_frac);
        assert!(!matches!(call, Call::Organelle(_)), "{call:?}");
        bait.targets[0].min_cover = Some(SHALLOW_MIN_COVER);
        assert_eq!(classify(&read, &bait, &params()).0, Call::Organelle(1));
        // the other target keeps the run's cover: a read half on its bait is not recruited
        let half = [&plastid[100..420], &other[..280]].concat();
        assert!(!matches!(classify(&half, &bait, &params()).0, Call::Organelle(_)));
        assert_eq!(bait.cover_of(0, 0.8), SHALLOW_MIN_COVER);
        assert_eq!(bait.cover_of(1, 0.8), 0.8);
        assert_eq!(bait.lowest_cover(0.8), SHALLOW_MIN_COVER);
        assert_eq!(bait_from(&genome, 15).lowest_cover(0.8), 0.8);
        // a whole read is recruited at either cover
        assert_eq!(classify(&genome[100..600], &bait, &params()).0, Call::Organelle(1));
    }

    #[test]
    fn targets_at_one_depth_are_measured_on_their_own_kmers() {
        // rice SAMEA115396709 at 15x of mitochondrion: both at the plastid's 52x; the
        // mitochondrion's own k-mers stand at 13x, the plastid's at 52x
        let own = [Some(13.0), Some(52.0)];
        let mut d = vec![Some(52.0), Some(52.0)];
        assert_eq!(resolve_shared_depths(&mut d, |t| own[t]), vec![0]);
        assert_eq!(d, vec![Some(13.0), Some(52.0)]);
        // full depth: 3-30 times apart, nothing measured again
        let mut d = vec![Some(700.0), Some(5000.0)];
        assert!(resolve_shared_depths(&mut d, |_| panic!("not called")).is_empty());
        assert_eq!(d, vec![Some(700.0), Some(5000.0)]);
        // no own k-mers: the depth stays
        let mut d = vec![Some(50.0), Some(52.0)];
        assert!(resolve_shared_depths(&mut d, |_| None).is_empty());
        assert_eq!(d, vec![Some(50.0), Some(52.0)]);
    }

    use super::*;

    #[test]
    fn source_exclusion_stops_read_bait_before_recruiting_dependent_reads() {
        use sha2::{Digest, Sha256};

        let dir = std::env::temp_dir().join(format!("ovasm-source-extension-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let reads = dir.join("reads.fq");
        let evidence = dir.join("proof.json");
        std::fs::write(&evidence, b"independent source test").unwrap();
        let digest = |bytes: &[u8]| format!("{:x}", Sha256::digest(bytes));
        let core = pseudo_random(300, 97);
        let tail = pseudo_random(55, 19);
        let bridge = [&core[25..], &tail].concat();
        let dependent = [&core[90..], &tail, &pseudo_random(20, 35)].concat();
        let raw = |id: &[u8], seq: &[u8]| Rec {
            id: id.to_vec(), seq: seq.to_vec(), qual: Some(vec![b'I'; seq.len()]),
        };
        let bridges = [raw(b"known-1/1 source", &bridge), raw(b"known-2 source", &bridge), raw(b"known-3 source", &bridge)];
        let mut input = Vec::new();
        write_rec(&mut input, &raw(b"known-1/2", &core)).unwrap();
        for read in &bridges {
            write_rec(&mut input, read).unwrap();
        }
        write_rec(&mut input, &raw(b"dependent", &dependent)).unwrap();
        std::fs::write(&reads, input).unwrap();
        let records: Vec<_> = bridges.iter().map(|read| serde_json::json!({
            "target":"mito","read_id_hex":read.id.iter().map(|b|format!("{b:02x}")).collect::<String>(),
            "sequence_sha256":digest(&read.seq),"quality_sha256":digest(read.qual.as_ref().unwrap()),
            "provenance":{"path":"proof.json","sha256":digest(b"independent source test")},
        })).collect();
        let mut decl = serde_json::json!({"schema":"ovasm.read-source-exclusions.v1",
            "scope":"exclude bridge but preserve its distinct mate","records":records});
        let manifest = dir.join("exclusions.json");
        std::fs::write(&manifest, serde_json::to_vec(&decl).unwrap()).unwrap();
        let config = |name: &str| {
            let mut cfg = test_config(&reads, dir.join(name), 4, false);
            cfg.mates_together = true;
            cfg.params.numt_min_block = 40;
            cfg
        };
        let bait = bait_from(&core, 21);
        let normal = run(bait.clone(), config("normal")).unwrap();
        assert!(normal.iterations_run > 1);
        assert_eq!(normal.outputs[0].kept_reads, 5);
        let mut guarded = Vec::new();
        for (label, cache) in [("guarded", false), ("guarded-replay", true)] {
            let mut cfg = config(label);
            if cache {
                cfg.replay_dir = Some(dir.join("cache"));
            }
            let report = run_with_options(bait.clone(), cfg, false, None, Some(&manifest)).unwrap();
            assert_eq!(report.outputs[0].kept_reads, 1);
            assert_eq!(report.iterations[0].bait_kmers_added, vec![0]);
            let audit = serde_json::to_value(report.read_source_exclusions.unwrap()).unwrap();
            assert_eq!(audit["records"][0]["organelle_match_passes"], serde_json::json!([1]));
            guarded.push(std::fs::read(&report.outputs[0].output).unwrap());
        }
        assert_eq!(guarded[0], guarded[1]);
        assert!(guarded[0].starts_with(b"@known-1/2\n"));

        // Admission must not override a same-record, same-target exclusion.
        decl["schema"] = serde_json::json!("ovasm.read-admission.v1");
        let admission = dir.join("admission.json");
        std::fs::write(&admission, serde_json::to_vec(&decl).unwrap()).unwrap();
        let error = run_with_options(bait, config("contradiction"), false, Some(&admission), Some(&manifest))
            .err().unwrap();
        assert!(error.to_string().contains("conflicting admission and source exclusion"));
        assert!(!dir.join("contradiction").exists());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn exact_read_admission_preserves_bait_and_original_quality_across_replay() {
        use sha2::{Digest, Sha256};

        let dir = std::env::temp_dir().join(format!("ovasm-read-admission-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let reads = dir.join("reads.fq");
        let proof = dir.join("proof.json");
        let manifest = dir.join("manifest.json");
        let digest = |bytes: &[u8]| format!("{:x}", Sha256::digest(bytes));
        let core = pseudo_random(150, 97);
        let extension = [&core[..135], &pseudo_random(15, 19)].concat();
        let partial = Rec {
            id: b"partial/2 source metadata".to_vec(),
            seq: [&core[..75], &pseudo_random(75, 83)].concat(),
            qual: Some([b'!'; 75].into_iter().chain([b'I'; 75]).collect()),
        };
        let mut data = Vec::new();
        write_rec(&mut data, &partial).unwrap();
        let mut admitted = data.clone();
        for i in 0..3 {
            write_rec(&mut data, &Rec {
                id: format!("known-{i}").into_bytes(),
                seq: extension.clone(),
                qual: Some(vec![b'J'; 150]),
            }).unwrap();
        }
        std::fs::write(&reads, data).unwrap();
        let evidence = br#"{"fixture":"exact partial original"}"#;
        std::fs::write(&proof, evidence).unwrap();
        let hex: String = partial.id.iter().map(|b| format!("{b:02x}")).collect();
        std::fs::write(&manifest, serde_json::to_vec(&serde_json::json!({
            "schema": "ovasm.read-admission.v1",
            "scope": "synthetic original record",
            "records": [{
                "target": "mito",
                "read_id_hex": hex,
                "sequence_sha256": digest(&partial.seq),
                "quality_sha256": digest(partial.qual.as_ref().unwrap()),
                "provenance": {"path": "proof.json", "sha256": digest(evidence)}
            }]
        })).unwrap()).unwrap();

        let config = |label: &str| {
            let mut cfg = test_config(&reads, dir.join(label), 3, false);
            cfg.params.numt_min_block = 40;
            cfg
        };
        let bait = bait_from(&core, 21);
        let baseline = run(bait.clone(), config("baseline")).unwrap();
        let baseline_reads = std::fs::read(dir.join("baseline/mito.fastq")).unwrap();
        assert!(baseline.iterations_run > 1);
        assert!(baseline.read_admission.is_none());
        assert_eq!(std::fs::read(dir.join("baseline/numt_candidates.fastq")).unwrap(), admitted);
        let mut expected = baseline_reads;
        expected.append(&mut admitted);
        for label in ["uncached", "cached"] {
            let mut cfg = config(label);
            if label == "cached" {
                cfg.replay_dir = Some(dir.join("replay"));
            }
            let report = run_with_options(bait.clone(), cfg, false, Some(&manifest), None).unwrap();
            assert_eq!(report.iterations_run, baseline.iterations_run);
            assert_eq!(report.outputs[0].recruitment_state, baseline.outputs[0].recruitment_state);
            assert_eq!(report.outputs[0].kept_reads, baseline.outputs[0].kept_reads + 1);
            assert_eq!(std::fs::read(dir.join(label).join("mito.fastq")).unwrap(), expected);
            assert_eq!(std::fs::read(dir.join(label).join("numt_candidates.fastq")).unwrap(),
                std::fs::read(dir.join("baseline/numt_candidates.fastq")).unwrap());
            let audit = serde_json::to_value(report.read_admission.unwrap()).unwrap();
            assert_eq!(audit["records"][0]["baseline"], "partial");
            assert_eq!(audit["records"][0]["status"], "admitted");
        }
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn optional_frontier_evidence_keeps_recruitment_and_source_outputs() {
        let dir = std::env::temp_dir().join(format!("ovasm-frontier-audit-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let reads = dir.join("reads.fa");
        let target = pseudo_random(150, 97);
        let background = pseudo_random(150, 83);
        let bait = bait_from(&target, 21);
        let known = std::str::from_utf8(&target).unwrap();
        let partial = [&target[..75], &background[75..]].concat();
        let partial = std::str::from_utf8(&partial).unwrap();
        let data = format!(">partial\n{partial}\n")
            + &(0..5200).map(|i| format!(">r{i}\n{known}\n")).collect::<String>();
        std::fs::write(&reads, data).unwrap();
        let config = |label: &str| {
            let mut cfg = test_config(&reads, dir.join(label), 3, false);
            cfg.params.numt_min_block = 40;
            cfg.extend_depth = 1.0;
            cfg
        };
        let standard = run(bait.clone(), config("standard")).unwrap();
        let audited = run_with_options(bait, config("audited"), true, None, None).unwrap();
        let relative = Path::new("source_candidates/frontier-evidence.jsonl");
        assert!(!dir.join("standard").join(relative).exists());
        assert_eq!(standard.outputs[0].recruitment_state, audited.outputs[0].recruitment_state);
        assert_eq!(standard.iterations[0].extended_from_reads, audited.iterations[0].extended_from_reads);
        for file in ["mito.fastq", "numt_candidates.fastq", "source_candidates/nuclear-insertion-candidates.jsonl"] {
            assert_eq!(std::fs::read(dir.join("standard").join(file)).unwrap(),
                       std::fs::read(dir.join("audited").join(file)).unwrap());
        }
        let evidence = &audited.source_candidates["frontier_evidence"];
        let subsampled = &evidence["targets"][0]["reasons"][0];
        assert_eq!(subsampled["reason"], "extension_subsampled");
        assert_eq!(subsampled["extension_records"],
            audited.outputs[0].recruited_reads - audited.iterations[0].extended_from_reads[0]);
        assert_eq!(subsampled["sampled"], 8);
        let rows = std::fs::read_to_string(dir.join("audited").join(relative)).unwrap();
        assert_eq!(rows.lines().count(), 8);
        for line in rows.lines() {
            let row: serde_json::Value = serde_json::from_str(line).unwrap();
            assert_eq!(row["reason"], "extension_subsampled");
            assert_eq!(row["in_final_partial_pool"], false);
            assert_eq!(row["flank_origin"], "unknown");
        }
        std::fs::remove_dir_all(dir).unwrap();
    }


    #[test]
    fn recruitment_state_requires_an_observed_closure() {
        let dir = std::env::temp_dir().join(format!("ovasm-recruit-state-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let reads = dir.join("reads.fa");
        let target = pseudo_random(150, 97);
        let background = pseudo_random(150, 83);
        let bait = bait_from(&target, 21);
        let data = format!(">target\n{}\n", std::str::from_utf8(&target).unwrap());
        std::fs::write(&reads, &data).unwrap();
        let config = |label, passes| test_config(&reads, dir.join(label), passes, false);

        let full = run(bait.clone(), config("full", 3)).unwrap();
        let exact = &full.outputs[0];
        assert_eq!(full.iterations_run, 1);
        assert_eq!(exact.stop_reason, "bait_complete");
        assert_eq!(exact.recruitment_state, RecruitmentState::Converged);
        assert!(exact.converged);
        let json = serde_json::to_value(exact).unwrap();
        assert_eq!(json["recruitment_state"], "converged");
        assert_eq!(json["converged"], true);

        let one = run(bait.clone(), config("one", 1)).unwrap();
        let one = &one.outputs[0];
        assert_eq!(one.stop_reason, "single_pass");
        assert_eq!(one.recruitment_state, RecruitmentState::Truncated);
        assert!(!one.converged);
        assert_eq!(std::fs::read(&one.output).unwrap(), std::fs::read(&exact.output).unwrap());

        let mut capped = config("output-capped", 3);
        capped.max_bases = Some(1);
        let capped = run(bait.clone(), capped).unwrap();
        assert!(capped.outputs[0].sampling_fraction < 1.0);
        assert_eq!(capped.outputs[0].recruitment_state, RecruitmentState::Converged);

        let partial = [&target[..75], &background[75..]].concat();
        std::fs::write(&reads, format!("{data}>partial\n{}\n",
            std::str::from_utf8(&partial).unwrap())).unwrap();
        let mut with_partial = config("partial", 3);
        with_partial.params.numt_min_block = 40;
        let partial = run(bait.clone(), with_partial).unwrap();
        assert_eq!(partial.numt_candidates, 1);
        assert_eq!(partial.outputs[0].stop_reason, "bait_complete");
        assert_eq!(partial.outputs[0].recruitment_state, RecruitmentState::Unresolved);
        assert_eq!(std::fs::read(&partial.outputs[0].output).unwrap(), std::fs::read(&exact.output).unwrap());

        let novel = [&target[..130], &background[130..]].concat();
        std::fs::write(&reads, format!("{data}>below-support\n{}\n",
            std::str::from_utf8(&novel).unwrap())).unwrap();
        let below_support = run(bait.clone(), config("below-support", 3)).unwrap();
        assert_eq!(below_support.outputs[0].recruited_reads, 2);
        assert_eq!(below_support.outputs[0].stop_reason, "bait_complete");
        assert_eq!(below_support.outputs[0].recruitment_state, RecruitmentState::Unresolved);

        let common = [&target[..], &background[..10]].concat();
        let rare = [&common[..], &background[10..30]].concat();
        let common = std::str::from_utf8(&common).unwrap();
        let rare = std::str::from_utf8(&rare).unwrap();
        std::fs::write(&reads, format!(
            "{data}>common1\n{common}\n>common2\n{common}\n>common3\n{common}\n>rare\n{rare}\n"
        )).unwrap();
        let unsupported_tail = run(bait.clone(), config("gain-and-unsupported-tail", 3)).unwrap();
        assert_eq!(unsupported_tail.iterations_run, 2);
        assert!(unsupported_tail.iterations[0].bait_kmers_added[0] > 0);
        assert_eq!(unsupported_tail.iterations[1].extended_from_reads[0], 0);
        assert_eq!(unsupported_tail.numt_candidates, 0);
        assert_eq!(unsupported_tail.outputs[0].recruited_reads, 5);
        assert_eq!(unsupported_tail.outputs[0].stop_reason, "bait_complete");
        assert_eq!(unsupported_tail.outputs[0].recruitment_state, RecruitmentState::Unresolved);

        let mut multi_bait = bait.clone();
        let growing = multi_bait.target("growing").unwrap();
        multi_bait.add_sequence(growing, &background[..130]);
        let second = std::str::from_utf8(&background).unwrap();
        std::fs::write(&reads, format!("{data}>grow1\n{second}\n>grow2\n{second}\n>grow3\n{second}\n")).unwrap();
        let mixed = run(multi_bait, config("mixed", 2)).unwrap();
        assert_eq!(mixed.iterations_run, 2);
        assert_eq!(mixed.outputs[0].stop_reason, "bait_complete");
        assert_eq!(mixed.outputs[growing].stop_reason, "iteration_limit");
        assert!(mixed.outputs.iter().all(|o| o.recruitment_state == RecruitmentState::Truncated));

        let text: String = (0..5200).map(|i| format!(">r{i}\n{}\n",
            std::str::from_utf8(&target).unwrap())).collect();
        std::fs::write(&reads, text).unwrap();
        let mut sampled = config("extension-sampled", 3);
        sampled.extend_depth = 1.0;
        let sampled = run(bait, sampled).unwrap();
        assert_eq!(sampled.outputs[0].recruited_reads, 5200);
        assert_eq!(sampled.outputs[0].kept_reads, 5200);
        assert!(sampled.iterations[0].extended_from_reads[0] < 5200);
        assert_eq!(sampled.outputs[0].stop_reason, "bait_complete");
        assert_eq!(sampled.outputs[0].recruitment_state, RecruitmentState::Unresolved);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn recruitment_guard_states_distinguish_budget_from_insufficient_evidence() {
        use RecruitmentState::{Converged, Truncated, Unresolved};
        let state = RecruitmentState::from_stop;
        assert_eq!(state("bootstrap_limit", false, false, true), Truncated);
        assert_eq!(state("bootstrap_limit", false, false, false), Unresolved);
        assert_eq!(state("size_cap", false, false, false), Truncated);
        assert_eq!(state("saturated", false, false, false), Unresolved);
        assert_eq!(state("growing", false, false, false), Unresolved);
        assert_eq!(state("seeded_from_reads", false, false, false), Unresolved);
        assert_eq!(state("bait_complete", false, true, false), Converged);
    }

    #[test]
    fn accepted_short_partial_reads_are_audited_without_source_claims() {
        let mt = pseudo_random(1000, 41); let pt = pseudo_random(1000, 42);
        let shared = pseudo_random(120, 43); let nuc = pseudo_random(30, 44);
        let mut bait = BaitSet::new(21);
        let m = bait.target("mitochondrion").unwrap(); let q = bait.target("plastid").unwrap();
        bait.add_sequence(m, &mt); bait.add_sequence(q, &pt);
        bait.add_sequence(m, &shared); bait.add_sequence(q, &shared);
        let junction = [&mt[880..1000], nuc.as_slice()].concat();
        let tied = [shared.as_slice(), nuc.as_slice()].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-partial-audit-{}",std::process::id()));
        std::fs::create_dir_all(&dir).unwrap(); let input = dir.join("reads.fa");
        let mut data = String::new();
        for i in 0..5 { data.push_str(&format!(">n{i}\n{}\n",String::from_utf8_lossy(&junction))); }
        data.push_str(&format!(">shared\n{}\n",String::from_utf8_lossy(&tied)));
        std::fs::write(&input,data).unwrap();
        let make_cfg = |label:&str, iterations, replay: bool| RecruitConfig {
            bait_growth_guard:false,replay_dir:replay.then(|| dir.join(format!("cache-{label}"))),inputs:vec![input.clone()],
            params:ClassifyParams {min_cover:0.8,min_hit_frac:0.2,numt_min_block:usize::MAX,block_gap:40,min_distinct:0.0},
            iterations,extend_min_count:3,auto_shallow_edge_support:false,extend_depth:200.0,saturation:0.05,
            target_depth:None,salt:0,out_dir:dir.join(label),bootstrap:false,extend_gate:false,max_read_depth:None,
            max_bases:None,mates_together:false,kmer_gate:false,gate_fold:None,nuclear_depth:None,genome_size:None,growth_bound:None,precomputed_gate:None,prebuilt_replay:None,restore_qualities:true
        };
        let report = run(bait.clone(), make_cfg("one",1,false)).unwrap();
        assert_eq!(report.outputs[0].recruited_reads,6); assert_eq!(report.outputs[1].recruited_reads,1);
        let read_audit = |label:&str| -> serde_json::Value {
            serde_json::from_slice(&std::fs::read(dir.join(label).join("source_candidates/accepted-partial.json")).unwrap()).unwrap()
        };
        let audit = read_audit("one");
        assert_eq!(audit["targets"][0]["total"],6); assert_eq!(audit["targets"][1]["total"],1);
        assert_eq!(audit["targets"][0]["samples"][0]["unexplained_intervals"],serde_json::json!([[120,150]]));
        assert_eq!(audit["targets"][0]["samples"][0]["flank_origin"],"unknown");
        assert_eq!(report.numt_candidates,0);
        run(bait.clone(),make_cfg("one-replay",1,true)).unwrap();
        assert_eq!(audit,read_audit("one-replay"));
        let uncached = run(bait.clone(),make_cfg("multi",3,false)).unwrap();
        let replayed = run(bait,make_cfg("multi-replay",3,true)).unwrap();
        assert!(uncached.iterations_run > 1 && replayed.iterations_run > 1);
        assert_eq!(read_audit("multi"),read_audit("multi-replay"));
    }

    #[test]
    fn accepted_partial_sample_is_bounded_and_order_independent() {
        let mut a = AcceptedPartialAudit::default(); let mut b = AcceptedPartialAudit::default();
        let rows:Vec<_> = (0..1001).map(|i|(format!("read{}",i % 401),format!("ACGT{}",i))).collect();
        for (id,seq) in &rows { a.offer(name_key(id.as_bytes()),id.as_bytes(),seq.as_bytes()); }
        for (id,seq) in rows.iter().rev() { b.offer(name_key(id.as_bytes()),id.as_bytes(),seq.as_bytes()); }
        assert_eq!(a.total,1001); assert_eq!(b.total,1001);
        a.samples.sort_unstable();a.samples.truncate(100);
        b.samples.sort_unstable();b.samples.truncate(100);
        assert_eq!(a.samples,b.samples); assert_eq!(a.samples.len(),100);
    }

    #[test]
    fn reads_growing_past_a_stopped_walk_stop_the_target() {
        // JN-L's mitochondrion after its walk stopped at pass 3: 1.96 M to 2.48 M reads
        assert!(stopped_walk_overgrown(true, 1_962_195, 2_475_819));
        // its walk going on: no bound from this rule
        assert!(!stopped_walk_overgrown(false, 1_962_195, 2_475_819));
        // gaps closing by the reads' own edges: a few percent a pass
        assert!(!stopped_walk_overgrown(true, 2_000_000, 2_080_000));
        assert!(!stopped_walk_overgrown(true, 0, 100));
    }

    #[test]
    fn a_gain_spike_while_the_walk_closes_is_not_runaway() {
        // Lepiota venenata SRR30015126, pass 3: ends 342 -> 337
        assert!(runaway_growth(Some(7_156), 22_084, 0, false));
        assert!(!runaway_growth(Some(7_156), 22_084, 0, true));
        assert!(!runaway_growth(Some(20_000), 15_001, 0, false));
    }

    #[test]
    fn mates_may_close_a_few_gaps_whatever_the_pass_added() {
        // ZM4's mitochondrion, pass 2: 1,454 k-mers from mates against its own 1,332
        assert!(1_454 <= mate_cap(1_332));
        // above the allowance, the pass's own extension bounds them as before
        assert_eq!(mate_cap(10_000), 10_000);
        // JN-L's plastid at pass 3: 2,820 against its own 86 stays refused
        assert!(2_820 > mate_cap(86));
    }

    #[test]
    fn the_walks_gap_filling_is_not_growth() {
        // ZM4's mitochondrion (`run short`), pass 1: the walk's 186,208 k-mers and the reads' 2,883
        let present = previous_gain(None, Some(103_784));
        assert!(runaway_growth(present, 189_091, 0, false));
        assert!(!runaway_growth(present, reads_gain(189_091, 186_208, 0), 0, false));
        // the reads' own growth still counts, the k-mers about to join with it
        assert_eq!(reads_gain(189_091, 186_208, 160_000), 162_883);
        assert!(runaway_growth(present, reads_gain(189_091, 186_208, 160_000), 0, false));
        assert_eq!(reads_gain(10, 20, 5), 5);
    }

    #[test]
    fn a_first_pass_gain_is_weighed_against_the_bait_at_depth() {
        // first passes (bait k-mers at depth, gain): oat SAMEA111508749's mitochondrion stops
        assert!(runaway_growth(previous_gain(None, Some(338_658)), 962_196, 0, false));
        // ZM4, Nipponbare, JN-L (`run short`) and rice SAMEA115396717 (pan) go on
        for (present, gain) in [(103_784, 117_264), (130_738, 105_067), (190_571, 135_385), (369_042, 17_183)] {
            assert!(!runaway_growth(previous_gain(None, Some(present)), gain, 0, false));
        }
        // later passes, and targets without the k-mer gate, are as before
        assert_eq!(previous_gain(Some(7_156), Some(338_658)), Some(7_156));
        assert_eq!(previous_gain(None, None), None);
    }

    #[test]
    fn runaway_gain_detects_jnl_but_keeps_closing_organelle_frontiers() {
        assert!(!runaway_bait_gain(Some(20_000), 15_001, 0));
        assert!(runaway_bait_gain(Some(20_000), 15_000 + 15_001, 0));
        // Recorded JN-L gains before 76 million reads were recruited.
        assert!(!runaway_bait_gain(None, 141_275, 0));
        assert!(!runaway_bait_gain(Some(141_275), 152_343, 0));
        assert!(runaway_bait_gain(Some(152_343), 492_828, 0));
        // WL354's complete organelle approaches closure without this growth.
        for (a, b) in [(82_929, 83_137), (83_137, 13_740), (13_740, 1_531)] {
            assert!(!runaway_bait_gain(Some(a), b, 0));
        }
        assert!(!runaway_bait_gain(Some(0), 19_999, 0));
        assert!(!runaway_bait_gain(Some(20_000), 30_000, 0));
        assert!(runaway_bait_gain(Some(20_000), 30_001, 0));
        // Musa-scale megabase bait (4M target k-mers -> floor = 200,000)
        assert!(!runaway_bait_gain(Some(25_000), 199_999, 4_000_000));
        assert!(runaway_bait_gain(Some(25_000), 200_000, 4_000_000));
    }

    #[test]
    fn two_targets_sharing_half_their_bait_are_measured_on_their_own_kmers() {
        // a mitochondrion at 20x whose bait is half plastid-derived (its own 3 kb and 3 kb of the
        // plastid), the plastid at 200x: the shared k-mers stand at the plastid's depth
        let own = pseudo_random(3000, 51);
        let plastid = pseudo_random(6000, 52);
        let table = crate::frontier::KmerCounts::with_k(20, 21);
        for (seq, copies) in [(&own, 20), (&plastid, 200)] {
            for _ in 0..copies {
                for (_, km) in CanonicalKmers::new(seq, 21) {
                    table.add(km);
                }
            }
        }
        let windows = |s: &'static [u8]| -> Vec<&'static [u8]> { (0..s.len() - 150).step_by(10).map(|a| &s[a..a + 150]).collect() };
        let own: &'static [u8] = Box::leak(own.into_boxed_slice());
        let plastid: &'static [u8] = Box::leak(plastid.into_boxed_slice());
        let mut bait = BaitSet::new(21);
        let (m, p) = (bait.target("mitochondrion").unwrap(), bait.target("plastid").unwrap());
        bait.add_sequence(m, own);
        bait.add_sequence(m, &plastid[..3000]);
        bait.add_sequence(p, plastid);
        bait.prepare_lookup();
        let mut reads_m = windows(own);
        reads_m.extend(windows(&plastid[..3000]));
        let reads_p = windows(plastid);
        let reads = |t: usize| if t == m { reads_m.clone() } else { reads_p.clone() };
        // on its own k-mers each target stands at its own depth
        let mine = kmer_depth(&table, &bait, m, &reads(m), true).unwrap();
        assert!((mine - 20.0).abs() < 2.0, "{mine}");
        let theirs = kmer_depth(&table, &bait, p, &reads(p), true).unwrap();
        assert!((theirs - 200.0).abs() < 10.0, "{theirs}");
        // both placed at the plastid's depth: the mitochondrion is measured again, the plastid
        // keeps its depth
        let mut d = vec![None; 2];
        d[m] = Some(200.0);
        d[p] = Some(200.0);
        let again = resolve_shared_depths(&mut d, |t| kmer_depth(&table, &bait, t, &reads(t), true));
        assert_eq!(again, vec![m]);
        assert!((d[m].unwrap() - 20.0).abs() < 2.0, "{d:?}");
        assert!((d[p].unwrap() - 200.0).abs() < 10.0, "{d:?}");
        // fewer own k-mers than `MIN_EXCLUSIVE_KMERS`: no exclusive depth, the shared one stays
        let mut small = BaitSet::new(21);
        let (m2, p2) = (small.target("mitochondrion").unwrap(), small.target("plastid").unwrap());
        small.add_sequence(m2, &own[..500]);
        small.add_sequence(m2, &plastid[..3000]);
        small.add_sequence(p2, plastid);
        small.prepare_lookup();
        let mut reads_small = windows(&own[..500]);
        reads_small.extend(windows(&plastid[..3000]));
        assert_eq!(kmer_depth(&table, &small, m2, &reads_small, true), None);
    }

    #[test]
    fn the_kmer_gate_lets_organelle_sequence_extend_and_keeps_the_nucleus_out() {
        // an organelle at 200x, its bait the first 1,000 bp; the nucleus at 5x, joined to the
        // organelle's 900-1,000 bp by a NUMT
        let organelle = pseudo_random(2000, 41);
        let nucleus = pseudo_random(1000, 42);
        let table = crate::frontier::KmerCounts::with_k(20, 21);
        let count = |seq: &[u8], copies: usize| {
            for _ in 0..copies {
                for (_, km) in CanonicalKmers::new(seq, 21) {
                    table.add(km);
                }
            }
        };
        count(&organelle, 200);
        count(&nucleus, 5);
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &organelle[..1000]);
        bait.prepare_lookup();
        let reads: Vec<&[u8]> = (0..800).step_by(20).map(|a| &organelle[a..a + 150]).collect();
        let depth = kmer_depth(&table, &bait, t, &reads, false).unwrap();
        assert!((depth - 200.0).abs() < 10.0, "{depth}");
        // 120 bp on the bait and 30 bp further into the organelle: extends
        assert!(kmer_extends(&table, &bait, t, &organelle[880..1030], depth, KMER_GATE_FLOOR * depth, false));
        assert!(kmer_extends(&table, &bait, t, &organelle[880..1030], depth, KMER_GATE_FLOOR * depth, true));
        // 120 bp on the bait and 30 bp into the nucleus past the NUMT: does not
        let numt_edge = [&organelle[880..1000], &nucleus[..30]].concat();
        assert!(!kmer_extends(&table, &bait, t, &numt_edge, depth, KMER_GATE_FLOOR * depth, false));
    }

    #[test]
    fn a_mate_past_the_edge_extends_and_one_in_the_nucleus_does_not() {
        // an organelle at 200x, its bait the first 1,000 bp; the nucleus at 5x
        let organelle = pseudo_random(2000, 51);
        let nucleus = pseudo_random(1000, 52);
        let table = crate::frontier::KmerCounts::with_k(20, 21);
        for (seq, copies) in [(&organelle, 200), (&nucleus, 5)] {
            for _ in 0..copies {
                for (_, km) in CanonicalKmers::new(seq, 21) {
                    table.add(km);
                }
            }
        }
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &organelle[..1000]);
        bait.prepare_lookup();
        let floor = KMER_GATE_FLOOR * 200.0;
        // past the edge, no bait in it: extends (a read the bait would not take)
        assert!(mate_extends(&table, &bait, t, &organelle[1100..1250], 200.0, floor));
        // inside the bait: adds nothing, not taken
        assert!(!mate_extends(&table, &bait, t, &organelle[100..250], 200.0, floor));
        // in the nucleus: not taken
        assert!(!mate_extends(&table, &bait, t, &nucleus[100..250], 200.0, floor));
        // the mates' pair key, whole-name mates and /1 /2 mates alike
        assert_eq!(pair_key(b"SRR1.7 A:1:2 length=150"), pair_key(b"SRR1.7 A:1:2 length=150"));
        assert_eq!(pair_key(b"run/7/1"), pair_key(b"run/7/2"));
        assert_ne!(pair_key(b"SRR1.7 x"), pair_key(b"SRR1.8 x"));
        // offered by the scan: only the mate of a recruited pair, only past the edge
        let pairs = vec![[pair_key(b"SRR1.7")].into_iter().collect::<FxHashSet<u64>>()];
        let depth = [Some(200.0)];
        let fl = [Some(floor)];
        let reach = MateReach { pairs: &pairs, table: &table, depth: &depth, floor: &fl };
        let mut out: Vec<Sample<MATE_READS>> = vec![Sample::default()];
        let rec = |id: &[u8], seq: &[u8]| Rec { id: id.to_vec(), seq: seq.to_vec(), qual: None };
        { let r = rec(b"SRR1.7 x", &organelle[1100..1250]); MateReach::take(reach.matches(&r.id, || &r.seq[..], &bait), &r, &mut out); }
        { let r = rec(b"SRR1.8 x", &organelle[1300..1450]); MateReach::take(reach.matches(&r.id, || &r.seq[..], &bait), &r, &mut out); }
        { let r = rec(b"SRR1.7 x", &nucleus[100..250]); MateReach::take(reach.matches(&r.id, || &r.seq[..], &bait), &r, &mut out); }
        assert_eq!(out[0].reads(), vec![&organelle[1100..1250]]);
    }

    #[test]
    fn mates_are_sampled_together_only_when_asked() {
        let (a, b) = (b"SRR13333747.1 1/1".as_slice(), b"SRR13333747.1 1/2".as_slice());
        assert_eq!(sample_name(a, true), sample_name(b, true));
        assert_eq!(unit_hash(sample_name(a, true), 3), unit_hash(sample_name(b, true), 3));
        assert_eq!(sample_name(a, false), a);
        assert_ne!(unit_hash(sample_name(a, false), 3), unit_hash(sample_name(b, false), 3));
    }

    #[test]
    fn slash_mates_share_sampling_decisions_without_changing_other_names() {
        let a = b"instrument/read/1";
        let b = b"instrument/read/2";
        assert_eq!(sample_name(a, true), b"instrument/read");
        assert_eq!(sample_name(b, true), b"instrument/read");
        for salt in [0, 3, u64::MAX] {
            let ha = unit_hash(sample_name(a, true), salt);
            let hb = unit_hash(sample_name(b, true), salt);
            assert_eq!(ha, hb);
            for fraction in [0.1, 0.5, 0.9] { assert_eq!(ha < fraction, hb < fraction); }
        }
        assert_eq!(sample_name(b"instrument/read/12", true), b"instrument/read/12");
        assert_eq!(sample_name(b"instrument/1/read", true), b"instrument/1/read");
        assert_eq!(sample_name(b"plain", true), b"plain");
        assert_eq!(sample_name(b"/1", true), b"/1");
        assert_eq!(sample_name(b"/2", true), b"/2");
        assert_eq!(sample_name(b"x/1 comment", true), b"x");
        assert_eq!(sample_name(a, false), a);
        assert_eq!(sample_name(b, false), b);
    }

    #[test]
    fn unchanged_keys_preserve_calls_across_competing_target_growth() {
        let a = pseudo_random(2000, 601);
        let b = pseudo_random(2000, 602);
        let mut bait = bait_from(&a[..400], 21);
        bait.target("plastid").unwrap();
        bait.track_changes();
        let mut flanked = pseudo_random(1500, 603);
        flanked.extend_from_slice(&a);
        flanked.extend(pseudo_random(1500, 604));
        let reads = [&a[..], &b[..], &a[..300], &flanked[..], &b[400..800]];
        for (target, sequence) in [(0, &a[..]), (1, &a[..]), (1, &b[..])] {
            let old: Vec<_> = reads
                .iter()
                .map(|r| classify(r, &bait, &params()).0)
                .collect();
            bait.add_sequence(target, sequence);
            let delta = bait.take_changes();
            for (read, previous) in reads.iter().zip(old) {
                let changed = CanonicalKmers::new(read, 21).any(|(_, key)| delta.get(key) != 0);
                let replayed = if changed {
                    classify(read, &bait, &params()).0
                } else {
                    previous
                };
                assert_eq!(replayed, classify(read, &bait, &params()).0);
            }
        }
    }

    #[test]
    fn reads_skipped_by_their_cover_bound_keep_the_calls_of_a_full_reclassification() {
        // a repeat in every "nuclear" read; bait grows by organelle pieces and by the repeat
        let organelle = pseudo_random(30_000, 701);
        let repeat = pseudo_random(60, 702);
        let mut reads: Vec<Vec<u8>> = Vec::new();
        for i in 0..60u64 {
            let mut r = pseudo_random(3000, 800 + i);
            let at = (i as usize * 37) % 2900;
            r[at..at + 60].copy_from_slice(&repeat);
            if i % 5 == 0 {
                // a NUMT-like read: 600 bp of organelle in nuclear flanks
                let o = (i as usize * 401) % 29_000;
                r[1000..1600].copy_from_slice(&organelle[o..o + 600]);
            }
            reads.push(r);
        }
        for i in 0..20 {
            reads.push(organelle[i * 1400..i * 1400 + 3000].to_vec());
        }
        let p = ClassifyParams {
            min_distinct: 0.0,
            min_cover: 0.8,
            min_hit_frac: 0.2,
            numt_min_block: 300,
            block_gap: 50,
        };
        let mut bait = bait_from(&organelle[..2000], 21);
        bait.target("plastid").unwrap();
        bait.track_changes();
        let (mut calls, mut bounds): (Vec<Call>, Vec<u16>) = reads
            .iter()
            .map(|r| {
                let (c, s) = classify(r, &bait, &p);
                (c, s.cover as u16)
            })
            .unzip();
        let mut skipped = 0;
        let pieces: Vec<(usize, Vec<u8>)> = (0..14)
            .map(|i| (0, organelle[2000 + i * 2000..4000 + i * 2000].to_vec()))
            .chain([(0, repeat[..40].to_vec()), (1, repeat.clone()), (1, organelle[100..900].to_vec())])
            .collect();
        for (target, piece) in pieces {
            bait.add_sequence(target, &piece);
            bait.prepare_lookup();
            let delta = bait.take_changes();
            for (i, r) in reads.iter().enumerate() {
                let fresh = classify(r, &bait, &p);
                if let Some(added) = added_cover(r, &delta, p.block_gap) {
                    match still_other(calls[i], bounds[i], added, r.len(), &p) {
                        Some(b) => {
                            skipped += 1;
                            assert!(b as usize >= fresh.1.cover, "bound {b} below cover {}", fresh.1.cover);
                            bounds[i] = b;
                        }
                        None => {
                            calls[i] = fresh.0;
                            bounds[i] = fresh.1.cover as u16;
                        }
                    }
                }
                assert_eq!(calls[i], fresh.0, "read {i}");
            }
        }
        assert!(skipped > 30, "the bound skipped only {skipped} reclassifications");
    }

    fn bait_from(seq: &[u8], k: usize) -> BaitSet {
        let mut b = BaitSet::new(k);
        let t = b.target("mito").unwrap();
        b.add_sequence(t, seq);
        b.targets[t].seed_length = seq.len() as u64;
        b
    }

    fn params() -> ClassifyParams {
        ClassifyParams {
            min_distinct: 0.0,
            min_cover: 0.8,
            min_hit_frac: 0.2,
            numt_min_block: 40,
            block_gap: 10,
        }
    }

    fn pseudo_random(n: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x % 4) as usize]
            })
            .collect()
    }

    #[test]
    fn organelle_read_is_recruited() {
        let genome = pseudo_random(2000, 7);
        let bait = bait_from(&genome, 15);
        let (call, score) = classify(&genome[100..600], &bait, &params());
        assert_eq!(call, Call::Organelle(1));
        assert!(score.cover_frac > 0.99);
    }

    #[test]
    fn presence_index_preserves_calls_and_scores_across_read_contexts() {
        for (k, gap, hit, numt) in [
            (21, 50, 0.2, 1000),
            (15, 200, 0.05, 2000),
            (21, 40, 0.2, usize::MAX),
            (31, 0, 0.2, 40),
        ] {
            let shared = pseudo_random(2500, 39);
            let mut exact = BaitSet::new(k);
            let mut reads = vec![Vec::new(), vec![b'N'; 300], pseudo_random(5000, 99)];
            for i in 0..8 {
                let t = exact.target(&format!("target{i}")).unwrap();
                let genome = pseudo_random(5000, 7 + i);
                exact.add_sequence(t, &genome);
                exact.add_sequence(t, &shared);
                reads.push(genome.clone());
                let mut flanked = pseudo_random(2500, 101);
                flanked.extend_from_slice(&genome[1000..3500]);
                flanked.extend(pseudo_random(2500, 103));
                reads.push(flanked);
                let mut with_gap = genome;
                with_gap[2000..2500].fill(b'N');
                reads.push(with_gap);
            }
            reads.push(shared);
            let reverse_reads: Vec<Vec<u8>> = reads
                .iter()
                .map(|r| {
                    r.iter()
                        .rev()
                        .map(|b| match b {
                            b'A' => b'T',
                            b'C' => b'G',
                            b'G' => b'C',
                            b'T' => b'A',
                            _ => b'N',
                        })
                        .collect()
                })
                .collect();
            reads.extend(reverse_reads);
            let mut indexed = exact.clone();
            indexed.prepare_lookup();
            let p = ClassifyParams {
                min_distinct: 0.0,
                min_cover: 0.8,
                min_hit_frac: hit,
                numt_min_block: numt,
                block_gap: gap,
            };
            for read in &reads {
                let (a, x) = classify(read, &exact, &p);
                let (b, y) = classify(read, &indexed, &p);
                assert_eq!(a, b);
                assert_eq!(x.cover_frac.to_bits(), y.cover_frac.to_bits());
                assert_eq!(x.hit_frac.to_bits(), y.hit_frac.to_bits());
                assert_eq!(x.longest_block, y.longest_block);
            }
        }
    }

    #[test]
    fn nuclear_read_is_ignored() {
        let genome = pseudo_random(2000, 7);
        let bait = bait_from(&genome, 15);
        let nuclear = pseudo_random(500, 99);
        assert_eq!(classify(&nuclear, &bait, &params()).0, Call::Other);
    }

    #[test]
    fn mt_depth_band_stays_below_the_plastid() {
        // Rubus caesius: mitochondrion 531x, plastid 6,445x
        let core = [Some(531.0), Some(6445.0)];
        let (lo, hi) = mt_depth_band(&core, 0, 0b10).unwrap();
        assert!((lo - 265.5).abs() < 1e-9 && (hi - 1062.0).abs() < 1e-9);
        // a plastid at exactly five times: the band ends at half its depth
        let core = [Some(100.0), Some(500.0)];
        assert_eq!(mt_depth_band(&core, 0, 0b10), Some((50.0, 200.0)));
        let core = [Some(100.0), Some(150.0)];
        assert_eq!(mt_depth_band(&core, 0, 0b10), Some((50.0, 75.0)));
        assert_eq!(mt_depth_band(&[None, Some(500.0)], 0, 0b10), None);
    }

    #[test]
    fn organelle_segment_with_foreign_flanks_is_a_numt_candidate() {
        let genome = pseudo_random(2000, 7);
        let bait = bait_from(&genome, 15);
        let mut read = pseudo_random(200, 11);
        read.extend_from_slice(&genome[500..600]);
        read.extend(pseudo_random(200, 13));
        let (call, score) = classify(&read, &bait, &params());
        assert_eq!(call, Call::NumtCandidate(0));
        assert!(score.longest_block >= 90);
    }

    #[test]
    fn error_clusters_are_bridged_but_not_without_gap_tolerance() {
        // Isolated errors cost one base of block coverage; what breaks coverage on raw ONT is
        // error-dense stretches where no error-free k-mer fits. Every 100 bp here carries six
        // errors 7 bp apart (positions 40..75), leaving a ~36 bp hit-free hole.
        let genome = pseudo_random(3000, 7);
        let bait = bait_from(&genome, 15);
        let mut noisy = genome[500..1500].to_vec();
        for seg in (0..noisy.len()).step_by(100) {
            for off in [40, 47, 54, 61, 68, 75] {
                if let Some(b) = noisy.get_mut(seg + off) {
                    *b = if *b == b'A' { b'C' } else { b'A' };
                }
            }
        }
        let bridged = ClassifyParams {
            min_distinct: 0.0,
            min_cover: 0.8,
            min_hit_frac: 0.05,
            numt_min_block: 5000,
            block_gap: 50,
        };
        assert_eq!(classify(&noisy, &bait, &bridged).0, Call::Organelle(1));
        let strict = ClassifyParams {
            min_distinct: 0.0,
            block_gap: 0,
            ..bridged
        };
        assert_eq!(classify(&noisy, &bait, &strict).0, Call::Other);
    }

    #[test]
    fn exact_hits_break_coverage_ties_and_identical_copies_go_to_both() {
        let mito = pseudo_random(2000, 7);
        let mut plastid = pseudo_random(2000, 21);
        plastid[800..1000].copy_from_slice(&mito[800..1000]); // MTPT-like shared segment
        let snv = 900; // the plastid copy differs by one SNV
        plastid[snv] = if mito[snv] == b'A' { b'C' } else { b'A' };
        let mut bait = BaitSet::new(15);
        let (m, c) = (
            bait.target("mito").unwrap(),
            bait.target("plastid").unwrap(),
        );
        bait.add_sequence(m, &mito);
        bait.add_sequence(c, &plastid);
        let p = ClassifyParams {
            min_distinct: 0.0,
            min_cover: 0.8,
            min_hit_frac: 0.2,
            numt_min_block: 5000,
            block_gap: 40,
        };
        // A mito read spanning the SNV: both targets are fully covered once the gap is bridged,
        // but the mito copy has more exact hits.
        assert_eq!(
            classify(&mito[850..950], &bait, &p).0,
            Call::Organelle(1 << m)
        );
        // A read from the identical part fits both equally and is assigned to both.
        assert_eq!(
            classify(&mito[810..880], &bait, &p).0,
            Call::Organelle((1 << m) | (1 << c))
        );
    }

    #[test]
    fn an_empty_pass_file_has_no_records() {
        let dir = std::env::temp_dir().join(format!("ovasm-empty-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(".pass.mitochondrion.fastq");
        std::fs::write(&path, b"").unwrap();
        let mut n = 0;
        for_each_rec(&path, |_| n += 1).unwrap();
        assert_eq!(n, 0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_distant_seed_is_bootstrapped_from_deep_partial_reads_only() {
        // The mitochondrion's seed is one 1.5 kb gene, so no 3 kb read reaches 80% cover; the
        // plastid seed is complete. A nuclear insertion of the same gene (NUMT) at nuclear depth
        // must not bootstrap the mitochondrion, nor may plastid reads.
        let mito = pseudo_random(12_000, 7);
        let plastid = pseudo_random(20_000, 21);
        let mut nuclear = pseudo_random(300_000, 33);
        let gene = mito[5000..6500].to_vec();
        nuclear[150_000..151_500].copy_from_slice(&gene);
        let circular_reads = |g: &[u8], step: usize, tag: &str| -> Vec<(String, Vec<u8>)> {
            let circ = [g, &g[..3000]].concat();
            (0..g.len())
                .step_by(step)
                .enumerate()
                .map(|(i, st)| (format!("{tag}{i}"), circ[st..st + 3000].to_vec()))
                .collect()
        };
        let mut reads = circular_reads(&mito, 30, "m"); // 100x
        reads.extend(circular_reads(&plastid, 10, "p")); // 300x
        reads.extend(
            (0..nuclear.len() - 3000)
                .step_by(1500)
                .enumerate()
                .map(|(i, st)| (format!("n{i}"), nuclear[st..st + 3000].to_vec())),
        ); // 2x, three reads span the NUMT
        let dir = std::env::temp_dir().join(format!("ovasm-boot-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let text: String = reads
            .iter()
            .map(|(id, s)| format!(">{id}\n{}\n", std::str::from_utf8(s).unwrap()))
            .collect();
        std::fs::write(&fa, text).unwrap();
        let mut bait = BaitSet::new(21);
        let (m, c) = (
            bait.target("mitochondrion").unwrap(),
            bait.target("plastid").unwrap(),
        );
        bait.add_sequence(m, &gene);
        bait.add_sequence(c, &plastid);
        bait.targets[m].seed_length = mito.len() as u64;
        bait.targets[c].seed_length = plastid.len() as u64;
        let cfg = |bootstrap| RecruitConfig {
            bait_growth_guard: false,
            replay_dir: None,
            inputs: vec![fa.clone()],
            params: ClassifyParams {
                min_distinct: 0.0,
                min_cover: 0.8,
                min_hit_frac: 0.2,
                numt_min_block: 1000,
                block_gap: 50,
            },
            iterations: 40,
            extend_min_count: 3,
            auto_shallow_edge_support: false,
            extend_depth: 200.0,
            saturation: 0.05,
            target_depth: None,
            salt: 0,
            out_dir: dir.join(format!("boot{bootstrap}")),
            bootstrap,
            extend_gate: false,
            max_read_depth: None,
            max_bases: None,
            mates_together: false,
            kmer_gate: false,
            gate_fold: None,
            nuclear_depth: None,
            genome_size: None,
            growth_bound: None,
            precomputed_gate: None,
            prebuilt_replay: None,
            restore_qualities: true,
        };
        let ids = |path: &str| {
            let mut v = Vec::new();
            for_each_rec(Path::new(path), |r| {
                v.push(String::from_utf8(r.id).unwrap())
            })
            .unwrap();
            v
        };
        let plain = run(bait.clone(), cfg(false)).unwrap();
        assert_eq!(
            plain.outputs[m].recruited_reads, 0,
            "the gene alone recruits nothing"
        );
        // replayed passes write no NUMT candidates: the bootstrap takes them from the cache
        let mut replayed = cfg(true);
        replayed.out_dir = dir.join("boot-replayed");
        replayed.replay_dir = Some(dir.join("boot-cache"));
        let cached = run(bait.clone(), replayed).unwrap();
        let boot = run(bait, cfg(true)).unwrap();
        assert_same_recruitment(&boot, &cached);
        let got = ids(&boot.outputs[m].output);
        assert_eq!(got.len(), 400, "every mitochondrial read");
        assert!(got.iter().all(|id| id.starts_with('m')), "{got:?}");
        assert!(boot
            .iterations
            .iter()
            .any(|it| it.bootstrapped_from_reads[m] > 0));
        assert!(boot
            .iterations
            .iter()
            .all(|it| it.bootstrapped_from_reads[c] == 0));
        let pt = ids(&boot.outputs[c].output);
        assert_eq!(pt.len(), 2000);
        assert!(pt.iter().all(|id| id.starts_with('p')));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn successive_mitochondrial_leftovers_can_bootstrap_after_bait_growth() {
        let main = pseudo_random(12_000, 307);
        let mut second = pseudo_random(10_000, 341);
        let mut third = pseudo_random(10_000, 342);
        let mut nuclear = pseudo_random(300_000, 333);
        let gene_a = pseudo_random(1_500, 345);
        let gene_b = pseudo_random(1_500, 346);
        second[2000..3500].copy_from_slice(&gene_a);
        second[6000..7500].copy_from_slice(&gene_b);
        third[4000..5500].copy_from_slice(&gene_b);
        nuclear[150_000..151_500].copy_from_slice(&gene_b);
        let mut fasta = circle_reads(&main, 30, "m");
        fasta.push_str(&circle_reads(&second, 30, "s"));
        fasta.push_str(&circle_reads(&third, 30, "t"));
        fasta.push_str(&linear_reads(&nuclear, 1500, "n"));
        let dir = std::env::temp_dir().join(format!("ovasm-two-leftovers-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, fasta).unwrap();
        let mut bait = BaitSet::new(21);
        let m = bait.target("mitochondrion").unwrap();
        bait.add_sequence(m, &main);
        bait.add_sequence(m, &gene_a);
        bait.targets[m].seed_length = 32_000;
        let mut cfg = test_config(&fa, dir.join("out"), 40, false);
        cfg.bootstrap = true;
        cfg.auto_shallow_edge_support = true;
        cfg.extend_depth = 200.0;
        cfg.saturation = 0.05;
        let rep = run(bait, cfg).unwrap();
        assert_eq!(count_reads(&rep.outputs[m].output, b's'), 334);
        assert_eq!(count_reads(&rep.outputs[m].output, b't'), 334);
        assert_eq!(count_reads(&rep.outputs[m].output, b'n'), 0);
        assert_eq!(rep.iterations.iter().filter(|it| it.bootstrapped_from_reads[m] > 0).count(), 2);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn bootstrap_sequence_dedup_rejects_duplicate_and_reverse_complement() {
        let seq = b"AACCGTACGTAA".to_vec();
        let reverse = b"TTACGTACGGTT".to_vec();
        let reads = vec![seq.clone(), seq, reverse];
        assert_eq!(unique_bootstrap_sequences(&reads).len(), 1);
    }

    #[test]
    fn third_mitochondrial_leftover_retry_is_bounded_and_recovers_four_circles() {
        let main = pseudo_random(12_000, 307);
        let mut second = pseudo_random(10_000, 341);
        let mut third = pseudo_random(10_000, 342);
        let mut fourth = pseudo_random(10_000, 343);
        let mut nuclear = pseudo_random(300_000, 333);
        let gene_a = pseudo_random(1_500, 345);
        let gene_b = pseudo_random(1_500, 346);
        let gene_c = pseudo_random(1_500, 347);
        second[2000..3500].copy_from_slice(&gene_a);
        second[6000..7500].copy_from_slice(&gene_b);
        third[2000..3500].copy_from_slice(&gene_b);
        third[6000..7500].copy_from_slice(&gene_c);
        fourth[4000..5500].copy_from_slice(&gene_c);
        nuclear[150_000..151_500].copy_from_slice(&gene_b);
        let mut fasta = circle_reads(&main, 30, "m");
        fasta.push_str(&circle_reads(&second, 30, "s"));
        fasta.push_str(&circle_reads(&third, 30, "t"));
        // Keep all reads except four out of five reads fully spanning gene_c:
        // this models uneven coverage while retaining target-depth flanks.
        let circ = [&fourth[..], &fourth[..3000]].concat();
        let mut fourth_count = 0usize;
        let mut seed_seen = 0usize;
        for (i, st) in (0..fourth.len()).step_by(30).enumerate() {
            let overlaps = st.max(4000) < (st + 3000).min(5500);
            let overlap = if overlaps { (st + 3000).min(5500) - st.max(4000) } else { 0 };
            if overlap >= 1000 { seed_seen += 1; if seed_seen % 5 != 0 { continue; } }
            fasta.push_str(&format!(">f{i}\n{}\n", std::str::from_utf8(&circ[st..st+3000]).unwrap()));
            fourth_count += 1;
        }
        fasta.push_str(&linear_reads(&nuclear, 1500, "n"));
        let dir = std::env::temp_dir().join(format!("ovasm-three-leftovers-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, fasta).unwrap();
        let mut bait = BaitSet::new(21);
        let m = bait.target("mitochondrion").unwrap();
        bait.add_sequence(m, &main);
        bait.add_sequence(m, &gene_a);
        bait.targets[m].seed_length = 42_000;
        let mut cfg = test_config(&fa, dir.join("out"), 40, false);
        cfg.bootstrap = true;
        cfg.auto_shallow_edge_support = true;
        cfg.extend_depth = 200.0;
        cfg.saturation = 0.05;
        let rep = run(bait, cfg).unwrap();
        assert_eq!(count_reads(&rep.outputs[m].output, b's'), 334);
        assert_eq!(count_reads(&rep.outputs[m].output, b't'), 334);
        assert_eq!(count_reads(&rep.outputs[m].output, b'f'), fourth_count);
        assert_eq!(count_reads(&rep.outputs[m].output, b'n'), 0);
        assert_eq!(rep.iterations.iter().filter(|it| it.bootstrapped_from_reads[m] > 0).count(), 3);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn duplicate_only_third_retry_stays_unresolved() {
        let main = pseudo_random(12_000, 307);
        let mut second = pseudo_random(10_000, 341);
        let mut third = pseudo_random(10_000, 342);
        let mut fourth = pseudo_random(10_000, 343);
        let mut nuclear = pseudo_random(300_000, 333);
        let gene_a = pseudo_random(1_500, 345);
        let gene_b = pseudo_random(1_500, 346);
        let gene_c = pseudo_random(1_500, 347);
        second[2000..3500].copy_from_slice(&gene_a);
        second[6000..7500].copy_from_slice(&gene_b);
        third[2000..3500].copy_from_slice(&gene_b);
        third[6000..7500].copy_from_slice(&gene_c);
        fourth[4000..5500].copy_from_slice(&gene_c);
        nuclear[150_000..151_500].copy_from_slice(&gene_b);
        let mut fasta = circle_reads(&main, 30, "m");
        fasta.push_str(&circle_reads(&second, 30, "s"));
        fasta.push_str(&circle_reads(&third, 30, "t"));
        // Keep all reads except four out of five reads fully spanning gene_c:
        // this models uneven coverage while retaining target-depth flanks.
        let circ = [&fourth[..], &fourth[..3000]].concat();
        let mut fourth_count = 0usize;
        let mut seed_seen = 0usize;
        for (i, st) in (0..fourth.len()).step_by(30).enumerate() {
            let overlaps = st.max(4000) < (st + 3000).min(5500);
            let overlap = if overlaps { (st + 3000).min(5500) - st.max(4000) } else { 0 };
            if overlap >= 1000 { seed_seen += 1; if seed_seen % 5 != 0 { continue; } }
            let seq = if overlap >= 1000 { &circ[3000..6000] } else { &circ[st..st+3000] };
            fasta.push_str(&format!(">f{i}\n{}\n", std::str::from_utf8(seq).unwrap()));
            fourth_count += 1;
        }
        fasta.push_str(&linear_reads(&nuclear, 1500, "n"));
        let dir = std::env::temp_dir().join(format!("ovasm-three-leftovers-duplicate-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, fasta).unwrap();
        let mut bait = BaitSet::new(21);
        let m = bait.target("mitochondrion").unwrap();
        bait.add_sequence(m, &main);
        bait.add_sequence(m, &gene_a);
        bait.targets[m].seed_length = 42_000;
        let mut cfg = test_config(&fa, dir.join("out"), 40, false);
        cfg.bootstrap = true;
        cfg.auto_shallow_edge_support = true;
        cfg.extend_depth = 200.0;
        cfg.saturation = 0.05;
        let rep = run(bait, cfg).unwrap();
        assert_eq!(count_reads(&rep.outputs[m].output, b's'), 334);
        assert_eq!(count_reads(&rep.outputs[m].output, b't'), 334);
        assert!(count_reads(&rep.outputs[m].output, b'f') < fourth_count);
        assert_eq!(rep.outputs[m].stop_reason, "bootstrap_limit");
        assert!(!rep.outputs[m].converged);
        assert_eq!(rep.iterations.last().unwrap().bait_kmers_added[m], 0);
        assert!(rep.warnings.iter().any(|w| w.contains("insufficient independent sequence support")));
        assert_eq!(count_reads(&rep.outputs[m].output, b'n'), 0);
        assert_eq!(rep.iterations.iter().filter(|it| it.bootstrapped_from_reads[m] > 0).count(), 2);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn oversized_third_retry_remains_unresolved_without_bait_growth() {
        let main = pseudo_random(12_000, 307);
        let mut second = pseudo_random(10_000, 341);
        let mut third = pseudo_random(10_000, 342);
        let mut fourth = pseudo_random(10_000, 343);
        let mut nuclear = pseudo_random(300_000, 333);
        let gene_a = pseudo_random(1_500, 345);
        let gene_b = pseudo_random(1_500, 346);
        let gene_c = pseudo_random(1_500, 347);
        second[2000..3500].copy_from_slice(&gene_a);
        second[6000..7500].copy_from_slice(&gene_b);
        third[2000..3500].copy_from_slice(&gene_b);
        third[6000..7500].copy_from_slice(&gene_c);
        fourth[4000..5500].copy_from_slice(&gene_c);
        nuclear[150_000..151_500].copy_from_slice(&gene_b);
        let mut fasta = circle_reads(&main, 30, "m");
        fasta.push_str(&circle_reads(&second, 30, "s"));
        fasta.push_str(&circle_reads(&third, 30, "t"));
        fasta.push_str(&circle_reads(&fourth, 30, "f"));
        fasta.push_str(&linear_reads(&nuclear, 1500, "n"));
        let dir = std::env::temp_dir().join(format!("ovasm-three-leftovers-budget-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, fasta).unwrap();
        let mut bait = BaitSet::new(21);
        let m = bait.target("mitochondrion").unwrap();
        bait.add_sequence(m, &main);
        bait.add_sequence(m, &gene_a);
        bait.targets[m].seed_length = 42_000;
        let mut cfg = test_config(&fa, dir.join("out"), 40, false);
        cfg.bootstrap = true;
        cfg.auto_shallow_edge_support = true;
        cfg.extend_depth = 200.0;
        cfg.saturation = 0.05;
        let rep = run(bait, cfg).unwrap();
        assert_eq!(count_reads(&rep.outputs[m].output, b's'), 334);
        assert_eq!(count_reads(&rep.outputs[m].output, b't'), 334);
        assert_eq!(count_reads(&rep.outputs[m].output, b'f'), 0);
        assert!(count_reads(&rep.numt_output, b'f') > 0);
        assert_eq!(rep.outputs[m].stop_reason, "bootstrap_limit");
        assert!(!rep.outputs[m].converged);
        assert_eq!(rep.iterations.last().unwrap().bait_kmers_added[m], 0);
        assert!(rep.warnings.iter().any(|w| w.contains("origins remain unresolved")));
        assert_eq!(count_reads(&rep.outputs[m].output, b'n'), 0);
        assert_eq!(rep.iterations.iter().filter(|it| it.bootstrapped_from_reads[m] > 0).count(), 2);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn shared_high_copy_blocks_ambiguous_leftover_without_misrecruitment() {
        let main = pseudo_random(12_000, 307);
        let mut second = pseudo_random(10_000, 341);
        let mut third = pseudo_random(10_000, 342);
        let mut nuclear = pseudo_random(300_000, 333);
        let mut high_copy = pseudo_random(10_000, 343);
        let gene_a = pseudo_random(1_500, 345);
        let gene_b = pseudo_random(1_500, 346);
        second[2000..3500].copy_from_slice(&gene_a);
        second[6000..7500].copy_from_slice(&gene_b);
        third[4000..5500].copy_from_slice(&gene_b);
        nuclear[150_000..151_500].copy_from_slice(&gene_b);
        high_copy[4000..5500].copy_from_slice(&gene_b);
        let mut fasta = circle_reads(&main, 30, "m");
        fasta.push_str(&circle_reads(&second, 30, "s"));
        fasta.push_str(&circle_reads(&third, 30, "t"));
        fasta.push_str(&linear_reads(&nuclear, 1500, "n"));
        fasta.push_str(&circle_reads(&high_copy, 10, "d"));
        let dir = std::env::temp_dir().join(format!("ovasm-two-leftovers-high-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, fasta).unwrap();
        let mut bait = BaitSet::new(21);
        let m = bait.target("mitochondrion").unwrap();
        bait.add_sequence(m, &main);
        bait.add_sequence(m, &gene_a);
        bait.targets[m].seed_length = 32_000;
        let mut cfg = test_config(&fa, dir.join("out"), 40, false);
        cfg.bootstrap = true;
        cfg.auto_shallow_edge_support = true;
        cfg.extend_depth = 200.0;
        cfg.saturation = 0.05;
        let rep = run(bait, cfg).unwrap();
        assert_eq!(count_reads(&rep.outputs[m].output, b's'), 334);
        assert_eq!(rep.outputs[m].stop_reason, "bait_complete");
        assert_eq!(count_reads(&rep.outputs[m].output, b'n'), 0);
        assert_eq!(count_reads(&rep.outputs[m].output, b'd'), 0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_second_circle_at_the_targets_depth_is_bootstrapped_from_leftovers() {
        // The mitochondrion is two circles at 100x: the first (12 kb) is the seed, the second
        // (10 kb) shares nothing with it and holds a 1.5 kb gene that is in the seed too, so no
        // 3 kb read of it reaches 80% cover. A third circle, 10 kb at 300x (three times the
        // target's depth: a high-copy nuclear repeat), also holds a seed gene and must stay out,
        // as must a NUMT of the second circle's gene at nuclear depth. Their partial reads are
        // fewer than the first circle's, so the seed has not failed: they are leftovers.
        let main = pseudo_random(12_000, 7);
        let mut second = pseudo_random(10_000, 41);
        let mut deep = pseudo_random(10_000, 43);
        let mut nuclear = pseudo_random(300_000, 33);
        let gene = pseudo_random(1_500, 45);
        let deep_gene = pseudo_random(1_500, 47);
        second[4000..5500].copy_from_slice(&gene);
        deep[4000..5500].copy_from_slice(&deep_gene);
        nuclear[150_000..151_500].copy_from_slice(&gene);
        let mut fasta = circle_reads(&main, 30, "m"); // 100x
        fasta.push_str(&circle_reads(&second, 30, "s")); // 100x
        fasta.push_str(&circle_reads(&deep, 10, "d")); // 300x
        fasta.push_str(&linear_reads(&nuclear, 1500, "n")); // 2x
        let dir = std::env::temp_dir().join(format!("ovasm-leftover-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, fasta).unwrap();
        let mut bait = BaitSet::new(21);
        let m = bait.target("mitochondrion").unwrap();
        bait.add_sequence(m, &main);
        bait.add_sequence(m, &gene);
        bait.add_sequence(m, &deep_gene);
        bait.targets[m].seed_length = (main.len() + second.len()) as u64;
        let mut cfg = test_config(&fa, dir.join("out"), 40, false);
        cfg.bootstrap = true;
        cfg.extend_depth = 200.0;
        cfg.saturation = 0.05;
        let rep = run(bait, cfg).unwrap();
        let out = &rep.outputs[m].output;
        assert_eq!(count_reads(out, b'm'), 400, "every read of the first circle");
        assert_eq!(count_reads(out, b's'), 334, "every read of the second circle");
        assert_eq!(count_reads(out, b'd'), 0, "nothing of the deep circle");
        assert_eq!(count_reads(out, b'n'), 0, "nothing of the nucleus");
        assert!(rep.iterations.iter().any(|it| it.bootstrapped_from_reads[m] > 0));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_shallow_second_circle_uses_the_extension_gate_for_bootstrap() {
        // Main circle 20x, second circle 12x, nucleus 5x, decoy 60x.
        // The second circle meets 0.5-2x own depth but fails the global 15x gate.
        let main = pseudo_random(12_000, 7);
        let mut second = pseudo_random(10_000, 41);
        let mut deep = pseudo_random(10_000, 43);
        let mut nuclear = pseudo_random(300_000, 33);
        let gene = pseudo_random(1_500, 45);
        let deep_gene = pseudo_random(1_500, 47);
        second[4000..5500].copy_from_slice(&gene);
        deep[4000..5500].copy_from_slice(&deep_gene);
        nuclear[150_000..151_500].copy_from_slice(&gene);
        let mut fasta = circle_reads(&main, 150, "m"); // 20x
        fasta.push_str(&circle_reads(&second, 250, "s")); // 12x
        fasta.push_str(&circle_reads(&deep, 50, "d")); // 60x
        fasta.push_str(&linear_reads(&nuclear, 600, "n")); // 5x
        let mut erroneous = gene.clone();
        erroneous.extend(pseudo_random(1_500, 99));
        fasta.push_str(&format!(">e0\n{}\n", String::from_utf8_lossy(&erroneous)));
        let dir = std::env::temp_dir().join(format!("ovasm-shallow-leftover-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, fasta).unwrap();
        let mut bait = BaitSet::new(21);
        let m = bait.target("mitochondrion").unwrap();
        bait.add_sequence(m, &main);
        bait.add_sequence(m, &gene);
        bait.add_sequence(m, &deep_gene);
        bait.targets[m].seed_length = (main.len() + second.len()) as u64;
        let mut cfg = test_config(&fa, dir.join("out"), 40, true);
        cfg.bootstrap = true;
        cfg.nuclear_depth = Some(5);
        assert_eq!(cfg.extend_min_count, 3, "exercise the default support threshold");
        {
            // a shallow target's edges take k-mers two reads hold, under the automatic policy only
            let mut c = test_config(&fa, dir.join("edge"), 40, true);
            c.params.min_cover = 0.8;
            c.extend_min_count = 3;
            c.auto_shallow_edge_support = true;
            assert_eq!(edge_min_count(&c, Some(23.0)), 2);
            assert_eq!(edge_min_count(&c, Some(8.0)), 2);
            assert_eq!(edge_min_count(&c, Some(32.0)), 3);
            assert_eq!(edge_min_count(&c, Some(300.0)), 3);
            assert_eq!(edge_min_count(&c, None), 3, "unmeasured: as given");
            c.extend_min_count = 1;
            assert_eq!(edge_min_count(&c, Some(8.0)), 1, "never above the floor given");
            c.auto_shallow_edge_support = false;
            c.extend_min_count = 3;
            assert_eq!(edge_min_count(&c, Some(8.0)), 3);
        }
        cfg.extend_depth = 200.0;
        cfg.saturation = 0.05;
        let mut hard = test_config(&fa, dir.join("hard10"), 40, true);
        hard.bootstrap = true;
        hard.nuclear_depth = Some(5);
        hard.extend_min_count = 10;
        hard.auto_shallow_edge_support = false;
        let strict = run(bait.clone(), hard).unwrap();
        assert!(count_reads(&strict.outputs[m].output, b's') < 40,
            "an explicit hard support floor must not silently use support 2");
        assert!(!strict.auto_shallow_edge_support);
        assert!(!strict.warnings.iter().any(|w| w.contains("edge support")));
        let rep = run(bait, cfg).unwrap();
        assert!(rep.auto_shallow_edge_support);
        assert!(rep.iterations_run < 40, "automatic recovery must converge");
        assert_eq!(rep.outputs[m].stop_reason, "bait_complete");
        let out = &rep.outputs[m].output;
        assert_eq!(count_reads(out, b'm'), 80, "every read of the first circle");
        assert_eq!(count_reads(out, b's'), 40, "every read of the second circle");
        assert_eq!(count_reads(out, b'd'), 0, "nothing of the deep circle");
        assert_eq!(count_reads(out, b'n'), 0, "nothing of the nucleus");
        assert_eq!(count_reads(out, b'e'), 0, "no unsupported erroneous tail");
        assert!(rep.iterations.iter().any(|it| it.bootstrapped_from_reads[m] > 0));
        let g = DepthGate::long_reads(&[fa]).unwrap();
        let mut empty = BaitSet::new(21);
        let mt = empty.target("mitochondrion").unwrap();
        let first = &second[..3000];
        let shifted = &second[250..3250];
        let rc: Vec<u8> = first.iter().rev().map(|b| match b {
            b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N',
        }).collect();
        assert!(shallow_edge_kmers(&empty, mt, &[first, first, &rc], &g, 12.0, 0.8, 3).is_empty(),
            "duplicate sequences and their reverse complements are one observation");
        assert!(!shallow_edge_kmers(&empty, mt, &[first, shifted, &second[500..3500]], &g, 12.0, 0.8, 3).is_empty(),
            "independent overlapping reads supply shallow edge support");
        assert!(shallow_edge_kmers(&empty, mt, &[&main[..3000], &main[150..3150]], &g, 12.0, 0.8, 3).is_empty(),
            "the main circle does not inherit relaxed support");
        assert!(shallow_edge_kmers(&empty, mt, &[&deep[..3000], &deep[50..3050]], &g, 12.0, 0.8, 3).is_empty());
        assert!(shallow_edge_kmers(&empty, mt, &[&nuclear[..3000], &nuclear[600..3600]], &g, 12.0, 0.8, 3).is_empty());
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_plastid_is_not_bootstrapped_from_leftovers() {
        // The case above with the plastid as the target: a plastid is one circle and what is left at
        // its depth beside it is nuclear repeat sequence, so no leftover bootstrap is made and the
        // second circle, which no read the bait covers reaches, stays out.
        let main = pseudo_random(12_000, 7);
        let mut second = pseudo_random(10_000, 41);
        let mut deep = pseudo_random(10_000, 43);
        let mut nuclear = pseudo_random(300_000, 33);
        let gene = pseudo_random(1_500, 45);
        let deep_gene = pseudo_random(1_500, 47);
        second[4000..5500].copy_from_slice(&gene);
        deep[4000..5500].copy_from_slice(&deep_gene);
        nuclear[150_000..151_500].copy_from_slice(&gene);
        let mut fasta = circle_reads(&main, 30, "m"); // 100x
        fasta.push_str(&circle_reads(&second, 30, "s")); // 100x
        fasta.push_str(&circle_reads(&deep, 10, "d")); // 300x
        fasta.push_str(&linear_reads(&nuclear, 1500, "n")); // 2x
        let dir = std::env::temp_dir().join(format!("ovasm-leftover-pt-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, fasta).unwrap();
        let mut bait = BaitSet::new(21);
        let m = bait.target("plastid").unwrap();
        bait.add_sequence(m, &main);
        bait.add_sequence(m, &gene);
        bait.add_sequence(m, &deep_gene);
        bait.targets[m].seed_length = (main.len() + second.len()) as u64;
        let mut cfg = test_config(&fa, dir.join("out"), 40, false);
        cfg.bootstrap = true;
        cfg.extend_depth = 200.0;
        cfg.saturation = 0.05;
        let rep = run(bait, cfg).unwrap();
        let out = &rep.outputs[m].output;
        assert_eq!(count_reads(out, b'm'), 400, "every read of the first circle");
        assert!(count_reads(out, b's') < 334, "the second circle is not bootstrapped in");
        assert_eq!(count_reads(out, b'd'), 0, "nothing of the deep circle");
        assert_eq!(count_reads(out, b'n'), 0, "nothing of the nucleus");
        assert!(rep.iterations.iter().all(|it| it.bootstrapped_from_reads[m] == 0));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn the_extension_gate_keeps_a_stray_seed_out_of_the_nucleus() {
        // The seed holds the 12 kb mitochondrion (120x) plus 20 kb of a nuclear genome at 30x,
        // deep enough for its k-mers to pass extension's depth-relative floor. Extending to the
        // fixed point walks along that genome from the stray stretch; with the gate, its reads
        // (the dominant depth in the sketch, so not organelle-deep) never extend the bait.
        let mito = pseudo_random(12_000, 7);
        let nuclear = pseudo_random(200_000, 33);
        let circ = [mito.clone(), mito[..3000].to_vec()].concat();
        let mut text = String::new();
        for (i, st) in (0..mito.len()).step_by(25).enumerate() {
            text.push_str(&format!(
                ">m{i}\n{}\n",
                std::str::from_utf8(&circ[st..st + 3000]).unwrap()
            ));
        }
        for (i, st) in (0..nuclear.len() - 3000).step_by(100).enumerate() {
            text.push_str(&format!(
                ">n{i}\n{}\n",
                std::str::from_utf8(&nuclear[st..st + 3000]).unwrap()
            ));
        }
        let dir = std::env::temp_dir().join(format!("ovasm-gate-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, text).unwrap();
        let mut bait = bait_from(&mito, 21);
        bait.add_sequence(0, &nuclear[100_000..120_000]);
        let cfg = |extend_gate| RecruitConfig {
            bait_growth_guard: false,
            replay_dir: None,
            inputs: vec![fa.clone()],
            params: ClassifyParams {
                min_distinct: 0.0,
                min_cover: 0.8,
                min_hit_frac: 0.2,
                numt_min_block: 1000,
                block_gap: 50,
            },
            iterations: 30,
            extend_min_count: 3,
            auto_shallow_edge_support: false,
            extend_depth: 200.0,
            saturation: 0.0,
            target_depth: None,
            salt: 0,
            out_dir: dir.join(format!("gate{extend_gate}")),
            bootstrap: false,
            extend_gate,
            max_read_depth: None,
            max_bases: None,
            mates_together: false,
            kmer_gate: false,
            gate_fold: None,
            nuclear_depth: None,
            genome_size: None,
            growth_bound: None,
            precomputed_gate: None,
            prebuilt_replay: None,
            restore_qualities: true,
        };
        let nuclear_reads = |r: &RecruitReport| {
            let mut n = 0;
            for_each_rec(Path::new(&r.outputs[0].output), |rec| {
                n += usize::from(rec.id.starts_with(b"n"));
            })
            .unwrap();
            n
        };
        let plain = run(bait.clone(), cfg(false)).unwrap();
        // the depth sketch from the cache is the one from the input
        let mut replayed = cfg(true);
        replayed.out_dir = dir.join("gate-replayed");
        replayed.replay_dir = Some(dir.join("gate-cache"));
        let cached = run(bait.clone(), replayed).unwrap();
        let gated = run(bait, cfg(true)).unwrap();
        assert_same_recruitment(&gated, &cached);
        assert_eq!(gated.depth_gate.as_ref().unwrap().source, "first pass and inputs");
        assert_eq!(
            cached.depth_gate.as_ref().unwrap().source,
            "first pass and recruitment cache"
        );
        assert!(
            nuclear_reads(&plain) > nuclear_reads(&gated) + 100,
            "extension walks into the nucleus: {}",
            nuclear_reads(&plain)
        );
        assert!(
            nuclear_reads(&gated) <= 200,
            "only reads the stray seed covers: {}",
            nuclear_reads(&gated)
        );
        assert_eq!(
            gated.outputs[0].recruited_reads as usize - nuclear_reads(&gated),
            480
        );
        assert!(gated
            .iterations
            .iter()
            .any(|it| it.extension_gated_out[0] > 0));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn unit_hash_is_deterministic_uniform_and_salted() {
        let ids: Vec<Vec<u8>> = (0..20000)
            .map(|i| format!("read{i}").into_bytes())
            .collect();
        let a: Vec<f64> = ids.iter().map(|i| unit_hash(i, 0)).collect();
        let b: Vec<f64> = ids.iter().map(|i| unit_hash(i, 0)).collect();
        assert_eq!(a, b);
        let kept = a.iter().filter(|&&u| u < 0.25).count() as f64 / a.len() as f64;
        assert!((kept - 0.25).abs() < 0.02, "fraction {kept}");
        let c: Vec<f64> = ids.iter().map(|i| unit_hash(i, 1)).collect();
        assert_ne!(a, c);
    }

    #[test]
    fn files_are_read_in_parallel_and_merged_round_robin_by_bases() {
        // 1 MiB reads: eight fill a batch. A: 20 reads -> 8, 8, 4; B: 10 reads -> 8, 2.
        let dir = std::env::temp_dir().join(format!("ovasm-batches-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let body = "ACGT".repeat(1 << 18);
        let write = |name: &str, n: usize| {
            let p = dir.join(format!("{name}.fa"));
            let text: String = (0..n).map(|i| format!(">{name}{i}\n{body}\n")).collect();
            std::fs::write(&p, text).unwrap();
            p
        };
        let (a, b) = (write("a", 20), write("b", 10));
        let (rx, reader) = read_batches(&[a, b]);
        let batches: Vec<Vec<String>> = rx
            .iter()
            .map(|batch| {
                batch
                    .iter()
                    .map(|r| String::from_utf8(r.id.clone()).unwrap())
                    .collect()
            })
            .collect();
        reader.join().unwrap().unwrap();
        let names = |p: &str, r: std::ops::Range<usize>| -> Vec<String> {
            r.map(|i| format!("{p}{i}")).collect()
        };
        assert_eq!(
            batches,
            vec![
                names("a", 0..8),
                names("b", 0..8),
                names("a", 8..16),
                names("b", 8..10),
                names("a", 16..20),
            ]
        );
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn iterative_baiting_grows_from_a_partial_seed_and_stops_when_saturated() {
        // 12 kb circular genome, seeded with its first 5 kb only; 2 kb reads every 25 bp,
        // plus unrelated nuclear reads that must never be recruited.
        let genome = pseudo_random(12_000, 7);
        let circ = [genome.clone(), genome[..2000].to_vec()].concat();
        let mut fasta = String::new();
        for (i, st) in (0..genome.len()).step_by(25).enumerate() {
            let r = std::str::from_utf8(&circ[st..st + 2000])
                .unwrap()
                .to_string();
            fasta.push_str(&format!(
                ">g{i}
{r}
"
            ));
        }
        for i in 0..200 {
            let r = pseudo_random(2000, 1000 + i);
            fasta.push_str(&format!(
                ">n{i}
{}
",
                std::str::from_utf8(&r).unwrap()
            ));
        }
        let dir = std::env::temp_dir().join(format!("ovasm-iter-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let reads = dir.join("reads.fa");
        let mut fastq = String::new();
        let lines: Vec<_> = fasta.lines().collect();
        for (i, pair) in lines.chunks(2).enumerate() {
            let qual: String = (0..pair[1].len())
                .map(|j| (33 + ((i + j) % 94) as u8) as char)
                .collect();
            fastq.push_str(&format!("@{}\n{}\n+\n{}\n", &pair[0][1..], pair[1], qual));
        }
        std::fs::write(&reads, fastq).unwrap();
        let mut bait = bait_from(&genome[..5000], 21);
        bait.targets[0].seed_length = genome.len() as u64;
        let cfg = |iterations| RecruitConfig {
            bait_growth_guard: false,
            replay_dir: None,
            inputs: vec![reads.clone()],
            params: ClassifyParams {
                min_distinct: 0.0,
                min_cover: 0.8,
                min_hit_frac: 0.2,
                numt_min_block: 1000,
                block_gap: 50,
            },
            iterations,
            extend_min_count: 3,
            auto_shallow_edge_support: false,
            extend_depth: 200.0,
            saturation: 0.05,
            target_depth: None,
            salt: 0,
            out_dir: dir.join(format!("out{iterations}")),
            bootstrap: false,
            extend_gate: false,
            max_read_depth: None,
            max_bases: None,
            mates_together: false,
            kmer_gate: false,
            gate_fold: None,
            nuclear_depth: None,
            genome_size: None,
            growth_bound: None,
            precomputed_gate: None,
            prebuilt_replay: None,
            restore_qualities: true,
        };
        let one = run(bait.clone(), cfg(1)).unwrap();
        let mut single_cfg = cfg(1);
        single_cfg.out_dir = dir.join("replayed-one");
        single_cfg.replay_dir = Some(dir.join("cache-one"));
        let single = run(bait.clone(), single_cfg).unwrap();
        assert_eq!(
            single
                .input_replay
                .as_ref()
                .unwrap()
                .final_output_input_passes,
            0
        );
        assert_eq!(
            std::fs::read(&one.outputs[0].output).unwrap(),
            std::fs::read(&single.outputs[0].output).unwrap()
        );
        let many = run(bait.clone(), cfg(40)).unwrap();
        let mut replay_cfg = cfg(40);
        replay_cfg.out_dir = dir.join("replayed");
        replay_cfg.replay_dir = Some(dir.join("cache"));
        let cached = run(bait, replay_cfg).unwrap();
        assert_eq!(many.iterations_run, cached.iterations_run);
        for (a, b) in many.iterations.iter().zip(&cached.iterations) {
            let mut a = serde_json::to_value(a).unwrap();
            let mut b = serde_json::to_value(b).unwrap();
            a.as_object_mut().unwrap().remove("seconds");
            b.as_object_mut().unwrap().remove("seconds");
            assert_eq!(a, b);
        }
        for (a, b) in many.outputs.iter().zip(&cached.outputs) {
            assert_eq!(
                std::fs::read(&a.output).unwrap(),
                std::fs::read(&b.output).unwrap()
            );
        }
        assert_eq!(
            std::fs::read(&many.numt_output).unwrap(),
            std::fs::read(&cached.numt_output).unwrap()
        );
        assert_eq!(
            cached
                .input_replay
                .as_ref()
                .unwrap()
                .source_classification_passes,
            1
        );
        assert!(!dir.join("cache").exists());
        let genome_reads = (genome.len() / 25) as u64;
        assert!(
            one.outputs[0].recruited_reads < genome_reads / 2,
            "a partial seed alone"
        );
        assert_eq!(
            many.outputs[0].recruited_reads, genome_reads,
            "iteration reaches every read"
        );
        assert!(
            many.iterations_run < 40,
            "stops once the bait no longer grows"
        );
        let last = many.iterations.last().unwrap();
        assert!(last.bait_kmers_added.iter().all(|&a| a == 0));
        // later passes extend only from reads not used before
        let used: u64 = many
            .iterations
            .iter()
            .map(|it| it.extended_from_reads[0])
            .sum();
        assert!(
            used <= genome_reads,
            "each read extends the bait at most once: {used}"
        );
    }

    #[test]
    fn recruit_base_jump_without_broader_anchors_rolls_back() {
        let seed = pseudo_random(1200, 994);
        let flank = pseudo_random(260, 987);
        let bridge = [&seed[..], &flank].concat();
        let repeat = [&seed[420..], &flank].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-recruit-jump-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let mut data = String::new();
        for (seq, n, tag) in [(&bridge, 3, "old"), (&repeat, 70, "new")] {
            for i in 0..n {
                data.push_str(&format!(">{tag}{i}
{}
", std::str::from_utf8(seq).unwrap()));
            }
        }
        std::fs::write(&fa, data).unwrap();
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &seed);
        bait.targets[t].seed_length = seed.len() as u64;
        // A gate with or without a resolved low single-copy peak (48/13, the alfalfa spectrum).
        let gate = |low_peak: bool| {
            let mut g = DepthGate::long_reads(std::slice::from_ref(&fa)).unwrap();
            g.set_nuclear_depth(48, "reads");
            g.report.single_copy_peak_depth = low_peak.then_some(13);
            g
        };
        for replay in [false, true] {
            let config = |label: &str, low_peak: Option<bool>| {
                let mut cfg = test_config(&fa, dir.join(format!("{label}{replay}")), 3, false);
                if replay {
                    cfg.replay_dir = Some(dir.join(format!("cache-{label}")));
                }
                if let Some(low_peak) = low_peak {
                    // Final downsampling only; a bound this high keeps every read.
                    cfg.max_read_depth = Some(1e9);
                    cfg.precomputed_gate = Some(gate(low_peak));
                }
                cfg
            };
            // No low peak, with no gate or an ordinary one: the jump is recruited as before.
            for (label, low_peak) in [("plain", None), ("ordinary", Some(false))] {
                let report = run(bait.clone(), config(label, low_peak)).unwrap();
                assert!(!report.warnings.iter().any(|s| s.contains("rejected pass")), "{label}");
                assert_ne!(report.outputs[t].stop_reason, "recruit_growth_guard", "{label}");
                assert!(report.iterations_run > 1, "{label}");
                assert!(report.outputs[t].recruited_reads > 3, "{label}");
                assert!(count_reads(&report.outputs[t].output, b'n') > 0, "{label}");
            }
            // A low peak: the jump without broader original-anchor coverage rolls back.
            let report = run(bait.clone(), config("low", Some(true))).unwrap();
            assert!(report.warnings.iter().any(|s| s.contains("rejected pass 2")));
            assert_eq!(report.iterations_run, 1);
            assert_eq!(report.outputs[t].recruited_reads, 3);
            assert_eq!(report.outputs[t].stop_reason, "recruit_growth_guard");
            assert_eq!(count_reads(&report.outputs[t].output, b'o'), 3);
            assert_eq!(count_reads(&report.outputs[t].output, b'n'), 0);
        }
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn growth_guard_needs_a_low_single_copy_peak() {
        let dir = std::env::temp_dir().join(format!("ovasm-guard-scope-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, format!(">r\n{}\n", std::str::from_utf8(&pseudo_random(2_000, 5)).unwrap())).unwrap();
        let mut g = DepthGate::long_reads(&[fa]).unwrap();
        assert!(!growth_guard_active(None));
        g.set_nuclear_depth(48, "reads");
        assert!(!growth_guard_active(Some(&g)));
        g.report.single_copy_peak_depth = Some(13);
        assert!(growth_guard_active(Some(&g)));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn recruit_base_growth_needs_proportionate_anchor_gain() {
        assert!(!excessive_recruit_growth(100, 400));
        assert!(excessive_recruit_growth(100, 401));
        assert!(!anchor_growth_supports(100, 500, 10, 10));
        assert!(!anchor_growth_supports(100, 500, 10, 11));
        assert!(anchor_growth_supports(100, 500, 10, 15));
        assert!(!anchor_growth_supports(0, 200, 0, 0));
        assert!(anchor_growth_supports(0, 200, 0, 15));
    }

    /// The same biological result, pass by pass and file by file (timings aside).
    fn assert_same_recruitment(a: &RecruitReport, b: &RecruitReport) {
        assert_eq!(a.iterations_run, b.iterations_run);
        for (x, y) in a.iterations.iter().zip(&b.iterations) {
            let mut x = serde_json::to_value(x).unwrap();
            let mut y = serde_json::to_value(y).unwrap();
            x.as_object_mut().unwrap().remove("seconds");
            y.as_object_mut().unwrap().remove("seconds");
            assert_eq!(x, y);
        }
        for (x, y) in a.outputs.iter().zip(&b.outputs) {
            assert_eq!(
                std::fs::read(&x.output).unwrap(),
                std::fs::read(&y.output).unwrap()
            );
            assert_eq!(
                (x.stop_reason, x.kept_reads),
                (y.stop_reason, y.kept_reads)
            );
        }
        assert_eq!(
            std::fs::read(&a.numt_output).unwrap(),
            std::fs::read(&b.numt_output).unwrap()
        );
        assert_eq!(a.core_depth, b.core_depth);
    }

    /// FASTA of 3 kb reads every `step` bp around the circular `genome`, named `tag<i>`.
    fn circle_reads(genome: &[u8], step: usize, tag: &str) -> String {
        let circ = [genome, &genome[..3000]].concat();
        (0..genome.len())
            .step_by(step)
            .enumerate()
            .map(|(i, st)| {
                format!(
                    ">{tag}{i}\n{}\n",
                    std::str::from_utf8(&circ[st..st + 3000]).unwrap()
                )
            })
            .collect()
    }

    /// 3 kb reads every `step` bp along a linear genome.
    fn linear_reads(genome: &[u8], step: usize, tag: &str) -> String {
        (0..genome.len() - 3000)
            .step_by(step)
            .enumerate()
            .map(|(i, st)| {
                format!(
                    ">{tag}{i}\n{}\n",
                    std::str::from_utf8(&genome[st..st + 3000]).unwrap()
                )
            })
            .collect()
    }

    fn count_reads(path: &str, tag: u8) -> usize {
        let mut n = 0;
        for_each_rec(Path::new(path), |r| n += usize::from(r.id[0] == tag)).unwrap();
        n
    }

    fn test_config(fa: &Path, out: PathBuf, iterations: usize, extend_gate: bool) -> RecruitConfig {
        RecruitConfig {
            bait_growth_guard: false,
            replay_dir: None,
            inputs: vec![fa.to_path_buf()],
            params: ClassifyParams {
                min_distinct: 0.0,
                min_cover: 0.8,
                min_hit_frac: 0.2,
                numt_min_block: 1000,
                block_gap: 50,
            },
            iterations,
            extend_min_count: 3,
            auto_shallow_edge_support: true,
            // no subsampling: every new read extends
            extend_depth: 1e9,
            saturation: 0.0,
            target_depth: None,
            salt: 0,
            out_dir: out,
            bootstrap: false,
            extend_gate,
            max_read_depth: None,
            max_bases: None,
            mates_together: false,
            kmer_gate: false,
            gate_fold: None,
            nuclear_depth: None,
            genome_size: None,
            growth_bound: None,
            precomputed_gate: None,
            prebuilt_replay: None,
            restore_qualities: true,
        }
    }

    #[test]
    fn the_gate_keeps_extension_off_organelle_like_reads_far_shallower_than_the_target() {
        // As in `the_extension_gate_keeps_a_stray_seed_out_of_the_nucleus` (a 12 kb
        // mitochondrion at 120x seeded with 20 kb of another genome at 25x), but beside a nuclear
        // genome at 5x: the other genome is then five times the nuclear depth and passes the
        // nuclear-relative test, as everything did where the nuclear peak came out at 2x. A
        // quarter of the mitochondrion's own depth (30x) it does not reach.
        let mito = pseudo_random(12_000, 7);
        let other = pseudo_random(200_000, 41);
        let nuclear = pseudo_random(300_000, 33);
        let dir = std::env::temp_dir().join(format!("ovasm-floor-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let text = circle_reads(&mito, 25, "m")
            + &linear_reads(&other, 120, "o")
            + &linear_reads(&nuclear, 600, "n");
        std::fs::write(&fa, text).unwrap();
        let mut bait = bait_from(&mito, 21);
        bait.add_sequence(0, &other[100_000..120_000]);
        let plain = run(bait.clone(), test_config(&fa, dir.join("plain"), 30, false)).unwrap();
        let gated = run(bait, test_config(&fa, dir.join("gated"), 30, true)).unwrap();
        // the reads of the other genome that the stray stretch covers by 80%
        let stray = (0..other.len() - 3000)
            .step_by(120)
            .filter(|&st| (99_400..=117_600).contains(&st))
            .count();
        let other_reads = |r: &RecruitReport| count_reads(&r.outputs[0].output, b'o');
        assert!(
            other_reads(&plain) > stray + 100,
            "ungated, extension walks along the other genome: {} of {stray}",
            other_reads(&plain)
        );
        assert_eq!(other_reads(&gated), stray);
        assert_eq!(count_reads(&gated.outputs[0].output, b'm'), 480);
        assert_eq!(count_reads(&gated.outputs[0].output, b'n'), 0);
        let core = gated.core_depth[0].unwrap();
        assert!((core - 119.0).abs() < 3.0, "core depth {core}");
        let first = &gated.iterations[0];
        assert_eq!(first.extension_gated_out[0], 0, "organelle-like by depth");
        assert_eq!(first.extension_shallow_out[0], stray as u64);
        assert_eq!(gated.outputs[0].recruitment_state, RecruitmentState::Unresolved);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn the_gate_keeps_extension_off_a_high_copy_repeat_far_deeper_than_the_target() {
        // A 12 kb mitochondrion at 120x seeded with 3 kb of a 6 kb repeat at 1,500x, beside a
        // nuclear genome at 5x. The first pass recruits more repeat reads than mitochondrial
        // ones, yet the target's depth is the mitochondrion's (`target_depth`), and the repeat,
        // over ten times deeper, does not extend it.
        let mito = pseudo_random(12_000, 7);
        let repeat = pseudo_random(6_000, 43);
        let nuclear = pseudo_random(300_000, 33);
        let dir = std::env::temp_dir().join(format!("ovasm-ceiling-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let text = circle_reads(&mito, 25, "m")
            + &linear_reads(&repeat, 2, "r")
            + &linear_reads(&nuclear, 600, "n");
        std::fs::write(&fa, text).unwrap();
        let mut bait = bait_from(&mito, 21);
        bait.add_sequence(0, &repeat[1500..4500]);
        let plain = run(bait.clone(), test_config(&fa, dir.join("plain"), 30, false)).unwrap();
        let gated = run(bait, test_config(&fa, dir.join("gated"), 30, true)).unwrap();
        let repeat_reads = |r: &RecruitReport| count_reads(&r.outputs[0].output, b'r');
        // the repeat's reads that the seeded stretch covers by 80%: starts 900 to 2100
        let seeded = (0..3000).step_by(2).filter(|&st| (900..=2100).contains(&st)).count();
        assert_eq!(repeat_reads(&plain), 1500, "ungated, extension walks the whole repeat");
        assert_eq!(repeat_reads(&gated), seeded);
        assert_eq!(count_reads(&gated.outputs[0].output, b'm'), 480);
        let core = gated.core_depth[0].unwrap();
        assert!((core - 119.0).abs() < 5.0, "core depth {core}");
        assert!(gated.iterations[0].extension_deep_out[0] > 0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_target_little_deeper_than_the_nucleus_extends_through_the_gate() {
        // A 40 kb mitochondrion at 40x, 6 kb of it at 33x (reads every 90 bp instead of 75),
        // beside a 200 kb nucleus at 30x. The gate's threshold is 90x; halfway between the
        // nucleus and the core depth is 35x, above the shallower stretch, so extension from the
        // 6 kb seed stopped at it. Three quarters of the core depth (30x) takes the seed through
        // it to the whole mitochondrion, as ungated recruitment does.
        let mito = pseudo_random(40_000, 7);
        let nuclear = pseudo_random(200_000, 33);
        let circ = [mito.as_slice(), &mito[..3000]].concat();
        let starts: Vec<usize> = (0..20_000)
            .step_by(75)
            .chain((20_000..26_000).step_by(90))
            .chain((26_000..40_000).step_by(75))
            .collect();
        let mut text: String = starts
            .iter()
            .enumerate()
            .map(|(i, &st)| format!(">m{i}\n{}\n", std::str::from_utf8(&circ[st..st + 3000]).unwrap()))
            .collect();
        text += &linear_reads(&nuclear, 100, "n");
        let dir = std::env::temp_dir().join(format!("ovasm-little-deeper-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, text).unwrap();
        let bait = bait_from(&mito[..6000], 21);
        let plain = run(bait.clone(), test_config(&fa, dir.join("plain"), 80, false)).unwrap();
        let gated = run(bait.clone(), test_config(&fa, dir.join("gated"), 80, true)).unwrap();
        let gate = gated.depth_gate.as_ref().unwrap();
        assert_eq!((gate.nuclear_peak_depth, gate.organelle_min_depth), (30, 90.0));
        assert_eq!(gated.core_depth[0], Some(40.0));
        assert_eq!(gated.extension_deep_depth[0], Some(30.0));
        let mito_reads = |r: &RecruitReport| count_reads(&r.outputs[0].output, b'm');
        assert_eq!(mito_reads(&plain), starts.len());
        assert_eq!(mito_reads(&gated), starts.len());
        assert_eq!(count_reads(&gated.outputs[0].output, b'n'), 0);
        // --gate-fold sets the gate's own threshold
        let cfg = RecruitConfig {
            bait_growth_guard: false,
            gate_fold: Some(1.5),
            ..test_config(&fa, dir.join("fold"), 80, true)
        };
        let fold = run(bait, cfg).unwrap();
        let gate = fold.depth_gate.as_ref().unwrap();
        assert_eq!((gate.organelle_min_depth, gate.depth_fold), (45.0, 1.5));
        assert_eq!(mito_reads(&fold), starts.len());
        // --nuclear-depth and --genome-size set the nuclear peak; the judged one is kept
        let cfg = RecruitConfig {
            bait_growth_guard: false,
            nuclear_depth: Some(20),
            ..test_config(&fa, dir.join("given"), 80, true)
        };
        let given = run(bait_from(&mito[..6000], 21), cfg).unwrap();
        let gate = given.depth_gate.as_ref().unwrap();
        assert_eq!((gate.nuclear_peak_depth, gate.organelle_min_depth), (20, 60.0));
        assert_eq!((gate.nuclear_source, gate.judged_peak_depth), ("given", 30));
        assert_eq!(mito_reads(&given), starts.len());
        assert_eq!(count_reads(&given.outputs[0].output, b'n'), 0);
        let size = gate.sketch_bases / 25;
        let cfg = RecruitConfig {
            bait_growth_guard: false,
            genome_size: Some(size),
            growth_bound: None,
            ..test_config(&fa, dir.join("size"), 80, true)
        };
        let sized = run(bait_from(&mito[..6000], 21), cfg).unwrap();
        let gate = sized.depth_gate.as_ref().unwrap();
        assert_eq!((gate.nuclear_peak_depth, gate.nuclear_source), (25, "genome size"));
        assert_eq!(mito_reads(&sized), starts.len());
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_nuclear_peak_twice_the_kmer_peak_is_doubted() {
        let nuclear = pseudo_random(200_000, 33);
        let dir = std::env::temp_dir().join(format!("ovasm-nuclear-doubt-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, linear_reads(&nuclear, 100, "n")).unwrap();
        let mut g = DepthGate::long_reads(&[fa]).unwrap();
        // agreeing peaks: no warning
        let lespedeza = [Some(72.0), Some(3437.0)];
        assert_eq!(nuclear_depth_doubt(&g.report, &lespedeza), None);
        // Lespedeza davurica: read medians at 56x, the k-mer peak at 28x, the mitochondrion's
        // core at 72x under the 168x threshold
        g.report.nuclear_peak_depth = 56;
        g.report.organelle_min_depth = 168.0;
        g.report.kmer_peak_depth = 28;
        g.report.nuclear_source = "reads";
        let w = nuclear_depth_doubt(&g.report, &lespedeza).unwrap();
        assert!(w.contains("2.0 times") && w.contains("1 target(s)") && w.contains("--genome-size"), "{w}");
        // every target above the threshold: the read peak does no harm
        assert_eq!(nuclear_depth_doubt(&g.report, &[Some(679.0), Some(18284.0), None]), None);
        // a k-mer peak at the error spike (Carex echinata: 61x over 2x) is no evidence
        g.report.kmer_peak_depth = 2;
        assert_eq!(nuclear_depth_doubt(&g.report, &lespedeza), None);
        g.report.kmer_peak_depth = 28;
        // a given depth half the k-mer peak: the unit is doubted, whatever the targets
        g.set_nuclear_depth(14, "genome size");
        let w = nuclear_depth_doubt(&g.report, &[]).unwrap();
        assert!(w.contains("14x (genome size)") && w.contains("not the 2C"), "{w}");
        g.set_nuclear_depth(27, "genome size");
        assert_eq!(nuclear_depth_doubt(&g.report, &lespedeza), None);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn extension_deep_is_three_quarters_of_a_core_little_deeper_than_the_nucleus() {
        let nuclear = pseudo_random(200_000, 33);
        let dir = std::env::temp_dir().join(format!("ovasm-little-deeper-rule-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, linear_reads(&nuclear, 100, "n")).unwrap();
        let g = DepthGate::long_reads(&[fa]).unwrap();
        assert_eq!((g.nuclear_peak_depth, g.organelle_min_depth), (30, 90.0));
        let at = |c| extension_deep(&g, c);
        assert_eq!(at(None), 90.0);
        // nine times the nucleus and deeper: the gate's threshold
        assert_eq!(at(Some(3000.0)), 90.0);
        assert_eq!(at(Some(270.0)), 90.0);
        // halfway (log scale) from 1.8 times the nucleus up
        assert_eq!(at(Some(120.0)), 60.0);
        assert_eq!(at(Some(30.0 * 1.8)), (30.0f64 * 54.0).sqrt().min(40.5));
        // below: three quarters of the core, not below the nucleus
        assert_eq!(at(Some(48.0)), 36.0);
        assert_eq!(at(Some(40.0)), 30.0);
        // at or under the nuclear depth, halfway as before
        assert_eq!(at(Some(30.0)), 30.0);
        assert_eq!(at(Some(20.0)), (600.0f64).sqrt());
        // Lespedeza davurica: read medians at 56x, the k-mer peak at 28x; extension measures the
        // 72x mitochondrion against 28x, the 3437x plastid still against the gate's 168x
        let mut g = g;
        g.nuclear_peak_depth = 56;
        g.organelle_min_depth = 168.0;
        g.report.kmer_peak_depth = 28;
        g.report.nuclear_source = "reads";
        assert_eq!(extension_deep(&g, Some(72.0)), (28.0f64 * 72.0).sqrt());
        assert_eq!(extension_deep(&g, Some(3437.0)), 168.0);
        // a k-mer peak at the error spike, or far from half the read peak: the read peak
        g.report.kmer_peak_depth = 2;
        assert_eq!(extension_deep(&g, Some(72.0)), 56.0f64.max(0.75 * 72.0).min((56.0f64 * 72.0).sqrt()));
        g.report.kmer_peak_depth = 18;
        assert_eq!(extension_deep(&g, Some(72.0)), 56.0f64.max(0.75 * 72.0).min((56.0f64 * 72.0).sqrt()));
        // a given nuclear depth is used as it is
        g.report.kmer_peak_depth = 28;
        g.set_nuclear_depth(40, "given");
        assert_eq!(extension_deep(&g, Some(72.0)), 54.0f64.min((40.0f64 * 72.0).sqrt()));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn short_read_saturation_requires_bait_to_stop_growing() {
        assert!(!can_stop_after_read_saturation(false, true, true, true, Some(3295)));
        assert!(!can_stop_after_read_saturation(false, true, true, true, None));
        assert!(can_stop_after_read_saturation(false, true, true, true, Some(0)));
        assert!(!can_stop_after_read_saturation(false, false, true, true, Some(0)));
        assert!(!can_stop_after_read_saturation(true, true, true, true, Some(0)));
        assert!(can_stop_after_read_saturation(false, true, true, false, Some(3295)));
    }

    #[test]
    fn a_gated_target_growing_steadily_is_not_saturated() {
        // A 24 kb mitochondrion at 120x seeded with 4 kb of itself grows by the same 32 reads
        // every pass, a smaller share each time: under a 20% saturation the ungated target stops
        // after a few passes; the gated one keeps going until it closes the circle. (The first
        // pass's reads count as its growth, so a close seed still stops at its second pass.)
        let mito = pseudo_random(24_000, 9);
        let nuclear = pseudo_random(300_000, 33);
        let dir = std::env::temp_dir().join(format!("ovasm-steady-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, circle_reads(&mito, 25, "m") + &linear_reads(&nuclear, 600, "n")).unwrap();
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &mito[..4000]);
        let config = |name: &str, gate: bool| {
            let mut c = test_config(&fa, dir.join(name), 40, gate);
            c.saturation = 0.2;
            c
        };
        let plain = run(bait.clone(), config("plain", false)).unwrap();
        let gated = run(bait, config("gated", true)).unwrap();
        let mito_reads = |r: &RecruitReport| count_reads(&r.outputs[0].output, b'm');
        assert_eq!(plain.outputs[0].stop_reason, "saturated");
        assert_eq!(plain.outputs[0].recruitment_state, RecruitmentState::Unresolved);
        assert!(mito_reads(&plain) < 480, "{}", mito_reads(&plain));
        assert_eq!(mito_reads(&gated), 960);
        assert_ne!(gated.outputs[0].recruitment_state, RecruitmentState::Truncated);
        assert_eq!(count_reads(&gated.outputs[0].output, b'n'), 0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_tandem_array_the_bait_covers_is_not_recruited() {
        // a satellite: one 1 kb unit along a whole 17 kb read
        let unit = pseudo_random(1000, 61);
        let array: Vec<u8> = unit.iter().cycle().take(17_000).copied().collect();
        assert!(distinct_share(&pseudo_random(17_000, 62), 21) > 0.95);
        let d = distinct_share(&array, 21);
        assert!(d < 0.1, "{d}");
        // two tandem copies of a 5 kb organelle segment in a 15 kb read stay above the cutoff
        let segment = pseudo_random(5000, 63);
        let duplication = [&segment[..], &segment[..], &pseudo_random(5000, 64)[..]].concat();
        let d = distinct_share(&duplication, 21);
        assert!(d > HIFI_MIN_DISTINCT && d < 0.8, "{d}");
        // a bait holding the unit (and its junction) covers the whole array
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &[&unit[..], &unit[..]].concat());
        let mut p = params();
        assert_eq!(classify(&array, &bait, &p).0, Call::Organelle(1));
        p.min_distinct = HIFI_MIN_DISTINCT;
        let (call, score) = classify(&array, &bait, &p);
        assert_eq!(call, Call::Tandem);
        assert!(score.tandem);
    }

    #[test]
    fn a_target_settles_when_its_reads_and_its_genome_have() {
        // Medicago polymorpha's mitochondrion at its sixth pass: +1,755 reads after +4,382
        // (settled), its genome 131,310 to 169,392 bp after +39,696 (still growing)
        assert!(settled(50_356, 48_601, 4_382, 0.05, true));
        assert!(!settled(169_392, 131_310, 39_696, 0.05, true));
        // a close seed still stops at its second pass: the first pass's reads count as growth
        assert!(settled(10_300, 10_000, 10_000, 0.05, true));
        // no growth is not steady growth; ungated, only the 5% rule
        assert!(settled(10_000, 10_000, 0, 0.05, true));
        assert!(settled(10_300, 10_000, 300, 0.05, false));
        assert!(!settled(10_300, 10_000, 300, 0.05, true));
        // the Lophophora williamsii mitochondrion at its 14th pass with the extension of d06c6fe:
        // its genome 1,691,974 to 1,756,606 bp after +150,009, under half and under 5%, but eight
        // of its 8.1 kb reads; at the 26th of 0.3.2, +7,391 bp after +46,115
        assert!(settled(1_756_606, 1_691_974, 150_009, 0.05, true));
        assert!(!genome_settled(1_756_606, 1_691_974, 150_009, 0.05, 8_137));
        assert!(genome_settled(1_906_388, 1_898_997, 46_115, 0.05, 8_140));
    }

    #[test]
    fn extension_takes_at_least_min_extend_reads() {
        // the Schoenoplectus lacustris plastid's first pass: 289 reads at 5,355x for a "genome"
        // of 214 bp; all of them extend
        assert_eq!(extension_fraction(289, 4_380_000, 214.0, 200.0), 1.0);
        // its sixth: 9,115 reads, 139 Mb over 8,923 bp
        let f = extension_fraction(9_115, 139_255_348, 8_923.0, 200.0);
        assert!((f - 5000.0 / 9115.0).abs() < 1e-9, "{f}");
        // a deep plastid with many reads is still subsampled to about extend_depth
        let f = extension_fraction(391_044, 4_052_425_282, 120_971.0, 200.0);
        assert!((f - 5000.0 / 391_044.0).abs() < 1e-9, "{f}");
        // and to extend_depth when that keeps more than MIN_EXTEND_READS (20,000x of 2 Mb)
        let f = extension_fraction(4_000_000, 40_000_000_000, 2_000_000.0, 200.0);
        assert!((f - 0.01).abs() < 1e-9, "{f}");
        // shallow enough: everything
        assert_eq!(extension_fraction(100_000, 1_000_000_000, 10_000_000.0, 200.0), 1.0);
    }

    #[test]
    fn independent_growth_guard_preserves_a_small_organelle_without_kmer_gate() {
        let mito = pseudo_random(30_000, 11);
        let dir = std::env::temp_dir().join(format!("ovasm-independent-growth-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, circle_reads(&mito, 25, "m")).unwrap();
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &mito[..4000]);
        let mut cfg = test_config(&fa, dir.join("guard"), 60, false);
        cfg.bait_growth_guard = true;
        assert!(!cfg.kmer_gate);
        let result = run(bait, cfg).unwrap();
        assert_eq!(count_reads(&result.outputs[0].output, b'm'), 1200);
        assert_ne!(result.outputs[0].recruitment_state, RecruitmentState::Truncated);
        assert!(result.depth_gate.is_none());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn frontier_reads_extend_a_gated_target_within_a_pass() {
        // A 30 kb mitochondrion at 120x seeded with 4 kb of itself: one pass moves each edge by a
        // fraction of a read; from the pass's partial reads at the edges the gated target moves
        // them further within the pass, and recruits the same reads in far fewer passes.
        let mito = pseudo_random(30_000, 11);
        let nuclear = pseudo_random(300_000, 33);
        let dir = std::env::temp_dir().join(format!("ovasm-frontier-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, circle_reads(&mito, 25, "m") + &linear_reads(&nuclear, 600, "n")).unwrap();
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &mito[..4000]);
        let plain = run(bait.clone(), test_config(&fa, dir.join("plain"), 60, false)).unwrap();
        let gated = run(bait, test_config(&fa, dir.join("gated"), 60, true)).unwrap();
        let mito_reads = |r: &RecruitReport| count_reads(&r.outputs[0].output, b'm');
        assert_eq!(mito_reads(&plain), 1200);
        assert_eq!(mito_reads(&gated), 1200);
        assert_eq!(count_reads(&gated.outputs[0].output, b'n'), 0);
        for report in [&gated, &plain] {
            assert_ne!(report.outputs[0].recruitment_state, RecruitmentState::Truncated);
        }
        let frontier: u64 = gated.iterations.iter().map(|it| it.frontier_reads[0]).sum();
        assert!(frontier > 0);
        assert!(
            3 * gated.iterations.len() < plain.iterations.len(),
            "passes: gated {}, plain {}",
            gated.iterations.len(),
            plain.iterations.len()
        );
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn leftovers_beyond_their_bases_must_stand_at_the_targets_depth() {
        let spread = |q: [u32; 5]| -> Vec<u32> { (0..800).map(|i| q[i * 5 / 800]).collect() };
        // Carex laevigata leftovers beside 718x, deciles 1, 3, 5, 7, 9 (errors at the low end)
        assert!(new_sequence_at_depth(&mut spread([7, 361, 734, 830, 1131]), 718.0));
        // a second circle at three quarters of the target's depth
        assert!(new_sequence_at_depth(&mut spread([9, 480, 540, 570, 650]), 718.0));
        // Pseudognaphalium luteoalbum leftovers beside 1,146x
        assert!(!new_sequence_at_depth(&mut spread([119, 608, 2091, 7201, 21775]), 1146.0));
        // Acer campestre second round beside 1,030x: median at half the target, spread wide
        assert!(!new_sequence_at_depth(&mut spread([60, 300, 516, 1620, 3000]), 1030.0));
        // Carex laevigata second round beside 723x
        assert!(!new_sequence_at_depth(&mut spread([53, 214, 441, 923, 2338]), 723.0));
        // shallow: nuclear single-copy flanks
        assert!(!new_sequence_at_depth(&mut [60; 200], 718.0));
        // too few to judge
        assert!(!new_sequence_at_depth(&mut [718; MIN_DEPTH_SAMPLES - 1], 718.0));
        assert!(!new_sequence_at_depth(&mut [718; 100], 0.0));
    }

    #[test]
    fn read_error_depth_is_half_the_nucleus_and_at_least_three() {
        assert_eq!(MIN_GENOMIC_DEPTH, 3.0);
        // leftovers stand at half the target's depth at least, the target three times the
        // nucleus or more: always above the floor
        let (nuclear, target): (f64, f64) = (17.0, 51.0);
        assert!((nuclear / 2.0).max(MIN_GENOMIC_DEPTH) < LEFTOVER_DEPTH.0 * target);
    }

    #[test]
    fn whole_target_scale_leftovers_need_a_tighter_depth_band() {
        let depths = |median, upper| {
            let mut sampled = vec![median; 24];
            sampled.extend([upper; 16]);
            sampled
        };
        let (own, established) = (1163.0, 147_742_185);
        assert!(new_sequence_at_depth(&mut depths(1053, 1860), own));
        assert!(!established_leftovers_at_depth(
            &mut depths(1053, 1860), own, 135_344, established,
        ));
        assert!(established_leftovers_at_depth(
            &mut depths(1053, 1860), own, 125_000, established,
        ));
        assert!(established_leftovers_at_depth(
            &mut depths(1000, 1500), own, 135_344, established,
        ));
        assert!(!established_leftovers_at_depth(
            &mut depths(1000, 1501), own, 135_344, established,
        ));
    }

    #[test]
    fn leftovers_may_add_no_more_than_the_genome_they_stand_for() {
        // Pseudognaphalium luteoalbum: 5,620 leftovers, 44 Mb, at a ~1,786x mitochondrion
        assert!(leftovers_outgrow_their_depth(2_586_749, 44_000_000, 25_000, 1786.0));
        // and its first round: 137 reads, 1.08 Mb, at 1,146x, 418,332 k-mers
        assert!(leftovers_outgrow_their_depth(418_332, 1_080_000, 25_000, 1146.0));
        // Buxus sempervirens: an 89 kb circle at 1,434x, 8 kb reads, beside 1,366x
        let bases = 89_000 * 1434;
        assert!(!leftovers_outgrow_their_depth(89_000, bases, 8_000, 1366.0));
        // even at the lowest admitted depth, half the target's
        assert!(!leftovers_outgrow_their_depth(89_000, 89_000 * 683, 0, 1366.0));
        assert!(leftovers_outgrow_their_depth(89_000, 89_000 * 600, 0, 1366.0));
        // a stretch of 11 reads of 3 kb, one every 250 bp (12x), covers 5.5 kb, beyond
        // the 3.3 kb its bases stand for at 10x by its ends
        assert!(!leftovers_outgrow_their_depth(5_500, 33_000, 3_000, 20.0));
        // 15 reads of 3 kb at 100x on both sides of a bait gap: 3,929 new k-mers
        assert!(!leftovers_outgrow_their_depth(3_929, 45_000, 3_000, 100.0));
        assert!(!leftovers_outgrow_their_depth(1, 1, 0, 0.0));
    }

    #[test]
    fn new_bait_kmers_are_kept_at_the_targets_depth_each_by_its_own_count() {
        let seq = |seed: u64, n: usize| -> Vec<u8> {
            let mut x = seed;
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 33) as usize % 4]
                })
                .collect()
        };
        let table = crate::frontier::KmerCounts::new(20);
        let (organelle, nuclear) = (seq(1, 200), seq(2, 200));
        let mut error = organelle.clone();
        error[100] = if error[100] == b'A' { b'C' } else { b'A' };
        for _ in 0..100 {
            table.add_seq(&organelle);
        }
        for _ in 0..10 {
            table.add_seq(&nuclear);
        }
        for _ in 0..3 {
            table.add_seq(&error);
        }
        let k = crate::frontier::K;
        let kmers = |s: &[u8]| -> Vec<u64> { CanonicalKmers::new(s, k).map(|(_, km)| km).collect() };
        let mut new: Vec<u64> = [kmers(&organelle), kmers(&nuclear), kmers(&error)].concat();
        new.sort_unstable();
        new.dedup();
        let mut kept = new.clone();
        keep_at_target_depth(Some(&table), Some(100.0), None, &mut kept);
        let mut want = kmers(&organelle);
        want.sort_unstable();
        want.dedup();
        assert_eq!(kept, want);
        // without a table or a depth nothing is dropped
        let mut all = new.clone();
        keep_at_target_depth(None, Some(100.0), None, &mut all);
        keep_at_target_depth(Some(&table), None, None, &mut all);
        assert_eq!(all, new);
    }

    #[test]
    fn a_target_the_kmer_gate_places_under_the_depth_cap_is_not_downsampled() {
        // oat SAMEA111508750's mitochondrion: sketched at its plastid-derived reads' depth
        assert_eq!(cap_read_depth(Some(1271.0), Some(22.8), 250.0), (None, Some("kmer_under_cap")));
        // rice SAMEA115396710's: over the cap by its k-mers too, the sketch stays
        assert_eq!(cap_read_depth(Some(1709.0), Some(298.8), 250.0), (Some(1709.0), Some("sketch")));
        // Nipponbare, ZM4
        assert_eq!(cap_read_depth(Some(844.0), Some(794.0), 250.0), (Some(844.0), Some("sketch")));
        assert_eq!(cap_read_depth(Some(330.0), Some(363.0), 250.0), (Some(330.0), Some("sketch")));
        // one estimate alone; a k-mer depth of zero is unknown
        assert_eq!(cap_read_depth(None, Some(380.0), 250.0), (Some(380.0), Some("kmer")));
        assert_eq!(cap_read_depth(Some(300.0), Some(0.0), 250.0), (Some(300.0), Some("sketch")));
        assert_eq!(cap_read_depth(Some(83.0), None, 250.0), (Some(83.0), Some("sketch")));
        assert_eq!(cap_read_depth(None, None, 250.0), (None, None));
    }

    #[test]
    fn a_kmer_depth_is_a_read_depth_by_the_words_a_read_holds() {
        // Nipponbare plastid: k-mer depth 7,870 at k 21 in 150 bp reads
        let d = kmer_read_depth(7870.0, 1_000_000, 150_000_000, 21).unwrap();
        assert!((d - 7870.0 * 150.0 / 130.0).abs() < 1e-6, "{d}");
        // long reads: nearly the same
        let d = kmer_read_depth(100.0, 10, 150_000, 21).unwrap();
        assert!((d - 100.0).abs() < 0.2, "{d}");
        // reads no longer than k hold no k-mer
        assert_eq!(kmer_read_depth(100.0, 10, 200, 21), None);
        assert_eq!(kmer_read_depth(100.0, 0, 0, 21), None);
    }

    #[test]
    fn the_kmer_frontier_walks_every_pass_and_bridges_once_the_bait_holds_the_individual() {
        // An 8 kb mitochondrion at ~130x in 150 bp reads, its bait a relative's copy of its
        // first 3 kb (a difference every 40 bp), beside a shallow nucleus. On the relative's
        // k-mers no walk rejoins (`frontier::JOIN_RUN`), so the first pass's walk keeps nothing;
        // once a pass has added the individual's own k-mers, a walk from its edge goes round the
        // circle to its other edge, and that bridge is kept.
        let mito = pseudo_random(8000, 81);
        let nuclear = pseudo_random(100_000, 82);
        let dir = std::env::temp_dir().join(format!("ovasm-kmer-passes-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, tiled(&mito, 1, 150, true, "m") + &tiled(&nuclear, 30, 150, false, "n")).unwrap();
        let mut relative = mito[..3000].to_vec();
        for i in (20..3000).step_by(40) {
            relative[i] = if relative[i] == b'A' { b'C' } else { b'A' };
        }
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &relative);
        let mut config = test_config(&fa, dir.join("out"), 20, false);
        config.kmer_gate = true;
        let report = run(bait, config).unwrap();
        let walks = &report.kmer_frontier[0];
        let grew: Vec<(u64, bool)> = report.iterations.iter().map(|it| (it.recruited[0].reads, it.saturated[0])).collect();
        assert!(walks.len() >= 2, "{grew:?} {walks:?}");
        assert_eq!(walks[0].new_kmers, 0, "{:?}", walks[0]);
        assert!(walks[1..].iter().any(|w| w.new_kmers > 4000), "{walks:?}");
        assert_eq!(count_reads(&report.outputs[0].output, b'm'), 8000);
        assert_eq!(count_reads(&report.outputs[0].output, b'n'), 0);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// `len` bp reads every `step` bp along `genome` (around it when `circular`), named `tag<i>`.
    fn tiled(genome: &[u8], step: usize, len: usize, circular: bool, tag: &str) -> String {
        let (seq, last) = match circular {
            true => ([genome, &genome[..len]].concat(), genome.len()),
            false => (genome.to_vec(), genome.len() - len),
        };
        (0..last)
            .step_by(step)
            .enumerate()
            .map(|(i, st)| {
                let read = std::str::from_utf8(&seq[st..st + len]).unwrap();
                format!(">{tag}{i}\n{read}\n")
            })
            .collect()
    }

    #[test]
    fn an_organelle_array_is_recruited_and_a_satellite_is_not() {
        // A 19.2 kb mitochondrion at 100x in 3 kb reads: 16 kb, then 7 copies of a 455 bp unit,
        // as Sarcophaga caerulescens's control region; beside a 300 kb nucleus and a 1.37 Mb
        // satellite of another 455 bp unit (3,000 copies) at 10x; seeded with the first 8 kb of
        // the mitochondrion. A read inside either array is under a fifth distinct. The
        // mitochondrion's array has 7 copies and its reads hold up to 6.6 of them, so they are as
        // deep, per copy they hold, as the molecule; the satellite's, 4,500x per copy at 100x.
        // The mitochondrion recruits the reads it recruits with no tandem rule at all. Seeded
        // with the satellite's unit too, it covers the satellite's reads, which are then most of
        // its tandem reads: it takes none of them, its own array's included, as before the rule.
        let unique = pseudo_random(16_000, 81);
        let unit = pseudo_random(455, 82);
        let array: Vec<u8> = unit.iter().cycle().take(455 * 7).copied().collect();
        let mito = [&unique[..], &array[..]].concat();
        let sat_unit = pseudo_random(455, 83);
        let satellite: Vec<u8> = sat_unit.iter().cycle().take(455 * 3000).copied().collect();
        let nuclear = [pseudo_random(300_000, 84), satellite].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-sat-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let text = tiled(&mito, 30, 3000, true, "m") + &tiled(&nuclear, 300, 3000, false, "n");
        std::fs::write(&fa, text).unwrap();
        assert!(distinct_share(&array[..3000], 21) < 0.2);
        assert!(distinct_share(&nuclear[400_000..403_000], 21) < 0.2);
        let recruit = |name: &str, min_distinct: f64, cache: bool, sat: bool| {
            let mut bait = BaitSet::new(21);
            let t = bait.target("mitochondrion").unwrap();
            bait.add_sequence(t, &mito[..8000]);
            if sat {
                bait.add_sequence(t, &[&sat_unit[..], &sat_unit[..]].concat());
            }
            let mut config = test_config(&fa, dir.join(name), 8, true);
            config.params.min_distinct = min_distinct;
            if cache {
                config.replay_dir = Some(dir.join(format!("{name}-cache")));
            }
            let r = run(bait, config).unwrap();
            let out = &r.outputs[0].output;
            (count_reads(out, b'm'), count_reads(out, b'n'), r)
        };
        let (mito_all, _, _) = recruit("none", 0.0, false, false);
        let (_, sat_all, _) = recruit("none-sat", 0.0, false, true);
        assert!(sat_all > 4000, "no tandem rule: the satellite comes in ({sat_all})");
        for (name, cache) in [("plain", false), ("cached", true)] {
            let (m, n, r) = recruit(name, HIFI_MIN_DISTINCT, cache, false);
            // a pass before it took them left them out
            assert!(r.iterations.iter().any(|i| i.tandem_reads > 0), "{name}");
            assert_eq!((m, n), (mito_all, 0), "{name}");
            assert!(r.iterations.iter().any(|i| i.tandem_admitted[0]), "{name}");
            let (m, n, r) = recruit(&format!("{name}-sat"), HIFI_MIN_DISTINCT, cache, true);
            assert_eq!(n, 0, "{name}: the satellite");
            assert!(m < mito_all, "{name}: its array's reads stay out with the satellite's");
            assert!(r.iterations.iter().all(|i| !i.tandem_admitted[0]), "{name}");
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn tandem_reads_are_taken_while_most_are_at_the_targets_depth() {
        // Sarcophaga caerulescens: 86 reads, median copy ratio 0.87, 514,685 bp at 134x (3.8 kb)
        // beside a 20.7 kb genome
        let mut own: Vec<f32> = (0..86).map(|i| 0.7 + 0.01 * i as f32).collect();
        assert!(tandem_admitted(&mut own, 514_685, Some(134.0), Some(20_673)));
        // Coccinella septempunctata's satellite: median 2.98, 8.4 Mb at 298x (28 kb) beside what
        // its reads made a 50.6 kb genome
        let mut sat: Vec<f32> = (0..685).map(|i| 2.2 + 0.0025 * i as f32).collect();
        assert!(!tandem_admitted(&mut sat, 8_377_977, Some(298.0), Some(50_632)));
        // at the target's depth, but a gigabase at 623x (1.6 Mb) against 0.27 Mb
        assert!(!tandem_admitted(&mut own.clone(), 1_000_000_000, Some(623.0), Some(271_000)));
        // nothing judged, or no depth to judge by
        assert!(!tandem_admitted(&mut [], 0, Some(134.0), Some(20_673)));
        assert!(!tandem_admitted(&mut own.clone(), 514_685, None, Some(20_673)));
        assert!(!tandem_admitted(&mut own, 514_685, Some(134.0), None));
    }

    #[test]
    fn a_tandem_read_without_a_core_depth_is_not_cleared() {
        // no sketch, or a sketch but no core depth for the target: rejected as before
        let unit = pseudo_random(455, 85);
        let array: Vec<u8> = unit.iter().cycle().take(4000).copied().collect();
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &[&unit[..], &unit[..]].concat());
        let mut p = params();
        p.min_distinct = HIFI_MIN_DISTINCT;
        assert_eq!(classify_with(&array, &bait, &p, None).0, Call::Tandem);
    }

    #[test]
    fn extension_gets_past_a_tandem_array_its_bait_holds() {
        // A 52 kb mitochondrion at 200x in 20 kb reads: 20 kb, a 6 kb tandem array (40 copies of
        // 150 bp), 20 kb, the array again; seeded with the first 20 kb and the arrays, as the
        // Schoenoplectus lacustris plastid's bait held its inverted repeat's arrays. Every read
        // into the second 20 kb that the bait covers by 80% holds a whole array: 30% of its
        // k-mers, 80 times as deep as the rest and few distinct. Only the sequence it adds is
        // organelle-like, and from that the bait closes the circle.
        let unit = pseudo_random(150, 71);
        let array: Vec<u8> = unit.iter().cycle().take(6000).copied().collect();
        let (a, b) = (pseudo_random(20_000, 72), pseudo_random(20_000, 73));
        let mito = [&a[..], &array, &b, &array].concat();
        let nuclear = pseudo_random(300_000, 33);
        let dir = std::env::temp_dir().join(format!("ovasm-array-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let text =
            tiled(&mito, 100, 20_000, true, "m") + &tiled(&nuclear, 4000, 20_000, false, "n");
        std::fs::write(&fa, text).unwrap();
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &mito[..26_000]);
        bait.add_sequence(t, &mito[46_000..]);
        let mut config = test_config(&fa, dir.join("gated"), 60, true);
        config.params.min_distinct = HIFI_MIN_DISTINCT;
        let gated = run(bait, config).unwrap();
        assert_eq!(count_reads(&gated.outputs[0].output, b'm'), 520);
        assert_eq!(count_reads(&gated.outputs[0].output, b'n'), 0);
        let by_new: u64 = gated.iterations.iter().map(|it| it.extension_new_part[0]).sum();
        assert!(by_new > 0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn extension_gets_through_a_stretch_of_its_target_near_the_organelle_threshold() {
        // A 30 kb mitochondrion at 120x beside a nucleus at 24x (organelle threshold 72x), 3 kb of
        // it missing from half of its molecules and so at 60x, as Lophophora williamsii's had two
        // stretches at 66-90x (threshold 66x); seeded away from that stretch. Its k-mers count as
        // deep from halfway between the nucleus and the target (54x), and the reads across it
        // extend the bait; the nuclear reads stay out.
        let full = pseudo_random(30_000, 74);
        let short = [&full[..15_000], &full[18_000..]].concat();
        let nuclear = pseudo_random(300_000, 33);
        let dir = std::env::temp_dir().join(format!("ovasm-near-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let text = circle_reads(&full, 50, "f")
            + &circle_reads(&short, 50, "s")
            + &linear_reads(&nuclear, 125, "n");
        std::fs::write(&fa, text).unwrap();
        let mut bait = BaitSet::new(21);
        let t = bait.target("mitochondrion").unwrap();
        bait.add_sequence(t, &full[..6000]);
        let gated = run(bait, test_config(&fa, dir.join("gated"), 60, true)).unwrap();
        assert_eq!(count_reads(&gated.outputs[0].output, b'f'), 600);
        assert_eq!(count_reads(&gated.outputs[0].output, b's'), 540);
        assert_eq!(count_reads(&gated.outputs[0].output, b'n'), 0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn the_gate_floor_is_the_valley_between_the_nucleus_and_the_target() {
        // a nucleus at ~10 (3 M k-mers), its repeats falling as depth^-3 up to 2,000 copies,
        // a mitochondrion at ~224 (4,000 k-mers): the valley is under the mitochondrion's peak
        let mut c: Vec<u32> = (0..3_000_000u32).map(|i| 7 + i % 7).collect();
        for x in 14u64..20_000 {
            c.extend(std::iter::repeat(x as u32).take((3_000_000_000 / (x * x * x)) as usize));
        }
        c.extend((0..4000u32).map(|i| 180 + i % 90));
        let f = kmer_gate_floor(&mut c.clone(), 224.0);
        assert!(f > 0.25 * 224.0 && f <= 0.5 * 224.0 + 1.0, "{f}");
        // a library without repeats between: the middle of the empty gap, under the quarter
        let mut clean: Vec<u32> = (0..3_000_000u32).map(|i| 7 + i % 7).collect();
        clean.extend((0..4000u32).map(|i| 180 + i % 90));
        assert_eq!(kmer_gate_floor(&mut clean, 224.0), 0.25 * 224.0);
        // a target hardly deeper than the nucleus: the quarter
        assert_eq!(kmer_gate_floor(&mut c.clone(), 15.0), 0.25 * 15.0);
    }

    #[test]
    fn a_high_copy_repeat_does_not_set_a_targets_depth() {
        // the first pass of the Lophophora williamsii plastid: most reads a repeat at ~700,000x,
        // the plastid's own at ~440x, some nuclear reads at 22x below the organelle threshold
        let mut reads: Vec<(f64, usize)> = (0..1800)
            .map(|i| (650_000.0 + 100.0 * i as f64, 10_000))
            .collect();
        reads.extend((0..900).map(|i| (400.0 + (i % 80) as f64, 10_000)));
        reads.extend((0..100).map(|_| (22.0, 10_000)));
        let d = target_depth(&mut reads, 66.0, 1.0);
        assert!((400.0..480.0).contains(&d), "{d}");
        // a mitochondrion with plastid-deep reads among its own keeps its median, as Medicago
        // polymorpha's did (3,212x, its sequence at 1,045x)
        let mut mito: Vec<(f64, usize)> = (0..2000)
            .map(|i| (900.0 + (i % 200) as f64, 10_000))
            .collect();
        mito.extend((0..2500).map(|i| (2_000.0 + 11.2 * i as f64, 10_000)));
        let mut sorted = mito.clone();
        sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
        let median = sorted[sorted.len() / 2].0;
        assert!(median > 4.0 * 1100.0, "{median}");
        assert_eq!(target_depth(&mut mito, 165.0, 1.0), median);
        // no organelle-deep read: the median
        assert_eq!(
            target_depth(&mut [(20.0, 5000), (22.0, 5000), (25.0, 5000)], 66.0, 1.0),
            22.0
        );
        // a plastid far deeper than the few shallow reads of other sequence among its own keeps
        // its median: the Linaria vulgaris plastid's first pass (a 2,000-read sample of 666 Mb),
        // 95% of its reads along the plastid at thousands x, the rest at ~169x
        let mut plastid: Vec<(f64, usize)> = (0..1900)
            .map(|i| (3_000.0 + 10.0 * i as f64, 13_000))
            .collect();
        plastid.extend((0..100).map(|i| (160.0 + (i % 20) as f64, 13_000)));
        let mut sorted = plastid.clone();
        sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
        let median = sorted[sorted.len() / 2].0;
        let scale = 666e6 / (2000.0 * 13_000.0);
        assert_eq!(target_depth(&mut plastid, 90.0, scale), median);
        // the same reads standing for less than a read: a repeat, its depth left out
        assert!(target_depth(&mut plastid, 90.0, 1e-3) < 200.0);
    }


    #[test]
    fn outputs_are_downsampled_to_the_read_depth_and_to_the_base_cap() {
        // a 20 kb plastid at 600x (4,000 reads of 3 kb, 12 Mb) beside a nuclear genome at 10x
        let plastid = pseudo_random(20_000, 21);
        let nuclear = pseudo_random(200_000, 33);
        let dir = std::env::temp_dir().join(format!("ovasm-cap-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(
            &fa,
            circle_reads(&plastid, 5, "p") + &linear_reads(&nuclear, 300, "n"),
        )
        .unwrap();
        let mut bait = BaitSet::new(21);
        let t = bait.target("plastid").unwrap();
        bait.add_sequence(t, &plastid);
        bait.targets[t].seed_length = plastid.len() as u64;
        let mut by_depth = test_config(&fa, dir.join("depth"), 1, false);
        by_depth.max_read_depth = Some(150.0);
        let d = run(bait.clone(), by_depth).unwrap();
        let o = &d.outputs[t];
        assert_eq!(o.recruited_reads, 4000);
        let depth = o.read_depth.unwrap();
        assert!((depth - 596.0).abs() < 5.0, "read depth {depth}");
        assert!((o.implied_size.unwrap() as f64 - 20_000.0).abs() < 500.0);
        assert_eq!(o.sampled_by, Some("max_read_depth"));
        assert!(
            (o.kept_reads as f64 - 4000.0 * 150.0 / depth).abs() < 100.0,
            "{}",
            o.kept_reads
        );
        assert_eq!(o.stop_reason, "single_pass");

        let mut by_bases = test_config(&fa, dir.join("bases"), 1, false);
        by_bases.max_read_depth = Some(1000.0);
        by_bases.max_bases = Some(3_000_000);
        let b = run(bait, by_bases).unwrap();
        let o = &b.outputs[t];
        assert_eq!(o.sampled_by, Some("max_bases"));
        assert!((o.kept_bases as f64 - 3e6).abs() < 2e5, "{}", o.kept_bases);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn only_plastids_and_mitochondria_have_a_size_cap() {
        assert_eq!(over_size_cap("plastid", Some(1_000_000)), None);
        assert_eq!(
            over_size_cap("plastid", Some(1_000_001)),
            Some((1_000_001, 1_000_000))
        );
        assert_eq!(over_size_cap("mitochondrion", Some(19_000_000)), None);
        assert!(over_size_cap("mitochondrion", Some(21_000_000)).is_some());
        assert_eq!(over_size_cap("mito", Some(u64::MAX)), None);
        assert_eq!(over_size_cap("plastid", None), None);
    }

    #[test]
    fn a_depth_sample_is_the_same_whatever_the_order() {
        let reads: Vec<(u64, Vec<u8>)> = (0..10_000u64)
            .map(|i| (name_key(format!("r{i}").as_bytes()), pseudo_random(50, i)))
            .collect();
        let mut forward = Sample::<DEPTH_SAMPLE>::default();
        let mut backward = Sample::<DEPTH_SAMPLE>::default();
        for (k, s) in &reads {
            forward.offer(*k, s);
        }
        for (k, s) in reads.iter().rev() {
            backward.offer(*k, s);
        }
        assert_eq!(forward.reads(), backward.reads());
        let mut smallest: Vec<&(u64, Vec<u8>)> = reads.iter().collect();
        smallest.sort_unstable_by_key(|r| r.0);
        let expected: Vec<&[u8]> = smallest[..DEPTH_SAMPLE]
            .iter()
            .map(|r| r.1.as_slice())
            .collect();
        assert_eq!(forward.reads(), expected);
    }

    #[test]
    fn trans_mtpt_junction_read_with_exclusive_flank_is_recruited_to_mitochondrion() {
        // 10 kb read: 1,500 bp mitochondrial-unique flank + 7,000 bp walked MTPT + 1,500 bp
        // unwalked MTPT (plastid covers 8,500 bp = 85%, mitochondrion covers 8,500 bp = 85% or
        // 8,100 bp = 81% < 85%). Without exclusive-flank protection, plastid (8,500 > 8,100)
        // steals the read alone; with it, mitochondrion is co-assigned too.
        let mut s = 91u64;
        let mut rnd = |n: usize| -> Vec<u8> {
            (0..n).map(|_| {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[((s >> 33) & 3) as usize]
            }).collect()
        };
        let mt_flank = rnd(1_500);
        let mtpt = rnd(8_500);
        let read: Vec<u8> = [mt_flank.as_slice(), mtpt.as_slice()].concat();
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &read[..8_100]); // 1.5 kb flank + 6.6 kb walked MTPT = 81%
        bait.add_sequence(pt, &mtpt);          // 8.5 kb MTPT = 85% > 81%
        bait.prepare_lookup();
        let p = ClassifyParams {
            min_cover: 0.80,
            min_hit_frac: 0.20,
            block_gap: 50,
            numt_min_block: 1_000,
            min_distinct: 0.50,
        };
        let (call, score) = classify_with(&read, &bait, &p, None);
        assert_eq!(score.exclusive_flank_mask & (1 << mt), 1 << mt);
        assert_eq!(call, Call::Organelle((1 << mt) | (1 << pt)));

        // Same evidence with the permissive CLR classifier must not copy the donor
        // read into the recipient pool (including the recipient's partial frontier).
        bait.high_error = true;
        let clr = ClassifyParams {
            min_cover: crate::longread::HIGH_ERROR_MIN_COVER,
            min_hit_frac: crate::longread::HIGH_ERROR_MIN_HIT_FRAC,
            block_gap: crate::longread::HIGH_ERROR_BLOCK_GAP,
            numt_min_block: crate::longread::HIGH_ERROR_PARTIAL_MIN_BLOCK,
            min_distinct: 0.30,
        };
        let (call, score) = classify_with(&read, &bait, &clr, None);
        assert_eq!(call, Call::Organelle(1 << pt));
        assert_eq!(score.exclusive_flank_mask | score.trans_mtpt_mask, 0);
        let partial = ClassifyParams { min_cover: 0.90, ..clr.clone() };
        assert_eq!(classify(&read, &bait, &partial).0, Call::NumtCandidate(pt));
        // A sequence shared exactly by the two baits still has a legitimate two-way tie.
        assert_eq!(
            classify(&read[1_500..8_100], &bait, &clr).0,
            Call::Organelle((1 << mt) | (1 << pt))
        );
    }

    #[test]
    fn larix_internal_repeat_does_not_hijack_megabase_target_depth() {
        // 25,000 real mitochondrial reads at 83x (standing for ~4.5 Mb) + 26,500 internal repeat
        // reads at 35,228x (standing for ~11.3 kb, plus 500 intermediate repeat reads at 800x
        // bringing >10x repeat span to ~21 kb > 15 kb read length).
        let mut reads = Vec::new();
        reads.extend(std::iter::repeat((83.0, 15_000usize)).take(25_000));
        reads.extend(std::iter::repeat((800.0, 15_000usize)).take(650));
        reads.extend(std::iter::repeat((35_228.0, 15_000usize)).take(26_500));
        let d = target_depth(&mut reads, 30.0, 1.0);
        assert!((d - 83.0).abs() < 1.0, "expected ~83x genome depth, got {d}");

        // Linaria vulgaris plastid control: 2,800 shallow reads at 169x (~248 kb) + 47,800 plastid
        // reads at 4,500x (~159 kb > 50 kb) must keep the 4,500x plastid median!
        let mut linaria = Vec::new();
        linaria.extend(std::iter::repeat((169.0, 15_000usize)).take(2_800));
        linaria.extend(std::iter::repeat((4_500.0, 15_000usize)).take(47_800));
        let d_lin = target_depth(&mut linaria, 30.0, 1.0);
        assert!((d_lin - 4_500.0).abs() < 1.0, "Linaria plastid must stay at 4,500x, got {d_lin}");
    }

    #[test]
    fn numt_from_cache_o1_uses_extra_partial_and_matches_fallback() {
        let dir = std::env::temp_dir().join(format!("ovasm-numt-cache-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mt_flank = pseudo_random(1_200, 71);
        let shared = pseudo_random(2_000, 72);
        let trans_read: Vec<u8> = [mt_flank.as_slice(), shared.as_slice()].concat();
        let pure_pt = shared.clone();
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &shared[..500]);
        bait.add_sequence(pt, &shared);
        bait.prepare_lookup();
        let p = ClassifyParams {
            min_cover: 0.80,
            min_hit_frac: 0.20,
            numt_min_block: 1_000,
            block_gap: 50,
            min_distinct: 0.50,
        };
        let mut cache = crate::replay::Replay::new(&dir.join("cache")).unwrap();
        let entries = vec![
            crate::replay::Entry {
                rec: Rec { id: b"trans".to_vec(), seq: trans_read.clone(), qual: None },
                packed: None,
                len: trans_read.len(),
            },
            crate::replay::Entry {
                rec: Rec { id: b"pure_pt".to_vec(), seq: pure_pt.clone(), qual: None },
                packed: None,
                len: pure_pt.len(),
            },
        ];
        cache.store(&entries).unwrap();
        cache.finish().unwrap();
        // `trans` is classified as Organelle(pt), but with mt exclusive_flank_mask (`extra_partial != 0`)
        // Wait: `mt_flank` is NOT in `bait` yet; put `mt_flank` into `mt` bait in `bait` (so exclusive to `mt`, while `pt` covers 2000/3200 > 1200/3200 and `mt` < 0.80):
        drop(bait);
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &mt_flank);
        bait.add_sequence(pt, &shared);
        bait.prepare_lookup();
        // Actually in `pure_pt`, `shared` is 100% pt; in `trans_read`, `pt` covers 2000/3200=0.625 < 0.80 unless `shared` is longer:
        // Use Organelle(1 << pt) call with `extra_partial = [1 << mt, 0]` for O(1) vs fallback comparison
        let long_shared = pseudo_random(6_000, 73);
        let trans_long: Vec<u8> = [mt_flank.as_slice(), long_shared.as_slice()].concat();
        let mut bait2 = BaitSet::new(21);
        let mt2 = bait2.target("mitochondrion").unwrap();
        let pt2 = bait2.target("plastid").unwrap();
        bait2.add_sequence(mt2, &mt_flank);
        bait2.add_sequence(pt2, &long_shared);
        bait2.prepare_lookup();
        let mut cache2 = crate::replay::Replay::new(&dir.join("cache2")).unwrap();
        let e2 = vec![
            crate::replay::Entry {
                rec: Rec { id: b"trans".to_vec(), seq: trans_long.clone(), qual: None },
                packed: None,
                len: trans_long.len(),
            },
            crate::replay::Entry {
                rec: Rec { id: b"pure_pt".to_vec(), seq: long_shared.clone(), qual: None },
                packed: None,
                len: long_shared.len(),
            },
        ];
        cache2.store(&e2).unwrap();
        cache2.finish().unwrap();
        cache2.calls = vec![Call::Organelle(1 << pt2), Call::Organelle(1 << pt2)];
        cache2.cover_bounds = vec![6000, 6000];
        cache2.extra_partial = vec![1 << mt2, 0];

        let out_fast = dir.join("numt_fast.fastq");
        numt_from_cache(&cache2, &bait2, &p, &out_fast).unwrap();
        let mut fast_ids = Vec::new();
        for_each_rec(&out_fast, |r| fast_ids.push(r.id)).unwrap();
        assert_eq!(fast_ids, vec![b"trans".to_vec()]);

        cache2.extra_partial.clear();
        let out_fallback = dir.join("numt_fallback.fastq");
        numt_from_cache(&cache2, &bait2, &p, &out_fallback).unwrap();
        let mut fb_ids = Vec::new();
        for_each_rec(&out_fallback, |r| fb_ids.push(r.id)).unwrap();
        assert_eq!(fb_ids, fast_ids);
        let _ = cache.remove();
        let _ = cache2.remove();
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn c25_high_nuclear_peak_rejects_bait_matching_numt() {
        let dir = std::env::temp_dir().join(format!("ovasm-c25-recruit-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let seq = pseudo_random(12_000, 1337);
        let fa = dir.join("reads.fa");
        let bases = std::str::from_utf8(&seq).unwrap();
        let library: String = (0..45).map(|i| format!(">numt-{i}\n{bases}\n")).collect();
        std::fs::write(&fa, library).unwrap();
        let mut gate = DepthGate::long_reads(&[fa]).unwrap();
        gate.set_nuclear_depth(48, "reads");
        gate.report.kmer_peak_depth = 13;
        gate.report.single_copy_peak_depth = Some(13);

        // The bait match and the new nuclear flank are both 45x.
        let mut bait = bait_from(&seq[..10_000], gate.k());
        bait.prepare_lookup();
        assert_eq!(gate.median_depth(&seq), Some(45.0));
        let deep = extension_deep(&gate, Some(66.0));
        let lower = anchored_extension_deep(&gate, Some(66.0)).unwrap();
        assert_eq!(lower, (13.0f64 * 66.0).sqrt());
        // Even presenting the 45x NUMT as original bait cannot supply a deep seed anchor.
        let (verdict, _) = extends_with_anchor(&gate, &bait, 0, &seq, deep,
            (Some(33.0), Some(132.0)), 0, Some((&bait, lower)));
        std::fs::remove_dir_all(dir).unwrap();
        assert!(verdict != Gauge::Extends, "45x nuclear flanks must not extend a 66x core");
        assert_eq!(deep, 49.5);

        // A distant target alone is not evidence of collapse: 46/13 lies between multiples.
        gate.set_nuclear_depth(46, "reads");
        gate.report.single_copy_peak_depth = Some(13);
        assert_eq!(extension_deep(&gate, Some(200.0)), (46.0f64 * 200.0).sqrt());
        gate.set_nuclear_depth(52, "reads");
        gate.report.single_copy_peak_depth = Some(13);
        // A 4:1 spectrum alone is not enough if the target overlaps it.
        assert_eq!(extension_deep(&gate, Some(66.0)), 52.0);
        // Together they permit relaxation, but never below the high nuclear band.
        assert_eq!(extension_deep(&gate, Some(200.0)), 65.0);
        assert_eq!(extension_deep(&gate, None), 156.0);
    }

    #[test]
    fn polyploid_blind_bootstrap_rejects_uniform_collapsed_numts() {
        let dir = std::env::temp_dir().join(format!("ovasm-poly-bootstrap-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let pool = dir.join("leftovers.fa");
        let seqs = [pseudo_random(7_000, 77), pseudo_random(7_000, 83)];
        let mut library = String::new();
        let mut leftover = String::new();
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        for (i, (seq, copies)) in seqs.iter().zip([48, 52]).enumerate() {
            let text = std::str::from_utf8(seq).unwrap();
            for copy in 0..copies {
                library.push_str(&format!(">{i}-{copy}\n{text}\n"));
            }
            leftover.push_str(&format!(">numt-{i}\n{text}\n"));
            // The shared block is long enough for leftovers but far from enough to extend bait.
            bait.add_sequence(mt, &seq[..1_800]);
        }
        bait.prepare_lookup();
        std::fs::write(&fa, library).unwrap();
        std::fs::write(&pool, leftover).unwrap();
        let mut gate = DepthGate::long_reads(&[fa.clone()]).unwrap();
        gate.set_nuclear_depth(48, "reads");
        gate.report.kmer_peak_depth = 13;
        gate.report.single_copy_peak_depth = Some(13);
        let p = test_config(&fa, dir.join("unused"), 20, true).params;
        let pick = |gate: &DepthGate, deep| bootstrap_candidates(
            &pool, 33.0, mt, &bait, &p, gate, &FxHashSet::default(), deep, None,
        ).unwrap().0;
        assert_eq!(extension_deep(&gate, Some(66.0)), 49.5);
        assert_eq!(extension_deep(&gate, None), 144.0);
        assert_eq!(extension_deep(&gate, Some(48.0)), 48.0);
        // Both candidates reach the filter and would pass if handed the old unsafe threshold.
        let low = (13.0f64 * 66.0).sqrt();
        let leaked = pick(&gate, Some(low));
        assert_eq!(leaked.len(), 2);
        assert!(leaked.iter().all(|s| leftover_at_depth(&gate, &bait, mt, s, low, (33.0, 132.0))));
        assert!(leaked.iter().all(|s| !leftover_at_depth(&gate, &bait, mt, s, 144.0, (33.0, 132.0))));
        assert!(pick(&gate, None).is_empty());
        let blind = leftover_bootstrap_deep(&gate, 66.0);
        assert_eq!(blind, 144.0);
        assert!(pick(&gate, Some(blind)).is_empty());
        // Preserve legacy two-copy bootstrap, including entry for a disconnected shallow circle.
        gate.set_nuclear_depth(40, "reads");
        gate.report.kmer_peak_depth = 20;
        let old_style = leftover_bootstrap_deep(&gate, 64.0);
        assert_eq!(old_style, (20.0f64 * 64.0).sqrt());
        assert_eq!(pick(&gate, Some(old_style)).len(), 2);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn leftover_at_depth_rejects_pure_plastid_with_zero_unbaited_kmers() {
        let dir = std::env::temp_dir().join(format!("ovasm-carex-b-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let pt_seq = pseudo_random(12_000, 81);
        let mt_seq = pseudo_random(12_000, 82);
        let fa = dir.join("reads.fa");
        let mut text = String::new();
        for i in 0..80 {
            text.push_str(&format!(">pt{i}\n{}\n", std::str::from_utf8(&pt_seq).unwrap()));
        }
        for i in 0..20 {
            text.push_str(&format!(">mt{i}\n{}\n", std::str::from_utf8(&mt_seq).unwrap()));
        }
        std::fs::write(&fa, text).unwrap();
        let gate = DepthGate::long_reads(&[fa]).unwrap();
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &mt_seq[..3_000]);
        bait.add_sequence(pt, &pt_seq);
        bait.prepare_lookup();
        // Pure plastid read (0 unbaited k-mers) must be rejected when mt=20x (lo..hi = 10..40)
        assert!(!leftover_at_depth(&gate, &bait, mt, &pt_seq, 10.0, (10.0, 40.0)));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn pt_kmer_guard_blocks_plastid_kmers_unless_verified_mt_exclusive_sequence() {
        let mt_excl = pseudo_random(1_500, 91);
        let mtpt = pseudo_random(2_000, 92);
        let new_pt = pseudo_random(1_500, 93);
        let trans_read: Vec<u8> = [mt_excl.as_slice(), mtpt.as_slice(), new_pt.as_slice()].concat();
        let pure_pt_read: Vec<u8> = [mtpt.as_slice(), new_pt.as_slice()].concat();

        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &mt_excl);
        bait.add_sequence(pt, &pure_pt_read);
        bait.prepare_lookup();
        let p = ClassifyParams {
            min_cover: 0.80,
            min_hit_frac: 0.20,
            numt_min_block: 1_000,
            block_gap: 50,
            min_distinct: 0.50,
        };
        let core = vec![Some(50.0), Some(500.0)]; // pt 10x deeper than mt
        let pt_mask = pt_kmer_guard(&bait, mt, &core).expect("guard active");
        assert_eq!(pt_mask, 1 << pt);

        // Reads lacking mt-exclusive sequence cannot add `new_pt` (plastid-owned) k-mers
        let mut km_pt_only = bait.new_from_reads(mt, [&pure_pt_read[..]; 3], 3);
        filter_pt_owned_kmers(&bait, mt, &p, pt_mask, &[&pure_pt_read[..]; 3], Some(3), Some(3), None, &mut km_pt_only);
        assert!(km_pt_only.is_empty(), "pure plastid k-mers must be blocked");

        // Frontier/bootstrap strictly strips plastid-owned k-mers on one-sided chimera reads
        let mut km_frontier = bait.new_from_reads(mt, [&trans_read[..]; 3], 3);
        assert!(km_frontier.iter().any(|&km| bait.get(km) & pt_mask != 0));
        filter_pt_owned_kmers(&bait, mt, &p, pt_mask, &[&trans_read[..]; 3], None, Some(3), None, &mut km_frontier);
        assert!(km_frontier.iter().all(|&km| bait.get(km) & pt_mask == 0), "frontier must strip pt-owned k-mers on 1-sided chimeras");

        // Random chimeras below proportional bridge threshold (e.g. 3 < 10) are blocked in normal extension
        let mut km_low = bait.new_from_reads(mt, [&trans_read[..]; 3], 3);
        assert!(km_low.iter().any(|&km| bait.get(km) & pt_mask != 0), "fixture must propose pt k-mers before filtering");
        filter_pt_owned_kmers(&bait, mt, &p, pt_mask, &[&trans_read[..]; 3], Some(10), Some(3), None, &mut km_low);
        assert!(km_low.iter().all(|&km| bait.get(km) & pt_mask == 0), "low-count random chimera overlap must be blocked");

        // Reads carrying >= 1000 bp verified mt-exclusive sequence at sufficient depth CAN bridge MTPT
        let mut km_trans = bait.new_from_reads(mt, [&trans_read[..]; 3], 3);
        let before = km_trans.len();
        filter_pt_owned_kmers(&bait, mt, &p, pt_mask, &[&trans_read[..]; 3], Some(3), Some(3), None, &mut km_trans);
        assert_eq!(km_trans.len(), before);

        // Embedded MTPTs bracketed on BOTH sides by >= 300 bp mt-exclusive sequence pass even in frontier mode (None, Some(3))
        let mt_right = pseudo_random(600, 94);
        bait.add_sequence(mt, &mt_right);
        bait.prepare_lookup();
        let bracketed_read: Vec<u8> = [mt_excl.as_slice(), mtpt.as_slice(), new_pt.as_slice(), mt_right.as_slice()].concat();
        assert!(has_bracketed_mt_flanks(&bracketed_read, &bait, mt, pt_mask, p.block_gap, BRACKETED_MT_FLANK_MIN, None));
        assert!(!has_bracketed_mt_flanks(&trans_read, &bait, mt, pt_mask, p.block_gap, BRACKETED_MT_FLANK_MIN, None));
        let mut km_bracket = bait.new_from_reads(mt, [&bracketed_read[..]; 3], 3);
        assert!(km_bracket.iter().any(|&km| bait.get(km) & pt_mask != 0));
        filter_pt_owned_kmers(&bait, mt, &p, pt_mask, &[&bracketed_read[..]; 3], None, Some(3), None, &mut km_bracket);
        assert!(km_bracket.iter().any(|&km| bait.get(km) & pt_mask != 0), "bracketed embedded MTPT must survive frontier filter");

        // Uniformly mitochondrial-depth reads carrying pt_mask k-mers at mt depth pass at_mt_depth,
        // while chimeric mt+pt reads (60% d_mt + 40% d_pt, median still d_mt) are rejected.
        let gate_dir = std::env::temp_dir().join(format!("ovasm-at-mt-depth-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&gate_dir);
        std::fs::create_dir_all(&gate_dir).unwrap();
        let u_mt_pt = pseudo_random(10_000, 195);
        let u_mt_only = pseudo_random(10_000, 196);
        let hi_pt_tail = pseudo_random(6_000, 197);
        let chim_mt_pt: Vec<u8> = [u_mt_only[..9_000].to_vec(), hi_pt_tail.clone()].concat();
        let gate_fa = gate_dir.join("reads.fa");
        let mut gbody = String::new();
        for i in 0..20 {
            gbody.push_str(&format!(">u{i}\n{}\n", std::str::from_utf8(&u_mt_pt).unwrap()));
            gbody.push_str(&format!(">m{i}\n{}\n", std::str::from_utf8(&u_mt_only).unwrap()));
        }
        for i in 0..120 {
            gbody.push_str(&format!(">p{i}\n{}\n", std::str::from_utf8(&hi_pt_tail).unwrap()));
        }
        std::fs::write(&gate_fa, gbody).unwrap();
        let dgate = DepthGate::long_reads(&[gate_fa.clone()]).unwrap();
        let mut bait2 = BaitSet::new(21);
        let mt2 = bait2.target("mitochondrion").unwrap();
        let pt2 = bait2.target("plastid").unwrap();
        bait2.add_sequence(mt2, &u_mt_only);
        bait2.add_sequence(pt2, &u_mt_pt);
        bait2.add_sequence(pt2, &hi_pt_tail);
        bait2.prepare_lookup();
        let core2 = vec![Some(20.0), Some(120.0)];
        let pm2 = pt_kmer_guard(&bait2, mt2, &core2).unwrap();
        let band2 = mt_depth_band(&core2, mt2, pm2).unwrap();
        let mut km_uniform = bait2.new_from_reads(mt2, [&u_mt_pt[..]; 3], 3);
        assert!(km_uniform.iter().any(|&km| bait2.get(km) & pm2 != 0));
        filter_pt_owned_kmers(
            &bait2, mt2, &p, pm2, &[&u_mt_pt[..]; 3],
            None, None, Some((&dgate, band2, 3)), &mut km_uniform,
        );
        assert!(km_uniform.iter().any(|&km| bait2.get(km) & pm2 != 0), "uniform mt-depth read must pass at_mt_depth");

        let mut km_mixed = bait2.new_from_reads(mt2, [&chim_mt_pt[..]; 3], 3);
        assert!(km_mixed.iter().any(|&km| bait2.get(km) & pm2 != 0));
        filter_pt_owned_kmers(
            &bait2, mt2, &p, pm2, &[&chim_mt_pt[..]; 3],
            None, None, Some((&dgate, band2, 3)), &mut km_mixed,
        );
        assert!(km_mixed.iter().all(|&km| bait2.get(km) & pm2 == 0), "60% d_mt + 40% d_pt read must be rejected by at_mt_depth");

        // Asymmetric MTPT bridge: mt_baited + exact_pt (d_pt) + unbaited_mt (at d_mt) must pass
        // via unbaited-flank bracketing, while one-sided chimera or unbaited_nuclear flank (< lo) fails.
        let exact_pt = hi_pt_tail.clone(); // 6 kb at d_pt=120x
        let unbaited_mt = pseudo_random(2_500, 198); // at d_mt=20x
        let unbaited_nuc = pseudo_random(2_500, 199); // at d_nuc=4x (< lo=10x)
        let mut gbody3 = std::fs::read_to_string(&gate_fa).unwrap();
        for i in 0..20 {
            gbody3.push_str(&format!(">um{i}\n{}\n", std::str::from_utf8(&unbaited_mt).unwrap()));
        }
        for i in 0..4 {
            gbody3.push_str(&format!(">un{i}\n{}\n", std::str::from_utf8(&unbaited_nuc).unwrap()));
        }
        std::fs::write(&gate_fa, gbody3).unwrap();
        let dgate3 = DepthGate::long_reads(&[gate_fa]).unwrap();
        let asym_mtpt: Vec<u8> = [u_mt_only[..1_000].to_vec(), exact_pt.clone(), unbaited_mt].concat();
        let asym_nuc: Vec<u8> = [u_mt_only[..1_000].to_vec(), exact_pt.clone(), unbaited_nuc].concat();
        let asym_one_sided: Vec<u8> = [u_mt_only[..1_000].to_vec(), exact_pt].concat();

        let mut km_asym_mt = bait2.new_from_reads(mt2, [&asym_mtpt[..]; 3], 3);
        assert!(km_asym_mt.iter().any(|&km| bait2.get(km) & pm2 != 0));
        filter_pt_owned_kmers(
            &bait2, mt2, &p, pm2, &[&asym_mtpt[..]; 3],
            None, Some(3), Some((&dgate3, band2, 3)), &mut km_asym_mt,
        );
        assert!(km_asym_mt.iter().any(|&km| bait2.get(km) & pm2 != 0), "mt_baited + exact_pt + unbaited_mt must pass bracketed filter");

        for (label, bad_read) in [("unbaited nuclear flank", asym_nuc), ("one-sided chimera", asym_one_sided)] {
            let mut km_bad = bait2.new_from_reads(mt2, [&bad_read[..]; 3], 3);
            assert!(km_bad.iter().any(|&km| bait2.get(km) & pm2 != 0));
            filter_pt_owned_kmers(
                &bait2, mt2, &p, pm2, &[&bad_read[..]; 3],
                None, Some(3), Some((&dgate3, band2, 3)), &mut km_bad,
            );
            assert!(km_bad.iter().all(|&km| bait2.get(km) & pm2 == 0), "{label} must be rejected");
        }
        let _ = std::fs::remove_dir_all(&gate_dir);
    }

    #[test]
    fn long_mtpt_12kb_bridged_across_small_batches_and_chimeras_blocked() {
        assert_eq!(mtpt_bridge_min_count(195, Some(1087.0), 200.0, 3), 10);
        assert_eq!(mtpt_bridge_min_count(487, Some(814.0), 200.0, 3), 24);
        assert_eq!(mtpt_bridge_min_count(2000, Some(1087.0), 200.0, 3), 40);
        assert_eq!(mtpt_bridge_min_count(2000, Some(15.0), 200.0, 3), 6);
        assert_eq!(mtpt_bridge_min_count(25, Some(1087.0), 200.0, 3), 6);

        let mt_left = pseudo_random(1_500, 211);
        let mtpt_12k = pseudo_random(12_400, 212);
        let mt_right = pseudo_random(1_500, 213);
        let mt_bg = pseudo_random(4_000, 214);
        let pure_pt = pseudo_random(11_000, 215);

        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &mt_left);
        bait.add_sequence(mt, &mt_right);
        bait.add_sequence(mt, &mt_bg);
        bait.add_sequence(pt, &mtpt_12k);
        bait.add_sequence(pt, &pure_pt);
        bait.prepare_lookup();

        let p = ClassifyParams {
            min_cover: 0.80,
            min_hit_frac: 0.20,
            numt_min_block: 1_000,
            block_gap: 50,
            min_distinct: 0.50,
        };
        let core = vec![Some(1087.0), Some(9037.0)];
        let pt_mask = pt_kmer_guard(&bait, mt, &core).expect("guard active");

        let left_read: Vec<u8> = [mt_left.as_slice(), &mtpt_12k[..9_500]].concat();
        let right_read: Vec<u8> = [&mtpt_12k[2_900..], mt_right.as_slice()].concat();

        let min_b = mtpt_bridge_min_count(195, core[mt], 200.0, 3);
        assert_eq!(min_b, 10);

        let mut batch: Vec<&[u8]> = Vec::new();
        batch.extend(std::iter::repeat(left_read.as_slice()).take(10));
        batch.extend(std::iter::repeat(right_read.as_slice()).take(10));
        batch.extend(std::iter::repeat(mt_bg.as_slice()).take(175));
        assert_eq!(batch.len(), 195);

        let mut km_bridge = bait.new_from_reads(mt, batch.iter().copied(), 3);
        filter_pt_owned_kmers(&bait, mt, &p, pt_mask, &batch, Some(min_b), Some(3), None, &mut km_bridge);
        let admitted_pt = km_bridge.iter().filter(|&&km| bait.get(km) & pt_mask != 0).count();
        assert!(admitted_pt > 11_000, "all 12.4 kb MTPT k-mers must be admitted by 10L+10R reads in 195-read batch, got {admitted_pt}");

        // C3b #1 negative control: 10 discordant chimeras (10 distinct >=1 kb mt anchors fused to
        // the same plastid tail) propose pt k-mers before filtering and must all be blocked.
        let disc_reads: Vec<Vec<u8>> = (0..10u64)
            .map(|idx| {
                let anc = pseudo_random(1_200, 300 + idx);
                [anc.as_slice(), &mtpt_12k[..9_500]].concat()
            })
            .collect();
        for r in &disc_reads {
            bait.add_sequence(mt, &r[..1_200]);
        }
        bait.prepare_lookup();
        let mut disc_batch: Vec<&[u8]> = disc_reads.iter().map(Vec::as_slice).collect();
        disc_batch.extend(std::iter::repeat(mt_bg.as_slice()).take(20));
        let mut km_disc = bait.new_from_reads(mt, disc_batch.iter().copied(), 3);
        assert!(km_disc.iter().any(|&km| bait.get(km) & pt_mask != 0), "discordant chimeras must propose pt k-mers before filtering");
        filter_pt_owned_kmers(&bait, mt, &p, pt_mask, &disc_batch, Some(min_b), Some(3), None, &mut km_disc);
        assert!(km_disc.iter().all(|&km| bait.get(km) & pt_mask == 0), "10 discordant chimeras must not pool votes to admit plastid k-mers");

        // C3b #6 fix: make sure 3 chimeras are above solid_kmers bimodal threshold before filter_pt_owned_kmers
        let mut chim_batch: Vec<&[u8]> = Vec::new();
        chim_batch.extend(std::iter::repeat(left_read.as_slice()).take(3));
        chim_batch.extend(std::iter::repeat(mt_bg.as_slice()).take(10));
        let mut km_chim = bait.new_from_reads(mt, chim_batch.iter().copied(), 3);
        assert!(km_chim.iter().any(|&km| bait.get(km) & pt_mask != 0), "3x chimeras must propose pt k-mers before filtering");
        filter_pt_owned_kmers(&bait, mt, &p, pt_mask, &chim_batch, Some(min_b), Some(3), None, &mut km_chim);
        assert!(km_chim.iter().all(|&km| bait.get(km) & pt_mask == 0), "3x one-sided chimeras must be blocked by filter_pt_owned_kmers");

        let pure_batch: Vec<&[u8]> = std::iter::repeat(pure_pt.as_slice()).take(100).collect();
        let mut km_pure = bait.new_from_reads(mt, pure_batch.iter().copied(), 3);
        filter_pt_owned_kmers(&bait, mt, &p, pt_mask, &pure_batch, Some(min_b), Some(3), None, &mut km_pure);
        assert!(km_pure.is_empty(), "pure plastid reads must be completely blocked");

        // C3b #5 mirrored RC invariance check for unbaited flank threshold (290 vs 300 bp)
        let dir_rc = std::env::temp_dir().join(format!("ovasm-bracket-rc-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir_rc);
        std::fs::create_dir_all(&dir_rc).unwrap();
        let unb290 = pseudo_random(290, 401);
        let unb300 = pseudo_random(300, 402);
        let pt_mid = pseudo_random(1_000, 403);
        let mt_anc = pseudo_random(1_500, 404);
        let rc_fa = dir_rc.join("reads.fa");
        let mut rc_txt = String::new();
        for i in 0..25 {
            rc_txt.push_str(&format!(">u290_{i}\n{}\n>u300_{i}\n{}\n>ma_{i}\n{}\n",
                std::str::from_utf8(&unb290).unwrap(),
                std::str::from_utf8(&unb300).unwrap(),
                std::str::from_utf8(&mt_anc).unwrap()));
        }
        for i in 0..100 {
            rc_txt.push_str(&format!(">pt_{i}\n{}\n", std::str::from_utf8(&pt_mid).unwrap()));
        }
        std::fs::write(&rc_fa, rc_txt).unwrap();
        let rc_gate = DepthGate::long_reads(&[rc_fa]).unwrap();
        let mut rc_bait = BaitSet::new(21);
        let rc_mt = rc_bait.target("mitochondrion").unwrap();
        let rc_pt = rc_bait.target("plastid").unwrap();
        rc_bait.add_sequence(rc_mt, &mt_anc);
        rc_bait.add_sequence(rc_pt, &pt_mid);
        rc_bait.prepare_lookup();
        let rc_mask = plastid_targets_mask(&rc_bait);
        let fwd_290: Vec<u8> = [unb290.as_slice(), pt_mid.as_slice(), mt_anc.as_slice()].concat();
        let rev_290 = crate::evidence::revcomp(&fwd_290);
        let fwd_300: Vec<u8> = [unb300.as_slice(), pt_mid.as_slice(), mt_anc.as_slice()].concat();
        let rev_300 = crate::evidence::revcomp(&fwd_300);
        assert_eq!(
            has_bracketed_mt_flanks(&fwd_290, &rc_bait, rc_mt, rc_mask, 50, 300, Some((&rc_gate, (10.0, 40.0)))),
            has_bracketed_mt_flanks(&rev_290, &rc_bait, rc_mt, rc_mask, 50, 300, Some((&rc_gate, (10.0, 40.0)))),
        );
        assert!(!has_bracketed_mt_flanks(&fwd_290, &rc_bait, rc_mt, rc_mask, 50, 300, Some((&rc_gate, (10.0, 40.0)))));
        assert!(has_bracketed_mt_flanks(&fwd_300, &rc_bait, rc_mt, rc_mask, 50, 300, Some((&rc_gate, (10.0, 40.0)))));
        assert!(has_bracketed_mt_flanks(&rev_300, &rc_bait, rc_mt, rc_mask, 50, 300, Some((&rc_gate, (10.0, 40.0)))));
        std::fs::remove_dir_all(&dir_rc).ok();

        // C3b #2 production-path test: real recruit::run (with 80% min_cover & extend_gate=true)
        // must bridge a 12.4 kb exact-pt MTPT across left & right 1.5 kb mt seeds via frontier
        // while rejecting discordant one-sided chimeras.
        let run_dir = std::env::temp_dir().join(format!("ovasm-mtpt12k-run-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&run_dir);
        std::fs::create_dir_all(&run_dir).unwrap();
        let r_mt_l = pseudo_random(1_500, 501);
        let r_mtpt = pseudo_random(12_400, 502);
        let r_mt_r = pseudo_random(1_500, 503);
        let r_mt_core = pseudo_random(10_000, 504);
        let r_pt_other = pseudo_random(12_000, 505);
        let r_pt_tail = pseudo_random(4_000, 506);
        let r_left: Vec<u8> = [r_mt_l.as_slice(), &r_mtpt[..9_500]].concat();
        let r_right: Vec<u8> = [&r_mtpt[2_900..], r_mt_r.as_slice()].concat();
        let r_left_rc = crate::evidence::revcomp(&r_left);
        let r_right_rc = crate::evidence::revcomp(&r_right);
        let run_fa = run_dir.join("reads.fa");
        let mut rtxt = String::new();
        for i in 0..30 {
            rtxt.push_str(&format!(">core{i}\n{}\n", std::str::from_utf8(&r_mt_core).unwrap()));
        }
        for i in 0..10 {
            rtxt.push_str(&format!(">fl{i}\n{}\n>fr{i}\n{}\n",
                std::str::from_utf8(&r_mt_l).unwrap(), std::str::from_utf8(&r_mt_r).unwrap()));
        }
        for i in 0..15 {
            let ls = if i % 2 == 0 { &r_left } else { &r_left_rc };
            let rs = if i % 2 == 0 { &r_right } else { &r_right_rc };
            rtxt.push_str(&format!(">l{i}\n{}\n>r{i}\n{}\n",
                std::str::from_utf8(ls).unwrap(), std::str::from_utf8(rs).unwrap()));
        }
        let pt_span_l: Vec<u8> = [r_pt_other[..3_000].to_vec(), r_mtpt[..8_000].to_vec()].concat();
        let pt_span_r: Vec<u8> = [r_mtpt[4_400..].to_vec(), r_pt_other[3_000..6_000].to_vec()].concat();
        for i in 0..150 {
            rtxt.push_str(&format!(">pt{i}\n{}\n>ptc{i}\n{}\n>ptb{i}\n{}\n>ptt{i}\n{}\n",
                std::str::from_utf8(&pt_span_l).unwrap(),
                std::str::from_utf8(&pt_span_r).unwrap(),
                std::str::from_utf8(&r_pt_other).unwrap(),
                std::str::from_utf8(&r_pt_tail).unwrap()));
        }
        // Add 10 discordant chimeras sharing `r_pt_tail` with 10 distinct 1.2 kb mt-depth anchors
        // (each anchor at 25x so depth alone would not block `extends`, proving junction check works).
        let mut e2e_bait = BaitSet::new(21);
        let e2e_mt = e2e_bait.target("mitochondrion").unwrap();
        let e2e_pt = e2e_bait.target("plastid").unwrap();
        e2e_bait.add_sequence(e2e_mt, &r_mt_core);
        e2e_bait.add_sequence(e2e_mt, &r_mt_l);
        e2e_bait.add_sequence(e2e_mt, &r_mt_r);
        e2e_bait.add_sequence(e2e_pt, &r_mtpt);
        e2e_bait.add_sequence(e2e_pt, &r_pt_other);
        e2e_bait.add_sequence(e2e_pt, &r_pt_tail);
        for i in 0..10u64 {
            let anc = pseudo_random(1_200, 600 + i);
            e2e_bait.add_sequence(e2e_mt, &anc);
            for j in 0..25 {
                rtxt.push_str(&format!(">dca{i}_{j}\n{}\n", std::str::from_utf8(&anc).unwrap()));
            }
            let ch: Vec<u8> = [anc.as_slice(), r_pt_tail.as_slice()].concat();
            rtxt.push_str(&format!(">dc{i}\n{}\n", std::str::from_utf8(&ch).unwrap()));
        }
        std::fs::write(&run_fa, rtxt).unwrap();
        let e2e_cfg = RecruitConfig {
            bait_growth_guard: false,
            replay_dir: None,
            inputs: vec![run_fa],
            params: ClassifyParams { min_cover: 0.80, min_hit_frac: 0.20, numt_min_block: 1_000, block_gap: 50, min_distinct: 0.50 },
            iterations: 3,
            extend_min_count: 3,
            auto_shallow_edge_support: false,
            extend_depth: 200.0,
            saturation: 0.05,
            target_depth: None,
            salt: 0,
            out_dir: run_dir.join("out"),
            bootstrap: false,
            extend_gate: true,
            max_read_depth: None,
            max_bases: None,
            mates_together: false,
            kmer_gate: false,
            gate_fold: None,
            nuclear_depth: Some(5),
            genome_size: None,
            growth_bound: None,
            precomputed_gate: None,
            prebuilt_replay: None,
            restore_qualities: true,
        };
        let e2e_rep = run(e2e_bait, e2e_cfg).unwrap();
        let mt_fq = std::fs::read_to_string(run_dir.join("out/mitochondrion.fastq")).unwrap();
        let has_read = |prefix: &str| {
            mt_fq.lines().any(|l| {
                l.strip_prefix('@')
                    .or_else(|| l.strip_prefix('>'))
                    .is_some_and(|rest| rest == prefix || rest.starts_with(&format!("{prefix} ")))
            })
        };
        let has_prefix = |prefix: &str| {
            mt_fq.lines().any(|l| {
                l.strip_prefix('@')
                    .or_else(|| l.strip_prefix('>'))
                    .is_some_and(|rest| rest.starts_with(prefix))
            })
        };
        assert!(has_read("l0") && has_read("r0"),
            "production recruit::run with 80% min_cover must bridge 12.4 kb MTPT via frontier (recruited={})",
            e2e_rep.outputs[e2e_mt].recruited_reads);
        assert!(!has_prefix("pt"), "plastid reads spanning outside MTPT must stay out of mitochondrion.fastq");
        for i in 0..10 {
            assert!(!has_read(&format!("dc{i}")), "discordant one-sided chimera dc{i} must stay out of mitochondrion.fastq");
        }
        std::fs::remove_dir_all(&run_dir).ok();
    }

    #[test]
    fn scan_does_not_offer_mitochondrial_mtpt_flank_to_plastid_frontier() {
        let dir = std::env::temp_dir().join(format!("ovasm-pt-excl-scan-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mt_seq = pseudo_random(9_000, 101);
        let pt_seq = pseudo_random(1_500, 102);
        let read: Vec<u8> = [mt_seq.as_slice(), pt_seq.as_slice()].concat();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, format!(">r1
{}
", std::str::from_utf8(&read).unwrap())).unwrap();

        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &mt_seq);
        bait.add_sequence(pt, &pt_seq);
        bait.prepare_lookup();
        let p = ClassifyParams {
            min_cover: 0.80,
            min_hit_frac: 0.20,
            numt_min_block: 1_000,
            block_gap: 50,
            min_distinct: 0.0,
        };
        let used = vec![FxHashSet::default(); 2];
        let numt = dir.join("numt.fq");
        let w = Writes {
            out_dir: &dir,
            numt_path: &numt,
            used: &used,
            keep: None,
            mates: None,
            pt_targets_mask: plastid_targets_mask(&bait),
            anchors: None,
        };
        let res = scan(&[fa], &bait, &p, &w, None, None, None, false, true, None, None, None, ScanPolicies::default()).unwrap();
        assert_eq!(res.recruited[mt].reads, 1);
        assert_eq!(res.recruited[pt].reads, 0);
        assert!(res.frontier[pt].reads().is_empty(), "plastid frontier must never pull mt reads carrying an MTPT");
        assert!(!res.partial_candidates[pt]);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn plastid_does_not_strip_shallower_mitochondrion_in_extends_own() {
        let dir = std::env::temp_dir().join(format!("ovasm-strip-others-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let pt_seq = pseudo_random(6_000, 111);
        let mt_seq = pseudo_random(3_000, 112);
        let chimeric: Vec<u8> = [pt_seq.as_slice(), mt_seq.as_slice()].concat();
        let fa = dir.join("reads.fa");
        let mut text = String::new();
        for i in 0..80 {
            text.push_str(&format!(">pt{i}
{}
", std::str::from_utf8(&pt_seq).unwrap()));
        }
        for i in 0..20 {
            text.push_str(&format!(">mt{i}
{}
", std::str::from_utf8(&mt_seq).unwrap()));
        }
        std::fs::write(&fa, text).unwrap();
        let gate = DepthGate::long_reads(&[fa]).unwrap();
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &mt_seq);
        bait.add_sequence(pt, &pt_seq);
        bait.prepare_lookup();
        let core = vec![Some(20.0), Some(80.0)];
        assert_eq!(strippable_others(&bait, pt, &core), 0);
        assert_eq!(strippable_others(&bait, mt, &core), 1 << pt);
        let (verdict, _) = extends(
            &gate,
            &bait,
            pt,
            &chimeric,
            gate.organelle_min_depth,
            (Some(20.0), Some(400.0)),
            strippable_others(&bait, pt, &core),
        );
        assert_ne!(verdict, Gauge::Extends, "deep plastid must not pass extends by stripping shallower mt bait");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn one_copy_spread_allows_musa_variance_but_keeps_carex_acer_rejected() {
        let spread = |q: [u32; 5]| -> Vec<u32> { (0..800).map(|i| q[i * 5 / 800]).collect() };
        // Musa-like 1.75x upper/median spread passes under 1.85
        assert!(new_sequence_at_depth(&mut spread([40, 80, 100, 175, 220]), 100.0));
        // Carex (923/441=2.09) and Acer (1620/516=3.14) still rejected
        assert!(!new_sequence_at_depth(&mut spread([53, 214, 441, 923, 2338]), 723.0));
        assert!(!new_sequence_at_depth(&mut spread([60, 300, 516, 1620, 3000]), 1030.0));
    }

    #[test]
    fn drifted_read_depth_is_bounded_by_core_depth_for_leftover_own_and_cap() {
        assert_eq!(bounded_read_depth(Some(6008.0), Some(1546.0)), Some(1546.0));
        assert_eq!(bounded_read_depth(Some(113.0), Some(169.0)), Some(113.0));
        assert_eq!(bounded_read_depth(Some(500.0), None), Some(500.0));

        // 20 kb main mt circle at 100x + 10 kb second mt circle at 100x sharing a 1.5 kb gene.
        // An 8 kb repeat at 500x (< HIGH_COPY_FOLD = 10x core) shares a 2.5 kb block with `main`
        // so Pass 1 sets core_depth ~100x across `main`, then Pass 2+ extends around the 8 kb
        // repeat (1,334 reads > 667 main reads), drifting raw `depths.read[mt]` to ~500x.
        // Bounding by `core_depth[mt]` keeps leftover floors/bands at ~100x (rescuing `second`)
        // and prevents `max_read_depth = 50.0` from downsampling `main` by 50/500 = 10%.
        let mut main = pseudo_random(20_000, 701);
        let mut second = pseudo_random(10_000, 709);
        let mut mid_repeat = pseudo_random(8_000, 719);
        let nuclear = pseudo_random(300_000, 733);
        let gene = pseudo_random(1_500, 743);
        let rpt_junc = pseudo_random(2_500, 751);
        second[4000..5500].copy_from_slice(&gene);
        main[15_000..17_500].copy_from_slice(&rpt_junc);
        mid_repeat[0..2500].copy_from_slice(&rpt_junc);

        let mut fasta = circle_reads(&main, 30, "m"); // 100x, 667 reads
        fasta.push_str(&circle_reads(&second, 30, "s")); // 100x, 334 reads
        fasta.push_str(&circle_reads(&mid_repeat, 6, "r")); // 500x, 1,334 reads (> 667 main reads)
        fasta.push_str(&linear_reads(&nuclear, 1500, "n")); // 2x nuclear

        let dir = std::env::temp_dir().join(format!("ovasm-drift-bound-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, fasta).unwrap();

        let mut bait = BaitSet::new(21);
        let m = bait.target("mitochondrion").unwrap();
        bait.add_sequence(m, &main);
        bait.add_sequence(m, &gene);
        bait.targets[m].seed_length = (main.len() + second.len()) as u64;
        let mut cfg = test_config(&fa, dir.join("out"), 40, true);
        cfg.bootstrap = true;
        cfg.nuclear_depth = Some(2);
        cfg.extend_depth = 200.0;
        cfg.saturation = 0.05;
        cfg.max_read_depth = Some(50.0);
        let rep = run(bait, cfg).unwrap();
        let out = &rep.outputs[m].output;
        assert!(
            rep.core_depth[m].is_some_and(|c| (c - 100.0).abs() < 25.0),
            "core={:?}",
            rep.core_depth
        );
        assert!(
            rep.outputs[m].read_depth.unwrap_or(0.0) > 250.0,
            "expected repeat drift in raw read_depth: {:?}",
            rep.outputs[m].read_depth
        );
        assert_ne!(rep.outputs[m].stop_reason, "bootstrap_limit", "warnings: {:?}", rep.warnings);
        let s_kept = count_reads(out, b's');
        let m_kept = count_reads(out, b'm');
        assert!(
            (110..=230).contains(&s_kept),
            "second circle rescued and capped around 50% (100x -> 50x), got {s_kept}"
        );
        assert!(
            (240..=430).contains(&m_kept),
            "main circle capped around 50% (not 50/500=10%), got {m_kept}"
        );
        assert_eq!(count_reads(out, b'n'), 0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn prebuilt_replay_matches_baseline_including_single_iteration() {
        let dir = std::env::temp_dir().join(format!("ovasm-prebuilt-c1-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let organ = pseudo_random(6000, 11);
        let nuc = pseudo_random(18000, 29);
        let mut fastq = String::new();
        for (i, win) in organ.windows(600).step_by(120).enumerate() {
            let q = "H".repeat(win.len());
            fastq.push_str(&format!("@o{i}\n{}\n+\n{q}\n", std::str::from_utf8(win).unwrap()));
        }
        for (i, win) in nuc.windows(600).step_by(600).enumerate() {
            let q = "F".repeat(win.len());
            fastq.push_str(&format!("@n{i}\n{}\n+\n{q}\n", std::str::from_utf8(win).unwrap()));
        }
        let fq_path = dir.join("reads.fastq");
        std::fs::write(&fq_path, fastq).unwrap();
        let bait = bait_from(&organ[..1500], 21);

        for iters in [4usize, 1usize] {
            let base_rep = run(bait.clone(), test_config(&fq_path, dir.join(format!("base-{iters}")), iters, false)).unwrap();
            let cache_dir = dir.join(format!("shared-{iters}"));
            let (prebuilt, _sketch, _stage) = crate::replay::Replay::build_with_gate_sketch_within(
                &cache_dir,
                std::slice::from_ref(&fq_path),
                crate::replay::TEST_RAM,
                true,
            )
            .unwrap();
            assert!(prebuilt.is_in_memory());
            let has_qcache = prebuilt.has_qual_cache();
            assert!(has_qcache, "the in-memory cache holds the qualities");
            let fast_cfg = RecruitConfig {
                prebuilt_replay: Some(prebuilt),
                ..test_config(&fq_path, dir.join(format!("fast-{iters}")), iters, false)
            };
            let fast_rep_keep = run(bait.clone(), fast_cfg).unwrap();
            assert_eq!(
                std::fs::read(&base_rep.outputs[0].output).unwrap(),
                std::fs::read(&fast_rep_keep.outputs[0].output).unwrap(),
                "byte-identical FASTQ (including qualities) with qual_cache for iterations={iters}"
            );
            let ir_keep = fast_rep_keep.input_replay.as_ref().expect("input_replay recorded");
            assert_eq!(ir_keep.source_classification_passes, 0);
            assert_eq!(ir_keep.final_output_input_passes, usize::from(!has_qcache));

            let cache_dir_drop = dir.join(format!("shared-dropq-{iters}"));
            let (mut prebuilt_drop, _sketch_drop, _stage_drop) = crate::replay::Replay::build_with_gate_sketch_within(
                &cache_dir_drop,
                std::slice::from_ref(&fq_path),
                crate::replay::TEST_RAM,
                true,
            )
            .unwrap();
            prebuilt_drop.drop_qual_cache();
            let fast_cfg_drop = RecruitConfig {
                prebuilt_replay: Some(prebuilt_drop),
                ..test_config(&fq_path, dir.join(format!("fast-dropq-{iters}")), iters, false)
            };
            let fast_rep_drop = run(bait.clone(), fast_cfg_drop).unwrap();
            assert_eq!(
                std::fs::read(&base_rep.outputs[0].output).unwrap(),
                std::fs::read(&fast_rep_drop.outputs[0].output).unwrap(),
                "byte-identical FASTQ (including qualities) after dropping qual_cache for iterations={iters}"
            );
            let ir_drop = fast_rep_drop.input_replay.as_ref().expect("input_replay recorded");
            assert_eq!(ir_drop.source_classification_passes, 0);
            assert_eq!(ir_drop.final_output_input_passes, 1);

            // the shared cache on disk, as it is without `--ram-cache-gb`
            let cache_dir_disk = dir.join(format!("shared-disk-{iters}"));
            let (prebuilt_disk, _sketch_disk, _stage_disk) = crate::replay::Replay::build_with_gate_sketch_within(
                &cache_dir_disk,
                std::slice::from_ref(&fq_path),
                Some((0, 0)),
                true,
            )
            .unwrap();
            assert!(!prebuilt_disk.is_in_memory() && !prebuilt_disk.has_qual_cache());
            let fast_cfg_disk = RecruitConfig {
                prebuilt_replay: Some(prebuilt_disk),
                ..test_config(&fq_path, dir.join(format!("fast-disk-{iters}")), iters, false)
            };
            let fast_rep_disk = run(bait.clone(), fast_cfg_disk).unwrap();
            assert_eq!(
                std::fs::read(&base_rep.outputs[0].output).unwrap(),
                std::fs::read(&fast_rep_disk.outputs[0].output).unwrap(),
                "byte-identical FASTQ (including qualities) from the cache on disk for iterations={iters}"
            );
            let ir_disk = fast_rep_disk.input_replay.as_ref().expect("input_replay recorded");
            assert_eq!(ir_disk.source_classification_passes, 0);
            assert_eq!(ir_disk.final_output_input_passes, 1);

            let cache_dir2 = dir.join(format!("shared-noq-{iters}"));
            // placeholder qualities: an in-memory cache without them
            let (prebuilt2, _sketch2, _stage2) = crate::replay::Replay::build_with_gate_sketch_within(
                &cache_dir2,
                std::slice::from_ref(&fq_path),
                crate::replay::TEST_RAM,
                false,
            )
            .unwrap();
            assert!(prebuilt2.is_in_memory() && !prebuilt2.has_qual_cache());
            let fast_cfg_noq = RecruitConfig {
                prebuilt_replay: Some(prebuilt2),
                restore_qualities: false,
                ..test_config(&fq_path, dir.join(format!("fast-noq-{iters}")), iters, false)
            };
            let fast_rep = run(bait.clone(), fast_cfg_noq).unwrap();
            let collect_id_seq = |path: &str| {
                let mut v = Vec::new();
                for_each_rec(Path::new(path), |r| v.push((r.id, r.seq))).unwrap();
                v
            };
            assert_eq!(
                collect_id_seq(&base_rep.outputs[0].output),
                collect_id_seq(&fast_rep.outputs[0].output),
                "identical ids and sequences without quality restore for iterations={iters}"
            );
            assert_eq!(base_rep.numt_candidates, fast_rep.numt_candidates);
            assert_eq!(base_rep.outputs[0].recruited_reads, fast_rep.outputs[0].recruited_reads);
            let ir = fast_rep.input_replay.as_ref().expect("input_replay recorded");
            assert_eq!(ir.source_classification_passes, 0);
            assert_eq!(ir.final_output_input_passes, 0);
            assert!(!fast_rep.stages.is_empty());
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn packed_classify_delta_and_organelle_skip_match_unpacked() {
        let dir = std::env::temp_dir().join(format!("ovasm-packed-cls-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        let mt_seq = pseudo_random(4_000, 901);
        let pt_seq = pseudo_random(4_000, 902);
        let other_seq = pseudo_random(4_000, 903);
        let mtpt_shared = pseudo_random(2_500, 904);
        let mt_only_head = pseudo_random(2_000, 905);
        bait.add_sequence(mt, &mt_seq);
        bait.add_sequence(mt, &mtpt_shared);
        bait.add_sequence(pt, &pt_seq);
        bait.add_sequence(pt, &mtpt_shared);
        bait.track_changes();
        bait.add_sequence(mt, &mt_only_head);
        let delta = bait.take_changes();
        assert_eq!(delta.changed_targets, 1 << mt);
        bait.prepare_lookup();

        let p = test_config(&dir.join("unused"), dir.join("out"), 5, false).params;
        let mut cache = crate::replay::Replay::new(&dir).unwrap();
        let reads = vec![
            crate::replay::Entry { rec: Rec { id: b"mt".to_vec(), seq: mt_seq.clone(), qual: None }, packed: None, len: mt_seq.len() },
            crate::replay::Entry { rec: Rec { id: b"tie".to_vec(), seq: mtpt_shared.clone(), qual: None }, packed: None, len: mtpt_shared.len() },
            crate::replay::Entry { rec: Rec { id: b"other".to_vec(), seq: other_seq.clone(), qual: None }, packed: None, len: other_seq.len() },
            crate::replay::Entry { rec: Rec { id: b"part".to_vec(), seq: [&mt_seq[..1_200], &other_seq[..2_000]].concat(), qual: None }, packed: None, len: 3_200 },
        ];
        cache.store(&reads).unwrap();
        cache.finish().unwrap();
        let (rx, reader) = cache.batches_lazy();
        let lazy_batch: Vec<crate::replay::Entry> = rx.into_iter().flatten().collect();
        reader.join().unwrap().unwrap();
        for (orig, lazy) in reads.iter().zip(&lazy_batch) {
            let slot = std::cell::OnceCell::new();
            let (c1, s1) = classify_with(&orig.rec.seq, &bait, &p, None);
            let (c2, s2) = classify_with_entry(lazy, &slot, &bait, &p, None);
            assert_eq!(c1, c2);
            assert_eq!(s1.cover, s2.cover);
            assert_eq!(s1.longest_block, s2.longest_block);
            assert_eq!(s1.exclusive_flank_mask, s2.exclusive_flank_mask);

            let ((cb, sb), blocks) = classify_with_blocks(&orig.rec.seq, &bait, &p);
            assert_eq!(cb, c1);
            assert_eq!(sb.cover, s1.cover);
            assert_eq!(blocks, crate::retained::blocks(&orig.rec.seq, &bait, p.block_gap));

            if let Some(packed) = &lazy.packed {
                for bound in [0u16, 150, 900, u16::MAX] {
                    let from_packed = delta_still_other_packed(packed, lazy.len, &delta, bound, &p);
                    let from_seq = delta_still_other_seq(&orig.rec.seq, &delta, bound, &p);
                    assert_eq!(
                        from_packed,
                        from_seq,
                        "packed/seq delta mismatch for read {:?} bound={}",
                        String::from_utf8_lossy(&orig.rec.id),
                        bound
                    );
                }
            }
        }
        // Check clean_trans_mtpt_junctions also requires plastid overlap (`has_pt`).
        let no_pt_junction = clean_trans_mtpt_junctions(&[&mt_only_head[..], &mt_seq[..]].concat(), &bait, mt, 1 << pt, &p);
        assert!(no_pt_junction.is_empty());

        // Per-target delta filtering: if pt gains unrelated k-mers while mt already owns `mt_seq`
        // (with cached_extra == 0), `other_deltas[mt]` skips reclassifying `mt`, whereas gaining
        // k-mers present on `mt_seq` triggers reclassification.
        let mut bait2 = BaitSet::new(21);
        let m2 = bait2.target("mitochondrion").unwrap();
        let p2 = bait2.target("plastid").unwrap();
        bait2.add_sequence(m2, &mt_seq);
        bait2.add_sequence(p2, &pt_seq);
        bait2.track_changes();
        bait2.add_sequence(m2, &mt_only_head);
        bait2.add_sequence(p2, &other_seq);
        let d_unrel = bait2.take_changes();
        assert_eq!(d_unrel.changed_targets, (1 << m2) | (1 << p2));
        let other_pt = d_unrel.filter_targets(!(1u8 << m2));
        assert!(!other_pt.any_key(CanonicalKmers::new(&mt_seq, d_unrel.k).map(|(_, k)| k)));

        bait2.track_changes();
        bait2.add_sequence(p2, &mt_seq[..400]);
        let d_hit = bait2.take_changes();
        let other_pt_hit = d_hit.filter_targets(!(1u8 << m2));
        assert!(other_pt_hit.any_key(CanonicalKmers::new(&mt_seq, d_hit.k).map(|(_, k)| k)));

        crate::replay::Replay::remove_dir(&dir).ok();
    }

    fn frontier_test_sequence(len: usize, mut state: u64) -> Vec<u8> {
        (0..len)
            .map(|_| {
                state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect()
    }

    #[test]
    fn large_delta_keeps_old_partial_coverage_when_new_words_can_cross_threshold() {
        let read = frontier_test_sequence(2_000, 123);
        let unrelated = frontier_test_sequence(2_000, 234);
        let no_change = [&read[..700], &unrelated[700..]].concat();
        let filler = frontier_test_sequence(148_000, 345);
        let p = ClassifyParams {
            min_cover: 0.80,
            min_hit_frac: 0.20,
            numt_min_block: usize::MAX,
            block_gap: 10,
            min_distinct: 0.0,
        };
        let mut old = BaitSet::new(21);
        let mt = old.target("mitochondrion").unwrap();
        old.add_sequence(mt, &read[..700]);
        let (old_call, old_score) = classify(&read, &old, &p);
        assert_eq!(old_call, Call::Other);
        assert_eq!(old_score.cover, 700);
        let bound = old_score.cover as u16;
        let mut delta_only = BaitSet::new(old.k);
        delta_only.target("mitochondrion").unwrap();
        delta_only.add_sequence(mt, &read[680..]);
        assert_eq!(classify(&read, &delta_only, &p).0, Call::Other);

        old.track_changes();
        old.add_sequence(mt, &read[680..]);
        old.add_sequence(mt, &filler);
        let delta = old.take_changes_with_large_grid();
        assert_eq!(
            delta_still_other_packed(
                &crate::replay::pack(&no_change).unwrap(),
                no_change.len(),
                &delta,
                bound,
                &p,
            ),
            Some(bound)
        );
        assert_eq!(
            delta_still_other_packed(&crate::replay::pack(&read).unwrap(), read.len(), &delta, bound, &p),
            None
        );
        assert_eq!(delta_still_other_seq(&read, &delta, bound, &p), None);
        assert_eq!(classify(&read, &old, &p).0, Call::Organelle(1 << mt));
    }

    #[test]
    fn block_aware_delta_still_other_matches_full_classify_for_zero_and_nonzero_bound() {
        let mt_a = pseudo_random(400, 313);
        let mt_b = pseudo_random(400, 317);
        let spacer = pseudo_random(1_200, 319);
        let read = [&spacer[..200], &mt_a, &spacer[200..600], &mt_b, &spacer[600..]].concat();
        let mut packed = vec![0u8; read.len().div_ceil(4)];
        for (i, &b) in read.iter().enumerate() {
            let v = match b { b'A' => 0, b'C' => 1, b'G' => 2, b'T' => 3, _ => unreachable!() };
            packed[i / 4] |= v << (2 * (i % 4));
        }

        let mut old_bait = BaitSet::new(21);
        let t_old = old_bait.target("mitochondrion").unwrap();
        let mut combined_bait = BaitSet::new(21);
        let t_comb = combined_bait.target("mitochondrion").unwrap();
        let mut delta = BaitSet::new(21);
        let t_d = delta.target("delta").unwrap();

        let p = ClassifyParams {
            min_cover: 0.80,
            min_hit_frac: 0.20,
            numt_min_block: 500,
            block_gap: 50,
            min_distinct: 0.50,
        };

        // 1. Two 400 bp delta blocks separated by 400 bp (> block_gap): total 800 bp, max_block 400 < 500.
        // At bound = 0, block-aware bound returns Some(800) accurately without false crossing.
        delta.add_sequence(t_d, &mt_a);
        delta.add_sequence(t_d, &mt_b);
        delta.prepare_lookup();
        combined_bait.add_sequence(t_comb, &mt_a);
        combined_bait.add_sequence(t_comb, &mt_b);
        combined_bait.prepare_lookup();
        let (c_zero, _) = classify(&read, &combined_bait, &p);
        assert_eq!(c_zero, Call::Other);
        assert_eq!(delta_still_other_packed(&packed, read.len(), &delta, 0, &p), Some(800));
        assert_eq!(delta_still_other_seq(&read, &delta, 0, &p), Some(800));

        // 2. Old hit bridges the gap into one >= 500 bp block -> bound > 0 forces reclassify (None).
        let bridge_seq = &spacer[170..630];
        old_bait.add_sequence(t_old, bridge_seq);
        old_bait.prepare_lookup();
        let (old_call, old_score) = classify(&read, &old_bait, &p);
        assert_eq!(old_call, Call::Other);
        let bound = old_score.cover as u16;
        assert!(bound > 0);
        combined_bait.add_sequence(t_comb, bridge_seq);
        combined_bait.prepare_lookup();
        let (bridged_call, _) = classify(&read, &combined_bait, &p);
        assert!(matches!(bridged_call, Call::NumtCandidate(_)));
        assert_eq!(delta_still_other_packed(&packed, read.len(), &delta, bound, &p), None);
        assert_eq!(delta_still_other_seq(&read, &delta, bound, &p), None);
    }

    #[test]
    fn bootstrap_candidates_from_cache_matches_file_path() {
        let dir = std::env::temp_dir().join(format!("ovasm-boot-cache-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mt_a = pseudo_random(2_000, 911);
        let mt_b = pseudo_random(2_500, 912);
        let pt_a = pseudo_random(2_000, 913);
        let nuc = pseudo_random(3_000, 914);
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &mt_a);
        bait.add_sequence(pt, &pt_a);
        bait.prepare_lookup();

        let cand_mt: Vec<u8> = [&mt_a[..1_200], &mt_b].concat();
        let fa = dir.join("lib.fa");
        let mut lib = String::new();
        for copy in 0..40 {
            lib.push_str(&format!(">m-{copy}\n{}\n", std::str::from_utf8(&cand_mt).unwrap()));
        }
        for copy in 0..10 {
            lib.push_str(&format!(">n-{copy}\n{}\n", std::str::from_utf8(&nuc).unwrap()));
        }
        std::fs::write(&fa, lib).unwrap();
        let mut gate = DepthGate::long_reads(std::slice::from_ref(&fa)).unwrap();
        gate.set_nuclear_depth(10, "test");
        let p = test_config(&fa, dir.join("unused"), 20, true).params;

        let cache_dir = dir.join("cache");
        let mut cache = crate::replay::Replay::new(&cache_dir).unwrap();
        let entries = vec![
            crate::replay::Entry { rec: Rec { id: b"cand1".to_vec(), seq: cand_mt.clone(), qual: None }, packed: None, len: cand_mt.len() },
            crate::replay::Entry { rec: Rec { id: b"nuc1".to_vec(), seq: nuc.clone(), qual: None }, packed: None, len: nuc.len() },
            crate::replay::Entry { rec: Rec { id: b"mt1".to_vec(), seq: mt_a.clone(), qual: None }, packed: None, len: mt_a.len() },
        ];
        cache.store(&entries).unwrap();
        cache.finish().unwrap();
        cache.calls = vec![Call::NumtCandidate(mt), Call::Other, Call::Organelle(1 << mt)];
        cache.cover_bounds = vec![1200, 0, 2000];
        cache.extra_partial = vec![0, 0, 0];

        let numt_out = dir.join("numt.fastq");
        numt_from_cache(&cache, &bait, &p, &numt_out).unwrap();
        let used = FxHashSet::default();
        let (f_seqs, f_keys) = bootstrap_candidates(&numt_out, 20.0, mt, &bait, &p, &gate, &used, None, None).unwrap();
        let (c_seqs, c_keys) = bootstrap_candidates_from_cache(&cache, 20.0, mt, &bait, &p, &gate, &used, None, None).unwrap();
        assert_eq!(f_keys, c_keys);
        assert_eq!(f_seqs, c_seqs);
        assert_eq!(c_seqs.len(), 1);
        crate::replay::Replay::remove_dir(&cache_dir).ok();
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn cache_recount_keeps_frontier_walk_identical_to_keep_all() {
        let dir = std::env::temp_dir().join(format!("ovasm-cache-recount-frontier-{}", std::process::id()));
        std::fs::remove_dir_all(&dir).ok();
        std::fs::create_dir_all(&dir).unwrap();

        let mt_a = pseudo_random(2_000, 921);
        let mt_flank = pseudo_random(2_500, 922);
        let mt_full = mt_a.clone();
        let frontier_read: Vec<u8> = [&mt_a[..1_200], &mt_flank].concat();

        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        bait.add_sequence(mt, &mt_a);
        bait.prepare_lookup();

        let fa = dir.join("lib.fa");
        let lib = format!(
            ">r_full\n{}\n>r_frontier\n{}\n",
            std::str::from_utf8(&mt_full).unwrap(),
            std::str::from_utf8(&frontier_read).unwrap(),
        );
        std::fs::write(&fa, lib).unwrap();
        let p = test_config(&fa, dir.join("unused"), 20, true).params;

        let used = vec![FxHashSet::default()];
        let numt_a = dir.join("numt_all.fastq");
        let numt_c = dir.join("numt_cache.fastq");
        let out_a = dir.join("out_all");
        let out_c = dir.join("out_cache");
        std::fs::create_dir_all(&out_a).unwrap();
        std::fs::create_dir_all(&out_c).unwrap();

        let keep_all = [Keep::All];
        let keep_cache = [Keep::CacheRecount];
        let res_all = scan(
            std::slice::from_ref(&fa),
            &bait,
            &p,
            &Writes { out_dir: &out_a, numt_path: &numt_a, used: &used, keep: Some(&keep_all), mates: None, pt_targets_mask: 0, anchors: None },
            None, None, None, false, false, None, None, None,
            ScanPolicies::default(),
        ).unwrap();
        let res_cache = scan(
            std::slice::from_ref(&fa),
            &bait,
            &p,
            &Writes { out_dir: &out_c, numt_path: &numt_c, used: &used, keep: Some(&keep_cache), mates: None, pt_targets_mask: 0, anchors: None },
            None, None, None, false, false, None, None, None,
            ScanPolicies::default(),
        ).unwrap();

        assert_eq!(res_all.frontier[mt].kept, res_cache.frontier[mt].kept);
        assert!(!res_cache.frontier[mt].kept.is_empty());
        assert!(std::fs::metadata(pass_path(&out_a, "mitochondrion")).unwrap().len() > 0);
        assert_eq!(std::fs::metadata(pass_path(&out_c, "mitochondrion")).unwrap().len(), 0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_streaming_pass_offers_the_frontier_the_reads_a_cached_pass_does() {
        // More NUMT-candidate reads than a frontier holds (`FRONTIER_READS`): 20,000 reads of 100
        // seeded bases and 200 of their own, beside the reads that walk along a 6 kb genome
        // seeded with its first 2 kb. After the bait gains 400 bases, a cached pass offers the
        // frontier the reads those bases touch; a streaming pass remembers the calls of the
        // first pass (`StreamMeta`) and must offer the same reads. A streaming pass without them
        // reclassifies and offers every candidate again: the same ten thousand reads each pass.
        let genome = pseudo_random(6_000, 77);
        let dir = std::env::temp_dir().join(format!("ovasm-stream-meta-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let reads = dir.join("reads.fq");
        let mut fastq = String::new();
        let mut add = |id: String, seq: &[u8]| {
            fastq.push_str(&format!("@{id}\n{}\n+\n{}\n", std::str::from_utf8(seq).unwrap(), "I".repeat(seq.len())));
        };
        for st in (1_700..2_300).step_by(10) {
            add(format!("e{st}"), &genome[st..st + 300]);
        }
        for i in 0..2 * FRONTIER_READS {
            let junk = pseudo_random(200, 5_000 + i as u64);
            add(format!("j{i}"), &[&genome[..100], junk.as_slice()].concat());
        }
        std::fs::write(&reads, fastq).unwrap();
        let mut p = test_config(&reads, dir.join("unused"), 5, false).params;
        p.numt_min_block = 100;
        let used = vec![FxHashSet::default()];
        let numt = dir.join("numt.fastq");
        let new_bait = || {
            let mut b = bait_from(&genome[..2000], 21);
            b.track_changes();
            b.prepare_lookup();
            b
        };
        let pass = |bait: &BaitSet, replay: Option<&mut crate::replay::Replay>, meta: Option<&mut StreamMeta>, delta: Option<&BaitSet>| {
            scan(
                std::slice::from_ref(&reads),
                bait,
                &p,
                &Writes { out_dir: &dir, numt_path: &numt, used: &used, keep: None, mates: None, pt_targets_mask: 0, anchors: None },
                replay, meta, delta, false, false, None, None, None,
                ScanPolicies::default(),
            )
            .unwrap()
        };
        let grow = |bait: &mut BaitSet| {
            bait.add_sequence(0, &genome[2_000..2_400]);
            let delta = bait.take_changes();
            bait.prepare_lookup();
            delta
        };
        let first = pass(&new_bait(), None, None, None);
        assert!(first.numt.reads > FRONTIER_READS as u64);

        let mut cache = crate::replay::Replay::new(&dir.join("cache")).unwrap();
        let mut b = new_bait();
        pass(&b, Some(&mut cache), None, None);
        let delta = grow(&mut b);
        let cached = pass(&b, Some(&mut cache), None, Some(&delta)).frontier[0].reads().iter().map(|r| r.to_vec()).collect::<Vec<_>>();

        let mut meta = StreamMeta::default();
        let mut b = new_bait();
        pass(&b, None, Some(&mut meta), None);
        assert_eq!(meta.len() as u64, first.reads);
        let delta = grow(&mut b);
        let streamed = pass(&b, None, Some(&mut meta), Some(&delta)).frontier[0].reads().iter().map(|r| r.to_vec()).collect::<Vec<_>>();

        let mut b = new_bait();
        grow(&mut b);
        let reclassified = pass(&b, None, None, None).frontier[0].reads().iter().map(|r| r.to_vec()).collect::<Vec<_>>();

        assert!(!cached.is_empty() && cached.len() < FRONTIER_READS, "only the reads the new bases touch: {}", cached.len());
        assert_eq!(streamed, cached);
        assert_eq!(reclassified.len(), FRONTIER_READS, "every candidate again: the frontier is full");
        assert_ne!(reclassified, cached);
        crate::replay::Replay::remove_dir(&dir.join("cache")).ok();
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn streaming_passes_match_cached_passes_across_batches_files_and_targets() {
        // Two targets (mitochondrion, plastid) with a shared MTPT and reads crossing it, more than
        // one batch of the first file, a second file of two gzip members, the baits changing
        // between passes. A pass of a streaming run (`StreamMeta`) must give what the same pass
        // over the cache gives, whatever it counts: a call kept for the wrong read (an index
        // shifted by a batch or a file) changes the counts of kinds of read that are mixed through
        // the whole input.
        use std::io::Write as _;
        let m_seq = pseudo_random(6_000, 301);
        let p_seq = pseudo_random(6_000, 302);
        let shared = pseudo_random(3_000, 303);
        let flank = pseudo_random(1_500, 304);
        let mtpt = pseudo_random(8_500, 305);
        let trans: Vec<u8> = [flank.as_slice(), mtpt.as_slice()].concat();
        let mut recs: Vec<(String, Vec<u8>)> = Vec::new();
        for st in (0..2_600).step_by(40) {
            recs.push((format!("m{st}"), m_seq[st..st + 1_400].to_vec()));
            recs.push((format!("p{st}"), p_seq[st..st + 1_400].to_vec()));
        }
        // reads that end a little past a bait's end: partial NUMT candidates until the bait grows
        for st in (1_380..1_500).step_by(5).chain((2_180..2_300).step_by(5)).chain((2_785..2_900).step_by(5)) {
            recs.push((format!("em{st}"), m_seq[st..st + 1_400].to_vec()));
            recs.push((format!("ep{st}"), p_seq[st..st + 1_400].to_vec()));
        }
        for st in (0..1_800).step_by(100) {
            recs.push((format!("s{st}"), shared[st..st + 1_200].to_vec()));
        }
        for i in 0..40 {
            recs.push((format!("t{i}"), trans.clone()));
        }
        for i in 0..300u64 {
            recs.push((format!("n{i}"), [&m_seq[..1_200], pseudo_random(900, 7_000 + i).as_slice()].concat()));
        }
        for i in 0..4_700u64 {
            recs.push((format!("j{i}"), pseudo_random(2_000, 20_000 + i)));
        }
        // a fixed shuffle: the kinds are mixed through both files
        let mut x = 88_172_645_463_325_252u64;
        for i in (1..recs.len()).rev() {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            recs.swap(i, (x % (i as u64 + 1)) as usize);
        }
        let fastq = |rs: &[(String, Vec<u8>)]| -> String {
            rs.iter()
                .map(|(id, seq)| format!("@{id}\n{}\n+\n{}\n", std::str::from_utf8(seq).unwrap(), "I".repeat(seq.len())))
                .collect()
        };
        let cut = recs.len() * 92 / 100;
        // The first reads of the later batches (the second batch of the first file, and the second
        // file) are fixed to reads whose calls differ from their neighbours' and that no bait
        // change touches: a call taken from the neighbouring read is then plainly wrong.
        let mut acc = 0usize;
        let boundary = recs[..cut]
            .iter()
            .position(|r| {
                acc += r.1.len();
                acc >= BATCH_BASES
            })
            .unwrap();
        for (at, kinds) in [(boundary, "mpj"), (cut - 1, "jpm"), (cut, "pmj")] {
            for (k, kind) in kinds.chars().enumerate() {
                let seq = match kind {
                    'm' => m_seq[..1_400].to_vec(),
                    'p' => p_seq[..1_400].to_vec(),
                    _ => pseudo_random(2_000, 90_000 + at as u64 + k as u64),
                };
                recs[at + k] = (format!("mark{at}_{k}"), seq);
            }
        }
        let first_bases: usize = recs[..cut].iter().map(|r| r.1.len()).sum();
        assert!(first_bases > BATCH_BASES, "the first file is more than one batch: {first_bases}");
        let dir = std::env::temp_dir().join(format!("ovasm-stream-meta-multi-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let file_a = dir.join("a.fq");
        std::fs::write(&file_a, fastq(&recs[..cut])).unwrap();
        let file_b = dir.join("b.fq.gz");
        let half = cut + (recs.len() - cut) / 2;
        let mut gz = Vec::new();
        for part in [&recs[cut..half], &recs[half..]] {
            let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
            enc.write_all(fastq(part).as_bytes()).unwrap();
            gz.extend(enc.finish().unwrap());
        }
        std::fs::write(&file_b, gz).unwrap();
        let inputs = vec![file_a, file_b];

        let mut p = test_config(&inputs[0], dir.join("unused"), 5, false).params;
        p.numt_min_block = 1_000;
        let used = vec![FxHashSet::default(), FxHashSet::default()];
        let numt = dir.join("numt.fastq");
        let new_bait = || {
            let mut b = BaitSet::new(21);
            let mt = b.target("mitochondrion").unwrap();
            let pt = b.target("plastid").unwrap();
            b.add_sequence(mt, &m_seq[..2_500]);
            b.add_sequence(mt, &shared);
            b.add_sequence(mt, &trans[..8_100]);
            b.add_sequence(pt, &p_seq[..2_500]);
            b.add_sequence(pt, &shared);
            b.add_sequence(pt, &mtpt);
            b.track_changes();
            b.prepare_lookup();
            b
        };
        // what the bait gains before pass 2 and pass 3
        let grow = |bait: &mut BaitSet, step: usize| {
            if step == 1 {
                bait.add_sequence(0, &m_seq[2_500..3_300]);
                bait.add_sequence(1, &p_seq[2_500..3_300]);
            } else {
                bait.add_sequence(0, &trans[8_100..]);
                bait.add_sequence(0, &m_seq[3_300..3_900]);
                bait.add_sequence(1, &p_seq[3_300..3_900]);
            }
            let delta = bait.take_changes();
            bait.prepare_lookup();
            delta
        };
        let pass = |bait: &BaitSet, replay: Option<&mut crate::replay::Replay>, meta: Option<&mut StreamMeta>, delta: Option<&BaitSet>| {
            scan(
                &inputs,
                bait,
                &p,
                &Writes { out_dir: &dir, numt_path: &numt, used: &used, keep: None, mates: None, pt_targets_mask: 1 << 1, anchors: None },
                replay, meta, delta, false, false, None, None, None,
                ScanPolicies::default(),
            )
            .unwrap()
        };
        let digest = |reads: Vec<&[u8]>| -> u64 {
            let mut h = FxHasher::default();
            for r in reads {
                h.write(r);
            }
            h.finish()
        };
        let snap = |r: &ScanResult| -> Vec<String> {
            let mut v = vec![
                format!("reads {} bases {} reclassified {} multi {} tandem {}", r.reads, r.bases, r.reclassified, r.multi_target, r.tandem),
                format!("numt {} {} partial {:?} trans {:?}", r.numt.reads, r.numt.bases, r.partial_candidates, r.trans_mtpt_fresh),
            ];
            for t in 0..2 {
                v.push(format!(
                    "t{t} recruited {} {} fresh {} {} frontier {} {:x} all {:x} fresh_sample {:x}",
                    r.recruited[t].reads, r.recruited[t].bases, r.fresh[t].reads, r.fresh[t].bases,
                    r.frontier[t].reads().len(), digest(r.frontier[t].reads()), digest(r.all_sample[t].reads()), digest(r.fresh_sample[t].reads()),
                ));
            }
            v
        };

        // every read as the scan sees it, in its order
        let order: Vec<crate::replay::Entry> = {
            let (rx, reader) = crate::replay::source_batches(&inputs);
            let all = rx.into_iter().flatten().collect();
            reader.join().unwrap().unwrap();
            all
        };
        // after a pass, read by read: the cache and the streaming run hold the same call, bound and
        // flank mask, and the call is the one a fresh classification of that read gives
        let check_reads = |cache: &crate::replay::Replay, meta: &StreamMeta, bait: &BaitSet, label: &str| {
            assert_eq!(cache.calls.len(), order.len(), "{label}");
            assert_eq!(meta.len(), order.len(), "{label}");
            for (i, e) in order.iter().enumerate() {
                let (call, bound, extra) = meta.get(i);
                assert_eq!(
                    (cache.calls[i], cache.cover_bounds[i], cache.extra_partial[i]),
                    (call, bound, extra),
                    "{label}: read {} ({i}) cache vs streaming",
                    String::from_utf8_lossy(&e.rec.id)
                );
                assert_eq!(
                    call,
                    classify_with(&e.rec.seq, bait, &p, None).0,
                    "{label}: read {} ({i}) vs a fresh classification",
                    String::from_utf8_lossy(&e.rec.id)
                );
            }
        };
        let mut cache = crate::replay::Replay::new(&dir.join("cache")).unwrap();
        let mut meta = StreamMeta::default();
        let (mut bc, mut bs) = (new_bait(), new_bait());
        let first_c = pass(&bc, Some(&mut cache), None, None);
        let first_s = pass(&bs, None, Some(&mut meta), None);
        assert_eq!(snap(&first_c), snap(&first_s), "first pass");
        check_reads(&cache, &meta, &bs, "pass 1");
        assert_eq!(meta.len() as u64, first_s.reads);
        assert!(first_s.numt.reads > 0, "NUMT candidates");
        assert!(first_s.multi_target > 0, "reads of both targets");
        assert!(first_s.trans_mtpt_fresh.iter().sum::<u64>() > 0, "trans-MTPT reads");
        assert!(first_s.partial_candidates.iter().any(|&c| c), "partial candidates");
        for step in 1..=2 {
            let (dc, ds) = (grow(&mut bc, step), grow(&mut bs, step));
            let res_c = pass(&bc, Some(&mut cache), None, Some(&dc));
            let res_s = pass(&bs, None, Some(&mut meta), Some(&ds));
            assert_eq!(snap(&res_c), snap(&res_s), "pass {}", step + 1);
            check_reads(&cache, &meta, &bs, &format!("pass {}", step + 1));
            assert!(res_s.reclassified > 0 && res_s.reclassified < res_s.reads, "an incremental pass: {}", res_s.reclassified);
            assert!(res_s.frontier.iter().any(|f| !f.reads().is_empty()), "a frontier in pass {}: {:?}", step + 1, snap(&res_s));
        }
        // a later pass over a shorter input is an error, not a shifted index
        let (d, mut b) = (bs.take_changes(), new_bait());
        drop(d);
        b.add_sequence(0, &m_seq[2_500..3_300]);
        let delta = b.take_changes();
        b.prepare_lookup();
        let short = scan(
            &inputs[..1],
            &b,
            &p,
            &Writes { out_dir: &dir, numt_path: &numt, used: &used, keep: None, mates: None, pt_targets_mask: 1 << 1, anchors: None },
            None, Some(&mut meta), Some(&delta), false, false, None, None, None,
            ScanPolicies::default(),
        );
        assert!(short.is_err(), "fewer records than the first pass read");
        crate::replay::Replay::remove_dir(&dir.join("cache")).ok();
        std::fs::remove_dir_all(&dir).ok();
    }
}

#[cfg(test)]
mod adapter_tests {
    use super::*;

    #[test]
    fn short_reads_lose_their_adapter_read_through_and_long_reads_are_untouched() {
        let insert = b"ACGGCCTCTTGTTAATGGAGCATGTGGACTGTTTACCTTACACACTTTGC";
        let mut r = insert.to_vec();
        r.extend_from_slice(b"CTGTCTCTTATACACATCTAGATGTGTATAAGAGACAG");
        assert_eq!(adapter_start(&r), Some(insert.len()), "a whole Nextera mosaic end");
        let mut t = insert.to_vec();
        t.extend_from_slice(b"agatcggaagagcacacgtct");
        assert_eq!(adapter_start(&t), Some(insert.len()), "TruSeq, in lower case");
        let mut tail = insert.to_vec();
        tail.extend_from_slice(b"CTGTCTCTTA");
        assert_eq!(adapter_start(&tail), Some(insert.len()), "10 bases of one at the end");
        let mut short_tail = insert.to_vec();
        short_tail.extend_from_slice(b"CTGTCTCTT");
        assert_eq!(adapter_start(&short_tail), None, "9 bases may be chance");
        assert_eq!(adapter_start(insert), None);
        let long: Vec<u8> = r.iter().cycle().take(ADAPTER_READ_MAX + 1).copied().collect();
        assert_eq!(adapter_start(&long), None, "a long read is never cut");
    }

    #[test]
    fn reading_cuts_adapters_and_leaves_out_adapter_dimers() {
        let dir = std::env::temp_dir().join(format!("ovasm-adapter-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("r.fastq");
        let insert = "ACGGCCTCTTGTTAATGGAGCATGTGGACTGTTTACC";
        let through = format!("{insert}CTGTCTCTTATACACATCTAGATG");
        let dimer = "ACGTCTGTCTCTTATACACATCTAGATGTGTATAAG";
        let q = |s: &str| "F".repeat(s.len());
        std::fs::write(
            &p,
            format!(
                "@a\n{through}\n+\n{}\n@b\n{dimer}\n+\n{}\n@c\n{insert}\n+\n{}\n",
                q(&through),
                q(dimer),
                q(insert)
            ),
        )
        .unwrap();
        let (rx, reader) = read_batches(&[p]);
        let recs: Vec<Rec> = rx.iter().flatten().collect();
        reader.join().unwrap().unwrap();
        let got: Vec<(&[u8], usize, usize)> =
            recs.iter().map(|r| (r.id.as_slice(), r.seq.len(), r.qual.as_ref().unwrap().len())).collect();
        assert_eq!(got, vec![(&b"a"[..], insert.len(), insert.len()), (&b"c"[..], insert.len(), insert.len())]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

}
