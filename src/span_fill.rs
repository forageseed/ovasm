//! The stretch of a single-molecule organelle between the two ends of its longest unique anchor,
//! rebuilt from the HiFi reads that run through it when the graph laid it otherwise.
//!
//! A tandem array in a control region is one loop in the graph, and the graph's walks through it
//! are whole units: when the array's units are not all alike (two lengths of unit, a partial copy
//! at one end), no walk has the length the reads hold, `linearize`'s read-measured spans
//! (`spanned_walks`) find nothing, and depth lays a guess. Pterostichus madidus (PMAT2 panel, the
//! run's first 1.24 Gbp): the k 351 graph made the array one loop of 510 bp (u1 464 bp, u2 290 bp
//! overlapping it by 244), so walks were 464 + 510 n bp, while 24 of 25 reads that hold both ends
//! of the 17,755 bp anchor u0 carry 2,785-2,810 bp between them (the array's units are 510 and 403
//! bp); depth laid 1,484 bp, a 19,239 bp circle against the 20,555 bp of the reference, PMAT2,
//! HiMT and oatk. Bibio marci (first 0.9 Gbp): the array split into three short anchors and one
//! repeat, linearize left a linear 18,472 bp molecule, and the two reads across the gap agree on
//! 3,331 bp (the 19,706 bp circle of every other tool and of the random draw).
//!
//! The gap is the reads' majority length; its bases are the consensus of the reads that span it
//! and of those that enter it from either side (each aligned, anchored at its flank, to the
//! median spanning read, base by base by majority, twice). Nothing is done where the laid gap
//! already has the reads' length, where fewer than `MIN_SPANNING` reads span it or they do not
//! agree, or where the anchor is too short. A closed path in a discordant array
//! can still be polished within its own length class, using only exact changes
//! supported by a majority of full-span reads in that class.

use std::path::{Path, PathBuf};

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;

use crate::evidence::revcomp;
use crate::recruit::for_each_rec;

/// Bases at each end of the anchor that place a read.
const FLANK: usize = 500;
/// Word length of placing reads on the flanks.
const K: usize = 25;
/// Fewest words of a flank, at one place in the read, to place the read there.
const MIN_HITS: usize = 8;
/// Words of one flank that may disagree on where it lies in the read before the read is left out.
const PLACE_TOL: i64 = 20;
/// Fewest reads across the gap.
pub const MIN_SPANNING: usize = 2;
/// Share of the spanning reads whose gap has the majority length.
const AGREE_SHARE: f64 = 0.75;
/// Maximum offset from a laid gap for its own, closely matching length class.
const SAME_SPAN_TOL: usize = 50;
/// Least share of the molecule the anchor must be.
const MIN_ANCHOR_SHARE: f64 = 0.6;
/// Longest gap rebuilt.
const MAX_GAP: usize = 20_000;
/// Fewest bases a read must enter the gap by to vote from one side.
const MIN_ENTRY: usize = 100;
/// Half-width of the alignment band around its diagonal.
const BAND: i64 = 150;
/// Consensus rounds.
const ROUNDS: usize = 2;
/// A word read at most this many times the anchor's median count is single copy.
const SINGLE_COPY_FOLD: f64 = 1.5;
/// Share of a flank's words that must be single copy.
const SINGLE_COPY_SHARE: f64 = 0.8;
/// A word held twice or more by at least this many reads, and this share of the reads that hold
/// it, is a repeat's (a read longer than the genome holds a single-copy word twice too).
const MIN_RECURRING_READS: u32 = 2;
const RECURRING_SHARE: f64 = 0.1;
/// Bases at each end of the (trimmed) anchor rebuilt with the gap.
const MARGIN: usize = 100;
/// Most of the anchor trimmed at either end to reach single-copy flanks.
const MAX_TRIM_SHARE: f64 = 0.25;

#[derive(Debug, Clone, Default, Serialize)]
pub struct FillReport {
    pub molecule: String,
    pub anchor: String,
    pub anchor_length: usize,
    /// Bases of the anchor's ends left to the gap (read above single-copy depth).
    pub anchor_trimmed: usize,
    pub molecule_length: usize,
    pub circular: bool,
    /// Bases between the anchor's end and start in the molecule (None: linear).
    pub laid_gap: Option<usize>,
    /// Bases between the anchor's end and start in each read that holds both.
    pub spanning_gaps: Vec<usize>,
    pub majority_gap: Option<usize>,
    pub agreeing: usize,
    pub entering_left: usize,
    pub entering_right: usize,
    pub filled_gap: Option<usize>,
    pub filled: bool,
    pub reason: String,
}

fn word_index(flank: &[u8], unique: &FxHashMap<&[u8], u32>) -> FxHashMap<Vec<u8>, usize> {
    let mut out = FxHashMap::default();
    for (o, w) in flank.windows(K).enumerate() {
        if unique.get(w).copied() == Some(1) {
            out.insert(w.to_vec(), o);
        }
    }
    out
}

/// Where a flank's end (`at_end`) or start lies in `read`, from the words that place it.
fn place(read: &[u8], words: &FxHashMap<Vec<u8>, usize>, at_end: bool) -> Option<i64> {
    let mut at: Vec<i64> = read
        .windows(K)
        .enumerate()
        .filter_map(|(p, w)| {
            words.get(w).map(|&o| if at_end { p as i64 + (FLANK - o) as i64 } else { p as i64 - o as i64 })
        })
        .collect();
    if at.len() < MIN_HITS {
        return None;
    }
    at.sort_unstable();
    let m = at[at.len() / 2];
    let near = at.iter().filter(|&&x| (x - m).abs() <= PLACE_TOL).count();
    (near >= MIN_HITS && near * 10 >= at.len() * 7).then_some(m)
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Op {
    /// read base i on backbone base j
    Pair(usize, usize),
    /// read base i between backbone bases
    Ins(usize),
    /// backbone base j not in the read
    Del(usize),
}

#[derive(Clone, Copy, PartialEq)]
enum Ends {
    /// both from their first base to their last
    Global,
    /// from both first bases to where either runs out (a read entering from the left)
    FreeEnd,
    /// from anywhere in the backbone to both last bases (a read entering from the right)
    FreeStart,
}

/// Banded edit-distance alignment of `a` (read) to `b` (backbone). All three modes run forward
/// and trace back alike (a match first, so an indel in a homopolymer run goes to the run's first
/// base): every read puts a run's indel in the same column, and the votes do not split. (Reads
/// entering from the right were once aligned reversed, which put their indels at the runs' other
/// end: Sarcophaga caerulescens' rebuilt array came out with five T runs a base long and two A
/// runs short against the reads, HiMT and oatk.)
fn align(a: &[u8], b: &[u8], ends: Ends) -> Option<Vec<Op>> {
    let (n, m) = (a.len() as i64, b.len() as i64);
    if n == 0 || m == 0 {
        return None;
    }
    let (lo, hi) = match ends {
        Ends::FreeEnd => (-BAND, BAND),
        Ends::FreeStart => ((m - n) - BAND, (m - n) + BAND),
        Ends::Global => ((m - n).min(0) - BAND, (m - n).max(0) + BAND),
    };
    let w = (hi - lo + 1) as usize;
    const INF: u32 = u32::MAX / 2;
    let mut cost = vec![INF; (n as usize + 1) * w];
    let mut back = vec![0u8; (n as usize + 1) * w];
    let cell = |i: i64, j: i64| -> Option<usize> {
        let d = j - i;
        (d >= lo && d <= hi && j >= 0 && j <= m).then(|| i as usize * w + (d - lo) as usize)
    };
    for i in 0..=n {
        for d in lo..=hi {
            let j = i + d;
            if j < 0 || j > m {
                continue;
            }
            let c = cell(i, j).unwrap();
            if i == 0 && (j == 0 || ends == Ends::FreeStart) {
                cost[c] = 0;
                continue;
            }
            let mut best = (INF, 0u8);
            if i > 0 && j > 0 {
                if let Some(p) = cell(i - 1, j - 1) {
                    let s = cost[p] + u32::from(a[(i - 1) as usize] != b[(j - 1) as usize]);
                    if s < best.0 {
                        best = (s, 0);
                    }
                }
            }
            if i > 0 {
                if let Some(p) = cell(i - 1, j) {
                    if cost[p] + 1 < best.0 {
                        best = (cost[p] + 1, 1);
                    }
                }
            }
            if j > 0 {
                if let Some(p) = cell(i, j - 1) {
                    if cost[p] + 1 < best.0 {
                        best = (cost[p] + 1, 2);
                    }
                }
            }
            cost[c] = best.0;
            back[c] = best.1;
        }
    }
    let (mut i, mut j) = if ends == Ends::FreeEnd {
        let mut end = None;
        let mut best = INF;
        for jj in 0..=m {
            if let Some(c) = cell(n, jj) {
                if cost[c] < best {
                    best = cost[c];
                    end = Some((n, jj));
                }
            }
        }
        for ii in 0..=n {
            if let Some(c) = cell(ii, m) {
                if cost[c] < best {
                    best = cost[c];
                    end = Some((ii, m));
                }
            }
        }
        end?
    } else {
        cell(n, m)?;
        (n, m)
    };
    if cost[cell(i, j)?] >= INF {
        return None;
    }
    let mut ops = Vec::new();
    while i > 0 || (j > 0 && ends != Ends::FreeStart) {
        let c = cell(i, j)?;
        match back[c] {
            0 if i > 0 && j > 0 => {
                ops.push(Op::Pair((i - 1) as usize, (j - 1) as usize));
                i -= 1;
                j -= 1;
            }
            1 if i > 0 => {
                ops.push(Op::Ins((i - 1) as usize));
                i -= 1;
            }
            _ if j > 0 => {
                ops.push(Op::Del((j - 1) as usize));
                j -= 1;
            }
            _ => return None,
        }
    }
    ops.reverse();
    Some(ops)
}

struct Votes {
    base: Vec<[u32; 5]>,
    ins: Vec<FxHashMap<Vec<u8>, u32>>,
    ins_cover: Vec<u32>,
}

/// The vote slot of a read base; None for N (and any other symbol): a read that does not call
/// the base abstains, it does not vote the base away (slot 4 is a deletion).
fn code(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

impl Votes {
    fn new(m: usize) -> Self {
        Votes { base: vec![[0; 5]; m], ins: vec![FxHashMap::default(); m + 1], ins_cover: vec![0; m + 1] }
    }

    /// One read's alignment (`ops` from `align`, forward).
    fn add(&mut self, read: &[u8], ops: &[Op], m: usize) {
        // insertion strings by slot: slot s lies before backbone base s (s = m: after the last)
        let mut slots: FxHashMap<usize, Vec<u8>> = FxHashMap::default();
        let (mut first, mut last) = (usize::MAX, 0usize);
        let mut pending: Vec<u8> = Vec::new();
        for op in ops {
            let j = match *op {
                Op::Ins(i) => {
                    pending.push(read[i]);
                    continue;
                }
                Op::Pair(i, j) => {
                    if let Some(c) = code(read[i]) {
                        self.base[j][c] += 1;
                    }
                    j
                }
                Op::Del(j) => {
                    self.base[j][4] += 1;
                    j
                }
            };
            if !pending.is_empty() {
                slots.insert(j, std::mem::take(&mut pending));
            }
            first = first.min(j);
            last = last.max(j);
        }
        if first == usize::MAX {
            return;
        }
        if !pending.is_empty() {
            slots.insert(last + 1, pending);
        }
        // the slots this read sees (empty or not): those inside its aligned stretch, and the one
        // before the backbone's first base or after its last when the read starts or ends there
        // (a homopolymer run that begins the gap: its extra bases go before base 0, the reads
        // place an indel at a run's first base; Sarcophaga's gap began two A short of the reads)
        let lo = if first == 0 { 0 } else { first + 1 };
        let hi = if last + 1 == m { m } else { last };
        for s in lo..=hi {
            let ins = slots.remove(&s).unwrap_or_default();
            self.ins_cover[s] += 1;
            if !ins.is_empty() {
                *self.ins[s].entry(ins).or_default() += 1;
            }
        }
    }

    fn consensus(&self, backbone: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(backbone.len() + 16);
        for s in 0..=backbone.len() {
            if let Some((ins, &n)) = self.ins[s].iter().max_by(|x, y| x.1.cmp(y.1).then_with(|| y.0.cmp(x.0))) {
                if 2 * n > self.ins_cover[s] {
                    out.extend_from_slice(ins);
                }
            }
            if s == backbone.len() {
                break;
            }
            let v = &self.base[s];
            let total: u32 = v.iter().sum();
            if total == 0 {
                out.push(backbone[s]);
                continue;
            }
            let (best, _) = v.iter().enumerate().max_by(|x, y| x.1.cmp(y.1).then_with(|| y.0.cmp(&x.0))).unwrap();
            if best < 4 {
                out.push(b"ACGT"[best]);
            }
        }
        out
    }
}

pub(crate) fn consensus(spanning: &[Vec<u8>], left: &[Vec<u8>], right: &[Vec<u8>]) -> Vec<u8> {
    // the median read by length, ties by sequence: the backbone does not depend on read order
    let mut by_len: Vec<&Vec<u8>> = spanning.iter().collect();
    by_len.sort_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    let mut backbone = by_len[by_len.len() / 2].clone();
    for _ in 0..ROUNDS {
        let m = backbone.len();
        let mut v = Votes::new(m);
        for s in spanning {
            if let Some(ops) = align(s, &backbone, Ends::Global) {
                v.add(s, &ops, m);
            }
        }
        for s in left {
            let clip = &s[..s.len().min(m + BAND as usize)];
            if let Some(ops) = align(clip, &backbone, Ends::FreeEnd) {
                v.add(clip, &ops, m);
            }
        }
        for s in right {
            let clip = &s[s.len().saturating_sub(m + BAND as usize)..];
            if let Some(ops) = align(clip, &backbone, Ends::FreeStart) {
                v.add(clip, &ops, m);
            }
        }
        backbone = v.consensus(&backbone);
    }
    vote_runs(backbone, spanning, left, right)
}

/// Shortest homopolymer run whose length is voted as a whole. Shorter runs are left to the column
/// votes, which settle them; beside a short tandem repeat a short run's edge is not where reads
/// agree to put it (Bibio marci: T x7 next to (AT)n became T x9 by a whole-run vote).
const RUN_MIN: usize = 10;

/// Homopolymer runs of the consensus set to the length most reads hold whole. A long run's
/// lengths spread over several values in HiFi reads (A x22: reads of 21 to 25), so no column vote
/// of the run reaches a majority and the backbone read's length stays; the run's most common
/// length, among the reads that cover it from base before to base after, is the run's.
/// Sarcophaga caerulescens' rebuilt array: A x22 for the A x23 of the reads, HiMT and oatk.
fn vote_runs(backbone: Vec<u8>, spanning: &[Vec<u8>], left: &[Vec<u8>], right: &[Vec<u8>]) -> Vec<u8> {
    let m = backbone.len();
    let mut runs: Vec<(usize, usize)> = Vec::new();
    let mut s = 0;
    while s < m {
        let mut e = s + 1;
        while e < m && backbone[e] == backbone[s] {
            e += 1;
        }
        if e - s >= RUN_MIN && backbone[s] != b'N' {
            runs.push((s, e));
        }
        s = e;
    }
    if runs.is_empty() {
        return backbone;
    }
    // column -> run index
    let mut run_of = vec![usize::MAX; m + 1];
    for (r, &(s, e)) in runs.iter().enumerate() {
        for j in s..=e {
            run_of[j] = r;
        }
    }
    let mut counts: Vec<FxHashMap<usize, u32>> = vec![FxHashMap::default(); runs.len()];
    let mut tally = |read: &[u8], ops: &[Op]| {
        let mut len = vec![0usize; runs.len()];
        let (mut first, mut last) = (usize::MAX, 0usize);
        let mut pending: Vec<u8> = Vec::new();
        for op in ops {
            let j = match *op {
                Op::Ins(i) => {
                    pending.push(read[i]);
                    continue;
                }
                Op::Pair(i, j) => {
                    let r = run_of[j];
                    if r != usize::MAX && j < runs[r].1 && read[i] == backbone[j] {
                        len[r] += 1;
                    }
                    j
                }
                Op::Del(j) => j,
            };
            // inserted bases before column j: a run's own base where j is in the run or just after
            let r = run_of[j];
            if r != usize::MAX && !pending.is_empty() && pending.iter().all(|&b| b == backbone[runs[r].0]) {
                len[r] += pending.len();
            }
            pending.clear();
            first = first.min(j);
            last = last.max(j);
        }
        if first == usize::MAX {
            return;
        }
        for (r, &(s, e)) in runs.iter().enumerate() {
            // the read holds the base before the run (or starts with the gap) and the one after
            let covers_start = first < s || (s == 0 && first == 0);
            let covers_end = last >= e || (e == m && last + 1 == m);
            if covers_start && covers_end {
                *counts[r].entry(len[r]).or_default() += 1;
            }
        }
    };
    for s in spanning {
        if let Some(ops) = align(s, &backbone, Ends::Global) {
            tally(s, &ops);
        }
    }
    for s in left {
        let clip = &s[..s.len().min(m + BAND as usize)];
        if let Some(ops) = align(clip, &backbone, Ends::FreeEnd) {
            tally(clip, &ops);
        }
    }
    for s in right {
        let clip = &s[s.len().saturating_sub(m + BAND as usize)..];
        if let Some(ops) = align(clip, &backbone, Ends::FreeStart) {
            tally(clip, &ops);
        }
    }
    let mut out = Vec::with_capacity(m + 16);
    let mut prev = 0;
    for (r, &(s, e)) in runs.iter().enumerate() {
        out.extend_from_slice(&backbone[prev..s]);
        let own = e - s;
        let c = &counts[r];
        let own_n = c.get(&own).copied().unwrap_or(0);
        // the most common length, ties by length; it must be held more often than the run's own
        let best = c.iter().filter(|&(&l, _)| l > 0).max_by(|x, y| x.1.cmp(y.1).then_with(|| y.0.cmp(x.0)));
        let l = match best {
            Some((&l, &n)) if n > own_n => l,
            _ => own,
        };
        out.extend(std::iter::repeat(backbone[s]).take(l));
        prev = e;
    }
    out.extend_from_slice(&backbone[prev..]);
    out
}

/// Whether a read across the gap has the laid length (within 1 bp).
fn laid_held(lens: &[usize], laid: usize) -> bool {
    lens.iter().any(|&l| l.abs_diff(laid) <= 1)
}

/// The linearization's anchors (`anchors`, names) with their sequences from `gfa`.
pub fn anchors_of(gfa: &Path, linearization: &serde_json::Value) -> Result<Vec<(String, Vec<u8>)>> {
    let g = crate::evidence::parse_gfa(gfa)?;
    Ok(linearization["anchors"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(serde_json::Value::as_str)
        .filter_map(|a| g.names.iter().position(|n| n == a).map(|i| (a.to_string(), g.seqs[i].clone())))
        .collect())
}

fn header_tokens(h: &str, len: usize, n: usize) -> String {
    let mut out: Vec<String> = h
        .split(' ')
        .map(|f| {
            if f.starts_with("length=") {
                format!("length={len}")
            } else if f.starts_with("circular=") {
                "circular=true".to_string()
            } else {
                f.to_string()
            }
        })
        .collect();
    out.push(format!("gap_from_reads={n}"));
    out.join(" ")
}

// The same length class can still carry different bases from the graph's laid path.
// Compare exact alleles there: several different deletions in one repeat are
// not votes for any one replacement.
fn polish_span_alleles(backbone: &[u8], spanning: &[&[u8]]) -> Vec<u8> {
    type Edit = (usize, usize, Vec<u8>);
    let mut votes: FxHashMap<Edit, usize> = FxHashMap::default();
    for &read in spanning {
        let Some(ops) = align(read, backbone, Ends::Global) else { continue };
        let mut seen = FxHashSet::default();
        let (mut q, mut t) = (0, 0);
        let mut change: Option<(usize, usize)> = None;
        let save = |change: Option<(usize, usize)>, q_end: usize, t_end: usize, seen: &mut FxHashSet<Edit>| {
            let Some((q_start, t_start)) = change else { return };
            let alt = &read[q_start..q_end];
            if t_start < K || t_end > backbone.len().saturating_sub(K)
                || alt.len().max(t_end - t_start) > SAME_SPAN_TOL
                || alt.iter().any(|&b| code(b).is_none())
            {
                return;
            }
            let (mut start, mut end, mut allele) = (t_start, t_end, alt.to_vec());
            // Equivalent placements in a repeated word must share one vote.
            if start == end {
                if !allele.is_empty() {
                    while start > K && allele.last() == Some(&backbone[start - 1]) {
                        start -= 1;
                        end -= 1;
                        allele.rotate_right(1);
                    }
                }
            } else if allele.is_empty() {
                while start > K && backbone[start - 1] == backbone[end - 1] {
                    start -= 1;
                    end -= 1;
                }
            }
            if backbone[start..end] != allele {
                seen.insert((start, end, allele));
            }
        };
        for op in ops {
            match op {
                Op::Pair(i, j) if read[i] == backbone[j] || code(read[i]).is_none() => {
                    save(change.take(), q, t, &mut seen);
                    q += 1;
                    t += 1;
                }
                Op::Pair(_, _) => {
                    change.get_or_insert((q, t));
                    q += 1;
                    t += 1;
                }
                Op::Ins(_) => {
                    change.get_or_insert((q, t));
                    q += 1;
                }
                Op::Del(_) => {
                    change.get_or_insert((q, t));
                    t += 1;
                }
            }
        }
        save(change, q, t, &mut seen);
        for edit in seen {
            *votes.entry(edit).or_default() += 1;
        }
    }
    let mut edits: Vec<_> = votes.into_iter().filter_map(|(e, n)| (2 * n > spanning.len()).then_some(e)).collect();
    edits.sort_unstable();
    if edits.windows(2).any(|e| e[0].1 > e[1].0 || e[0].0 == e[1].0) {
        return backbone.to_vec();
    }
    let mut result = Vec::with_capacity(backbone.len());
    let mut at = 0;
    for (start, end, alt) in edits {
        result.extend_from_slice(&backbone[at..start]);
        result.extend_from_slice(&alt);
        at = end;
    }
    result.extend_from_slice(&backbone[at..]);
    result
}

const TRACT_MIN_HP: usize = 8;
const TRACT_MIN_STR: usize = 12;
const TRACT_MAX_PERIOD: usize = 4;
const TRACT_MAX_FLANK_EXT: usize = 12;
const MAX_FLANK_READS: usize = 160;
const FLANK_MARGIN: usize = 20;

fn select_flank_reads(reads: &[Vec<u8>]) -> Vec<&[u8]> {
    let mut refs: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
    refs.sort_unstable_by(|a, b| a.len().cmp(&b.len()).then_with(|| (*a).cmp(*b)));
    if refs.len() <= MAX_FLANK_READS {
        return refs;
    }
    (0..MAX_FLANK_READS).map(|i| refs[i * refs.len() / MAX_FLANK_READS]).collect()
}

fn is_primitive_unit(unit: &[u8]) -> bool {
    let p = unit.len();
    if p <= 1 {
        return p == 1;
    }
    !(1..p).any(|d| p.is_multiple_of(d) && unit.chunks(d).all(|c| c == &unit[..d]))
}

fn find_repeat_tracts(seq: &[u8]) -> Vec<(usize, usize, usize)> {
    let mut tracts: Vec<(usize, usize, usize)> = Vec::new();
    let limit = seq.len().saturating_sub(K);
    let mut i = K;
    while i < limit {
        if code(seq[i]).is_none() {
            i += 1;
            continue;
        }
        let mut best: Option<(usize, usize)> = None;
        for p in 1..=TRACT_MAX_PERIOD {
            if i + p >= limit {
                continue;
            }
            let unit = &seq[i..i + p];
            if unit.iter().any(|&b| code(b).is_none()) || !is_primitive_unit(unit) {
                continue;
            }
            let mut e = i + p;
            while e < limit && seq[e] == seq[i + (e - i) % p] {
                e += 1;
            }
            let min_len = if p == 1 { TRACT_MIN_HP } else { TRACT_MIN_STR.max(3 * p) };
            if e - i >= min_len && best.is_none_or(|(be, _)| e > be) {
                best = Some((e, p));
            }
        }
        if let Some((e, p)) = best {
            let mut mask = 0u8;
            for &b in &seq[i..i + p] {
                if let Some(c) = code(b) {
                    mask |= 1u8 << c;
                }
            }
            let mut ext_s = i;
            let mut ext_l = 0usize;
            while ext_s > K && ext_l < TRACT_MAX_FLANK_EXT {
                if let Some(c) = code(seq[ext_s - 1]) {
                    if (mask & (1u8 << c)) != 0 {
                        ext_s -= 1;
                        ext_l += 1;
                        continue;
                    }
                }
                break;
            }
            let mut ext_e = e;
            let mut ext_r = 0usize;
            while ext_e < limit && ext_r < TRACT_MAX_FLANK_EXT {
                if let Some(c) = code(seq[ext_e]) {
                    if (mask & (1u8 << c)) != 0 {
                        ext_e += 1;
                        ext_r += 1;
                        continue;
                    }
                }
                break;
            }
            if let Some(prev) = tracts.last_mut() {
                if ext_s <= prev.1 {
                    prev.1 = prev.1.max(ext_e);
                    prev.2 = prev.2.max(p);
                } else {
                    tracts.push((ext_s, ext_e, p));
                }
            } else {
                tracts.push((ext_s, ext_e, p));
            }
            i = e;
        } else {
            i += 1;
        }
    }
    tracts
}

/// Polish homopolymers and short tandem repeats within a closed length class when
/// spanning reads disagree across exact repeat counts yet show directional length
/// agreement (using spanning reads across all tracts, plus flank-anchored entering reads
/// on each half of the gap).
fn polish_span_repeat_tracts(backbone: &[u8], spanning: &[&[u8]], left: &[Vec<u8>], right: &[Vec<u8>]) -> Vec<u8> {
    let tracts = find_repeat_tracts(backbone);
    if tracts.is_empty() || spanning.len() < crate::tile_polish::MIN_READS as usize {
        return backbone.to_vec();
    }
    let m = backbone.len();
    let half = m / 2;
    let band = BAND as usize;
    let mut obs: Vec<Vec<Vec<u8>>> = vec![Vec::new(); tracts.len()];
    let mut span_cov: Vec<usize> = vec![0; tracts.len()];
    for &read in spanning {
        let Some(ops) = align(read, backbone, Ends::Global) else { continue };
        let mut matched_q: Vec<Option<usize>> = vec![None; m];
        for op in ops {
            if let Op::Pair(i, j) = op {
                if read[i] == backbone[j] {
                    matched_q[j] = Some(i);
                }
            }
        }
        for (idx, &(s, e, _)) in tracts.iter().enumerate() {
            let (Some(ql), Some(qr)) = (
                s.checked_sub(1).and_then(|k| matched_q.get(k).copied().flatten()),
                matched_q.get(e).copied().flatten(),
            ) else {
                continue;
            };
            if qr <= ql {
                continue;
            }
            let sub = &read[ql + 1..qr];
            if sub.len().abs_diff(e - s) <= SAME_SPAN_TOL && sub.iter().all(|&b| code(b).is_some()) {
                obs[idx].push(sub.to_vec());
                span_cov[idx] += 1;
            }
        }
    }
    if !left.is_empty() && tracts.iter().any(|&(s, e, _)| s + e <= m) {
        let left_end = (half + band).min(m);
        let left_bb = &backbone[..left_end];
        for &read in &select_flank_reads(left) {
            let clip = &read[..read.len().min(left_end + band)];
            let Some(ops) = align(clip, left_bb, Ends::FreeEnd) else { continue };
            let mut matched_q: Vec<Option<usize>> = vec![None; left_end];
            let mut max_t = 0usize;
            for op in ops {
                if let Op::Pair(i, j) = op {
                    if clip[i] == left_bb[j] {
                        matched_q[j] = Some(i);
                        max_t = max_t.max(j);
                    }
                }
            }
            for (idx, &(s, e, _)) in tracts.iter().enumerate() {
                if s + e > m || e >= left_end || e + FLANK_MARGIN > max_t {
                    continue;
                }
                let (Some(ql), Some(qr)) = (
                    s.checked_sub(1).and_then(|k| matched_q.get(k).copied().flatten()),
                    matched_q.get(e).copied().flatten(),
                ) else {
                    continue;
                };
                if qr <= ql {
                    continue;
                }
                let sub = &clip[ql + 1..qr];
                if sub.len().abs_diff(e - s) <= SAME_SPAN_TOL && sub.iter().all(|&b| code(b).is_some()) {
                    obs[idx].push(sub.to_vec());
                }
            }
        }
    }
    if !right.is_empty() && tracts.iter().any(|&(s, e, _)| s + e > m) {
        let right_start = half.saturating_sub(band);
        let right_bb = &backbone[right_start..];
        let right_len = right_bb.len();
        for &read in &select_flank_reads(right) {
            let clip = &read[read.len().saturating_sub(right_len + band)..];
            let Some(ops) = align(clip, right_bb, Ends::FreeStart) else { continue };
            let mut matched_q: Vec<Option<usize>> = vec![None; right_len];
            let mut min_t = usize::MAX;
            for op in ops {
                if let Op::Pair(i, j) = op {
                    if clip[i] == right_bb[j] {
                        matched_q[j] = Some(i);
                        min_t = min_t.min(j);
                    }
                }
            }
            for (idx, &(s, e, _)) in tracts.iter().enumerate() {
                if s + e <= m || s < right_start + 1 {
                    continue;
                }
                let (ls, le) = (s - right_start, e - right_start);
                if min_t == usize::MAX || ls < min_t.saturating_add(FLANK_MARGIN) || le >= right_len {
                    continue;
                }
                let (Some(ql), Some(qr)) = (
                    ls.checked_sub(1).and_then(|k| matched_q.get(k).copied().flatten()),
                    matched_q.get(le).copied().flatten(),
                ) else {
                    continue;
                };
                if qr <= ql {
                    continue;
                }
                let sub = &clip[ql + 1..qr];
                if sub.len().abs_diff(e - s) <= SAME_SPAN_TOL && sub.iter().all(|&b| code(b).is_some()) {
                    obs[idx].push(sub.to_vec());
                }
            }
        }
    }
    let mut out = Vec::with_capacity(m);
    let mut at = 0;
    for (idx, &(s, e, p)) in tracts.iter().enumerate() {
        out.extend_from_slice(&backbone[at..s]);
        let own = &backbone[s..e];
        let list = &obs[idx];
        let quorum = span_cov[idx] >= crate::tile_polish::MIN_READS as usize
            && 2 * span_cov[idx] >= spanning.len()
            && list.len() >= crate::tile_polish::MIN_READS as usize;
        let shorter = list.iter().filter(|x| x.len() < own.len()).count();
        let longer = list.iter().filter(|x| x.len() > own.len()).count();
        let biased = if list.len() < 30 {
            4 * shorter >= 3 * list.len() || 4 * longer >= 3 * list.len()
        } else {
            20 * shorter >= 11 * list.len() || 20 * longer >= 11 * list.len()
        };
        if quorum && biased {
            let mut lens: Vec<usize> = list.iter().map(Vec::len).collect();
            lens.sort_unstable();
            let med_len = lens[lens.len() / 2];
            let tol = p / 2;
            let mut counts: FxHashMap<&[u8], usize> = FxHashMap::default();
            for seq in list {
                if seq.len().abs_diff(med_len) <= tol {
                    *counts.entry(seq.as_slice()).or_default() += 1;
                }
            }
            if let Some((chosen, _)) = counts.into_iter().max_by(|a, b| {
                a.1.cmp(&b.1)
                    .then_with(|| b.0.len().abs_diff(med_len).cmp(&a.0.len().abs_diff(med_len)))
                    .then_with(|| b.0.cmp(a.0))
            }) {
                out.extend_from_slice(chosen);
            } else {
                out.extend_from_slice(own);
            }
        } else {
            out.extend_from_slice(own);
        }
        at = e;
    }
    out.extend_from_slice(&backbone[at..]);
    out
}

fn polish_disagreeing_span(
    hay: &[u8], anchor: &[u8], laid: usize, median: usize, agree: &[Vec<u8>],
    left: &[Vec<u8>], right: &[Vec<u8>],
) -> Option<(Vec<u8>, usize)> {
    // The graph has already selected a circle in the read length class. Polish
    // within that class, never rebuild it to a different repeat-copy length
    // using partial spans or reads from another class.
    if laid > MAX_GAP || laid.abs_diff(median) > SAME_SPAN_TOL {
        return None;
    }
    let reads: Vec<_> = agree.iter().filter(|s| s.len().abs_diff(laid) <= SAME_SPAN_TOL)
        .map(|s| s.as_slice()).collect();
    if reads.len() < crate::tile_polish::MIN_READS as usize {
        return None;
    }
    let start = hay.windows(anchor.len()).position(|w| w == anchor)? + anchor.len();
    let backbone = hay.get(start..start + laid)?;
    let polished = polish_span_alleles(backbone, &reads);
    let gap = polish_span_repeat_tracts(&polished, &reads, left, right);
    (gap != backbone && gap.len().abs_diff(laid) <= SAME_SPAN_TOL).then_some((gap, reads.len()))
}

fn write_filled_gap(
    mut rep: FillReport, out: &Path, header: &str, anchor: &[u8], gap: &[u8],
    agreeing: usize, reason: &str,
) -> Result<Option<FillReport>> {
    rep.filled_gap = Some(gap.len());
    rep.filled = true;
    rep.agreeing = agreeing;
    rep.reason = reason.into();
    let seq = [anchor, gap].concat();
    let mut text = format!(">{}\n", header_tokens(header, seq.len(), agreeing));
    for c in seq.chunks(80) {
        text.push_str(std::str::from_utf8(c)?);
        text.push('\n');
    }
    std::fs::write(out, text)?;
    Ok(Some(rep))
}

/// Rebuild the gap of the single molecule of `fasta` (see the module); `anchors` are the
/// linearization's anchor segments (name, sequence). Writes `out` only when the gap is rebuilt
/// and returns the report either way (None: not a single molecule).
pub fn fill(fasta: &Path, anchors: &[(String, Vec<u8>)], reads: &[PathBuf], out: &Path) -> Result<Option<FillReport>> {
    let mut recs: Vec<(String, Vec<u8>)> = Vec::new();
    for line in std::fs::read_to_string(fasta)?.lines() {
        if let Some(h) = line.strip_prefix('>') {
            recs.push((h.to_string(), Vec::new()));
        } else if let Some(r) = recs.last_mut() {
            r.1.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if recs.len() != 1 {
        return Ok(None);
    }
    let (header, mol) = &recs[0];
    let circular = header.split(' ').any(|f| f == "circular=true");
    let mut rep = FillReport {
        molecule: header.split(' ').next().unwrap_or("").to_string(),
        molecule_length: mol.len(),
        circular,
        ..Default::default()
    };
    // the longest anchor found whole in the molecule, either strand (a circle is searched doubled)
    let hay: Vec<u8> = if circular { [mol.as_slice(), mol.as_slice()].concat() } else { mol.clone() };
    let find = |needle: &[u8]| hay.windows(needle.len()).position(|w| w == needle);
    let mut best: Option<(&String, Vec<u8>, usize)> = None;
    for (name, seq) in anchors {
        let seq = seq.to_ascii_uppercase();
        if seq.len() < 2 * FLANK || seq.len() > mol.len() || best.as_ref().is_some_and(|b| b.1.len() >= seq.len()) {
            continue;
        }
        for s in [seq.clone(), revcomp(&seq)] {
            if let Some(p) = find(&s) {
                best = Some((name, s, p));
                break;
            }
        }
    }
    let Some((name, anchor, at)) = best else {
        rep.reason = "no anchor found whole in the molecule".into();
        return Ok(Some(rep));
    };
    rep.anchor = name.clone();
    rep.anchor_length = anchor.len();
    if (anchor.len() as f64) < MIN_ANCHOR_SHARE * mol.len() as f64 {
        rep.reason = "anchor under the share of the molecule".into();
        return Ok(Some(rep));
    }
    let _ = at;
    // The anchor's ends may lie in the repeat (an array's partial copy joined to it): their words
    // are read once per copy, and a read places a flank at whichever copy it holds. Haliclona
    // indistincta (random draw, recruited reads alone): the linear 19,246 bp u0 began and ended in
    // its 1,454 bp unit, and 21 reads "spanned" a gap of 0 bp of the 5,818 the array holds. The
    // anchor is trimmed to the stretch whose words are read at single-copy depth at both ends.
    // per word: times read, reads that hold it, reads that hold it twice or more (a tandem unit's
    // word recurs within one read; depth alone is not enough: Haliclona's array ends were read
    // 160 times against an anchor median of 108, its single-copy stretches 45-144)
    let mut in_reads: FxHashMap<Vec<u8>, u32> = anchor.windows(K).map(|w| (w.to_vec(), 0)).collect();
    let mut held: FxHashMap<Vec<u8>, (u32, u32)> = FxHashMap::default();
    for path in reads {
        for_each_rec(path, |r| {
            let fw = r.seq.to_ascii_uppercase();
            let rc = revcomp(&fw);
            let mut here: FxHashMap<&[u8], u32> = FxHashMap::default();
            for read in [&fw, &rc] {
                for w in read.windows(K) {
                    if let Some(c) = in_reads.get_mut(w) {
                        *c += 1;
                        *here.entry(w).or_default() += 1;
                    }
                }
            }
            for (w, n) in here {
                let e = held.entry(w.to_vec()).or_default();
                e.0 += 1;
                if n >= 2 {
                    e.1 += 1;
                }
            }
        })?;
    }
    let recurs = |w: &[u8]| {
        held.get(w).is_some_and(|&(n, twice)| twice >= MIN_RECURRING_READS && f64::from(twice) >= RECURRING_SHARE * f64::from(n))
    };
    let mut seen: Vec<u32> = in_reads.values().copied().filter(|&c| c > 0).collect();
    if seen.is_empty() {
        rep.reason = "no read holds the anchor".into();
        return Ok(Some(rep));
    }
    seen.sort_unstable();
    let single = f64::from(seen[seen.len() / 2]) * SINGLE_COPY_FOLD;
    let single_copy: Vec<bool> = anchor
        .windows(K)
        .map(|w| {
            let c = in_reads[w];
            c > 0 && f64::from(c) <= single && !recurs(w)
        })
        .collect();
    let window_ok = |s: usize| {
        let ok = single_copy[s..s + FLANK - K + 1].iter().filter(|&&x| x).count();
        ok as f64 >= SINGLE_COPY_SHARE * (FLANK - K + 1) as f64
    };
    let max_trim = (MAX_TRIM_SHARE * anchor.len() as f64) as usize;
    let Some(start) = (0..=max_trim.min(anchor.len() - FLANK)).find(|&s| window_ok(s)) else {
        rep.reason = "the anchor's start is not single copy".into();
        return Ok(Some(rep));
    };
    let Some(end) = (0..=max_trim)
        .map(|t| anchor.len() - t)
        .filter(|&e| e >= start + 2 * FLANK)
        .find(|&e| window_ok(e - FLANK))
    else {
        rep.reason = "the anchor's end is not single copy".into();
        return Ok(Some(rep));
    };
    // The flanks place the reads; the anchor's last and first `MARGIN` bp are rebuilt with the gap
    // (an assembly error at the anchor's very end is voted by the reads too: Sarcophaga
    // caerulescens' anchor ended two A short in a run 11 bp from its end, read by every read across)
    let flanked: Vec<u8> = anchor[start..end].to_vec();
    let anchor: Vec<u8> = flanked[MARGIN..flanked.len() - MARGIN].to_vec();
    rep.anchor_trimmed = rep.anchor_length - anchor.len();
    rep.laid_gap = circular.then(|| mol.len() - anchor.len());
    // words unique in the molecule, both strands (a flank's copy of a repeat places nothing)
    let mut count: FxHashMap<&[u8], u32> = FxHashMap::default();
    let rc_hay = revcomp(&hay);
    for w in hay.windows(K).chain(rc_hay.windows(K)) {
        *count.entry(w).or_default() += 1;
    }
    if circular {
        // the doubled circle holds every word twice
        for v in count.values_mut() {
            *v = v.div_ceil(2);
        }
    }
    let left_words = word_index(&flanked[flanked.len() - FLANK..], &count);
    let right_words = word_index(&flanked[..FLANK], &count);
    let m = MARGIN as i64;
    let (mut spanning, mut left, mut right) = (Vec::new(), Vec::new(), Vec::new());
    for path in reads {
        for_each_rec(path, |r| {
            let fw = r.seq.to_ascii_uppercase();
            let rc = revcomp(&fw);
            for read in [fw, rc] {
                let l = place(&read, &left_words, true);
                let rr = place(&read, &right_words, false);
                let n = read.len() as i64;
                // each read from MARGIN before the left flank's end to MARGIN after the right's start
                match (l, rr) {
                    (Some(l), Some(r)) if r >= l && l - m >= 0 && r + m <= n => {
                        spanning.push(read[(l - m) as usize..(r + m) as usize].to_vec());
                    }
                    (Some(l), None) if l - m >= 0 && n - l >= MIN_ENTRY as i64 => left.push(read[(l - m) as usize..].to_vec()),
                    (None, Some(r)) if r + m <= n && r >= MIN_ENTRY as i64 => right.push(read[..(r + m) as usize].to_vec()),
                    _ => {}
                }
            }
        })?;
    }
    rep.spanning_gaps = spanning.iter().map(Vec::len).collect();
    rep.spanning_gaps.sort_unstable();
    rep.entering_left = left.len();
    rep.entering_right = right.len();
    if spanning.len() < MIN_SPANNING {
        rep.reason = format!("{} reads across the gap", spanning.len());
        return Ok(Some(rep));
    }
    let median = rep.spanning_gaps[rep.spanning_gaps.len() / 2];
    let tol = |x: usize| (0.05 * x as f64).max(50.0);
    let agree: Vec<Vec<u8>> = spanning
        .into_iter()
        .filter(|s| (s.len() as f64 - median as f64).abs() <= tol(median))
        .collect();
    rep.majority_gap = Some(median);
    rep.agreeing = agree.len();
    if (agree.len() as f64) < AGREE_SHARE * rep.spanning_gaps.len() as f64 || agree.len() < MIN_SPANNING {
        if let Some((gap, n)) = rep.laid_gap.and_then(|laid| polish_disagreeing_span(&hay, &anchor, laid, median, &agree, &left, &right)) {
            return write_filled_gap(rep, out, header, &anchor, &gap, n, "gap polished within the laid length class");
        }
        rep.reason = "the reads across the gap disagree on its length".into();
        return Ok(Some(rep));
    }
    if median > MAX_GAP {
        rep.reason = "gap longer than the longest rebuilt".into();
        return Ok(Some(rep));
    }
    // A laid gap of about the reads' length is still checked against them when no read across it
    // has its length (within 1 bp): a short tandem repeat laid a few units short is within the
    // tolerance. Bibio marci (real first 0.9 Gbp): laid 4,093 bp, the two reads across 4,096 and
    // 4,097, PMAT2 and the random draw two (AT)n units longer.
    let mut laid_seq: Option<Vec<u8>> = None;
    if let Some(laid) = rep.laid_gap {
        if (laid as f64 - median as f64).abs() <= tol(median) {
            // a read across the gap holds the laid length (within 1 bp); lying between the
            // reads' shortest and longest is not that (4,090 and 4,110 do not hold 4,100)
            if laid_held(&agree.iter().map(Vec::len).collect::<Vec<_>>(), laid) {
                rep.reason = "the laid gap has the reads' length".into();
                return Ok(Some(rep));
            }
            // the molecule's own bases between the anchor's end and its start
            let pos = hay.windows(anchor.len()).position(|w| w == anchor.as_slice());
            laid_seq = pos.map(|p| hay[p + anchor.len()..p + anchor.len() + laid].to_vec());
            if laid_seq.is_none() {
                rep.reason = "the trimmed anchor is not in the molecule".into();
                return Ok(Some(rep));
            }
        }
    }
    let gap = consensus(&agree, &left, &right);
    if (gap.len() as f64 - median as f64).abs() > tol(median) {
        rep.reason = format!("consensus of {} bp off the reads' {} bp", gap.len(), median);
        return Ok(Some(rep));
    }
    if laid_seq.as_ref().is_some_and(|l| *l == gap) {
        rep.reason = "the reads' consensus is the laid gap".into();
        return Ok(Some(rep));
    }
    write_filled_gap(rep, out, header, &anchor, &gap, agree.len(), "gap rebuilt from the reads")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: &mut u64) -> u64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *seed >> 33
    }

    fn random(n: usize, seed: &mut u64) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(lcg(seed) % 4) as usize]).collect()
    }

    #[test]
    fn global_alignment_finds_one_insertion() {
        let b = b"ACGTACGTTTGCA".to_vec();
        let a = b"ACGTACGATTTGCA".to_vec();
        let ops = align(&a, &b, Ends::Global).unwrap();
        assert_eq!(ops.iter().filter(|o| matches!(o, Op::Ins(_))).count(), 1);
        assert_eq!(ops.iter().filter(|o| matches!(o, Op::Del(_))).count(), 0);
    }

    #[test]
    fn consensus_outvotes_single_read_errors() {
        let mut seed = 7;
        let truth = random(2000, &mut seed);
        let mut reads = Vec::new();
        for r in 0..5usize {
            let mut s = truth.clone();
            let p = 100 + 300 * r;
            s.remove(p); // one deletion per read, each elsewhere
            reads.push(s);
        }
        assert_eq!(consensus(&reads, &[], &[]), truth);
    }

    /// A homopolymer run one base long in the backbone (two of three spanning reads), and right
    /// in the reads entering from either side: the run comes back to the reads' length, because
    /// reads from the right put the missing base in the same column as reads from the left.
    #[test]
    fn reads_from_both_sides_vote_a_homopolymer_run_in_one_column() {
        let mut seed = 17;
        let left_half = random(700, &mut seed);
        let right_half = random(700, &mut seed);
        let truth: Vec<u8> = [left_half.as_slice(), b"TTTTTTTT", &right_half].concat();
        let long: Vec<u8> = [left_half.as_slice(), b"TTTTTTTTT", &right_half].concat();
        let spanning = vec![long.clone(), long, truth.clone()];
        let left: Vec<Vec<u8>> = (0..6).map(|i| truth[..900 + 20 * i].to_vec()).collect();
        let right: Vec<Vec<u8>> = (0..6).map(|i| truth[500 - 20 * i..].to_vec()).collect();
        assert_eq!(consensus(&spanning, &left, &right), truth);
    }

    /// N in reads abstains: two of three reads with N at a base do not delete it (N and a
    /// deletion are not one vote).
    #[test]
    fn n_in_reads_does_not_vote_a_base_away() {
        let mut seed = 53;
        let truth = random(800, &mut seed);
        let mut with_n = truth.clone();
        with_n[400] = b'N';
        let spanning = vec![truth.clone(), with_n.clone(), with_n];
        assert_eq!(consensus(&spanning, &[], &[]), truth);
    }

    /// The laid length is held by a read within 1 bp of it, not by lying between the reads.
    #[test]
    fn a_laid_gap_is_held_only_by_a_read_of_its_length() {
        assert!(!laid_held(&[4090, 4110], 4100));
        assert!(laid_held(&[4090, 4101], 4100));
        assert!(laid_held(&[4100], 4100));
    }

    /// A 22-base run read 21 to 25 times over: the most common length wins although no single
    /// column has a majority.
    #[test]
    fn a_long_run_takes_the_reads_most_common_length() {
        let mut seed = 41;
        let a = random(600, &mut seed);
        let b = random(600, &mut seed);
        let with = |n: usize| -> Vec<u8> { [a.as_slice(), &vec![b'A'; n], &b].concat() };
        // backbone (median by length): 22; reads 21, 22, 23 x4, 24, 25
        let spanning: Vec<Vec<u8>> = [22, 22, 22, 21, 23, 23, 23, 23, 24, 25].iter().map(|&n| with(n)).collect();
        assert_eq!(consensus(&spanning[..3], &[], &[]), with(22));
        let mut s2 = spanning.clone();
        s2.truncate(10);
        // the backbone is the median read; with four reads at 23 and three at 22, 23 wins
        let got = consensus(&s2, &[], &[]);
        assert_eq!(got, with(23));
    }

    /// A gap that begins and ends inside homopolymer runs the backbone holds short: the reads'
    /// extra bases before its first base and after its last are voted in too.
    #[test]
    fn runs_at_the_gap_ends_are_voted_too() {
        let mut seed = 29;
        let middle = random(1200, &mut seed);
        let truth: Vec<u8> = [b"AAAAAA".as_slice(), &middle, b"TTTTTT"].concat();
        let short: Vec<u8> = [b"AAAA".as_slice(), &middle, b"TTTTT"].concat();
        let spanning = vec![short.clone(), short, truth.clone(), truth.clone(), truth.clone()];
        let mut by_len = spanning.clone();
        by_len.sort_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
        // the median read is a true one here; make the backbone the short one by length order
        let spanning = vec![by_len[0].clone(), by_len[1].clone(), by_len[2].clone()];
        let left: Vec<Vec<u8>> = (0..5).map(|i| truth[..800 + 30 * i].to_vec()).collect();
        let right: Vec<Vec<u8>> = (0..5).map(|i| truth[400 - 30 * i..].to_vec()).collect();
        assert_eq!(consensus(&spanning, &left, &right), truth);
    }

    /// Reads of one length that differ, in any order: the same consensus (no first-come backbone).
    #[test]
    fn consensus_does_not_depend_on_read_order() {
        let mut seed = 3;
        let truth = random(1500, &mut seed);
        let mut reads = Vec::new();
        for r in 0..4usize {
            let mut s = truth.clone();
            let p = 200 + 250 * r;
            s[p] = if s[p] == b'A' { b'C' } else { b'A' }; // one substitution each, same length
            reads.push(s);
        }
        let first = consensus(&reads, &[], &[]);
        assert_eq!(first, truth);
        for rot in 1..4 {
            let mut r = reads.clone();
            r.rotate_left(rot);
            r.reverse();
            assert_eq!(consensus(&r, &[], &[]), first);
        }
    }

    /// A circle whose 1,000 bp gap the molecule lays at 400: three reads across it rebuild it.
    #[test]
    fn a_gap_the_reads_hold_longer_is_rebuilt() {
        let mut seed = 11;
        let anchor = random(6000, &mut seed);
        let gap = random(1000, &mut seed);
        let dir = std::env::temp_dir().join(format!("ovasm-span-fill-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mol = [anchor.as_slice(), &gap[..400]].concat();
        std::fs::write(dir.join("m.fa"), format!(">linear circular=true length={}\n{}\n", mol.len(), String::from_utf8(mol).unwrap())).unwrap();
        let circle = [anchor.as_slice(), gap.as_slice(), anchor.as_slice()].concat();
        let mut fq = String::new();
        for (i, start) in [5000usize, 5200, 5400].iter().enumerate() {
            let s = &circle[*start..start + 2500];
            fq.push_str(&format!("@r{i}\n{}\n+\n{}\n", String::from_utf8(s.to_vec()).unwrap(), "I".repeat(s.len())));
        }
        std::fs::write(dir.join("r.fq"), fq).unwrap();
        let rep = fill(&dir.join("m.fa"), &[("u0".into(), anchor.clone())], &[dir.join("r.fq")], &dir.join("o.fa"))
            .unwrap()
            .unwrap();
        assert!(rep.filled, "{rep:?}");
        // the gap and the anchor's last and first MARGIN bp
        assert_eq!(rep.filled_gap, Some(1000 + 2 * MARGIN));
        let out = std::fs::read_to_string(dir.join("o.fa")).unwrap();
        assert!(out.starts_with(">linear circular=true length=7000"));
        let seq: String = out.lines().skip(1).collect();
        let truth = [anchor.as_slice(), gap.as_slice()].concat();
        assert_eq!(seq.len(), truth.len());
        assert!([seq.as_bytes(), seq.as_bytes()].concat().windows(truth.len()).any(|w| w == truth.as_slice()));
        // the molecule already of the reads' length is left alone
        std::fs::copy(dir.join("o.fa"), dir.join("m2.fa")).unwrap();
        let again = fill(&dir.join("m2.fa"), &[("u0".into(), anchor)], &[dir.join("r.fq")], &dir.join("o2.fa"))
            .unwrap()
            .unwrap();
        assert!(!again.filled);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_mixture_of_repeat_lengths_does_not_vote_for_a_single_indel() {
        let mut seed = 971;
        let backbone = random(600, &mut seed);
        let mut expected = backbone.clone();
        expected[100] = if backbone[100] == b'A' { b'C' } else { b'A' };
        let mut reads = Vec::new();
        for i in 0..8 {
            let mut s = expected.clone();
            if i < 6 {
                let insert = if i < 3 { b"T".as_slice() } else { b"TT".as_slice() };
                s.splice(300..300, insert.iter().copied());
            }
            reads.push(s);
        }
        let refs: Vec<_> = reads.iter().map(|s| s.as_slice()).collect();
        assert_eq!(polish_span_alleles(&backbone, &refs), expected);
    }

    #[test]
    fn a_skewed_tandem_repeat_in_a_length_class_polishes_to_median_length() {
        let mut seed = 733;
        let left = b"GTCGATGCCGATTAGCGCTAGTAGCTGACTAGCTGACGTAGCTGACTAGCTGACCATGCA".to_vec();
        let mid = b"GCTAGCATGCTAGCTGATCGATCGATGCTAGCATCGATGCTAGCTAGCATCGATCGTAGCTA".to_vec();
        let mid2 = b"CGATCGATCGATCGATGCGCTAGCGATCGATGCGATGCGATCGATGCGATCGATGCTAGCAT".to_vec();
        let right = b"TGCATGCCGATTAGCGCTAGTAGCTGACTAGCTGACGTAGCTGACTAGCTGACCATGCG".to_vec();
        let rep = |ta_pairs: usize| -> Vec<u8> { b"TA".repeat(ta_pairs) };
        let flanks_comp = |a_n: usize, ta_pairs: usize| -> Vec<u8> {
            [b"ATTC".as_slice(), &vec![b'A'; a_n], &rep(ta_pairs), b"TTAAC".as_slice()].concat()
        };
        // tract1: 7/8 (87.5% >= 75%) longer -> polished to median clean sequence (17 pairs).
        // tract2: homopolymer-flanked ATTC AAAAA (TA)_n TTAAC where 8/8 (100%) are shorter
        //         and 1 error read sits at exact med_len=36, while clean mode is len=37 (A_3 + TA_15 + TTAA).
        // tract3: only 5/8 (62.5% < 75%) longer -> left unchanged.
        let backbone = [
            left.as_slice(),
            &rep(12),
            &mid,
            &flanks_comp(5, 17),
            &mid2,
            &rep(15),
            &right,
        ]
        .concat();
        let mut reads = Vec::new();
        let t1_pairs = [12, 16, 17, 17, 17, 18, 18, 19];
        // Clean sequences for tract2 have lengths [33, 35, 35, 37, 37, 37, 39], plus 1 error seq of len 36:
        // sorted lengths: [33, 35, 35, 36, 37, 37, 37, 39] -> med_len=37 (wait: idx 4 is 37; make idx 4=36 with 39->35 or error=36 at [33,33,35,35,36,37,37,37] -> med_len=36!)
        let t2_variants: Vec<Vec<u8>> = vec![
            flanks_comp(3, 13), // 3+26+5+4 = 38? wait: len(ATTC..TTAAC): A_3 + TA*13(26) + TTAA(4) = 33
            flanks_comp(3, 13), // 33
            flanks_comp(3, 14), // 35
            flanks_comp(3, 14), // 35
            // 1 error read at len 36 inside tol=1 of clean mode len 37
            [b"ATTC".as_slice(), b"AAA", b"TATATTATATATATATATATATATATAT", b"TTAAC"].concat(), // 4+3+28+5 -> inside C..C: 3+28+4=35? Wait A_4 + TA*14(28) + TTAA(4)=36!
            flanks_comp(3, 15), // 37
            flanks_comp(3, 15), // 37
            flanks_comp(3, 15), // 37
        ];
        //Wait: make t2_variants[4] exact length 36 (`A_4 + (TA)*14 + TTAA`) cleanly: flanks_comp(4, 14) = 4+28+4 = 36 (1 read), while flanks_comp(3, 15) = 37 (3 reads)!
        let mut t2_variants = t2_variants;
        t2_variants[4] = flanks_comp(4, 14);
        let t3_pairs = [14, 15, 15, 16, 16, 16, 16, 16]; // 5/8 = 62.5% < 75% -> unchanged
        for i in 0..8 {
            reads.push(
                [
                    left.as_slice(),
                    &rep(t1_pairs[i]),
                    &mid,
                    &t2_variants[i],
                    &mid2,
                    &rep(t3_pairs[i]),
                    &right,
                ]
                .concat(),
            );
        }
        let expected = [
            left.as_slice(),
            &rep(17),
            &mid,
            &flanks_comp(3, 15),
            &mid2,
            &rep(15),
            &right,
        ]
        .concat();
        let refs: Vec<_> = reads.iter().map(|s| s.as_slice()).collect();
        let got = polish_span_repeat_tracts(&backbone, &refs, &[], &[]);
        assert_eq!(got, expected);
        let plain = random(500, &mut seed);
        let plain_reads = vec![plain.clone(); 6];
        let plain_refs: Vec<_> = plain_reads.iter().map(|s| s.as_slice()).collect();
        assert_eq!(polish_span_repeat_tracts(&plain, &plain_refs, &[], &[]), plain);
    }

    #[test]
    fn flank_entering_reads_polish_skewed_repeat_tracts_on_each_half() {
        let mut seed = 887;
        let f1 = random(120, &mut seed);
        let mid = random(300, &mut seed);
        let f2 = random(120, &mut seed);
        let rep = |ta: usize| b"TA".repeat(ta);
        // Backbone: left-half tract has 12 pairs, right-half tract has 12 pairs.
        let backbone = [f1.as_slice(), &rep(12), &mid, &rep(12), &f2].concat();
        // Spanning reads (8) cover both tracts evenly around 14-15 pairs (insufficient <75% on small N),
        // wait: give 8 spanning reads half 12, half 15 (only 50% biased -> not triggered alone),
        // while 25 left-entering reads strongly hold 16-18 pairs on left tract (median 17),
        // and 25 right-entering reads strongly hold 16-18 pairs on right tract (median 17).
        let span_vals = [12, 12, 12, 12, 17, 17, 17, 17];
        let spanning: Vec<Vec<u8>> = span_vals
            .iter()
            .map(|&n| [f1.as_slice(), &rep(n), &mid, &rep(n), &f2].concat())
            .collect();
        let left_vals = [12, 15, 16, 16, 17, 17, 17, 17, 17, 18, 18, 18, 18, 18, 16, 17, 17, 17, 17, 17, 18, 18, 16, 17, 17];
        let left: Vec<Vec<u8>> = left_vals
            .iter()
            .map(|&n| [f1.as_slice(), &rep(n), &mid[..80]].concat())
            .collect();
        let right_vals = left_vals;
        let right: Vec<Vec<u8>> = right_vals
            .iter()
            .map(|&n| [&mid[mid.len() - 80..], &rep(n), &f2].concat())
            .collect();
        let refs: Vec<_> = spanning.iter().map(|s| s.as_slice()).collect();
        let expected = [f1.as_slice(), &rep(17), &mid, &rep(17), &f2].concat();
        assert_eq!(polish_span_repeat_tracts(&backbone, &refs, &left, &right), expected);
    }

    #[test]
    fn a_closed_path_is_polished_within_its_length_class() {
        let mut seed = 481;
        let anchor = random(6000, &mut seed);
        let mut gap = random(1400, &mut seed);
        let mut draft = gap.clone();
        draft[500] = if gap[500] == b'A' { b'C' } else { b'A' };
        let circle = [anchor.as_slice(), draft.as_slice()].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-span-polish-class-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let input = format!(">linear circular=true length={}\n{}\n", circle.len(), String::from_utf8(circle).unwrap());
        std::fs::write(dir.join("m.fa"), input).unwrap();
        let mut fq = String::new();
        let mut add = |i: usize, g: &[u8]| {
            let seq = [&anchor[5000..], g, &anchor[..1000]].concat();
            fq.push_str(&format!("@r{i}\n{}\n+\n{}\n", std::str::from_utf8(&seq).unwrap(), "I".repeat(seq.len())));
        };
        for i in 0..7 { add(i, &gap); }
        let truth = [anchor.as_slice(), gap.as_slice()].concat();
        gap.splice(250..250, random(603, &mut seed));
        for i in 7..12 { add(i, &gap); }
        std::fs::write(dir.join("r.fq"), fq).unwrap();
        let anchors = [("u0".into(), anchor)];
        let out = dir.join("o.fa");
        let rep = fill(&dir.join("m.fa"), &anchors, &[dir.join("r.fq")], &out).unwrap().unwrap();
        assert!(rep.filled, "{rep:?}");
        assert_eq!(rep.reason, "gap polished within the laid length class");
        let seq: String = std::fs::read_to_string(&out).unwrap().lines().skip(1).collect();
        assert_eq!(seq.len(), truth.len());
        assert!([seq.as_bytes(), seq.as_bytes()].concat().windows(truth.len()).any(|w| w == truth.as_slice()));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// The Haliclona shape: a linear anchor U S U whose ends are copies of a 300 bp tandem unit
    /// the circle holds four times (S U U U U). Reads from one end into the other must not close
    /// it at the unit junction (0 bp); the ends are left to the gap and the circle has its length.
    #[test]
    fn anchor_ends_in_a_tandem_unit_do_not_close_at_the_unit_junction() {
        let mut seed = 23;
        let unit = random(300, &mut seed);
        let s = random(6000, &mut seed);
        let circle: Vec<u8> = [s.as_slice(), &unit, &unit, &unit, &unit].concat();
        let anchor: Vec<u8> = [unit.as_slice(), &s, &unit].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-span-fill-unit-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("m.fa"), format!(">linear circular=false length={}\n{}\n", anchor.len(), String::from_utf8(anchor.clone()).unwrap())).unwrap();
        let twice = [circle.as_slice(), &circle].concat();
        let mut fq = String::new();
        for (i, start) in [4800usize, 4900, 5000, 5100].iter().enumerate() {
            let r = &twice[*start..start + 3800];
            fq.push_str(&format!("@r{i}\n{}\n+\n{}\n", String::from_utf8(r.to_vec()).unwrap(), "I".repeat(r.len())));
        }
        std::fs::write(dir.join("r.fq"), fq).unwrap();
        let rep = fill(&dir.join("m.fa"), &[("u0".into(), anchor)], &[dir.join("r.fq")], &dir.join("o.fa"))
            .unwrap()
            .unwrap();
        assert!(rep.anchor_trimmed > 0, "{rep:?}");
        if rep.filled {
            let out = std::fs::read_to_string(dir.join("o.fa")).unwrap();
            let seq: String = out.lines().skip(1).collect();
            assert_eq!(seq.len(), circle.len(), "{rep:?}");
            let doubled = [seq.as_bytes(), seq.as_bytes()].concat();
            assert!(doubled.windows(circle.len()).any(|w| w == circle.as_slice()));
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
