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
//! agree, or where the anchor is under `MIN_ANCHOR_SHARE` of the molecule.

use std::path::{Path, PathBuf};

use anyhow::Result;
use rustc_hash::FxHashMap;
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

/// Banded edit-distance alignment of `a` (read) to `b` (backbone), both from their first base;
/// `free_end`: it ends where either runs out (a read that stops inside the backbone, or a
/// backbone shorter than the read), otherwise at both ends.
fn align(a: &[u8], b: &[u8], free_end: bool) -> Option<Vec<Op>> {
    let (n, m) = (a.len() as i64, b.len() as i64);
    if n == 0 || m == 0 {
        return None;
    }
    let (lo, hi) = if free_end {
        (-BAND, BAND)
    } else {
        ((m - n).min(0) - BAND, (m - n).max(0) + BAND)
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
            if i == 0 && j == 0 {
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
    let (mut i, mut j) = if free_end {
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
    while i > 0 || j > 0 {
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

fn code(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

impl Votes {
    fn new(m: usize) -> Self {
        Votes { base: vec![[0; 5]; m], ins: vec![FxHashMap::default(); m + 1], ins_cover: vec![0; m + 1] }
    }

    /// One read's alignment (`ops` from `align`); `rev`: read and backbone were both reversed.
    fn add(&mut self, read: &[u8], ops: &[Op], m: usize, rev: bool) {
        let jmap = |j: usize| if rev { m - 1 - j } else { j };
        // insertion strings by slot: slot s lies before backbone base s (s = m: after the last)
        let mut slots: FxHashMap<usize, Vec<u8>> = FxHashMap::default();
        let (mut first, mut last) = (usize::MAX, 0usize);
        let mut pending: Vec<u8> = Vec::new();
        let mut prev_j: Option<usize> = None;
        for op in ops {
            match *op {
                Op::Pair(i, j) => {
                    self.base[jmap(j)][code(read[i])] += 1;
                    if prev_j.is_some() && !pending.is_empty() {
                        slots.insert(j, std::mem::take(&mut pending));
                    }
                    pending.clear();
                    prev_j = Some(j);
                    first = first.min(j);
                    last = last.max(j);
                }
                Op::Ins(i) => pending.push(read[i]),
                Op::Del(j) => {
                    self.base[jmap(j)][4] += 1;
                    if prev_j.is_some() && !pending.is_empty() {
                        slots.insert(j, std::mem::take(&mut pending));
                    }
                    pending.clear();
                    prev_j = Some(j);
                    first = first.min(j);
                    last = last.max(j);
                }
            }
        }
        if first == usize::MAX {
            return;
        }
        // slots strictly inside the aligned stretch are seen (empty or not) by this read
        for s in first + 1..=last {
            let (slot, ins) = match slots.remove(&s) {
                Some(mut x) => {
                    if rev {
                        x.reverse();
                        (m - s, x)
                    } else {
                        (s, x)
                    }
                }
                None => (if rev { m - s } else { s }, Vec::new()),
            };
            self.ins_cover[slot] += 1;
            if !ins.is_empty() {
                *self.ins[slot].entry(ins).or_default() += 1;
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

fn consensus(spanning: &[Vec<u8>], left: &[Vec<u8>], right: &[Vec<u8>]) -> Vec<u8> {
    // the median read by length, ties by sequence: the backbone does not depend on read order
    let mut by_len: Vec<&Vec<u8>> = spanning.iter().collect();
    by_len.sort_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    let mut backbone = by_len[by_len.len() / 2].clone();
    for _ in 0..ROUNDS {
        let m = backbone.len();
        let mut v = Votes::new(m);
        let rb: Vec<u8> = backbone.iter().rev().copied().collect();
        for s in spanning {
            if let Some(ops) = align(s, &backbone, false) {
                v.add(s, &ops, m, false);
            }
        }
        for s in left {
            let clip = &s[..s.len().min(m + BAND as usize)];
            if let Some(ops) = align(clip, &backbone, true) {
                v.add(clip, &ops, m, false);
            }
        }
        for s in right {
            let clip: Vec<u8> = s.iter().rev().take(m + BAND as usize).copied().collect();
            if let Some(ops) = align(&clip, &rb, true) {
                v.add(&clip, &ops, m, true);
            }
        }
        backbone = v.consensus(&backbone);
    }
    backbone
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
    rep.anchor_trimmed = anchor.len() - (end - start);
    let anchor: Vec<u8> = anchor[start..end].to_vec();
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
    let left_words = word_index(&anchor[anchor.len() - FLANK..], &count);
    let right_words = word_index(&anchor[..FLANK], &count);
    let (mut spanning, mut left, mut right) = (Vec::new(), Vec::new(), Vec::new());
    for path in reads {
        for_each_rec(path, |r| {
            let fw = r.seq.to_ascii_uppercase();
            let rc = revcomp(&fw);
            for read in [fw, rc] {
                let l = place(&read, &left_words, true);
                let rr = place(&read, &right_words, false);
                let n = read.len() as i64;
                match (l, rr) {
                    (Some(l), Some(r)) if r >= l && l >= 0 && r <= n => {
                        spanning.push(read[l as usize..r as usize].to_vec());
                    }
                    (Some(l), None) if l >= 0 && n - l >= MIN_ENTRY as i64 => left.push(read[l as usize..].to_vec()),
                    (None, Some(r)) if r <= n && r >= MIN_ENTRY as i64 => right.push(read[..r as usize].to_vec()),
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
    let (lo, hi) = (agree.iter().map(Vec::len).min().unwrap_or(0), agree.iter().map(Vec::len).max().unwrap_or(0));
    let mut laid_seq: Option<Vec<u8>> = None;
    if let Some(laid) = rep.laid_gap {
        if (laid as f64 - median as f64).abs() <= tol(median) {
            if laid + 1 >= lo && laid <= hi + 1 {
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
    rep.filled_gap = Some(gap.len());
    rep.filled = true;
    rep.reason = "gap rebuilt from the reads".into();
    let seq = [anchor.as_slice(), gap.as_slice()].concat();
    let mut text = format!(">{}\n", header_tokens(header, seq.len(), agree.len()));
    for c in seq.chunks(80) {
        text.push_str(std::str::from_utf8(c)?);
        text.push('\n');
    }
    std::fs::write(out, text)?;
    Ok(Some(rep))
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
        let ops = align(&a, &b, false).unwrap();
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
        assert_eq!(rep.filled_gap, Some(1000));
        let out = std::fs::read_to_string(dir.join("o.fa")).unwrap();
        assert!(out.starts_with(">linear circular=true length=7000"));
        let seq: String = out.lines().skip(1).collect();
        assert_eq!(seq.as_bytes(), [anchor.as_slice(), gap.as_slice()].concat().as_slice());
        // the molecule already of the reads' length is left alone
        std::fs::copy(dir.join("o.fa"), dir.join("m2.fa")).unwrap();
        let again = fill(&dir.join("m2.fa"), &[("u0".into(), anchor)], &[dir.join("r.fq")], &dir.join("o2.fa"))
            .unwrap()
            .unwrap();
        assert!(!again.filled);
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
