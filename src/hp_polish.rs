//! Homopolymer run lengths of noisy-read assemblies from the uncorrected reads
//! (`ovasm assemble polish`; `run ont` and `run hybrid` polish their molecules with it).
//!
//! Nanopore reads call homopolymer runs short far more often than long, at every strand alike, and
//! the k-mer self-correction keeps a read's short call where that call is itself a recurring,
//! solid k-mer: the molecules of Nipponbare ONT came out at 0.998 identity, 84% of the corrected
//! reads' remaining indels homopolymer deletions. Yet over many reads the most frequent call is the
//! true one: against the Nipponbare HiFi plastid, the mode of the raw ONT calls gave the true run
//! length at 99.94% of 13,916 runs read 10 times or more (length 8: 60% of calls exact, 34%
//! short; length 10: 32% exact, 54% short spread over several lengths). The rounded mean, as
//! `hpc::restore` takes, is biased short (length 10: mean 9.1).
//!
//! Each molecule is homopolymer-compressed. Every raw read, compressed too, is placed on it by the
//! exact compressed k-mers it shares with it (both orientations), each word extended along its
//! diagonal to the longest exact stretch. Compressed sequence is of low complexity and a lone
//! 19-word recurs: words alone put calls of other places on a run (Nipponbare plastid, A×5 at
//! 49,465: 35 of 70 word calls were "1", none by alignment); only a stretch of `STRETCH` exact
//! compressed bases places a read. Inside it the read's run at each position (the stretch's two
//! end runs aside) is an observation of the molecule's run there, once per read and position; a
//! read's first and last run are cut by its ends and do not count.
//!
//! A run read `MIN_OBSERVATIONS` times or more is judged. The most frequent call is still short at
//! the long runs (plastid T×7 at 7,223: 32 calls of 6, 30 of 7), so the calls are taken by
//! likelihood with the reads' own error model: P(call | true length), for A/T and G/C runs apart,
//! learned by hard EM from the runs' current lengths (first the mode), each run then given the
//! length of highest prior × likelihood, until no run changes. Short runs, read nearly always
//! exactly, anchor the model: the plastid's model gave length 7 read as 7 at 56%, as 6 at 21%;
//! homopolymer indels against the HiFi plastid went 236 (unpolished) → 110 (mode) → 51 (EM).
//! The compressed sequence itself is never changed.

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{bail, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;

use crate::recruit::read_batches;

/// Length of the exact compressed words that place a read (a compressed nanopore read of 91%
/// identity keeps about half of its 19-mers exact).
pub const WORD: usize = 19;
/// Fewest observations for a run to be judged.
pub const MIN_OBSERVATIONS: u32 = 10;
/// Reads are used until their bases reach this many times the molecules' length.
pub const MAX_DEPTH: f64 = 200.0;
/// Longest run length told apart; longer calls count here.
const MAX_RUN: usize = 63;
/// A read's exact word places it only with this many words (itself included) on diagonals at
/// most `DIAGONAL_SLACK` compressed bases apart (indels other than homopolymer ones shift it).
const MIN_WORDS_ON_DIAGONAL: usize = 3;
const DIAGONAL_SLACK: i64 = 20;
/// Fewest exact compressed bases in a row for a read's stretch to place it (40 and 80 placed the
/// plastid's runs alike; a lone 19-word misplaces).
pub const STRETCH: usize = 40;
/// Most rounds of the error model's EM.
const EM_ROUNDS: usize = 12;

#[derive(Default, Serialize, Clone)]
pub struct MoleculeReport {
    pub name: String,
    pub length_before: usize,
    pub length_after: usize,
    pub runs: usize,
    pub runs_judged: usize,
    pub runs_lengthened: usize,
    pub runs_shortened: usize,
    pub bases_added: usize,
    pub bases_removed: usize,
    /// (shallow polish) every run it changed or where the median and the model differ: where in
    /// the molecule before the polish, the base, its length before, the model's and the median's,
    /// and the calls as (length, reads)
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub shallow_runs: Vec<ShallowRun>,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct ShallowRun {
    pub at: usize,
    pub base: char,
    pub before: u32,
    pub model: u32,
    pub median: u32,
    pub calls: Vec<(u32, u32)>,
}

#[derive(Default, Serialize)]
pub struct PolishReport {
    pub reads: u64,
    pub read_bases: u64,
    pub reads_placed: u64,
    pub observations: u64,
    pub min_observations: u32,
    /// runs whose length the likelihood set apart from the most frequent call
    pub runs_moved_from_mode: usize,
    pub em_rounds: usize,
    /// (shallow polish) runs kept at their length because the error model and the lower median
    /// of their calls chose different lengths
    pub runs_held_model_and_median_apart: usize,
    /// P(call = L | true length L), A/T runs, lengths 1 to 12 (the learned model)
    pub at_exact_call_rate: Vec<f64>,
    pub molecules: Vec<MoleculeReport>,
    pub elapsed_seconds: f64,
}

struct Molecule {
    name: String,
    header: String,
    circular: bool,
    bases: Vec<u8>,
    runs: Vec<u32>,
    /// observation counts per position and run length
    seen: Vec<[u32; MAX_RUN + 1]>,
}

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// 2-bit words of `WORD` compressed bases with their start positions (windows holding N skipped).
fn words(seq: &[u8]) -> Vec<(usize, u64)> {
    let mask = (1u64 << (2 * WORD)) - 1;
    let mut out = Vec::new();
    let (mut v, mut valid) = (0u64, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        match code(b) {
            Some(c) => {
                v = ((v << 2) | c) & mask;
                valid += 1;
                if valid >= WORD {
                    out.push((i + 1 - WORD, v));
                }
            }
            None => valid = 0,
        }
    }
    out
}

fn revcomp_hpc(bases: &[u8], runs: &[u32]) -> (Vec<u8>, Vec<u32>) {
    (crate::evidence::revcomp(bases), runs.iter().rev().copied().collect())
}

/// Read a FASTA of molecules (header kept; `circular=true` in it marks a circle).
fn read_molecules(path: &Path) -> Result<Vec<Molecule>> {
    let text = fs::read_to_string(path)?;
    let mut out = Vec::new();
    let mut cur: Option<(String, Vec<u8>)> = None;
    let push = |h: String, s: Vec<u8>, out: &mut Vec<Molecule>| -> Result<()> {
        let (bases, runs) = crate::hpc::compress(&s)?;
        let n = bases.len();
        out.push(Molecule {
            name: h.split_whitespace().next().unwrap_or("").to_string(),
            circular: h.contains("circular=true"),
            header: h,
            bases,
            runs,
            seen: vec![[0; MAX_RUN + 1]; n],
        });
        Ok(())
    };
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            if let Some((h0, s0)) = cur.take() {
                push(h0, s0, &mut out)?;
            }
            cur = Some((h.to_string(), Vec::new()));
        } else if let Some((_, s)) = cur.as_mut() {
            s.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if let Some((h0, s0)) = cur.take() {
        push(h0, s0, &mut out)?;
    }
    Ok(out)
}

/// The lower median of a run's calls: the shortest length with at least half of them at or below it.
fn lower_median(seen: &[u32; MAX_RUN + 1]) -> Option<u32> {
    let total: u32 = seen.iter().sum();
    let mut below = 0;
    for (l, &v) in seen.iter().enumerate() {
        below += v;
        if total > 0 && 2 * below >= total {
            return Some(l as u32);
        }
    }
    None
}

/// The run length a position takes: the most frequent call when read `min_obs` times or more.
fn judge(current: u32, seen: &[u32; MAX_RUN + 1], min_obs: u32) -> Option<u32> {
    let total: u32 = seen.iter().sum();
    if total < min_obs {
        return None;
    }
    let top = *seen.iter().max().unwrap();
    if (current as usize) <= MAX_RUN && seen[current as usize] == top {
        return Some(current);
    }
    // the longest of the most frequent: nanopore errors are short calls
    let best = (1..=MAX_RUN).rev().find(|&l| seen[l] == top)?;
    Some(best as u32)
}

/// Run lengths by likelihood under the reads' own error model (hard EM). `runs` holds each judged
/// run's class (0 A/T, 1 G/C), its calls and its starting length (the mode); returns the lengths,
/// the rounds taken, and the model's exact-call rate of A/T lengths 1 to 12.
/// Known limitation: a length that no run starts at (the mode of its calls) is never chosen. Its
/// prior and its call table come from the same runs, the ones currently called that length, so
/// both are empty together; smoothing the prior changes nothing, and a table borrowed from the
/// length below, shifted a base, does not win either (runs all called 10 mix true 10s and 11s).
/// When a true 11 is read mostly as 10 the reads alone cannot tell it from a 10: with nanopore
/// reads alone the longest runs come out systematically short (Nipponbare ONT: exact-call rate 0
/// at 11 bp A/T). Telling them apart needs a parametric model of how the error grows with run
/// length, extrapolated from the short runs (not done). `run hybrid` judges the runs with its short
/// reads instead (see `longread::assemble`), which this does not affect.
fn em_fit(runs: &[(usize, &[u32; MAX_RUN + 1])], start: &[u32]) -> (Vec<u32>, usize, Vec<f64>, ErrorModel) {
    type Table = Vec<[f64; MAX_RUN + 1]>;
    let mut call = start.to_vec();
    let mut rounds = 0;
    let mut rate = Vec::new();
    let fit = |call: &[u32]| -> (Vec<Table>, Vec<Vec<f64>>, Vec<[f64; 13]>) {
        // counts of calls per (class, true length), and of lengths per class
        let mut counts = vec![vec![[0u64; MAX_RUN + 1]; MAX_RUN + 1]; 2];
        let mut prior = vec![vec![0u64; MAX_RUN + 1]; 2];
        for ((c, seen), &l) in runs.iter().zip(call) {
            let l = (l as usize).min(MAX_RUN);
            prior[*c][l] += 1;
            for (o, &v) in seen.iter().enumerate() {
                counts[*c][l][o] += v as u64;
            }
        }
        let mut exact = vec![[0.0; 13]; 2];
        let mut logp: Vec<Table> = vec![vec![[0.0; MAX_RUN + 1]; MAX_RUN + 1]; 2];
        let mut logprior = vec![vec![f64::NEG_INFINITY; MAX_RUN + 1]; 2];
        for c in 0..2 {
            let runs_c: u64 = prior[c].iter().sum();
            // Empirical probabilities P(o | l) before log, so sparse/unobserved long runs can
            // extrapolate smoothly from the highest well-sampled anchor length.
            let mut prob = vec![[0.0f64; MAX_RUN + 1]; MAX_RUN + 1];
            let mut anchor_l = 0usize;
            for l in 1..=MAX_RUN {
                if prior[c][l] > 0 {
                    logprior[c][l] = (prior[c][l] as f64 / runs_c as f64).ln();
                }
                let n: u64 = counts[c][l].iter().sum();
                let denom = n as f64 + 0.5 * (MAX_RUN + 1) as f64;
                for o in 0..=MAX_RUN {
                    prob[l][o] = (counts[c][l][o] as f64 + 0.5) / denom;
                }
                if l >= 4 && prior[c][l] >= 8 && n >= 80 {
                    anchor_l = l;
                }
            }
            // Parametric extrapolation for sparse/unobserved long runs (l > anchor_l):
            // 1. Geometric tail prior ratio r_c fit from adjacent well-sampled lengths (clamped to [0.15, 0.50]).
            // 2. Per-added-base slippage kernel: each extra homopolymer base is read as +1 base
            //    with probability (1 - q_del - q_ins), deleted (+0 shift, i.e. 1 short) with q_del,
            //    or over-called (+2 shift, i.e. 1 long) with q_ins, fit from mean call deficit growth.
            if anchor_l >= 4 && runs_c > 0 {
                let mut ratios = Vec::new();
                for l in 3..=anchor_l {
                    if prior[c][l - 1] >= 8 && prior[c][l] >= 3 {
                        ratios.push(prior[c][l] as f64 / prior[c][l - 1] as f64);
                    }
                }
                let r_prior = if ratios.is_empty() {
                    0.30
                } else {
                    ratios.sort_by(f64::total_cmp);
                    ratios[ratios.len() / 2].clamp(0.15, 0.50)
                };
                let mean_deficit = |l: usize| -> Option<f64> {
                    let n: u64 = counts[c][l].iter().sum();
                    if n < 50 {
                        return None;
                    }
                    let mean_o: f64 = counts[c][l]
                        .iter()
                        .enumerate()
                        .map(|(o, &v)| o as f64 * v as f64)
                        .sum::<f64>()
                        / n as f64;
                    Some((l as f64 - mean_o).max(0.0))
                };
                let d_hi = mean_deficit(anchor_l).unwrap_or(0.06 * anchor_l as f64);
                let d_lo = mean_deficit(anchor_l.saturating_sub(2).max(2)).unwrap_or(0.0);
                let span_l = (anchor_l - anchor_l.saturating_sub(2).max(2)).max(1) as f64;
                let q_del = ((d_hi - d_lo) / span_l).clamp(0.04, 0.22);
                let q_ins = 0.015f64;
                let q_keep = (1.0 - q_del - q_ins).max(0.50);

                let mut extrap = prob[anchor_l];
                let mut lp_tail = logprior[c][anchor_l];
                for l in (anchor_l + 1)..=MAX_RUN {
                    lp_tail += r_prior.ln();
                    // Convolve previous true length (l - 1) distribution with 1 added base:
                    // keep -> o + 1, deleted -> o + 0, over-called -> o + 2.
                    let mut next_p = [0.0f64; MAX_RUN + 1];
                    for o in 0..=MAX_RUN {
                        let p0 = extrap[o];
                        if p0 == 0.0 {
                            continue;
                        }
                        next_p[o] += p0 * q_del;
                        next_p[(o + 1).min(MAX_RUN)] += p0 * q_keep;
                        next_p[(o + 2).min(MAX_RUN)] += p0 * q_ins;
                    }
                    let sum_p: f64 = next_p.iter().sum();
                    if sum_p > 0.0 {
                        for x in &mut next_p {
                            *x /= sum_p;
                        }
                    }
                    extrap = next_p;
                    if prior[c][l] == 0 {
                        logprior[c][l] = lp_tail;
                    } else if prior[c][l] < 5 {
                        let w = prior[c][l] as f64 / 5.0;
                        let emp_lp = (prior[c][l] as f64 / runs_c as f64).ln();
                        logprior[c][l] = w * emp_lp + (1.0 - w) * lp_tail;
                    }
                    if prior[c][l] < 8 {
                        // Blend empirical distribution with the extrapolated slippage kernel by
                        // locus count `prior[c][l] / 8`, so a handful of mis-initialized longer
                        // runs at high read depth cannot distort P(o | l) for sparse lengths.
                        let w_emp = (prior[c][l] as f64 / 8.0).clamp(0.0, 1.0);
                        for o in 0..=MAX_RUN {
                            prob[l][o] = w_emp * prob[l][o] + (1.0 - w_emp) * extrap[o];
                        }
                    }
                }
            }
            for l in 1..=MAX_RUN {
                for o in 0..=MAX_RUN {
                    logp[c][l][o] = prob[l][o].max(1e-12).ln();
                }
                let n: u64 = counts[c][l].iter().sum();
                if l <= 12 {
                    exact[c][l] = if n > 0 {
                        counts[c][l][l] as f64 / n as f64
                    } else if anchor_l >= 4 && l > anchor_l {
                        prob[l][l]
                    } else {
                        0.0
                    };
                }
            }
        }
        (logp, logprior, exact)
    };
    let mut model = None;
    while rounds < EM_ROUNDS {
        let (logp, logprior, exact) = fit(&call);
        rate = exact[0][1..].to_vec();
        let m = ErrorModel { logp, logprior };
        let next: Vec<u32> = runs.par_iter().zip(&call).map(|((c, seen), &cur)| m.best_length(*c, seen, cur)).collect();
        rounds += 1;
        let changed = next.iter().zip(&call).filter(|(a, b)| a != b).count();
        call = next;
        model = Some(m);
        if changed == 0 {
            break;
        }
    }
    // the model the last lengths were given by (not refitted to them: without convergence it differs)
    let model = model.unwrap_or_else(|| {
        let (logp, logprior, _) = fit(&call);
        ErrorModel { logp, logprior }
    });
    (call, rounds, rate, model)
}

/// `em_fit` without the model.
fn em_lengths(runs: &[(usize, &[u32; MAX_RUN + 1])], start: &[u32]) -> (Vec<u32>, usize, Vec<f64>) {
    let (call, rounds, rate, _) = em_fit(runs, start);
    (call, rounds, rate)
}

/// The reads' error model a polish learned (`em_fit`): per class (0 A/T, 1 G/C), ln P(call | true
/// length) and the ln prior of each length.
#[derive(Clone)]
pub struct ErrorModel {
    logp: Vec<Vec<[f64; MAX_RUN + 1]>>,
    logprior: Vec<Vec<f64>>,
}

impl ErrorModel {
    /// The length of highest prior x likelihood for a run of class `c` with these calls; the
    /// current length wins a tie.
    fn best_length(&self, c: usize, seen: &[u32; MAX_RUN + 1], cur: u32) -> u32 {
        let lo = seen.iter().position(|&v| v > 0).unwrap_or(1).max(2) - 1;
        let hi = (seen.iter().rposition(|&v| v > 0).unwrap_or(MAX_RUN) + 1).min(MAX_RUN);
        let score = |l: usize| self.logprior[c][l] + seen.iter().enumerate().map(|(o, &v)| v as f64 * self.logp[c][l][o]).sum::<f64>();
        let mut best = (score(cur as usize), cur);
        for l in lo..=hi {
            let sc = score(l);
            if sc > best.0 {
                best = (sc, l as u32);
            }
        }
        best.1
    }
}

/// Polish the homopolymer runs of the molecules in `fasta` with the uncorrected `reads`; write
/// them to `out` (same headers, `length=` updated) and return the report.
pub fn polish(fasta: &Path, reads: &[PathBuf], out: &Path, min_obs: u32) -> Result<PolishReport> {
    polish_with(fasta, reads, out, min_obs, Some(MAX_DEPTH))
}

/// `polish` with every read seen when `max_depth` is None. A budget stops at the reads that come
/// first in the files, placed or not, so the runs judged depend on their order; the HiFi shallow
/// polish (a few reads per run) reads them all.
pub fn polish_with(fasta: &Path, reads: &[PathBuf], out: &Path, min_obs: u32, max_depth: Option<f64>) -> Result<PolishReport> {
    polish_inner(fasta, reads, out, min_obs, max_depth, false, None).map(|(rep, _)| rep)
}

/// `polish`, also returning the error model; with `model` the runs are given their lengths by that
/// model (learned on other molecules from the same reads) instead of one learned here, so a run read
/// alike in both sets of molecules comes out alike (master-circle isoforms beside their molecules).
pub fn polish_model(
    fasta: &Path,
    reads: &[PathBuf],
    out: &Path,
    min_obs: u32,
    model: Option<&ErrorModel>,
) -> Result<(PolishReport, ErrorModel)> {
    polish_inner(fasta, reads, out, min_obs, Some(MAX_DEPTH), false, model)
}

/// The polish of molecules assembled from a few uncorrected HiFi reads (`run`'s shallow polish):
/// every read is seen, and a judged run changes only where the error model and the lower median
/// of its calls choose the same length; where they differ it keeps its length. At 3 to 5 calls a
/// run either may follow one or two stray calls. Gibbula magus (PMAT2 panel, v3 draw, 8 reads at
/// ~4x): the model set T x9 called 9, 9, 10, 10 to 10, C x6 called 5, 6, 7, 7 to 7 and G x6
/// called 6, 6, 7, 7 to 7 (the medians 9, 6, 6), all three wrong by the 33x prefix reads, and
/// both set T x6 called 5, 5, 5, 6 to 5, right. The median alone lost Sterechinus' A x8 called
/// 7, 7, 8, 8, 8 (prefix reads; the model's 7 is what the v3 draw's reads call, 7 x4 and 8 x1),
/// which this rule keeps at 8; Limnoperna's G x13 called 13, 13, 14, 14, 15 goes to 14 by both,
/// and Sterechinus' five runs of the v3 draw stay as both set them. Returns the error model too;
/// with `model` (learned on the molecules) the master-circle isoforms are polished by the same
/// model and the same median rule, so a run they share with the molecules gets the same length.
pub fn polish_shallow(
    fasta: &Path,
    reads: &[PathBuf],
    out: &Path,
    min_obs: u32,
    model: Option<&ErrorModel>,
) -> Result<(PolishReport, ErrorModel)> {
    polish_inner(fasta, reads, out, min_obs, None, true, model)
}

fn polish_inner(
    fasta: &Path,
    reads: &[PathBuf],
    out: &Path,
    min_obs: u32,
    max_depth: Option<f64>,
    median: bool,
    model: Option<&ErrorModel>,
) -> Result<(PolishReport, ErrorModel)> {
    let t0 = Instant::now();
    let mut mols = read_molecules(fasta)?;
    if mols.is_empty() {
        bail!("{} holds no molecule", fasta.display());
    }
    let total_len: usize = mols.iter().map(|m| m.runs.iter().map(|&r| r as usize).sum::<usize>()).sum();
    // index: word -> (molecule, position); a circle's words run over its end
    let mut index: FxHashMap<u64, Vec<(u32, u32)>> = FxHashMap::default();
    for (mi, m) in mols.iter().enumerate() {
        let n = m.bases.len();
        let ext: Vec<u8> = if m.circular && n >= WORD {
            m.bases.iter().chain(&m.bases[..WORD - 1]).copied().collect()
        } else {
            m.bases.clone()
        };
        for (p, w) in words(&ext) {
            index.entry(w).or_default().push((mi as u32, p as u32));
        }
    }
    let lens: Vec<usize> = mols.iter().map(|m| m.bases.len()).collect();
    let mols_bases: Vec<Vec<u8>> = mols.iter().map(|m| m.bases.clone()).collect();
    let circular_mol: Vec<bool> = mols.iter().map(|m| m.circular).collect();
    // a circle opened inside a run: its first and last compressed bases are one run
    let circular_join: Vec<bool> = mols
        .iter()
        .map(|m| m.circular && m.bases.len() > 1 && m.bases.first() == m.bases.last())
        .collect();
    let budget = max_depth.map_or(u64::MAX, |d| (d * total_len as f64) as u64);
    let mut rep = PolishReport { min_observations: min_obs, ..Default::default() };
    let (rx, reader) = read_batches(reads);
    let mut stopped = false;
    'batches: for batch in rx {
        // per read: (molecule, position, run length) observations, once per read and position
        let found: Vec<Vec<(u32, u32, u32)>> = batch
            .par_iter()
            .map(|r| {
                let Ok((b, runs)) = crate::hpc::compress(&r.seq) else {
                    return Vec::new();
                };
                let (rb, rruns) = revcomp_hpc(&b, &runs);
                let mut seen: FxHashSet<(u32, u32)> = FxHashSet::default();
                let mut obs = Vec::new();
                for (seq, rl) in [(&b, &runs), (&rb, &rruns)] {
                    let last = seq.len().saturating_sub(1);
                    // (molecule, diagonal, molecule position, read position) of every exact word
                    let mut hits: Vec<(u32, i64, u32, usize)> = Vec::new();
                    for (q, w) in words(seq) {
                        if let Some(at) = index.get(&w) {
                            for &(mi, p) in at {
                                let n = lens[mi as usize] as i64;
                                hits.push((mi, (p as i64 - q as i64).rem_euclid(n), p, q));
                            }
                        }
                    }
                    // a word counts only beside others on its diagonal: a lone exact word of a
                    // read is as likely chance (or a nuclear copy's) as the read's place
                    hits.sort_unstable();
                    // the stretch last taken: (molecule, diagonal, its end on the read); the
                    // words inside it are the same stretch again
                    let mut covered: Option<(u32, i64, usize)> = None;
                    for i in 0..hits.len() {
                        let (mi, d, p, q) = hits[i];
                        if matches!(covered, Some((cm, cd, end)) if cm == mi && cd == d && q < end) {
                            continue;
                        }
                        let near = |j: usize| hits[j].0 == mi && (hits[j].1 - d).abs() <= DIAGONAL_SLACK;
                        let mut support = 1;
                        let mut j = i;
                        while j > 0 && support < MIN_WORDS_ON_DIAGONAL && near(j - 1) {
                            j -= 1;
                            support += 1;
                        }
                        j = i + 1;
                        while j < hits.len() && support < MIN_WORDS_ON_DIAGONAL && near(j) {
                            j += 1;
                            support += 1;
                        }
                        if support < MIN_WORDS_ON_DIAGONAL {
                            continue;
                        }
                        let n = lens[mi as usize];
                        let m = &mols_bases[mi as usize];
                        let circular = circular_mol[mi as usize];
                        // the molecule's base `off` places from p (None off a linear end)
                        let at = |off: i64| -> Option<u8> {
                            let x = p as i64 + off;
                            if circular {
                                Some(m[x.rem_euclid(n as i64) as usize])
                            } else if (0..n as i64).contains(&x) {
                                Some(m[x as usize])
                            } else {
                                None
                            }
                        };
                        // extend the word both ways while read and molecule agree (a circle at
                        // most once round)
                        let (mut a, mut c) = (0usize, WORD);
                        while a + c < n && a < q && at(-(a as i64) - 1) == Some(seq[q - a - 1]) {
                            a += 1;
                        }
                        while a + c < n && q + c < seq.len() && at(c as i64) == Some(seq[q + c]) {
                            c += 1;
                        }
                        covered = Some((mi, d, q + c));
                        if a + c < STRETCH {
                            continue;
                        }
                        let circle_edge = circular_join[mi as usize];
                        // the stretch's own end runs may be an indel's edge
                        for k in (1 - a as i64)..(c as i64 - 1) {
                            let qq = (q as i64 + k) as usize;
                            if qq == 0 || qq == last {
                                continue; // cut by the read's end
                            }
                            let pos = (p as i64 + k).rem_euclid(n as i64) as usize;
                            if circle_edge && (pos == 0 || pos + 1 == n) {
                                continue; // one run cut in two by where the circle is opened
                            }
                            if seen.insert((mi, pos as u32)) {
                                obs.push((mi, pos as u32, rl[qq]));
                            }
                        }
                    }
                }
                obs
            })
            .collect();
        for (r, obs) in batch.iter().zip(found) {
            rep.reads += 1;
            rep.read_bases += r.seq.len() as u64;
            rep.reads_placed += u64::from(!obs.is_empty());
            rep.observations += obs.len() as u64;
            for (mi, pos, len) in obs {
                mols[mi as usize].seen[pos as usize][(len as usize).min(MAX_RUN)] += 1;
            }
            if rep.read_bases >= budget {
                stopped = true;
                break 'batches;
            }
        }
    }
    // stopped early, the reader ends on its own once the channel is gone
    if !stopped {
        reader.join().map_err(|_| anyhow::anyhow!("read parser panicked"))??;
    }
    if let Some(dir) = out.parent() {
        fs::create_dir_all(dir)?;
    }
    // the most frequent call of every judged run, then lengths by likelihood (all molecules share
    // one error model: the same reads)
    let mut judged: Vec<(usize, usize)> = Vec::new();
    let mut classed: Vec<(usize, &[u32; MAX_RUN + 1])> = Vec::new();
    let mut mode: Vec<u32> = Vec::new();
    for (mi, m) in mols.iter().enumerate() {
        for (i, (&b, &cur)) in m.bases.iter().zip(&m.runs).enumerate() {
            if b == b'N' {
                continue;
            }
            if let Some(l) = judge(cur, &m.seen[i], min_obs) {
                judged.push((mi, i));
                classed.push((usize::from(b == b'C' || b == b'G'), &m.seen[i]));
                mode.push(l);
            }
        }
    }
    let (lengths, rounds, rate, model) = match model {
        None => em_fit(&classed, &mode),
        Some(m) => (
            classed.iter().zip(&mode).map(|((c, seen), &cur)| m.best_length(*c, seen, cur)).collect(),
            0,
            Vec::new(),
            m.clone(),
        ),
    };
    rep.em_rounds = rounds;
    rep.at_exact_call_rate = rate;
    rep.runs_moved_from_mode = lengths.iter().zip(&mode).filter(|(a, b)| a != b).count();
    let mut call: FxHashMap<(usize, usize), u32> = FxHashMap::default();
    for (k, l) in judged.into_iter().zip(lengths) {
        call.insert(k, l);
    }
    let mut w = BufWriter::new(File::create(out)?);
    let mut apart = 0usize;
    for (mi, m) in mols.iter().enumerate() {
        let mut r = MoleculeReport {
            name: m.name.clone(),
            runs: m.runs.len(),
            length_before: m.runs.iter().map(|&x| x as usize).sum(),
            ..Default::default()
        };
        let mut seq = Vec::with_capacity(r.length_before + 64);
        let mut at = 0usize;
        for (i, (&b, &cur)) in m.bases.iter().zip(&m.runs).enumerate() {
            let mut len = cur;
            if b != b'N' {
                if let Some(&l) = call.get(&(mi, i)) {
                    r.runs_judged += 1;
                    let by_model = l;
                    let l = match lower_median(&m.seen[i]).filter(|_| median) {
                        Some(x) => {
                            apart += usize::from(x != by_model);
                            if x != cur || by_model != cur {
                                r.shallow_runs.push(ShallowRun {
                                    at,
                                    base: b as char,
                                    before: cur,
                                    model: by_model,
                                    median: x,
                                    calls: m.seen[i].iter().enumerate().filter(|(_, &v)| v > 0).map(|(k, &v)| (k as u32, v)).collect(),
                                });
                            }
                            if x == by_model { x } else { cur }
                        }
                        None => l,
                    };
                    if l > cur {
                        r.runs_lengthened += 1;
                        r.bases_added += (l - cur) as usize;
                    } else if l < cur {
                        r.runs_shortened += 1;
                        r.bases_removed += (cur - l) as usize;
                    }
                    len = l;
                }
            }
            seq.extend(std::iter::repeat(b).take(len as usize));
            at += cur as usize;
        }
        r.length_after = seq.len();
        let header = header_with_length(&m.header, seq.len());
        writeln!(w, ">{header}")?;
        w.write_all(&seq)?;
        w.write_all(b"\n")?;
        rep.molecules.push(r);
    }
    w.flush()?;
    rep.runs_held_model_and_median_apart = apart;
    rep.elapsed_seconds = t0.elapsed().as_secs_f64();
    Ok((rep, model))
}

/// The header with its `length=` field (if any) set to `len`.
fn header_with_length(h: &str, len: usize) -> String {
    h.split(' ')
        .map(|f| if f.starts_with("length=") { format!("length={len}") } else { f.to_string() })
        .collect::<Vec<_>>()
        .join(" ")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Unbudgeted, the same reads in either order give the same molecule (a budget stops at
    /// whichever reads come first, placed or not).
    #[test]
    fn without_a_budget_the_read_order_does_not_matter() {
        let mut seed = 77u64;
        let mut base = |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[(lcg(&mut seed) * 4.0) as usize % 4]).collect() };
        let left = base(400);
        let right = base(400);
        let truth: Vec<u8> = [left.as_slice(), b"AAAAAAAA", &right].concat();
        let short: Vec<u8> = [left.as_slice(), b"AAAAAAA", &right].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-hp-order-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("m.fa"), format!(">m circular=false length={}\n{}\n", short.len(), String::from_utf8(short.clone()).unwrap())).unwrap();
        // reads: 4 with the truth, 2 one A short, and 30 that place nowhere
        let mut recs: Vec<String> = Vec::new();
        for i in 0..4 { recs.push(format!("@t{i}\n{}\n+\n{}\n", String::from_utf8(truth.clone()).unwrap(), "I".repeat(truth.len()))); }
        for i in 0..2 { recs.push(format!("@s{i}\n{}\n+\n{}\n", String::from_utf8(short.clone()).unwrap(), "I".repeat(short.len()))); }
        let junk = "C".repeat(800);
        for i in 0..30 { recs.push(format!("@x{i}\n{junk}\n+\n{}\n", "I".repeat(800))); }
        fs::write(dir.join("a.fq"), recs.concat()).unwrap();
        recs.reverse();
        fs::write(dir.join("b.fq"), recs.concat()).unwrap();
        polish_with(&dir.join("m.fa"), &[dir.join("a.fq")], &dir.join("oa.fa"), 3, None).unwrap();
        polish_with(&dir.join("m.fa"), &[dir.join("b.fq")], &dir.join("ob.fa"), 3, None).unwrap();
        assert_eq!(fs::read(dir.join("oa.fa")).unwrap(), fs::read(dir.join("ob.fa")).unwrap());
        fs::remove_dir_all(&dir).ok();
    }

    /// Review C24: above `MAX_DEPTH`. 600 reads over an 807 bp molecule (about 600x): the first
    /// 200x hold its 7 A (180 reads) over 8 (20), the 400 after them 8. Budgeted, the run stops
    /// within the first 200x and keeps 7; unbudgeted (the shallow HiFi polish) every read counts
    /// and the run is 8.
    #[test]
    fn unbudgeted_polish_reads_past_200x() {
        let mut seed = 91u64;
        let mut base = |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[(lcg(&mut seed) * 4.0) as usize % 4]).collect() };
        let left = base(400);
        let right = base(400);
        let truth: Vec<u8> = [left.as_slice(), b"AAAAAAAA", &right].concat();
        let short: Vec<u8> = [left.as_slice(), b"AAAAAAA", &right].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-hp-deep-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("m.fa"), format!(">m circular=false length={}\n{}\n", short.len(), String::from_utf8(short.clone()).unwrap())).unwrap();
        let rec = |i: usize, s: &[u8]| format!("@r{i}\n{}\n+\n{}\n", String::from_utf8(s.to_vec()).unwrap(), "I".repeat(s.len()));
        let mut fq = String::new();
        for i in 0..600 {
            let s = if i < 200 { if i % 10 == 0 { &truth } else { &short } } else { &truth };
            fq.push_str(&rec(i, s));
        }
        fs::write(dir.join("r.fq"), fq).unwrap();
        let seq_of = |p: &Path| -> Vec<u8> { fs::read_to_string(p).unwrap().lines().skip(1).collect::<String>().into_bytes() };
        let capped = polish_with(&dir.join("m.fa"), &[dir.join("r.fq")], &dir.join("capped.fa"), 3, Some(MAX_DEPTH)).unwrap();
        let all = polish_with(&dir.join("m.fa"), &[dir.join("r.fq")], &dir.join("all.fa"), 3, None).unwrap();
        assert!(all.read_bases > (MAX_DEPTH * short.len() as f64) as u64, "{}", all.read_bases);
        assert!(capped.read_bases < all.read_bases);
        assert_eq!(seq_of(&dir.join("capped.fa")), short);
        assert_eq!(seq_of(&dir.join("all.fa")), truth);
        fs::remove_dir_all(&dir).ok();
    }

    /// The shallow polish: a run changes only where the error model and the lower median of its
    /// calls agree. Gibbula magus (v3 draw): T x9 called 9, 9, 10, 10 (a tie) and C x6 called 5,
    /// 6, 7, 7 (a split) stay, T x6 called 5, 5, 5, 6 goes to 5; with them G x6 called 6, 6, 6, 7,
    /// Limnoperna's G x13 called 13, 13, 14, 14, 15 and Sterechinus' A x8 called 7, 7, 8, 8. Every
    /// run comes out as the rule says from the model and median the report gives; the plain
    /// polish (most frequent call, then the model) moves the split run.
    #[test]
    fn the_shallow_polish_changes_a_run_only_where_model_and_median_agree() {
        let mut seed = 77u64;
        let mut base = |n: usize| -> Vec<u8> {
            // no homopolymer run longer than 2 in the random stretches, none of the four bases
            let mut v: Vec<u8> = Vec::new();
            while v.len() < n {
                let b = b"ACGT"[(lcg(&mut seed) * 4.0) as usize % 4];
                if v.len() >= 2 && v[v.len() - 1] == b && v[v.len() - 2] == b {
                    continue;
                }
                v.push(b);
            }
            v
        };
        let flank: Vec<Vec<u8>> = (0..7).map(|_| base(150)).collect();
        // the molecule's runs and the four reads' calls of each
        // five reads; a run read four times is missing from the fifth read's calls (0: not spelled)
        let runs: [(u8, usize, [usize; 5]); 6] = [
            (b'T', 9, [9, 9, 10, 10, 0]),
            (b'C', 6, [5, 6, 7, 7, 0]),
            (b'G', 6, [6, 6, 6, 7, 0]),
            (b'T', 6, [5, 5, 5, 6, 0]),
            (b'G', 13, [13, 13, 14, 14, 15]),
            (b'A', 8, [7, 7, 8, 8, 0]),
        ];
        let spell = |lens: [usize; 6]| -> Vec<u8> {
            let mut v = flank[0].clone();
            for (k, (b, _, _)) in runs.iter().enumerate() {
                // a flank base unlike the run on each side
                let pad = if *b == b'A' { b'C' } else { b'A' };
                v.push(pad);
                v.extend(std::iter::repeat(*b).take(lens[k]));
                v.push(pad);
                v.extend(&flank[k + 1]);
            }
            v
        };
        let mol = spell(runs.map(|r| r.1));
        let dir = std::env::temp_dir().join(format!("ovasm-hp-shallow-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("m.fa"), format!(">m circular=false length={}\n{}\n", mol.len(), String::from_utf8(mol.clone()).unwrap())).unwrap();
        let mut fq = String::new();
        for r in 0..5 {
            // the fifth read covers only the G x13 run (from the flank before it)
            let s = if r < 4 { spell(runs.map(|x| x.2[r])) } else {
                let full = spell(runs.map(|x| if x.2[4] > 0 { x.2[4] } else { x.1 }));
                let at = (150 + 2) * 4 + runs[..4].iter().map(|x| x.1).sum::<usize>() + 150;
                full[at - 100..at + 2 + 15 + 100].to_vec()
            };
            fq.push_str(&format!("@r{r}\n{}\n+\n{}\n", String::from_utf8(s.clone()).unwrap(), "I".repeat(s.len())));
        }
        fs::write(dir.join("r.fq"), fq).unwrap();
        let seq_of = |p: &Path| -> Vec<u8> { fs::read_to_string(p).unwrap().lines().skip(1).collect::<String>().into_bytes() };
        let (rep, _) = polish_shallow(&dir.join("m.fa"), &[dir.join("r.fq")], &dir.join("s.fa"), 3, None).unwrap();
        let report = serde_json::to_string(&rep).unwrap();
        let shallow = &rep.molecules[0].shallow_runs;
        let want = runs.map(|(b, before, _)| {
            shallow.iter().find(|r| r.base == b as char && r.before == before as u32)
                .map_or(before, |r| if r.model == r.median { r.median as usize } else { before })
        });
        assert_eq!((want[0], want[1], want[3]), (9, 6, 5), "{report}");
        assert_eq!(seq_of(&dir.join("s.fa")), spell(want), "{report}");
        // every listed run: its median is the lower median of its calls
        for r in shallow {
            let n: u32 = r.calls.iter().map(|c| c.1).sum();
            let mut below = 0;
            let m = r.calls.iter().find(|c| { below += c.1; 2 * below >= n }).unwrap().0;
            assert_eq!(r.median, m, "{report}");
        }
        // the plain polish (most frequent call, then the model) moves the split run
        polish_with(&dir.join("m.fa"), &[dir.join("r.fq")], &dir.join("p.fa"), 3, None).unwrap();
        assert_ne!(seq_of(&dir.join("p.fa")), spell(want));
        fs::remove_dir_all(&dir).ok();
    }

    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 53) as f64
    }

    #[test]
    fn the_most_frequent_call_wins_and_ties_go_long() {
        let mut s = [0u32; MAX_RUN + 1];
        s[7] = 30;
        s[8] = 50;
        s[6] = 20;
        assert_eq!(judge(7, &s, 10), Some(8));
        s[7] = 50;
        assert_eq!(judge(7, &s, 10), Some(7), "the current length among the most frequent stays");
        assert_eq!(judge(6, &s, 10), Some(8), "a tie away from the current goes to the longer");
        let few = { let mut f = [0u32; MAX_RUN + 1]; f[3] = 9; f };
        assert_eq!(judge(4, &few, 10), None, "under the minimum nothing is judged");
    }

    #[test]
    fn the_learned_error_model_recovers_runs_whose_most_frequent_call_is_short() {
        // nanopore-like: length 7 read as 6 a little more often than as 7, so the mode of a true
        // 7 is often 6; lengths 1–6 mostly read right. 30 calls per run.
        let p = |l: usize| -> Vec<(usize, f64)> {
            match l {
                7 => vec![(5, 0.10), (6, 0.42), (7, 0.40), (8, 0.08)],
                6 => vec![(4, 0.08), (5, 0.20), (6, 0.64), (7, 0.08)],
                5 => vec![(4, 0.15), (5, 0.78), (6, 0.07)],
                _ => vec![(l - 1, 0.05), (l, 0.92), (l + 1, 0.03)],
            }
        };
        let mut seed = 11u64;
        let (mut truth, mut seen) = (Vec::new(), Vec::new());
        for i in 0..6000 {
            let l = [2, 2, 3, 3, 4, 5, 5, 6, 6, 7][i % 10];
            let mut s = [0u32; MAX_RUN + 1];
            for _ in 0..30 {
                let mut u = lcg(&mut seed);
                for (o, w) in p(l) {
                    if u < w {
                        s[o] += 1;
                        break;
                    }
                    u -= w;
                }
            }
            truth.push(l as u32);
            seen.push(s);
        }
        let start: Vec<u32> = seen.iter().map(|s| judge(1, s, 1).unwrap()).collect();
        let runs: Vec<(usize, &[u32; MAX_RUN + 1])> = seen.iter().map(|s| (0, s)).collect();
        let (call, rounds, rate) = em_lengths(&runs, &start);
        let right = |c: &[u32]| c.iter().zip(&truth).filter(|(a, b)| a == b).count();
        let sevens = |c: &[u32]| c.iter().zip(&truth).filter(|(a, b)| **b == 7 && a == b).count();
        assert!(sevens(&start) < 500, "the mode misses many 7s: {}", sevens(&start));
        assert!(sevens(&call) >= 570, "likelihood gets the 7s back: {} of 600", sevens(&call));
        assert!(right(&call) >= 5900, "{} of 6000", right(&call));
        assert!(rounds >= 2);
        assert!((rate[6] - 0.40).abs() < 0.05, "learned P(7|7) {}", rate[6]);
    }

    #[test]
    fn isoforms_polished_with_the_molecules_model_agree_on_shared_runs() {
        // a 3 kb circle (runs up to 9, every run of 6 or more one short in the "assembly") and an
        // isoform holding the first half of its compressed bases as a circle of its own; reads of the
        // big circle. The isoform is polished on its own pass with the big circle's error model.
        let mut seed = 41u64;
        let mut truth = Vec::new();
        while truth.len() < 3000 {
            let b = b"ACGT"[(lcg(&mut seed) * 4.0) as usize % 4];
            if truth.last() == Some(&b) {
                continue;
            }
            let len = if lcg(&mut seed) < 0.1 { 6 + (lcg(&mut seed) * 4.0) as usize } else { 1 + (lcg(&mut seed) * 3.0) as usize };
            truth.extend(std::iter::repeat(b).take(len));
        }
        let (tb, tr) = crate::hpc::compress(&truth).unwrap();
        // both circles start and end on different bases (no run cut by the opening)
        let mut n = tb.len();
        while tb[n - 1] == tb[0] {
            n -= 1;
        }
        let mut m = n / 2;
        while tb[m - 1] == tb[0] {
            m -= 1;
        }
        let (tb, tr) = (tb[..n].to_vec(), tr[..n].to_vec());
        let spell = |b: &[u8], runs: &[u32]| -> String {
            String::from_utf8(b.iter().zip(runs).flat_map(|(&x, &l)| std::iter::repeat(x).take(l as usize)).collect()).unwrap()
        };
        let damaged: Vec<u32> = tr.iter().map(|&l| if l >= 6 { l - 1 } else { l }).collect();
        let dir = std::env::temp_dir().join(format!("ovasm-hp-iso-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let (mol, iso) = (dir.join("m.fasta"), dir.join("i.fasta"));
        let main_seq = spell(&tb, &damaged);
        let iso_seq = spell(&tb[..m], &damaged[..m]);
        fs::write(&mol, format!(">m circular=true length={}\n{}\n", main_seq.len(), main_seq)).unwrap();
        fs::write(&iso, format!(">isoform.1.1 circular=true length={} conformation=isoform\n{}\n", iso_seq.len(), iso_seq)).unwrap();
        let mut fq = String::new();
        for i in 0..120 {
            let start = (lcg(&mut seed) * n as f64) as usize;
            let runs: Vec<u32> = (0..600)
                .map(|j| {
                    let l = tr[(start + j) % n];
                    if lcg(&mut seed) < 0.05 * l as f64 && l > 1 { l - 1 } else { l }
                })
                .collect();
            let bases: Vec<u8> = (0..600).map(|j| tb[(start + j) % n]).collect();
            let mut read = spell(&bases, &runs).into_bytes();
            if i % 2 == 1 {
                read = crate::evidence::revcomp(&read);
            }
            fq.push_str(&format!("@r{i}\n{}\n+\n{}\n", String::from_utf8(read.clone()).unwrap(), "I".repeat(read.len())));
        }
        let rq = dir.join("r.fastq");
        fs::write(&rq, fq).unwrap();
        let (mol_out, iso_out) = (dir.join("m.p.fasta"), dir.join("i.p.fasta"));
        let (_, model) = polish_model(&mol, &[rq.clone()], &mol_out, MIN_OBSERVATIONS, None).unwrap();
        let (irep, _) = polish_model(&iso, &[rq], &iso_out, MIN_OBSERVATIONS, Some(&model)).unwrap();
        assert!(irep.molecules[0].runs_lengthened > 0, "the isoform is polished too");
        let runs_of = |p: &Path| -> (Vec<u8>, Vec<u32>) {
            crate::hpc::compress(fs::read_to_string(p).unwrap().lines().nth(1).unwrap().as_bytes()).unwrap()
        };
        let (mb, mr) = runs_of(&mol_out);
        let (ib, ir) = runs_of(&iso_out);
        assert_eq!(mb, tb);
        assert_eq!(ib[..], tb[..m]);
        // the shared runs away from the isoform's own junction (reads cross it only on the big circle)
        let shared = 60..m - 60;
        assert_eq!(ir[shared.clone()], mr[shared.clone()], "shared runs polished alike");
        assert_eq!(ir[shared.clone()], tr[shared], "and to their true length");
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn short_homopolymer_calls_are_lengthened_back_from_the_reads() {
        // a 3 kb circle with runs up to 9; the "assembly" has every run of 6 or more one short;
        // 120 reads call runs short at a rate growing with length (never the mode), both strands
        let mut seed = 7u64;
        let mut truth = Vec::new();
        while truth.len() < 3000 {
            let b = b"ACGT"[(lcg(&mut seed) * 4.0) as usize % 4];
            if truth.last() == Some(&b) {
                continue;
            }
            let len = if lcg(&mut seed) < 0.1 { 6 + (lcg(&mut seed) * 4.0) as usize } else { 1 + (lcg(&mut seed) * 3.0) as usize };
            truth.extend(std::iter::repeat(b).take(len));
        }
        if truth.first() == truth.last() {
            let other = *b"ACGT".iter().find(|&&c| Some(&c) != truth.first()).unwrap();
            truth.push(other);
        }
        let (tb, tr) = crate::hpc::compress(&truth).unwrap();
        let spell = |runs: &[u32]| -> Vec<u8> {
            tb.iter().zip(runs).flat_map(|(&b, &l)| std::iter::repeat(b).take(l as usize)).collect()
        };
        let damaged: Vec<u32> = tr.iter().map(|&l| if l >= 6 { l - 1 } else { l }).collect();
        let dir = std::env::temp_dir().join(format!("ovasm-hp-polish-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("m.fasta");
        fs::write(&fa, format!(">m circular=true length={}\n{}\n", damaged.iter().sum::<u32>(), String::from_utf8(spell(&damaged)).unwrap())).unwrap();
        let mut fq = String::new();
        for i in 0..120 {
            let start = (lcg(&mut seed) * tr.len() as f64) as usize;
            let runs: Vec<u32> = (0..600)
                .map(|j| {
                    let l = tr[(start + j) % tr.len()];
                    let short = lcg(&mut seed) < 0.05 * l as f64; // length 9: 45% short, still not the mode
                    if short && l > 1 { l - 1 } else { l }
                })
                .collect();
            let bases: Vec<u8> = (0..600).map(|j| tb[(start + j) % tb.len()]).collect();
            let mut read: Vec<u8> = bases.iter().zip(&runs).flat_map(|(&b, &l)| std::iter::repeat(b).take(l as usize)).collect();
            if i % 2 == 1 {
                read = crate::evidence::revcomp(&read);
            }
            fq.push_str(&format!("@r{i}\n{}\n+\n{}\n", String::from_utf8(read.clone()).unwrap(), "I".repeat(read.len())));
        }
        let rq = dir.join("r.fastq");
        fs::write(&rq, fq).unwrap();
        let out = dir.join("p.fasta");
        let rep = polish(&fa, &[rq], &out, MIN_OBSERVATIONS).unwrap();
        let text = fs::read_to_string(&out).unwrap();
        let seq: Vec<u8> = text.lines().nth(1).unwrap().bytes().collect();
        assert!(text.starts_with(&format!(">m circular=true length={}", truth.len())), "{}", &text[..40]);
        assert_eq!(seq, truth, "every run back to its true length");
        assert_eq!(rep.molecules[0].runs_shortened, 0);
        assert!(rep.molecules[0].runs_lengthened > 0);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn unseen_mode_eleven_is_recovered_by_extrapolation_without_lengthening_tens() {
        let mut seed = 29u64;
        let p = |l: usize| -> Vec<(usize, f64)> {
            match l {
                11 => vec![(9, 0.14), (10, 0.46), (11, 0.36), (12, 0.04)],
                10 => vec![(8, 0.12), (9, 0.40), (10, 0.43), (11, 0.05)],
                9 => vec![(7, 0.10), (8, 0.33), (9, 0.51), (10, 0.06)],
                8 => vec![(6, 0.07), (7, 0.27), (8, 0.60), (9, 0.06)],
                7 => vec![(5, 0.05), (6, 0.21), (7, 0.69), (8, 0.05)],
                6 => vec![(5, 0.16), (6, 0.80), (7, 0.04)],
                5 => vec![(4, 0.11), (5, 0.86), (6, 0.03)],
                4 => vec![(3, 0.06), (4, 0.92), (5, 0.02)],
                3 => vec![(2, 0.03), (3, 0.95), (4, 0.02)],
                _ => vec![(1, 0.02), (2, 0.97), (3, 0.01)],
            }
        };
        let mut dist = Vec::new();
        for (l, n) in [(2, 3000), (3, 1000), (4, 350), (5, 130), (6, 55), (7, 25), (8, 12), (9, 5)] {
            dist.extend(std::iter::repeat(l).take(n));
        }
        let mut seen = Vec::new();
        for &l in &dist {
            let mut s = [0u32; MAX_RUN + 1];
            for _ in 0..60 {
                let mut u = lcg(&mut seed);
                for (o, w) in p(l) {
                    if u < w { s[o] += 1; break; }
                    u -= w;
                }
            }
            seen.push(s);
        }
        for _ in 0..4 {
            let mut s = [0u32; MAX_RUN + 1];
            s[8] = 7; s[9] = 24; s[10] = 26; s[11] = 3;
            dist.push(10);
            seen.push(s);
        }
        for _ in 0..3 {
            let mut s = [0u32; MAX_RUN + 1];
            s[9] = 10; s[10] = 26; s[11] = 22; s[12] = 2;
            dist.push(11);
            seen.push(s);
        }
        let start: Vec<u32> = seen.iter().map(|s| judge(1, s, 1).unwrap()).collect();
        assert_eq!(start.iter().filter(|&&c| c == 11).count(), 0, "no run starts at mode 11");
        let runs: Vec<(usize, &[u32; MAX_RUN + 1])> = seen.iter().map(|s| (0, s)).collect();
        let (call, _, _) = em_lengths(&runs, &start);
        let elevens = call.iter().zip(&dist).filter(|(&c, &t)| t == 11 && c == 11).count();
        let tens_ok = call.iter().zip(&dist).filter(|(&c, &t)| t == 10 && c == 10).count();
        assert!(elevens >= 2, "extrapolated model recovers true 11s: {elevens}/3");
        assert!(tens_ok >= 3, "true 10s are not over-lengthened to 11: {tens_ok}/4");
    }
}
