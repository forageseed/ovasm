//! Frontier extension for reference reconstruction: sequence of the target individual that no
//! reference path holds, found from the WGS k-mer counts before recruitment.
//!
//! Recruitment takes a short read only when its bait covers 80% of it, so each pass moves an edge
//! of the bait by about a fifth of a read, and the saturation rule stops it after the second pass.
//! The ZM4 individual's mitochondrion holds 15 kb that none of the eight reference runs has
//! (two pieces, 8.5 and 6.6 kb, at the same ~370x as the sequence on either side); recruitment
//! stopped at its edges. Extending pass after pass instead (`--saturation 0`, 60 passes) walked
//! into the nucleus at the fifth pass (0.94 M to 4.6 M reads) and closed nothing.
//!
//! So the extension is walked on the k-mer counts of the whole library: one pass counts every
//! 31-mer in a count-min table, the target's depth is the median count of its reference
//! k-mers, and from each place where the reference stops being present in the individual
//! (a reference k-mer at depth followed by one that is not), the walk takes the next k-mers
//! at the target's depth until it rejoins the reference, stops, or runs out of budget. Nuclear
//! sequence is far shallower than an organelle (ZM4: nuclear k-mers at most ~30x against the
//! mitochondrion's ~350x), so the walk cannot step into it as recruitment did; a plastid is far
//! deeper than a mitochondrion, so a mitochondrial walk stops at plastid-like sequence too.
//!
//! The walked sequence only joins the bait. Reads still enter the target by the recruitment
//! rules, and the individual graph still holds only what reads support (projection and de novo
//! assembly); nothing walked here is emitted as sequence.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU16, Ordering};
use std::time::Instant;

use anyhow::Result;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;

use crate::kmer::CanonicalKmers;

/// Word length of the walk: long enough that the short repeats of a plant mitochondrion (most
/// under 30 bp) do not branch it, and a 2-bit word still fits a `u64`. A walk on another table
/// (recruitment's k-mer gate counts the bait's 21-mers) takes that table's k (`Words`).
pub const K: usize = 31;

/// What the walk needs besides the counts.
#[derive(Debug, Clone, Serialize)]
pub struct Params {
    /// The count table holds 2^`slots_log2` 16-bit counters.
    pub slots_log2: u32,
    /// A k-mer is the target's from this share of its depth up. A quarter let the walk into the
    /// nucleus: ZM4's nuclear k-mers at a NUMT's edge count ~30, a collision in the table adds
    /// tens, and a quarter of the mitochondrion's 271 is 68.
    pub floor: f64,
    /// And up to this many times its depth (`recruit::HIGH_COPY_FOLD`): an organelle's own repeat
    /// is two or three times as deep, a plastid twenty times a mitochondrion.
    pub ceiling: f64,
    /// Of two next k-mers at depth, one less than this share of the other's count is taken for a
    /// sequencing error, a collision in the table or the nucleus at a NUMT's edge, not a branch:
    /// a branch of the organelle's own (a repeat's two exits) has both at its depth.
    pub dominance: f64,
    /// Most new k-mers walked from one place.
    pub max_per_end: usize,
    /// Most new k-mers walked for a target, as a multiple of its stored reference bases.
    pub max_fold: f64,
    /// `extend_from_kmers` walks from at most this many ends (`Extension::over_max_ends`): past
    /// it, the ends deeper than `deep_end` are held back, and of the rest those whose next k-mer
    /// stands nearest the target's depth are walked (`Extension::ends_held`).
    pub max_ends: usize,
    /// With more ends than `max_ends`, those whose next k-mer stands above this many times the
    /// target's depth are held back first: where an organelle's bait meets a nuclear repeat
    /// family the next k-mer holds the family's copies besides the organelle's, while the
    /// organelle's own gaps go on at its depth. Infinite: none held for depth alone.
    pub deep_end: f64,
    /// Highest G+C share of a newly walked (not `known`) k-mer; `None`: any. Only the high-copy
    /// plastid's AT-spacer bridges (`recruit::run_plastid_shallow_bridges`) set it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_gc_frac: Option<f64>,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            slots_log2: 31,
            floor: 0.4,
            ceiling: 10.0,
            dominance: 0.5,
            max_per_end: 50_000,
            max_fold: 2.0,
            max_ends: usize::MAX,
            deep_end: f64::INFINITY,
            max_gc_frac: None,
        }
    }
}

/// Counters of one cache line: a k-mer's four counters are in one line, so a count costs one
/// memory access, not four (`KmerCounts`).
#[repr(align(64))]
struct Line([AtomicU16; 32]);

/// Count-min table of canonical `K`-mers with conservative update: a k-mer increments only its
/// smallest counters, so a count overstates by little more than the k-mers sharing all four of
/// them. ZM4: 23 Gb of reads, about 21 G k-mers over 2^31 counters.
pub struct KmerCounts {
    lines: Vec<Line>,
    line_bits: u32,
    /// Word length counted (`K` for the frontier walk, the bait's for recruitment's gate).
    k: usize,
    pub reads: u64,
    pub bases: u64,
    pub seconds: f64,
    /// The distinct k-mers of a hash-chosen `1 / SAMPLED_KMERS` of all k-mers (`from_source`):
    /// their counts are the library's k-mer histogram, each k-mer once, whatever its depth.
    pub sampled: Vec<u64>,
}

/// One k-mer in this many is kept in `KmerCounts::sampled`: a rice library (~400 Mb nuclear,
/// ~500 kb mitochondrion) gives ~3 M nuclear and ~4,000 mitochondrial k-mers.
pub const SAMPLED_KMERS: u64 = 128;

#[inline]
fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

impl KmerCounts {
    pub fn new(slots_log2: u32) -> Self {
        Self::with_k(slots_log2, K)
    }

    /// A table of canonical `k`-mers.
    pub fn with_k(slots_log2: u32, k: usize) -> Self {
        let line_bits = slots_log2.max(5) - 5;
        Self {
            lines: (0..1usize << line_bits)
                .map(|_| Line(std::array::from_fn(|_| AtomicU16::new(0))))
                .collect(),
            line_bits,
            k,
            reads: 0,
            bases: 0,
            seconds: 0.0,
            sampled: Vec::new(),
        }
    }

    /// Count every read of `inputs` in one pass.
    pub fn from_reads(inputs: &[PathBuf], slots_log2: u32) -> Result<Self> {
        Self::from_source(crate::recruit::read_batches(inputs), slots_log2, K)
    }

    /// Count the `k`-mers of every read the batches give (the inputs, or a recruitment cache).
    pub fn from_source(source: crate::seedfree::Batches, slots_log2: u32, k: usize) -> Result<Self> {
        let start = Instant::now();
        let mut table = Self::with_k(slots_log2, k);
        let (batches, reader) = source;
        let mut sampled: rustc_hash::FxHashSet<u64> = Default::default();
        let bound = u64::MAX / SAMPLED_KMERS;
        for batch in batches {
            table.reads += batch.len() as u64;
            table.bases += batch.iter().map(|r| r.seq.len() as u64).sum::<u64>();
            let picked: Vec<Vec<u64>> = batch
                .par_iter()
                .map(|r| {
                    let mut v = Vec::new();
                    for (_, key) in CanonicalKmers::new(&r.seq, table.k) {
                        table.add(key);
                        if mix64(key ^ 0x5bd1_e995) < bound {
                            v.push(key);
                        }
                    }
                    v
                })
                .collect();
            sampled.extend(picked.into_iter().flatten());
        }
        table.sampled = sampled.into_iter().collect();
        table.sampled.sort_unstable();
        reader
            .join()
            .map_err(|_| anyhow::anyhow!("k-mer counting reader panicked"))??;
        table.seconds = start.elapsed().as_secs_f64();
        Ok(table)
    }

    pub(crate) fn add_seq(&self, seq: &[u8]) {
        for (_, key) in CanonicalKmers::new(seq, self.k) {
            self.add(key);
        }
    }

    /// The line and the four distinct counters of a k-mer.
    #[inline]
    fn slots(&self, key: u64) -> (&[AtomicU16; 32], [usize; 4]) {
        let h = mix64(key);
        let line = &self.lines[(h >> (64 - self.line_bits.max(1))) as usize & (self.lines.len() - 1)].0;
        let (mut slots, mut n, mut bits, mut round) = ([0usize; 4], 0, h, 0u64);
        while n < 4 {
            if bits == 0 {
                round += 1;
                bits = mix64(h ^ round);
            }
            let s = (bits & 31) as usize;
            bits >>= 5;
            if !slots[..n].contains(&s) {
                slots[n] = s;
                n += 1;
            }
        }
        (line, slots)
    }

    /// Conservative update: raise the k-mer's smallest counters by one. When another thread
    /// moves one of them first (a failed CAS), read the four again and retry: dropping that
    /// count lost most on the deepest k-mers, those many threads add at once.
    #[inline]
    pub(crate) fn add(&self, key: u64) {
        let (line, slots) = self.slots(key);
        'attempt: loop {
            let values = slots.map(|s| line[s].load(Ordering::SeqCst));
            let min = *values.iter().min().unwrap();
            if min == u16::MAX {
                return;
            }
            for (&s, &v) in slots.iter().zip(&values) {
                if v == min
                    && line[s]
                        .compare_exchange(min, min + 1, Ordering::SeqCst, Ordering::SeqCst)
                        .is_err()
                {
                    continue 'attempt;
                }
            }
            return;
        }
    }

    /// Approximate count, capped at 65,535: at least the k-mer's occurrences. Collisions
    /// overcount, and by how much depends on the order adds come in, so tables counted on
    /// different thread counts can differ a little.
    #[inline]
    pub fn get(&self, key: u64) -> u32 {
        let (line, slots) = self.slots(key);
        u32::from(slots.iter().map(|&s| line[s].load(Ordering::Relaxed)).min().unwrap())
    }
}

#[inline]
fn encode(base: u8) -> Option<u64> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Forward 2-bit words of one length, in the encoding of `kmer::CanonicalKmers`.
#[derive(Clone, Copy)]
struct Words {
    k: usize,
    mask: u64,
}

impl Words {
    fn new(k: usize) -> Self {
        assert!((1..=crate::kmer::MAX_K).contains(&k), "k must be in 1..={}", crate::kmer::MAX_K);
        Self { k, mask: (1u64 << (2 * k)) - 1 }
    }

    /// Reverse complement of a forward word.
    #[inline]
    fn rc(self, x: u64) -> u64 {
        let mut y = !x;
        y = ((y >> 2) & 0x3333_3333_3333_3333) | ((y & 0x3333_3333_3333_3333) << 2);
        y = ((y >> 4) & 0x0F0F_0F0F_0F0F_0F0F) | ((y & 0x0F0F_0F0F_0F0F_0F0F) << 4);
        y.swap_bytes() >> (64 - 2 * self.k)
    }

    #[inline]
    fn canonical(self, x: u64) -> u64 {
        x.min(self.rc(x))
    }

    /// Forward words of a sequence, as (start, word); windows with a non-ACGT base are skipped.
    fn forward(self, seq: &[u8]) -> Vec<(usize, u64)> {
        let (mut out, mut word, mut valid) = (Vec::new(), 0u64, 0usize);
        for (i, &b) in seq.iter().enumerate() {
            match encode(b) {
                Some(c) => {
                    word = ((word << 2) | c) & self.mask;
                    valid += 1;
                    if valid >= self.k {
                        out.push((i + 1 - self.k, word));
                    }
                }
                None => valid = 0,
            }
        }
        out
    }

    fn decode(self, word: u64) -> Vec<u8> {
        (0..self.k)
            .map(|i| b"ACGT"[((word >> (2 * (self.k - 1 - i))) & 3) as usize])
            .collect()
    }

    #[inline]
    fn successors(self, word: u64) -> [u64; 4] {
        std::array::from_fn(|b| ((word << 2) | b as u64) & self.mask)
    }

    #[inline]
    fn predecessors(self, word: u64) -> [u64; 4] {
        std::array::from_fn(|b| (word >> 2) | ((b as u64) << (2 * (self.k - 1))))
    }
}

/// The frontier extension of one target, for `reconstruct.json`.
#[derive(Debug, Clone, Serialize, Default)]
pub struct Extension {
    pub reference_kmers: usize,
    /// Reference words meeting MIN_DEPTH; does not certify organelle origin.
    pub depth_supported_kmers: usize,
    pub depth_supported_fraction: f64,
    /// Median count of the reference k-mers: the target's depth in the table.
    pub depth: f64,
    pub floor: f64,
    pub ceiling: f64,
    /// Reference k-mers at the target's depth.
    pub present_reference_kmers: usize,
    /// Places where the reference stops being present, each walked from.
    pub ends: usize,
    /// Ends whose walk found at least one new k-mer.
    pub ends_extended: usize,
    /// Steps of the walk back onto reference k-mers at depth.
    pub joins: usize,
    /// Steps where two next k-mers were at depth and comparable: both walked.
    pub branches: usize,
    /// Steps with no next k-mer at depth.
    pub dead_ends: usize,
    /// Ends whose walk stopped at `max_per_end`.
    pub capped_ends: usize,
    /// Walking stopped at the target's budget (`max_fold`).
    pub budget_reached: bool,
    pub new_kmers: usize,
    /// Walked pieces left out as tips (`MIN_TIP`).
    pub tips_removed: usize,
    pub unitigs: usize,
    pub unitig_bases: usize,
    /// None, or why the target was not walked.
    pub skipped: Option<&'static str>,
    /// `extend_from_kmers` only: ends held back when there were more than `Params::max_ends`,
    /// deeper than `Params::deep_end` or further from the target's depth than those walked;
    /// `ends` counts the rest, which were walked.
    #[serde(skip_serializing_if = "is_zero")]
    pub ends_held: usize,
    /// `extend_from_kmers` only: the bait had more ends than `Params::max_ends`.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub over_max_ends: bool,
    /// `extend_from_kmers` only: the ends found, by the count of their next k-mer as a multiple of
    /// the target's depth: under 0.75, 1.5, 3, 5, 10, and over (`END_DEPTH_BINS`).
    pub ends_by_depth: [usize; 6],
    /// `extend` only: the new k-mers a walk keeping all it reached at depth took, when they
    /// outnumbered `present_reference_kmers` and the walk was redone keeping bridges only
    /// (`extend`).
    pub unbridged_walk_kmers: Option<usize>,
    /// Steps refused because a competing plastid panel explains their sequence and depth.
    #[serde(skip_serializing_if = "is_zero")]
    pub plastid_steps_held: usize,
    #[serde(skip)]
    pub sequences: Vec<Vec<u8>>,
}

/// Fewest median count for a target to be walked: below it, depth cannot tell it from the
/// nucleus, and its reference is mostly absent from the individual.
const MIN_DEPTH: f64 = 10.0;

/// Reference k-mers in a row a walk takes before it counts as rejoined (about two reads). A
/// short stretch the reference holds elsewhere does not end it: ZM4's walk into 8.5 kb no
/// reference run has stopped 1,480 bp short at ~30 bp the reference holds, from both sides, and
/// those reads were never recruited.
const JOIN_RUN: usize = 300;

/// Upper bounds of `Extension::ends_by_depth`, as multiples of the target's depth.
const END_DEPTH_BINS: [f64; 5] = [0.75, 1.5, 3.0, 5.0, 10.0];

/// Shortest walked piece kept when one of its ends leads nowhere (about a read).
const MIN_TIP: usize = 150;

/// Walk the frontier of a target whose reference is `reference` (its walk and node sequences,
/// as baited) and holds `stored_bases` (for the budget).
pub fn extend(
    counts: &KmerCounts,
    reference: &[Vec<u8>],
    stored_bases: u64,
    p: &Params,
) -> Extension {
    extend_with_plastid(counts, reference, stored_bases, p, None)
}

#[derive(Clone, Copy)]
pub(crate) struct PlastidCompetitor<'a> {
    pub words: &'a FxHashSet<u64>,
    pub depth: f64,
}

pub(crate) fn extend_with_plastid(
    counts: &KmerCounts,
    reference: &[Vec<u8>],
    stored_bases: u64,
    p: &Params,
    plastid: Option<PlastidCompetitor<'_>>,
) -> Extension {
    let w = Words::new(counts.k);
    let mut known: FxHashSet<u64> = FxHashSet::default();
    let words: Vec<Vec<(usize, u64)>> = reference.iter().map(|s| w.forward(s)).collect();
    for ws in &words {
        known.extend(ws.iter().map(|&(_, x)| w.canonical(x)));
    }
    let mut ext = Extension {
        reference_kmers: known.len(),
        ..Default::default()
    };
    if known.is_empty() {
        ext.skipped = Some("empty_reference");
        return ext;
    }
    // Absent panel alleles are not zero-depth observations of this individual's
    // organelle. Estimate only from reference words meeting the existing minimum
    // evidence depth; otherwise a larger pan can disable discovery altogether.
    let depths: Vec<u32> = known.par_iter().map(|&x| counts.get(x)).collect();
    let mut supported: Vec<u32> = depths.iter().copied()
        .filter(|&d| f64::from(d) >= MIN_DEPTH).collect();
    ext.depth_supported_kmers = supported.len();
    ext.depth_supported_fraction = supported.len() as f64 / known.len() as f64;
    if supported.is_empty() {
        ext.skipped = Some("too_shallow");
        return ext;
    }
    // Isolated above-threshold words can be count-min collisions. Require a
    // contiguous read-length reference anchor before recovering an absent-majority
    // panel; use the existing minimum retained sequence length, not a new depth gate.
    if supported.len() * 2 < known.len() {
        let anchored = words.iter().any(|ws| {
            let mut run = 0usize;
            let mut previous = None;
            ws.iter().any(|&(pos, key)| {
                if f64::from(counts.get(w.canonical(key))) >= MIN_DEPTH {
                    run = if previous == pos.checked_sub(1) { run + 1 } else { 1 };
                    previous = Some(pos);
                } else { run = 0; previous = None; }
                run >= MIN_TIP.saturating_sub(counts.k - 1)
            })
        });
        if !anchored { ext.skipped = Some("sparse_reference_support"); return ext; }
    }
    let mid = supported.len() / 2;
    let depth = f64::from(*supported.select_nth_unstable(mid).1);
    let Some(at_depth) = set_depth(&mut ext, depth, p) else {
        return ext;
    };
    // Compare abundances from the same WGS count table. The target's own
    // known words, including shared mitochondrial plastid transfers, stay in the walk.
    let plastid_guard = plastid
        .filter(|pt| pt.depth >= 2.5 * depth)
        .map(|pt| (pt.words, (pt.depth * 0.5).max(2.5 * depth)));
    ext.present_reference_kmers = depths.iter().filter(|&&c| at_depth(c)).count();
    // Ends: a present reference k-mer whose next one along the sequence (either strand) is not,
    // or that ends the sequence. Node sequences end where the graph goes on; their walk rejoins
    // the next node at once and adds nothing.
    let present = |x: u64| at_depth(counts.get(w.canonical(x)));
    let ends: Vec<u64> = words
        .par_iter()
        .flat_map_iter(|ws| {
            let mut out = Vec::new();
            for strand in [false, true] {
                let seq: Vec<u64> = if strand {
                    ws.iter().rev().map(|&(_, x)| w.rc(x)).collect()
                } else {
                    ws.iter().map(|&(_, x)| x).collect()
                };
                for i in 0..seq.len() {
                    if present(seq[i]) && (i + 1 == seq.len() || !present(seq[i + 1])) {
                        out.push(seq[i]);
                    }
                }
            }
            out
        })
        .collect();
    let budget = (p.max_fold * stored_bases as f64) as usize;
    let before = ext.clone();
    walk(counts, &known, ends.clone(), at_depth, budget, p, false, plastid_guard, &mut ext);
    // What an individual's organelle holds that its reference lacks is a share of what the
    // reference holds of it: rice's six pan reconstructions walked 0-23% of their present
    // reference k-mers (rice_715's mitochondrion 82,125 of 358,692). A walk that takes more than
    // the reference holds is in the nucleus. Oat SAMEA111508749's mitochondrion (Illumina, 11 Gb
    // nucleus under 1x, mitochondrion at 35): 114,765 reference k-mers present, 493,615 walked
    // in 15,207 pieces through 13,213 branches and 17,686 dead ends with 13 rejoins; its first
    // recruitment pass then took 2.8 M reads (47,599 without the walk) and the graph broke into
    // 30,613 unitigs. Such a walk keeps only its bridges, the paths that rejoin the reference
    // (`extend_from_kmers`), as recruitment's own walk does.
    // So does a walk that dies at more dead ends than the ends it set out from: sequence of the
    // molecule that the reference lacks goes on until it rejoins, so each end's walk dies at most
    // once, while a repeat family entered from an end branches into its copies and dies at each.
    // Rice's six pan reconstructions died at 11-44% of their ends (rice_717's mitochondrion 694
    // of 1,595). Oat's plastid, at depth 86 under the same nucleus, walked 61,449 k-mers (fewer
    // than its 85,589 present) in 1,846 pieces through 1,521 branches to 2,415 dead ends from
    // 1,348 ends; its first recruitment pass then took 1.17 M reads (98,434 without the walk).
    if ext.new_kmers > ext.present_reference_kmers || ext.dead_ends > ext.ends {
        let all = ext.new_kmers;
        ext = before;
        walk(counts, &known, ends, at_depth, budget, p, true, plastid_guard, &mut ext);
        ext.unbridged_walk_kmers = Some(all);
    }
    ext
}

/// Frontier walk from a target's k-mers alone (`known`, canonical, of `counts`' k), as
/// recruitment's bait holds them: no reference sequence orders them, and a bait of many species'
/// seeds holds much the individual lacks, so the target's `depth` is given (recruitment's k-mer
/// depth of its reads), not the median of `known`. Ends are the known k-mers at depth, either
/// strand, with a next k-mer at depth that is not known: the bait's edges, and every place where
/// the individual leaves the seeds (a difference from the related species). Only bridges are
/// kept: the k-mers on a walk's path from its end to where it rejoins `known`. In a genome's
/// worth of whole-genome reads a nuclear repeat family is as deep as a mitochondrion, and its
/// copies also hold the mitochondrion's own fragments of it: WL354's walks that kept every k-mer
/// at depth took 503,526 (9,131 branches, 59 rejoins), and recruitment then followed them to
/// 5.8 Gb of reads. At most `budget` new k-mers.
pub fn extend_from_kmers(
    counts: &KmerCounts,
    known: &FxHashSet<u64>,
    depth: f64,
    budget: usize,
    p: &Params,
) -> Extension {
    let w = Words::new(counts.k);
    let mut ext = Extension {
        reference_kmers: known.len(),
        ..Default::default()
    };
    if known.is_empty() {
        ext.skipped = Some("empty_reference");
        return ext;
    }
    let Some(at_depth) = set_depth(&mut ext, depth, p) else {
        return ext;
    };
    let present = |x: u64| at_depth(counts.get(w.canonical(x)));
    // each end with the count of its deepest next k-mer at depth that `known` lacks
    let found: Vec<(bool, Vec<(u64, u32)>)> = known
        .par_iter()
        .map(|&x| {
            if !present(x) {
                return (false, Vec::new());
            }
            let ends = [x, w.rc(x)]
                .into_iter()
                .filter_map(|y| {
                    w.successors(y)
                        .into_iter()
                        .filter(|&s| !known.contains(&w.canonical(s)) && gc_ok(w, s, p.max_gc_frac))
                        .map(|s| counts.get(w.canonical(s)))
                        .filter(|&c| at_depth(c))
                        .max()
                        .map(|c| (y, c))
                })
                .collect();
            (true, ends)
        })
        .collect();
    ext.present_reference_kmers = found.iter().filter(|f| f.0).count();
    let mut ends: Vec<(u64, u32)> = found.into_iter().flat_map(|f| f.1).collect();
    ends.sort_unstable();
    ends.dedup_by_key(|e| e.0);
    for e in &ends {
        let r = f64::from(e.1) / depth;
        ext.ends_by_depth[END_DEPTH_BINS.iter().position(|&b| r < b).unwrap_or(END_DEPTH_BINS.len())] += 1;
    }
    // Too many ends: each end is judged on its own, and the walk goes on from those nearest the
    // target's depth. Stopping the walk whole when the bait reached into nuclear repeats left
    // JN-L's mitochondrion with the ends at its gaps unwalked, among 28,445 ends at pass 3 (10,176
    // of them at 0.75-1.5 times its depth: repeat families of hundreds of copies stand there too).
    if ends.len() > p.max_ends {
        ext.over_max_ends = true;
        let found = ends.len();
        let deep = p.deep_end * depth;
        ends.retain(|e| f64::from(e.1) <= deep);
        if ends.len() > p.max_ends {
            let off = |c: u32| (f64::from(c) / depth).ln().abs();
            ends.sort_unstable_by(|a, b| off(a.1).total_cmp(&off(b.1)).then(a.0.cmp(&b.0)));
            ends.truncate(p.max_ends);
        }
        ext.ends_held = found - ends.len();
    }
    let ends: Vec<u64> = ends.into_iter().map(|e| e.0).collect();
    walk(counts, known, ends, at_depth, budget, p, true, None, &mut ext);
    ext
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

/// Whether canonical k-mer `x` of `counts`' k is a base error of another: a k-mer one substitution
/// away counted more than `fold` times as often. A base error recurs in about one read in a
/// thousand, so at a depth of thousands it is counted several times, and where it spells another
/// sequence the caller holds (a relative's copy in a many-species seed library) it is counted as
/// that sequence.
pub(crate) fn substitution_error(counts: &KmerCounts, x: u64, fold: f64) -> bool {
    let w = Words::new(counts.k);
    let c = f64::from(counts.get(x));
    (0..counts.k).any(|i| {
        let shift = 2 * i;
        let base = (x >> shift) & 3;
        (0..4u64).filter(|&b| b != base).any(|b| {
            let y = (x & !(3 << shift)) | (b << shift);
            f64::from(counts.get(w.canonical(y))) > fold * c
        })
    })
}

/// Whether k-mer `x` holds at most `max_gc_frac` of its bases as G or C (always, without one).
#[inline]
fn gc_ok(w: Words, x: u64, max_gc_frac: Option<f64>) -> bool {
    match max_gc_frac {
        None => true,
        Some(max_gc) => {
            let v = x & w.mask;
            let gc = ((v ^ (v >> 1)) & 0x5555_5555_5555_5555 & w.mask).count_ones();
            f64::from(gc) <= max_gc * (w.k as f64)
        }
    }
}

/// The target's depth band from its depth (`Extension::depth`, `floor`, `ceiling`); None, with
/// `skipped`, when it is too shallow to walk.
fn set_depth(ext: &mut Extension, depth: f64, p: &Params) -> Option<impl Fn(u32) -> bool + Copy + Sync> {
    ext.depth = depth;
    let (floor, ceiling) = (p.floor * depth, p.ceiling * depth);
    (ext.floor, ext.ceiling) = (floor, ceiling);
    if depth < MIN_DEPTH {
        ext.skipped = Some("too_shallow");
        return None;
    }
    Some(move |c: u32| f64::from(c) >= floor && f64::from(c) <= ceiling)
}

/// The ends `extend_from_kmers` would walk from: the strands of `known`'s k-mers at depth with a
/// successor at depth that `known` lacks. None for a depth too shallow to walk.
pub fn count_ends(counts: &KmerCounts, known: &FxHashSet<u64>, depth: f64, p: &Params) -> Option<usize> {
    let mut ext = Extension::default();
    let at_depth = set_depth(&mut ext, depth, p)?;
    let w = Words::new(counts.k);
    let present = |x: u64| at_depth(counts.get(w.canonical(x)));
    Some(
        known
            .par_iter()
            .filter(|&&x| present(x))
            .map(|&x| {
                [x, w.rc(x)]
                    .into_iter()
                    .filter(|&y| {
                        w.successors(y)
                            .into_iter()
                            .any(|s| !known.contains(&w.canonical(s)) && present(s))
                    })
                    .count()
            })
            .sum(),
    )
}

/// Split `new` into pieces, k-mers linked by an overlap of k-1 on either strand, and keep those
/// whose k-mers, added to `known`, leave it with no more ends (`count_ends`) than before: a piece
/// past an edge closes that end and opens one at its own tip, one across a gap closes two, and
/// one in a repeat family at the depth opens its branches. Pieces are taken in turn, each kept one
/// joining `known`. The kept k-mers, and the number withheld in how many pieces.
pub fn keep_closing_pieces(
    counts: &KmerCounts,
    known: &mut FxHashSet<u64>,
    new: &[u64],
    depth: f64,
    p: &Params,
) -> (Vec<u64>, usize, usize) {
    let mut ext = Extension::default();
    let Some(at_depth) = set_depth(&mut ext, depth, p) else {
        return (new.to_vec(), 0, 0);
    };
    let w = Words::new(counts.k);
    let present = |x: u64| at_depth(counts.get(w.canonical(x)));
    // the canonical neighbours of a canonical k-mer, on both strands
    let neighbours = |x: u64| {
        [x, w.rc(x)]
            .into_iter()
            .flat_map(|y| w.successors(y))
            .map(|s| w.canonical(s))
    };
    let index: FxHashMap<u64, usize> = new.iter().enumerate().map(|(i, &x)| (x, i)).collect();
    let mut parent: Vec<usize> = (0..new.len()).collect();
    fn find(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    for (i, &x) in new.iter().enumerate() {
        for n in neighbours(x) {
            if let Some(&j) = index.get(&n) {
                let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                if a != b {
                    parent[a] = b;
                }
            }
        }
    }
    let mut pieces: FxHashMap<usize, Vec<u64>> = FxHashMap::default();
    for (i, &x) in new.iter().enumerate() {
        let r = find(&mut parent, i);
        pieces.entry(r).or_default().push(x);
    }
    let mut pieces: Vec<Vec<u64>> = pieces.into_values().collect();
    pieces.sort_unstable_by_key(|piece| piece.iter().copied().min());
    // the strands of `x` with a successor at depth outside `held`
    let open = |x: u64, held: &dyn Fn(u64) -> bool| -> isize {
        if !present(x) {
            return 0;
        }
        [x, w.rc(x)]
            .into_iter()
            .filter(|&y| w.successors(y).into_iter().any(|s| !held(w.canonical(s)) && present(s)))
            .count() as isize
    };
    let (mut kept, mut withheld, mut withheld_pieces) = (Vec::new(), 0, 0);
    for piece in pieces {
        let inside: FxHashSet<u64> = piece.iter().copied().collect();
        let mut touched: Vec<u64> = piece.iter().flat_map(|&x| neighbours(x)).filter(|n| known.contains(n)).collect();
        touched.sort_unstable();
        touched.dedup();
        let before: isize = touched.iter().map(|&n| open(n, &|s| known.contains(&s))).sum();
        let held = |s: u64| known.contains(&s) || inside.contains(&s);
        let after: isize = touched.iter().chain(piece.iter()).map(|&n| open(n, &held)).sum();
        if after <= before {
            known.extend(piece.iter().copied());
            kept.extend(piece);
        } else {
            withheld += piece.len();
            withheld_pieces += 1;
        }
    }
    (kept, withheld, withheld_pieces)
}

/// Walk from every end (forward words) on the k-mers at depth, until the walk rejoins `known`
/// (`JOIN_RUN`), stops, or runs out of budget; the new k-mers' unitigs go to `ext.sequences`.
/// With `bridges_only`, an end's new k-mers are kept only on its paths to a rejoin, and the
/// bridges of the ends walked before it lead back to `known` as `known` does.
#[allow(clippy::too_many_arguments)]
fn walk(
    counts: &KmerCounts,
    known: &FxHashSet<u64>,
    mut ends: Vec<u64>,
    at_depth: impl Fn(u32) -> bool,
    budget: usize,
    p: &Params,
    bridges_only: bool,
    plastid_guard: Option<(&FxHashSet<u64>, f64)>,
    ext: &mut Extension,
) {
    let w = Words::new(counts.k);
    ends.sort_unstable();
    ends.dedup();
    ext.ends = ends.len();
    let mut new: FxHashSet<u64> = FxHashSet::default();
    'ends: for &end in &ends {
        // (k-mer, how many reference k-mers in a row the walk has just taken to reach it)
        let (mut stack, mut walked) = (vec![(end, 0usize)], 0usize);
        // What this end's walk has been through is kept by word (strand-specific), not by
        // canonical k-mer: in a palindrome (a stretch that reads the same on both strands, k or
        // longer) the words past its middle are the reverse complements of those before it, so
        // by canonical k-mer the walk took them for words already walked and stopped there.
        // PMAT2 benchmark, Lepiota venenata SRR30015126 (DNBSEQ 2 x 150 bp, `run short`): the
        // mitochondrion (PP933241.1, 51,173 bp, ~290x) holds a 26 bp palindrome at 49,999; the
        // walks from both sides of the 3 kb that recruitment had not reached (47,779-50,811)
        // stopped at it, 1,696 words in, and bridged nothing in 20 passes, while extension from
        // reads crept ~30 bp a pass, so the assembly lacked those 3 kb (93.5% of the reference).
        // By word, the same walks bridge 3,460 k-mers. A word is still walked once per end, so
        // the walk ends as before.
        // reference words this end's walk went through (`JOIN_RUN`), each once
        let mut through: FxHashSet<u64> = FxHashSet::default();
        // this end's new words; bridges only: the word each word was first reached from, the new
        // k-mers on the paths back from its rejoins, and the words those paths went through
        let (mut mine, mut from, mut bridge, mut traced) =
            (FxHashSet::default(), FxHashMap::default(), FxHashSet::default(), FxHashSet::default());
        while let Some((word, run)) = stack.pop() {
            let next: Vec<(u64, u32)> = w
                .successors(word)
                .into_iter()
                .filter_map(|x| {
                    let key = w.canonical(x);
                    let shared = known.contains(&key);
                    if !shared && !gc_ok(w, x, p.max_gc_frac) {
                        return None;
                    }
                    let count = counts.get(key);
                    if !at_depth(count) {
                        return None;
                    }
                    // Apply competition before dominance: a plastid branch
                    // can otherwise hide the weaker mitochondrial successor.
                    if !shared && plastid_guard.is_some_and(|(words, minimum)| {
                        f64::from(count) >= minimum && words.contains(&key)
                    }) {
                        ext.plastid_steps_held += 1;
                        return None;
                    }
                    Some((x, count))
                })
                .collect();
            let Some(top) = next.iter().map(|n| n.1).max() else {
                ext.dead_ends += 1;
                continue;
            };
            let taken: Vec<u64> = next
                .iter()
                .filter(|n| f64::from(n.1) >= p.dominance * f64::from(top))
                .map(|n| n.0)
                .collect();
            if taken.len() > 1 {
                ext.branches += 1;
            }
            for x in taken {
                let key = w.canonical(x);
                // An earlier end's bridge is a path to `known`, and reaching it is reaching
                // `known`: taken for a dead end, it cost JN-L's mitochondrion three gaps of 0.5-1.6
                // kb at its depth. Their walks went right across (2,400-2,500 of a gap's words
                // each), into a stretch of seed k-mers too short to count as a rejoin and then
                // into the bridge an end of that stretch had walked to the bait before them, and
                // were dropped; at passes 1 and 2 no walk bridged them, and no read was recruited.
                if known.contains(&key) || (bridges_only && new.contains(&key)) {
                    if run + 1 >= JOIN_RUN {
                        ext.joins += 1;
                        // bridges only: back along the walk to its end
                        let mut at = if bridges_only { word } else { end };
                        while at != end {
                            let k = w.canonical(at);
                            if !known.contains(&k) {
                                if !traced.insert(at) {
                                    break; // the rest of the way back is already a bridge
                                }
                                bridge.insert(k);
                            }
                            match from.get(&at) {
                                Some(&before) => at = before,
                                None => break,
                            }
                        }
                    } else if through.insert(x) {
                        if bridges_only {
                            from.entry(x).or_insert(word);
                        }
                        stack.push((x, run + 1));
                    }
                    continue;
                }
                if bridges_only {
                    // a k-mer an earlier end bridged is that end's
                    if new.contains(&key) || !mine.insert(x) {
                        continue;
                    }
                    from.entry(x).or_insert(word);
                } else {
                    if !mine.insert(x) {
                        continue;
                    }
                    // a k-mer an earlier end walked is that end's; one this end walked on the
                    // other strand is a palindrome's (see above), and the walk goes on
                    if !new.insert(key) {
                        if !mine.contains(&w.rc(x)) {
                            continue;
                        }
                    } else if new.len() >= budget {
                        ext.budget_reached = true;
                        ext.ends_extended += 1;
                        break 'ends;
                    }
                }
                walked += 1;
                if walked >= p.max_per_end {
                    ext.capped_ends += 1;
                    break;
                }
                stack.push((x, 0));
            }
            if walked >= p.max_per_end {
                break;
            }
        }
        if bridges_only {
            ext.ends_extended += usize::from(!bridge.is_empty());
            new.extend(bridge);
            if new.len() >= budget {
                ext.budget_reached = true;
                break;
            }
        } else {
            ext.ends_extended += usize::from(walked > 0);
        }
    }
    ext.new_kmers = new.len();
    // A piece that leads nowhere at one end and is shorter than a read is a sequencing error or
    // a collision in the table followed for a few steps, not sequence of the target.
    let anchored = |x: u64| known.contains(&w.canonical(x)) || new.contains(&w.canonical(x));
    let (kept, tips): (Vec<Vec<u8>>, Vec<Vec<u8>>) = unitigs(w, &new).into_iter().partition(|s| {
        let words = w.forward(s);
        let (first, last) = (words[0].1, words[words.len() - 1].1);
        let left = w.predecessors(first).into_iter().any(anchored);
        let right = w.successors(last).into_iter().any(anchored);
        (left && right) || s.len() >= MIN_TIP
    });
    ext.tips_removed = tips.len();
    ext.sequences = kept;
    ext.unitigs = ext.sequences.len();
    ext.unitig_bases = ext.sequences.iter().map(Vec::len).sum();
}

/// Maximal nonbranching chains of a set of canonical k-mers, as sequences.
fn unitigs(w: Words, set: &FxHashSet<u64>) -> Vec<Vec<u8>> {
    let has = |x: u64| set.contains(&w.canonical(x));
    let out_of = |x: u64| w.successors(x).into_iter().filter(|&y| has(y)).collect::<Vec<_>>();
    let into = |x: u64| w.predecessors(x).into_iter().filter(|&y| has(y)).count();
    // the one next k-mer of `x` in the set that has `x` as its only predecessor
    let next = |x: u64| match out_of(x)[..] {
        [y] if into(y) == 1 => Some(y),
        _ => None,
    };
    let mut keys: Vec<u64> = set.iter().copied().collect();
    keys.sort_unstable();
    let mut used: FxHashSet<u64> = FxHashSet::default();
    let mut result = Vec::new();
    for key in keys {
        if used.contains(&key) {
            continue;
        }
        // back to the chain's first k-mer: forward along the reverse complement (a cycle stops
        // where it comes round)
        let (mut first, mut back) = (key, FxHashSet::default());
        back.insert(key);
        while let Some(y) = next(w.rc(first)).map(|y| w.rc(y)) {
            if used.contains(&w.canonical(y)) || !back.insert(w.canonical(y)) {
                break;
            }
            first = y;
        }
        used.insert(w.canonical(first));
        let mut seq = w.decode(first);
        let mut word = first;
        while let Some(y) = next(word) {
            if !used.insert(w.canonical(y)) {
                break;
            }
            seq.push(b"ACGT"[(y & 3) as usize]);
            word = y;
        }
        result.push(seq);
    }
    result
}

/// Write the walked sequences of a target as FASTA (diagnostic: they are bait, not output).
pub fn write_fasta(path: &Path, name: &str, ext: &Extension) -> Result<()> {
    let mut text = String::new();
    for (i, s) in ext.sequences.iter().enumerate() {
        text.push_str(&format!(">{name}.frontier.{} length={}\n", i + 1, s.len()));
        text.push_str(std::str::from_utf8(s)?);
        text.push('\n');
    }
    std::fs::write(path, text)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const W: Words = Words { k: K, mask: (1u64 << (2 * K)) - 1 };
    fn forward_kmers(seq: &[u8]) -> Vec<(usize, u64)> {
        W.forward(seq)
    }
    fn canonical(x: u64) -> u64 {
        W.canonical(x)
    }
    fn rc(x: u64) -> u64 {
        W.rc(x)
    }
    fn decode(x: u64) -> Vec<u8> {
        W.decode(x)
    }

    // high bits of a mixed counter: xorshift's low bits repeat 31-mers in a few kb
    fn random(n: usize, seed: u64) -> Vec<u8> {
        (0..n as u64)
            .map(|i| b"ACGT"[(mix64(seed << 32 | i) >> 62) as usize])
            .collect()
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        crate::evidence::revcomp(s)
    }

    /// Reads of `genome` every `step` bases, both strands, `len` long.
    fn tile(table: &KmerCounts, genome: &[u8], len: usize, step: usize, copies: usize) {
        for _ in 0..copies {
            for a in (0..genome.len().saturating_sub(len)).step_by(step) {
                table.add_seq(&genome[a..a + len]);
                table.add_seq(&revcomp(&genome[a..a + len]));
            }
        }
    }

    #[test]
    fn a_walk_crosses_a_palindrome() {
        // Lepiota venenata SRR30015126: a 26 bp palindrome in the 3 kb no recruited read held;
        // the walks from both sides stopped at it and bridged nothing
        let k = 21;
        let left = random(1500, 61);
        let arm = random(13, 62);
        let palindrome = [arm.clone(), revcomp(&arm)].concat();
        let right = random(1500, 63);
        let organelle = [left.clone(), random(600, 64), palindrome, random(600, 65), right.clone()].concat();
        let table = KmerCounts::with_k(22, k);
        tile(&table, &organelle, 150, 3, 1);
        let known: FxHashSet<u64> = [&organelle[..1500], &organelle[organelle.len() - 1500..]]
            .into_iter()
            .flat_map(|s| CanonicalKmers::new(s, k).map(|(_, x)| x))
            .collect();
        let ext = extend_from_kmers(&table, &known, 100.0, 1_000_000, &Params::default());
        let w = Words::new(k);
        let held: FxHashSet<u64> = known
            .iter()
            .copied()
            .chain(ext.sequences.iter().flat_map(|s| w.forward(s).into_iter().map(|(_, x)| w.canonical(x))))
            .collect();
        assert!(
            CanonicalKmers::new(&organelle, k).all(|(_, x)| held.contains(&x)),
            "{ext:?}"
        );
    }

    #[test]
    fn words_match_the_canonical_kmers_of_the_bait() {
        let s = random(200, 7);
        let ours: Vec<u64> = forward_kmers(&s).iter().map(|&(_, x)| canonical(x)).collect();
        let theirs: Vec<u64> = CanonicalKmers::new(&s, K).map(|(_, x)| x).collect();
        assert_eq!(ours, theirs);
        let first = forward_kmers(&s)[0].1;
        assert_eq!(decode(first), s[..K].to_vec());
        assert_eq!(rc(first), forward_kmers(&revcomp(&s[..K]))[0].1);
    }

    /// Count `keys`, each `times` times, interleaved over a pool of `threads` threads.
    fn count_in_pool(table: &KmerCounts, keys: &[u64], times: usize, threads: usize) {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| {
            (0..keys.len() * times)
                .into_par_iter()
                .with_min_len(1)
                .for_each(|i| table.add(keys[i % keys.len()]));
        });
    }

    #[test]
    fn concurrent_adds_lose_no_count() {
        // ZM4 counts 21 G k-mers on 16 threads: a CAS that lost a race to another thread adding
        // the same k-mer dropped that count, most on the deepest k-mers, plastid repeats
        let keys: Vec<u64> = (0..64u64).map(|i| canonical(forward_kmers(&random(40, 500 + i))[0].1)).collect();
        for threads in [1, 8, 16] {
            let table = KmerCounts::new(22);
            count_in_pool(&table, &keys[..1], 40_000, threads);
            assert_eq!(table.get(keys[0]), 40_000, "one k-mer, {threads} threads");
            let table = KmerCounts::new(22);
            count_in_pool(&table, &keys, 500, threads);
            for &x in &keys {
                assert_eq!(table.get(x), 500, "64 k-mers, {threads} threads");
            }
        }
    }

    #[test]
    fn crowded_counts_stay_at_least_the_occurrences_on_any_thread_count() {
        // 400 k-mers over 1,024 counters: most counts are shared. Conservative update
        // depends on the order the adds come in, so the tables of 1, 8 and 16 threads differ
        // a little, but none undercounts
        let keys: Vec<u64> = (0..400u64).map(|i| canonical(forward_kmers(&random(40, 900 + i))[0].1)).collect();
        let mut tables = Vec::new();
        for threads in [1, 8, 16] {
            let table = KmerCounts::new(10);
            count_in_pool(&table, &keys, 50, threads);
            let counts: Vec<u32> = keys.iter().map(|&x| table.get(x)).collect();
            assert!(counts.iter().all(|&c| c >= 50), "{threads} threads: {counts:?}");
            tables.push(counts);
        }
        let differ = |a: &[u32], b: &[u32]| a.iter().zip(b).filter(|(x, y)| x != y).count();
        eprintln!(
            "crowded table, k-mers whose count differs from 1 thread: 8 threads {}, 16 threads {}",
            differ(&tables[0], &tables[1]),
            differ(&tables[0], &tables[2])
        );
    }

    #[test]
    fn counts_are_at_least_the_occurrences() {
        let table = KmerCounts::new(16);
        let s = random(400, 3);
        for _ in 0..7 {
            table.add_seq(&s);
        }
        table.add_seq(&revcomp(&s));
        for (_, x) in CanonicalKmers::new(&s, K) {
            assert_eq!(table.get(x), 8);
        }
        assert_eq!(table.get(canonical(forward_kmers(&random(40, 99))[0].1)), 0);
    }

    #[test]
    fn a_deep_plastid_successor_does_not_hide_the_mitochondrial_branch() {
        let prefix = random(800, 52);
        let mut extension = random(420, 53);
        extension[0] = b'A';
        let mut plastid_tail = random(400, 54);
        plastid_tail[0] = b'C';
        let mitochondrion = [prefix.as_slice(), &extension].concat();
        let plastid = [&prefix[prefix.len() - 80..], &plastid_tail].concat();
        let table = KmerCounts::new(18);
        for _ in 0..30 {
            table.add_seq(&mitochondrion);
        }
        for _ in 0..210 {
            table.add_seq(&plastid);
        }
        let words = |s: &[u8]| -> FxHashSet<u64> {
            CanonicalKmers::new(s, K).map(|(_, key)| key).collect()
        };
        let pt_words = words(&plastid);
        let mt_tail_words = words(&extension);
        let pt_tail_words = words(&plastid_tail);
        let params = Params::default();
        let reference = [prefix];
        let unguarded = extend(&table, &reference, 800, &params);
        let guarded = extend_with_plastid(
            &table, &reference, 800, &params,
            Some(PlastidCompetitor { words: &pt_words, depth: 210.0 }),
        );
        let emitted = |ext: &Extension| -> FxHashSet<u64> {
            ext.sequences.iter().flat_map(|seq| words(seq)).collect()
        };
        let unguarded_words = emitted(&unguarded);
        let guarded_words = emitted(&guarded);
        assert!(unguarded_words.intersection(&pt_tail_words).count() > 300);
        assert_eq!(unguarded_words.intersection(&mt_tail_words).count(), 0);
        assert!(guarded.plastid_steps_held > 0);
        assert_eq!(guarded_words.intersection(&pt_tail_words).count(), 0);
        assert!(guarded_words.intersection(&mt_tail_words).count() > 300);
    }

    #[test]
    fn walks_across_sequence_no_reference_holds_and_rejoins() {
        let genome = random(4000, 11);
        let table = KmerCounts::new(22);
        tile(&table, &genome, 150, 3, 1);
        // the reference lacks 1,000-1,800 and holds another allele there
        let reference = [genome[..1000].to_vec(), random(300, 5), genome[1800..].to_vec()].concat();
        let ext = extend(&table, &[reference], 3300, &Params::default());
        assert!(ext.skipped.is_none());
        assert!(ext.joins >= 1, "{ext:?}");
        let missing = &genome[1000 - K + 1..1800 + K - 1];
        let found = ext
            .sequences
            .iter()
            .any(|s| s.windows(missing.len()).any(|w| w == missing) || {
                let r = revcomp(s);
                r.windows(missing.len()).any(|w| w == missing)
            });
        assert!(found, "{ext:?}");
        assert_eq!(ext.new_kmers, 800 + K - 1);
    }

    #[test]
    fn isolated_supported_words_do_not_establish_organelle_depth() {
        let reference = random(10000, 101);
        let table = KmerCounts::new(22);
        for (_, key) in CanonicalKmers::new(&reference, K).step_by(1000) {
            for _ in 0..30 { table.add(key); }
        }
        let ext = extend(&table, &[reference], 10000, &Params::default());
        assert_eq!(ext.skipped, Some("sparse_reference_support"));
        assert!(ext.depth_supported_kmers > 0);
        assert!(ext.depth_supported_fraction < 0.01);
        assert_eq!(ext.new_kmers, 0);
    }

    #[test]
    fn absent_panel_alleles_do_not_disable_novel_sequence_discovery() {
        let genome = random(4000, 11);
        let table = KmerCounts::new(22);
        tile(&table, &genome, 150, 3, 1);
        let reference = [genome[..1000].to_vec(), random(300, 5), genome[1800..].to_vec()].concat();
        let base = extend(&table, &[reference.clone()], 3300, &Params::default());
        let enlarged = extend(&table, &[reference, random(12000, 99)], 15300, &Params::default());
        assert!(enlarged.skipped.is_none(), "{enlarged:?}");
        assert_eq!(base.depth, enlarged.depth);
        assert_eq!(base.new_kmers, enlarged.new_kmers);
        let mut a = base.sequences;
        let mut b = enlarged.sequences;
        a.sort(); b.sort();
        assert_eq!(a, b);
        let absent = extend(&table, &[random(12000, 99)], 12000, &Params::default());
        assert_eq!(absent.skipped, Some("too_shallow"));
    }

    #[test]
    fn a_short_stretch_the_reference_holds_elsewhere_does_not_stop_the_walk() {
        let genome = random(4000, 13);
        let table = KmerCounts::new(22);
        tile(&table, &genome, 150, 3, 1);
        // the reference lacks 1,000-2,000 but holds 1,400-1,440 elsewhere (another run's copy)
        let reference = [
            genome[..1000].to_vec(),
            random(200, 6),
            genome[1400..1440].to_vec(),
            random(200, 8),
            genome[2000..].to_vec(),
        ]
        .concat();
        let ext = extend(&table, &[reference], 3500, &Params::default());
        // every k-mer between the two pieces but those of the 40 bp the reference holds
        assert_eq!(ext.new_kmers, 1000 + K - 1 - (40 - K + 1), "{ext:?}");
    }

    #[test]
    fn a_short_dead_end_off_the_walk_is_left_out() {
        let genome = random(4000, 17);
        let table = KmerCounts::new(22);
        tile(&table, &genome, 150, 3, 1);
        // reads as deep as the genome's that leave it at 1,200 for 40 bases and stop
        let spur = [genome[1080..1200].to_vec(), random(40, 9)].concat();
        for _ in 0..40 {
            table.add_seq(&spur);
            table.add_seq(&revcomp(&spur));
        }
        // a reference of the first 1,000 bases: the one walk passes the branch at 1,200. It holds
        // more present elsewhere, another molecule, circular (its ends walk round and rejoin), so
        // the walk keeps all it took
        let other = random(4000, 18);
        tile(&table, &[other.clone(), other[..200].to_vec()].concat(), 150, 3, 1);
        let ext = extend(&table, &[genome[..1000].to_vec(), other], 7400, &Params::default());
        assert_eq!(ext.unbridged_walk_kmers, None, "{ext:?}");
        assert_eq!(ext.branches, 1, "{ext:?}");
        assert!(ext.tips_removed >= 1, "{ext:?}");
        let tail = &spur[120..];
        assert!(ext.sequences.iter().all(|s| {
            !s.windows(20).any(|w| w == &tail[..20]) && !revcomp(s).windows(20).any(|w| w == &tail[..20])
        }));
        // the walk on from 1,000 stays, in two pieces either side of the branch
        let held: FxHashSet<u64> = ext
            .sequences
            .iter()
            .flat_map(|s| forward_kmers(s).into_iter().map(|(_, x)| canonical(x)))
            .collect();
        let missing = &genome[1000 - K + 1..1600 + K - 1];
        assert!(forward_kmers(missing).iter().all(|&(_, x)| held.contains(&canonical(x))));
    }

    #[test]
    fn a_walk_taking_more_than_the_reference_holds_keeps_its_bridges_only() {
        // oat SAMEA111508749: a nuclear repeat family as deep as the mitochondrion, entered from
        // the gap the reference lacks, took four times the reference's present k-mers
        let genome = random(4000, 51);
        let family = [genome[1200..1400].to_vec(), random(8000, 52)].concat();
        let table = KmerCounts::new(22);
        tile(&table, &genome, 150, 3, 1); // ~100x
        tile(&table, &family, 150, 3, 1); // ~100x, leaving the organelle at 1,400
        let reference = [genome[..1000].to_vec(), random(300, 53), genome[1800..].to_vec()].concat();
        let ext = extend(&table, &[reference], 3300, &Params::default());
        let all = ext.unbridged_walk_kmers.expect("the walk took more than the reference holds");
        assert!(all > ext.present_reference_kmers, "{ext:?}");
        // the gap, rejoined on both sides, is kept; the family's own sequence is not
        assert!(ext.new_kmers <= 800 + K - 1, "{ext:?}");
        let held: FxHashSet<u64> = ext
            .sequences
            .iter()
            .flat_map(|s| forward_kmers(s).into_iter().map(|(_, x)| canonical(x)))
            .collect();
        let gap = &genome[1000..1800];
        assert!(forward_kmers(gap).iter().all(|&(_, x)| held.contains(&canonical(x))), "{ext:?}");
        let tail = &family[1000..1040];
        assert!(ext.sequences.iter().all(|s| {
            !s.windows(40).any(|w| w == tail) && !revcomp(s).windows(40).any(|w| w == tail)
        }));
        // a walk within the reference's own share keeps all it took
        let ok = extend(&table, &[genome.clone()], 4000, &Params::default());
        assert_eq!(ok.unbridged_walk_kmers, None);
    }

    #[test]
    fn a_walk_dying_at_more_dead_ends_than_it_set_out_from_keeps_its_bridges_only() {
        // a repeat family entered from the gap the reference lacks: sixteen copies, each sharing
        // 80 bases with the gap and going on into 200 of its own, each a dead end. The walk takes
        // fewer k-mers than the reference holds but dies at more dead ends than its ends
        let genome = random(4000, 61);
        let table = KmerCounts::new(22);
        tile(&table, &genome, 150, 3, 1);
        let mut tails = Vec::new();
        for i in 0..16u64 {
            // as deep as the genome: each leaves it after its 80 shared bases
            let at = 1100 + 40 * i as usize;
            let tail = random(200, 70 + i);
            let copy = [genome[at - 80..at].to_vec(), tail.clone()].concat();
            for _ in 0..40 {
                table.add_seq(&copy);
                table.add_seq(&revcomp(&copy));
            }
            tails.push(tail);
        }
        let other = random(4000, 62);
        tile(&table, &other, 150, 3, 1);
        let reference = [genome[..1000].to_vec(), random(300, 63), genome[1800..].to_vec()].concat();
        let ext = extend(&table, &[reference, other], 7600, &Params::default());
        let all = ext.unbridged_walk_kmers.expect("the walk died at more dead ends than its ends");
        assert!(all <= ext.present_reference_kmers, "{ext:?}");
        let held: FxHashSet<u64> = ext
            .sequences
            .iter()
            .flat_map(|s| forward_kmers(s).into_iter().map(|(_, x)| canonical(x)))
            .collect();
        let gap = &genome[1000..1800];
        assert!(forward_kmers(gap).iter().all(|&(_, x)| held.contains(&canonical(x))), "{ext:?}");
        for tail in &tails {
            assert!(forward_kmers(&tail[40..]).iter().all(|&(_, x)| !held.contains(&canonical(x))), "{ext:?}");
        }
    }

    #[test]
    fn shallow_nuclear_sequence_is_not_walked() {
        let organelle = random(3000, 21);
        let nucleus = [random(1500, 22), organelle[1200..1500].to_vec(), random(1500, 23)].concat();
        let table = KmerCounts::new(22);
        tile(&table, &organelle, 150, 3, 1); // ~100x
        tile(&table, &nucleus, 150, 30, 1); // ~10x, with a NUMT of the organelle
        let ext = extend(&table, &[organelle.clone()], 3000, &Params::default());
        assert_eq!(ext.new_kmers, 0, "{ext:?}");
        // and an organelle reference missing a piece still finds only that piece
        let partial = [organelle[..1000].to_vec(), organelle[1100..].to_vec()].concat();
        let ext = extend(&table, &[partial], 2900, &Params::default());
        assert_eq!(ext.new_kmers, 100 + K - 1, "{ext:?}");
    }

    #[test]
    fn budget_stops_the_walk() {
        let genome = random(4000, 31);
        let table = KmerCounts::new(22);
        tile(&table, &genome, 150, 3, 1);
        let ext = extend(&table, &[genome[..500].to_vec()], 50, &Params::default());
        assert!(ext.budget_reached);
        assert_eq!(ext.new_kmers, 100);
    }

    #[test]
    fn a_bait_of_kmers_alone_is_bridged_across_its_gaps_and_a_relatives_differences_only() {
        // recruitment's gate table: 21-mers; the bait is a relative's copy of the organelle (a
        // difference every 400) with 1,000 bases missing, beside the shallow nucleus and a
        // nuclear repeat family as deep as the organelle that shares 200 bases with it
        let k = 21;
        let organelle = random(4000, 41);
        let nucleus = [random(1500, 42), organelle[2500..2600].to_vec(), random(1500, 43)].concat();
        let repeat = [organelle[1300..1500].to_vec(), random(1000, 44)].concat();
        let table = KmerCounts::with_k(22, k);
        tile(&table, &organelle, 150, 3, 1); // ~100x
        tile(&table, &nucleus, 150, 30, 1); // ~10x, with a NUMT of the organelle
        tile(&table, &repeat, 150, 3, 1); // ~100x
        let mut relative = organelle.clone();
        for i in [200, 600, 1000, 2800, 3200] {
            relative[i] = if relative[i] == b'A' { b'C' } else { b'A' };
        }
        let known: FxHashSet<u64> = [&relative[..1500], &relative[2500..3900]]
            .into_iter()
            .flat_map(|s| CanonicalKmers::new(s, k).map(|(_, x)| x))
            .collect();
        let ext = extend_from_kmers(&table, &known, 100.0, 1_000_000, &Params::default());
        assert!(ext.skipped.is_none(), "{ext:?}");
        let w = Words::new(k);
        let held: FxHashSet<u64> = known
            .iter()
            .copied()
            .chain(ext.sequences.iter().flat_map(|s| w.forward(s).into_iter().map(|(_, x)| w.canonical(x))))
            .collect();
        let words = |s: &[u8]| CanonicalKmers::new(s, k).map(|(_, x)| x).collect::<Vec<u64>>();
        // the individual's organelle across the gap and the differences
        assert!(words(&organelle[..3900]).iter().all(|x| held.contains(x)), "{ext:?}");
        // but not past the bait's edge, where no walk rejoins
        assert!(words(&organelle[3880..3950]).iter().all(|x| !held.contains(x)), "{ext:?}");
        // nor into the repeat family, or anything of the nucleus
        let organelles = words(&organelle).into_iter().collect::<FxHashSet<u64>>();
        let foreign = words(&nucleus).into_iter().chain(words(&repeat)).filter(|x| !organelles.contains(x));
        assert!(foreign.into_iter().all(|x| !held.contains(&x)), "{ext:?}");
        assert!(ext.branches > 0, "{ext:?}");
        // a target far shallower than the floor is not walked
        let ext = extend_from_kmers(&table, &known, 5.0, 1_000_000, &Params::default());
        assert_eq!(ext.skipped, Some("too_shallow"));
        // one whose bait has more ends than the caller allows walks as many as it allows, those
        // nearest its depth, and holds back the rest
        let all = extend_from_kmers(&table, &known, 100.0, 1_000_000, &Params::default());
        assert!(!all.over_max_ends && all.ends_by_depth.iter().sum::<usize>() == all.ends, "{all:?}");
        let p = Params { max_ends: all.ends - 1, ..Params::default() };
        let capped = extend_from_kmers(&table, &known, 100.0, 1_000_000, &p);
        assert_eq!((capped.skipped, capped.ends, capped.ends_held, capped.over_max_ends), (None, all.ends - 1, 1, true));
        // the ends are those the walk counts
        assert_eq!(count_ends(&table, &known, 100.0, &Params::default()), Some(all.ends));
        assert_eq!(count_ends(&table, &known, 5.0, &Params::default()), None);
        // the walk's own bridges close the ends they leave from, and are kept whole; the repeat
        // family's k-mers at depth branch, and are withheld
        let bridges: Vec<u64> = all.sequences.iter().flat_map(|s| w.forward(s).into_iter().map(|(_, x)| w.canonical(x))).filter(|x| !known.contains(x)).collect::<FxHashSet<u64>>().into_iter().collect();
        let mut held = known.clone();
        let (kept, withheld, _) = keep_closing_pieces(&table, &mut held, &bridges, 100.0, &Params::default());
        assert_eq!((kept.len(), withheld), (bridges.len(), 0));
        assert!(count_ends(&table, &held, 100.0, &Params::default()).unwrap() <= all.ends);
        let family: Vec<u64> = words(&repeat).into_iter().filter(|x| !known.contains(x) && !organelles.contains(x)).collect::<FxHashSet<u64>>().into_iter().collect();
        if !family.is_empty() {
            let mut held = known.clone();
            let (kept, _, _) = keep_closing_pieces(&table, &mut held, &family, 100.0, &Params::default());
            assert!(count_ends(&table, &held, 100.0, &Params::default()).unwrap() <= all.ends, "{} kept", kept.len());
        }
        let p = Params { max_ends: all.ends, ..Params::default() };
        assert_eq!(extend_from_kmers(&table, &known, 100.0, 1_000_000, &p).sequences, all.sequences);
    }

    #[test]
    fn a_base_error_of_a_deep_kmer_is_told_from_a_kmer_at_its_own_depth() {
        let k = 21;
        let table = KmerCounts::with_k(22, k);
        let deep = random(200, 81);
        for _ in 0..500 {
            table.add_seq(&deep);
        }
        // a base error of the deep sequence, seen in 5 reads, beside an unrelated sequence at 5
        let mut error = deep.clone();
        error[100] = if error[100] == b'A' { b'C' } else { b'A' };
        let other = random(200, 82);
        for _ in 0..5 {
            table.add_seq(&error[60..140]);
            table.add_seq(&other);
        }
        let err: Vec<u64> = CanonicalKmers::new(&error[80..121], k).map(|(_, x)| x).collect();
        assert!(err.iter().all(|&x| substitution_error(&table, x, 20.0)));
        assert!(CanonicalKmers::new(&other, k).all(|(_, x)| !substitution_error(&table, x, 20.0)));
        assert!(CanonicalKmers::new(&deep, k).all(|(_, x)| !substitution_error(&table, x, 20.0)));
    }

    #[test]
    fn growing_ends_hold_back_those_deeper_than_the_target_and_walk_its_gaps() {
        // JN-L's mitochondrion: its walk stopped for good as its ends multiplied into nuclear
        // repeats, and gaps of 0.5-1 kb at its depth, flanked by its reads, were never closed.
        // Here the bait misses 500 bases of the organelle and meets, at another edge, a repeat
        // family five times as deep that holds 100 bases of it.
        let k = 21;
        let organelle = random(3000, 71);
        let repeat = [random(500, 72), organelle[1900..2000].to_vec(), random(1000, 73)].concat();
        let table = KmerCounts::with_k(22, k);
        tile(&table, &organelle, 150, 3, 1); // ~100x
        tile(&table, &repeat, 150, 3, 5); // ~500x
        let known: FxHashSet<u64> = [&organelle[..1000], &organelle[1500..2000]]
            .into_iter()
            .flat_map(|s| CanonicalKmers::new(s, k).map(|(_, x)| x))
            .collect();
        let all = extend_from_kmers(&table, &known, 100.0, 1_000_000, &Params::default());
        assert_eq!((all.ends, all.ends_held), (4, 0), "{all:?}");
        // more ends than allowed: the two into the repeat (both strands of its junction) are held
        // and the gap is walked from both sides
        let p = Params { max_ends: 2, deep_end: 3.0, ..Params::default() };
        let ext = extend_from_kmers(&table, &known, 100.0, 1_000_000, &p);
        assert_eq!((ext.skipped, ext.ends, ext.ends_held), (None, 2, 2), "{ext:?}");
        let w = Words::new(k);
        let held: FxHashSet<u64> = ext.sequences.iter().flat_map(|s| w.forward(s).into_iter().map(|(_, x)| w.canonical(x))).collect();
        assert!(CanonicalKmers::new(&organelle[1000..1500], k).all(|(_, x)| held.contains(&x) || known.contains(&x)), "{ext:?}");
        assert!(CanonicalKmers::new(&repeat[1100..], k).all(|(_, x)| !held.contains(&x)), "{ext:?}");
        // none held for depth alone: the ends nearest the target's depth are still those at its
        // gap, not those into the repeat family five times as deep
        let p = Params { max_ends: 2, ..Params::default() };
        let near = extend_from_kmers(&table, &known, 100.0, 1_000_000, &p);
        assert_eq!((near.skipped, near.ends, near.ends_held), (None, 2, 2), "{near:?}");
        assert_eq!(near.sequences, ext.sequences);
        // the ends at depth alone still more than allowed: the walk goes on from as many as allowed
        let p = Params { max_ends: 1, deep_end: 3.0, ..Params::default() };
        let one = extend_from_kmers(&table, &known, 100.0, 1_000_000, &p);
        assert_eq!((one.skipped, one.ends, one.ends_held, one.over_max_ends), (None, 1, 3, true), "{one:?}");
        let walked: FxHashSet<u64> = one.sequences.iter().flat_map(|s| w.forward(s).into_iter().map(|(_, x)| w.canonical(x))).collect();
        assert!(CanonicalKmers::new(&organelle[1000..1500], k).all(|(_, x)| walked.contains(&x) || known.contains(&x)), "{one:?}");
    }

    #[test]
    fn a_walk_that_reaches_an_earlier_ends_bridge_has_rejoined() {
        // JN-L's mitochondrion: seed k-mers on both sides of a gap, too few in a row to count as a
        // rejoin, and the bait's own sequence further out. The fragments' outer ends walk to the
        // bait first; then the walks across the gap reach those bridges and were dropped there.
        let k = 21;
        let w = Words::new(k);
        // a seed for which the fragments' outer ends are walked first (ends go in word order)
        let (organelle, seed) = (71..400u64)
            .map(|seed| (random(5000, seed), seed))
            .find(|(o, _)| {
                let fw = |a: usize| w.forward(&o[a..a + k])[0].1;
                let first = [w.rc(fw(1300)), fw(2639)];
                let later = [fw(979), w.rc(fw(3000)), fw(1339), w.rc(fw(2600))];
                first.iter().max() < later.iter().min()
            })
            .expect("a seed with the fragments' outer ends first");
        let table = KmerCounts::with_k(22, k);
        tile(&table, &organelle, 150, 3, 1); // ~100x
        let known: FxHashSet<u64> = [&organelle[..1000], &organelle[1300..1360], &organelle[2600..2660], &organelle[3000..]]
            .into_iter()
            .flat_map(|s| CanonicalKmers::new(s, k).map(|(_, x)| x))
            .collect();
        let ext = extend_from_kmers(&table, &known, 100.0, 1_000_000, &Params::default());
        let held: FxHashSet<u64> = ext.sequences.iter().flat_map(|s| w.forward(s).into_iter().map(|(_, x)| w.canonical(x))).collect();
        let missing = CanonicalKmers::new(&organelle[1000..3000], k).filter(|(_, x)| !held.contains(x) && !known.contains(x)).count();
        assert_eq!(missing, 0, "seed {seed}: {ext:?}");
    }
}
