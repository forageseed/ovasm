//! Seed-free organelle discovery.
//!
//! Organelle genomes are present at many times the nuclear copy number (Nipponbare HiFi:
//! mitochondria ~433x, plastids ~2,665x, nucleus ~80x), so their k-mers stand out in a depth
//! sketch without any reference. A read is organelle-like when its sampled k-mers are deep
//! AND uniformly deep along the read; high-copy nuclear repeats usually sit next to single-copy
//! flanks, which makes their depth profile uneven. Organelle-like reads are then split into
//! depth clusters (plastid and mitochondrion form separate peaks).

use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

use anyhow::{bail, Result};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::Serialize;

use crate::kmer::CanonicalKmers;
use crate::recruit::{peak_rss_mb, read_batches, unit_hash, write_rec, Rec};

#[derive(Debug, Clone, Serialize)]
pub struct DiscoverParams {
    pub k: usize,
    /// Keep one k-mer in `scale` (FracMinHash) for the depth sketch.
    pub scale: u64,
    /// Bases read to build the sketch; 0 reads the whole input. A prefix stands for the whole
    /// only when reads come in random order, and runs are not always shuffled: in the v4
    /// holdout Vicia run, 7,414 of its 7,449 plastid reads came after the first 3 Gb of 3.29 Gb,
    /// so a 3 Gb sketch saw the plastid at ~5x and judged none of its reads organelle-like.
    pub sketch_bases: u64,
    /// Organelle threshold = nuclear peak depth x this factor.
    pub depth_fold: f64,
    /// Minimum sampled k-mers for a read to be judged.
    pub min_sampled: usize,
    /// Fraction of the read's sampled k-mers that must exceed the organelle threshold.
    pub min_high_frac: f64,
    /// Maximum (Q3 - Q1) / median of sampled k-mer depths: uniformity along the read.
    pub max_spread: f64,
    /// Minimum distinct / total sampled k-mers within a read. Tandem arrays (rDNA,
    /// centromeric satellites) are deep and uniform too, but repeat their k-mers in-read.
    pub min_distinct: f64,
    /// Minimum reads for a depth peak to become a cluster.
    pub min_cluster_reads: usize,
    pub target_depth: Option<f64>,
    pub salt: u64,
    /// Write every read's features to profiles.tsv (threshold tuning).
    pub dump_profiles: bool,
}

#[inline]
fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn sampled(seq: &[u8], k: usize, threshold: u64) -> impl Iterator<Item = u64> + '_ {
    CanonicalKmers::new(seq, k)
        .map(|(_, km)| km)
        .filter(move |&km| mix64(km) < threshold)
}

/// The sampled k-mers of a packed read, in order: `sampled` of its unpacked sequence. Every pass
/// of the depth gate and of the protein seeds over the cached reads asks this of every read.
fn sampled_packed(packed: &[u8], len: usize, k: usize, threshold: u64) -> Vec<u64> {
    // one k-mer in `scale` (64) is sampled
    let mut out = Vec::with_capacity(len / 48 + 4);
    crate::kmer::for_each_packed_kmer(packed, len, k, |km| {
        if mix64(km) < threshold {
            out.push(km);
        }
    });
    out
}

/// Fewest distinct sampled k-mers `DepthGate::copy_depth` judges a read by. A read inside a
/// tandem array holds only its unit's k-mers, a few of which the sketch samples (a 455 bp unit:
/// about 7, by chance 1 or 2), and HiFi counts them exactly; a satellite's ratio is tens of times
/// over the ceiling at any of its k-mers.
pub const MIN_COPY_KMERS: usize = 1;

const TABLE_HASH_SALT: u64 = 0x9E37_79B9_7F4A_7C15;
const SHARD_BITS: u32 = 6;
const N_SHARDS: usize = 1 << SHARD_BITS;
const SHARD_MASK: usize = N_SHARDS - 1;
const SHARD_SALT: u64 = 0xD1B5_4A32_D192_ED03;

#[inline]
fn table_hash(km: u64) -> u64 {
    mix64(km.wrapping_add(TABLE_HASH_SALT))
}

#[inline]
fn shard_of(km: u64) -> usize {
    (mix64(km ^ SHARD_SALT) as usize) & SHARD_MASK
}

#[derive(Clone, Default)]
struct MixBuildHasher;

struct MixHasher(u64);

impl std::hash::BuildHasher for MixBuildHasher {
    type Hasher = MixHasher;

    #[inline]
    fn build_hasher(&self) -> MixHasher {
        MixHasher(0)
    }
}

impl std::hash::Hasher for MixHasher {
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.0 = table_hash(i);
    }

    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut h = self.0;
        let mut chunks = bytes.chunks_exact(8);
        for chunk in &mut chunks {
            let word = u64::from_le_bytes(chunk.try_into().unwrap());
            h = mix64(h ^ word.wrapping_add(TABLE_HASH_SALT));
        }
        let rem = chunks.remainder();
        if !rem.is_empty() {
            let mut buf = [0u8; 8];
            buf[..rem.len()].copy_from_slice(rem);
            let word = u64::from_le_bytes(buf) ^ ((rem.len() as u64) << 56);
            h = mix64(h ^ word.wrapping_add(TABLE_HASH_SALT));
        }
        self.0 = h;
    }

    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

type MixHashMap<K, V> = std::collections::HashMap<K, V, MixBuildHasher>;
type MixHashSet<K> = std::collections::HashSet<K, MixBuildHasher>;

/// One shard of the sampled k-mer counts, exact: a k-mer seen once sits in `singles` (a bare key
/// set, about half the bytes of a counted entry) and moves to `counts` on its second sighting.
/// Read errors make most of a long-read library's distinct sampled k-mers singletons, so this
/// saves their memory without approximating any count: an unseen k-mer reads 0, a singleton 1,
/// a recurrent one its exact count, as in the single map it replaces. (A Bloom filter in place
/// of `singles` was tried: its false positives turn singletons into count 2 and add 1 to some
/// recurrent counts, and the read depth medians built on them moved recruitment and assembly.)
#[derive(Default)]
struct Shard {
    counts: MixHashMap<u64, u32>,
    singles: MixHashSet<u64>,
}

impl Shard {
    #[inline]
    fn insert_key(&mut self, km: u64) {
        if let Some(v) = self.counts.get_mut(&km) {
            *v += 1;
        } else if self.singles.remove(&km) {
            self.counts.insert(km, 2);
        } else {
            self.singles.insert(km);
        }
    }

    #[inline]
    fn count(&self, km: u64) -> u32 {
        match self.counts.get(&km) {
            Some(&c) => c,
            None => self.singles.contains(&km) as u32,
        }
    }
}

struct Sketch {
    shards: Vec<Shard>,
    bases: u64,
}

impl Default for Sketch {
    fn default() -> Self {
        Self::new()
    }
}

impl Sketch {
    fn new() -> Self {
        Self {
            shards: (0..N_SHARDS).map(|_| Shard::default()).collect(),
            bases: 0,
        }
    }

    /// Times the sketch saw `km`: 0 never, 1 once, else the exact count.
    #[inline]
    fn count(&self, km: u64) -> u32 {
        self.shards[shard_of(km)].count(km)
    }

    fn distinct_sampled(&self) -> usize {
        self.shards.iter().map(|s| s.counts.len() + s.singles.len()).sum()
    }

    /// Insertion is per shard (a k-mer's count only ever changes in its own shard), so the shards
    /// fill in parallel; counts do not depend on the order the k-mers arrive in.
    fn add_sharded_chunks(&mut self, chunks: Vec<Vec<Vec<u64>>>) {
        self.shards.par_iter_mut().enumerate().for_each(|(s, shard)| {
            for chunk in &chunks {
                for &km in &chunk[s] {
                    shard.insert_key(km);
                }
            }
        });
    }

    #[cfg(test)]
    fn from_raw_counts_for_test(entries: impl IntoIterator<Item = (u64, u32)>) -> Self {
        let mut sketch = Self::new();
        for (km, c) in entries {
            let shard = &mut sketch.shards[shard_of(km)];
            if c == 1 {
                shard.singles.insert(km);
            } else {
                shard.counts.insert(km, c);
            }
        }
        sketch
    }

    #[cfg(test)]
    fn raw_histogram(&self) -> std::collections::BTreeMap<u32, u64> {
        let mut hist = std::collections::BTreeMap::new();
        for shard in &self.shards {
            for &count in shard.counts.values() {
                *hist.entry(count).or_insert(0) += 1;
            }
            if !shard.singles.is_empty() {
                *hist.entry(1).or_insert(0) += shard.singles.len() as u64;
            }
        }
        hist
    }
}

/// `find discover`'s long-read defaults, as `DepthGate::long_reads` sketches with them (scale
/// 64, the whole input).
fn long_read_gate_params() -> DiscoverParams {
    DiscoverParams {
        k: 21,
        scale: 64,
        sketch_bases: 0,
        depth_fold: 3.0,
        min_sampled: 20,
        min_high_frac: 0.9,
        max_spread: 1.5,
        min_distinct: 0.8,
        min_cluster_reads: 20,
        target_depth: None,
        salt: 0,
        dump_profiles: false,
    }
}

/// The depth gate's first sketch pass, counted from reads another pass already reads
/// (recruitment's first pass): `sample` per read on any thread, `add` in any order. The counts do
/// not depend on the order, so the gate is the one `DepthGate::long_reads_from` builds.
pub struct GateSketch {
    sketch: Sketch,
    k: usize,
    threshold: u64,
}

impl Default for GateSketch {
    fn default() -> Self {
        let p = long_read_gate_params();
        Self {
            sketch: Sketch::new(),
            k: p.k,
            threshold: u64::MAX / p.scale,
        }
    }
}

impl GateSketch {
    /// The sampled k-mers of one read.
    pub fn sample(k: usize, threshold: u64, seq: &[u8]) -> Vec<u64> {
        sampled(seq, k, threshold).collect()
    }

    /// `sample` of a read from its packed form (`replay::Entry::packed`): the same k-mers.
    pub fn sample_packed(k: usize, threshold: u64, packed: &[u8], len: usize) -> Vec<u64> {
        sampled_packed(packed, len, k, threshold)
    }

    /// `k` and `threshold` for `sample`.
    pub fn sampling(&self) -> (usize, u64) {
        (self.k, self.threshold)
    }

    /// One batch: the sampled k-mers of each read and the batch's bases.
    pub fn add(&mut self, reads: Vec<Vec<u64>>, bases: u64) {
        self.sketch.bases += bases;
        let total_kmers: usize = reads.iter().map(Vec::len).sum();
        if total_kmers < 4096 {
            for v in reads {
                for km in v {
                    self.sketch.shards[shard_of(km)].insert_key(km);
                }
            }
        } else {
            let chunk_sz = (reads.len() / (rayon::current_num_threads() * 2).max(1)).max(16);
            let chunks: Vec<Vec<Vec<u64>>> = reads
                .par_chunks(chunk_sz)
                .map(|slice| {
                    let mut local = vec![Vec::new(); N_SHARDS];
                    for v in slice {
                        for &km in v {
                            local[shard_of(km)].push(km);
                        }
                    }
                    local
                })
                .collect();
            self.sketch.add_sharded_chunks(chunks);
        }
    }
}

/// Batches of reads and the thread producing them: the input files (`read_batches`), or the
/// recruitment cache that holds their sequences (`Replay::sequences`).
pub type Batches = (
    crossbeam_channel::Receiver<Vec<Rec>>,
    std::thread::JoinHandle<Result<()>>,
);

fn build_sketch(batches: Batches, p: &DiscoverParams, threshold: u64) -> Result<Sketch> {
    let (rx, reader) = batches;
    let mut sketch = Sketch::new();
    for batch in rx.iter() {
        sketch.bases += batch.iter().map(|r| r.seq.len() as u64).sum::<u64>();
        let chunk_sz = (batch.len() / (rayon::current_num_threads() * 2).max(1)).max(16);
        let chunks: Vec<Vec<Vec<u64>>> = batch
            .par_chunks(chunk_sz)
            .map(|recs| {
                let mut local = vec![Vec::new(); N_SHARDS];
                for r in recs {
                    for km in sampled(&r.seq, p.k, threshold) {
                        local[shard_of(km)].push(km);
                    }
                }
                local
            })
            .collect();
        sketch.add_sharded_chunks(chunks);
        if p.sketch_bases > 0 && sketch.bases >= p.sketch_bases {
            break;
        }
    }
    drop(rx); // stops the reader early; its send error is an expected shutdown
    let _ = reader.join();
    Ok(sketch)
}

fn histogram_peak(hist: &FxHashMap<u32, u64>) -> u32 {
    hist.iter()
        .max_by_key(|&(&c, &n)| (n, std::cmp::Reverse(c)))
        .map_or(1, |(&c, _)| c)
}

/// Raw mode retained for audits: recurrent sequencing errors can also occur at count 2.
#[cfg(test)]
fn nuclear_peak(sketch: &Sketch) -> u32 {
    let mut hist: FxHashMap<u32, u64> = FxHashMap::default();
    for shard in &sketch.shards {
        for &c in shard.counts.values() {
            if c >= 2 {
                *hist.entry(c).or_insert(0) += 1;
            }
        }
    }
    histogram_peak(&hist)
}

/// A recurrent k-mer contributes to the nuclear histogram only when its count agrees
/// with the middle half of a carrier read's depth profile. This excludes low-count
/// errors on deeper reads without excluding genuinely shallow genomic sequence.
fn context_supported_keys(keys: Vec<u64>, sketch: &Sketch) -> Vec<u64> {
    if keys.is_empty() {
        return Vec::new();
    }
    let mut depths: Vec<u32> = keys.iter().map(|&key| sketch.count(key)).collect();
    depths.sort_unstable();
    let q = |f: f64| depths[((depths.len() - 1) as f64 * f).round() as usize];
    let (lo, hi) = (q(0.25), q(0.75));
    keys.into_iter()
        .filter(|&key| {
            let count = sketch.count(key);
            count >= 2 && count >= lo && count <= hi
        })
        .collect()
}

fn read_context_histogram(
    batches: Batches,
    sketch: &Sketch,
    p: &DiscoverParams,
    threshold: u64,
) -> Result<FxHashMap<u32, u64>> {
    let (rx, reader) = batches;
    let mut supported: Vec<MixHashSet<u64>> =
        (0..N_SHARDS).map(|_| MixHashSet::default()).collect();
    let mut bases = 0;
    for batch in rx.iter() {
        bases += batch.iter().map(|r| r.seq.len() as u64).sum::<u64>();
        let chunk_sz = (batch.len() / (rayon::current_num_threads() * 2).max(1)).max(16);
        let chunks: Vec<Vec<Vec<u64>>> = batch
            .par_chunks(chunk_sz)
            .map(|recs| {
                let mut local = vec![Vec::new(); N_SHARDS];
                for r in recs {
                    for km in context_supported_keys(
                        sampled(&r.seq, p.k, threshold).collect(),
                        sketch,
                    ) {
                        local[shard_of(km)].push(km);
                    }
                }
                local
            })
            .collect();
        // Each distinct k-mer contributes once, even when many reads support it.
        supported.par_iter_mut().enumerate().for_each(|(s, set)| {
            for chunk in &chunks {
                set.extend(chunk[s].iter().copied());
            }
        });
        if p.sketch_bases > 0 && bases >= p.sketch_bases {
            break;
        }
    }
    drop(rx);
    reader.join().expect("reader thread panicked")?;
    let histogram = (0..N_SHARDS)
        .into_par_iter()
        .map(|s| {
            let mut local: FxHashMap<u32, u64> = FxHashMap::default();
            let counts = &sketch.shards[s].counts;
            for &key in &supported[s] {
                if let Some(&c) = counts.get(&key) {
                    *local.entry(c).or_insert(0) += 1;
                }
            }
            local
        })
        .reduce(FxHashMap::default, |mut a, b| {
            for (k, v) in b {
                *a.entry(k).or_insert(0) += v;
            }
            a
        });
    Ok(histogram)
}

/// Per-read depth features from the sketch.
#[derive(Debug, Clone, Copy)]
struct Features {
    sampled: usize,
    distinct_frac: f64,
    high_frac: f64,
    spread: f64,
    median: f64,
}

fn features(
    seq: &[u8],
    sketch: &Sketch,
    p: &DiscoverParams,
    threshold: u64,
    organelle_min: f64,
) -> Option<Features> {
    features_of(&sampled(seq, p.k, threshold).collect::<Vec<u64>>(), sketch, organelle_min)
}

/// `features` of a read's sampled k-mers.
fn features_of(kmers: &[u64], sketch: &Sketch, organelle_min: f64) -> Option<Features> {
    features_and_depths(kmers, sketch, organelle_min).map(|(f, _)| f)
}

/// A read the nuclear pass found organelle-like but for its share of deep k-mers, which depends
/// on the organelle threshold the pass is run to find: `DepthGate::organelle_like_candidates`
/// then says what `DepthGate::profile_entry` would of every read, without another pass over them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GateCandidate {
    /// The read's place in the input order.
    pub read: u32,
    /// Its median sampled depth (`ReadDepth::median`).
    pub median: u32,
    /// The read is organelle-like at every organelle threshold up to this depth: the depth that
    /// `min_high_frac` of its counted k-mers reach.
    pub deep_from: u32,
}

/// Most reads the nuclear pass keeps candidates of (`GateCandidate::read` is a u32); a library of
/// more is read again by the protein seeds' pass 3.
#[cfg(not(test))]
const MAX_CANDIDATE_READS: usize = u32::MAX as usize;
#[cfg(test)]
const MAX_CANDIDATE_READS: usize = 5_000;

/// The deepest threshold at which a read's share of deep k-mers is `min_high_frac`, from its
/// counted depths in ascending order: `features_of` counts `high` k-mers at `organelle_min` or
/// deeper and `passes` asks `high / n >= min_high_frac`; the least such `high` is `need` (the
/// quotient only grows with it), and `need` k-mers are that deep exactly when the `need`-th
/// deepest is. `None` when no k-mer is needed (`min_high_frac` not positive).
fn deep_from(depths: &[u32], min_high_frac: f64) -> Option<u32> {
    let n = depths.len();
    let need = (0..=n).find(|&high| high as f64 / n as f64 >= min_high_frac)?;
    (need > 0).then(|| depths[n - need])
}

/// `features_of`, and the depths it counted (2 and over) in ascending order.
fn features_and_depths(kmers: &[u64], sketch: &Sketch, organelle_min: f64) -> Option<(Features, Vec<u32>)> {
    if kmers.is_empty() {
        return None;
    }
    let distinct: rustc_hash::FxHashSet<u64> = kmers.iter().copied().collect();
    // k-mers seen at most once carry this read's own sequencing errors (even HiFi puts an error
    // in a few percent of 21-mers); they say nothing about genomic depth, so they are left out.
    // Nuclear flanks still count as low depth: their k-mers recur at the nuclear depth (>= 2).
    let mut depths: Vec<u32> = kmers
        .iter()
        .map(|km| sketch.count(*km))
        .filter(|&d| d >= 2)
        .collect();
    if depths.is_empty() {
        return None;
    }
    let high = depths
        .iter()
        .filter(|&&d| d as f64 >= organelle_min)
        .count();
    depths.sort_unstable();
    let q = |f: f64| depths[((depths.len() - 1) as f64 * f).round() as usize] as f64;
    let (q1, median, q3) = (q(0.25), q(0.5), q(0.75));
    let features = Features {
        sampled: kmers.len(),
        distinct_frac: distinct.len() as f64 / kmers.len() as f64,
        high_frac: high as f64 / depths.len() as f64,
        spread: if median > 0.0 {
            (q3 - q1) / median
        } else {
            f64::INFINITY
        },
        median,
    };
    Some((features, depths))
}

fn passes(f: &Features, p: &DiscoverParams) -> bool {
    f.sampled >= p.min_sampled
        && f.distinct_frac >= p.min_distinct
        && f.high_frac >= p.min_high_frac
        && f.median > 0.0
        && f.spread <= p.max_spread
}

/// Peaks of the log2(median depth) histogram; returns peak centres (log2 units).
pub(crate) fn depth_peaks(medians: &[f64], min_reads: usize) -> Vec<f64> {
    const BIN: f64 = 0.25;
    let mut hist: FxHashMap<i64, usize> = FxHashMap::default();
    for &m in medians {
        *hist.entry((m.log2() / BIN).floor() as i64).or_insert(0) += 1;
    }
    let raw = |b: i64| hist.get(&b).copied().unwrap_or(0);
    // Smoothed count first; the raw count breaks the plateau that a single-bin population
    // leaves in the smoothed profile (its neighbours then share the same smoothed sum).
    let key = |b: i64| ((b - 1..=b + 1).map(raw).sum::<usize>(), raw(b));
    let mut bins: Vec<i64> = hist.keys().copied().collect();
    bins.sort_unstable();
    let mut peaks = Vec::new();
    for &b in &bins {
        let here = key(b);
        if here.0 >= min_reads && here >= key(b - 1) && here > key(b + 1) {
            peaks.push((b as f64 + 0.5) * BIN);
        }
    }
    // Merge peaks closer than 1 log2 unit (2-fold): one genome, not two.
    peaks.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut merged: Vec<f64> = Vec::new();
    for pk in peaks {
        match merged.last_mut() {
            Some(last) if pk - *last < 1.0 => *last = (*last + pk) / 2.0,
            _ => merged.push(pk),
        }
    }
    merged
}

/// The organelle-like read test of `find discover`, as a gate for reads found another way.
#[derive(Clone)]
pub struct DepthGate {
    sketch: Arc<Sketch>,
    params: DiscoverParams,
    threshold: u64,
    pub nuclear_peak_depth: u32,
    pub organelle_min_depth: f64,
    pub report: GateReport,
}

/// Depth of a plant mitochondrial seed cohort below the initial organelle gate.
#[derive(Clone, Copy, Debug, Serialize)]
pub(crate) struct MitochondrialDepthBand {
    pub low: f64,
    pub core: f64,
    pub high: f64,
}

/// How the gate's nuclear peak came about, for `recruit.json`.
#[derive(Debug, Clone, Serialize)]
pub struct GateReport {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) plant_mitochondrial_band: Option<MitochondrialDepthBand>,
    /// "inputs" or "recruitment cache": what the two sketch passes read.
    pub source: &'static str,
    pub sketch_bases: u64,
    pub sampled_kmers: usize,
    pub nuclear_peak_depth: u32,
    pub organelle_min_depth: f64,
    /// The organelle threshold over the nuclear peak (3, or `find recruit --gate-fold`).
    pub depth_fold: f64,
    /// "reads" (`nuclear_read_depth`), "low-depth read boundary" at its censoring floor and
    /// "low-depth k-mer ratio" below it (`censored_nuclear_depth`), or "kmers" where no read-depth peak stands for a nuclear
    /// genome (the mode of the read-context k-mer histogram); "given" (`find recruit
    /// --nuclear-depth`) or "genome size" (`--genome-size`) where it was not judged.
    pub nuclear_source: &'static str,
    /// A read-derived estimate has a local peak above both neighbouring shoulders.
    /// None for k-mer fallback, low-depth candidates or explicit depth: none is certified by this diagnostic.
    pub nuclear_peak_shape_supported: Option<bool>,
    pub nuclear_depth_warning: Option<&'static str>,
    /// The peak judged from the reads ("reads" or "kmers" above), kept where one was given.
    pub judged_peak_depth: u32,
    /// Reads whose median depth could be judged (see `nuclear_read_depth`).
    pub judged_reads: u64,
    /// The genome size the peak stands for: the bases of the reads within half a log2 unit of it
    /// over its depth (for "kmers", the peak's distinct k-mers times the sampling scale).
    pub peak_window_bases: u64,
    /// The mode of the read-context k-mer histogram, the nuclear peak up to 0.2.1.
    pub kmer_peak_depth: u32,
    /// At the censoring floor: the count-2 and count-3 k-mers and the depth they gave
    /// (`censored_nuclear_depth`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub censored_depth: Option<CensoredDepth>,
    /// Candidate single-copy peak in a resolved two-population spectrum.
    /// The read-median peak still sets the global depth gate.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub single_copy_peak_depth: Option<u32>,
    /// Judged reads per quarter-log2 bin of their median depth: (bin centre, reads).
    pub read_depth_histogram: Vec<(f64, u64)>,
    /// Integer read medians: (depth, reads, bases), retained for low-coverage inference.
    pub integer_read_depth_histogram: Vec<(u32, u64, u64)>,
    /// Context-supported distinct k-mers per multiplicity, without log-bin aliasing.
    pub supported_kmer_histogram: Vec<(u32, u64)>,
    pub seconds: f64,
}

/// Width of the read-depth bins, in log2 units: 19% of the depth, so a bin holds the same share of
/// a Poisson-spread depth peak whatever its depth.
const DEPTH_BIN: f64 = 0.25;
/// Reads with a lower median depth are not judged: their recurrent k-mers are mostly at count 2,
/// recurrent errors or sequence present once or twice.
const MIN_JUDGED_DEPTH: u32 = 3;
/// A depth peak whose reads stand for less sequence than this is no nuclear genome's (the smallest
/// land-plant nuclear genomes are ~60 Mb, mitochondria at most ~12 Mb).
pub const MIN_NUCLEAR_GENOME: u64 = 20_000_000;

/// The nuclear depth and the genome size its reads stand for: of the `DEPTH_BIN` bins of the
/// judged reads' median depths (each summed with its neighbours, to smooth), the fullest whose
/// reads stand for `min_genome` (`MIN_NUCLEAR_GENOME`), as the median depth of the reads within
/// two bins of it; none in a library too shallow for the nucleus to be judged (below 3x), or one of
/// organelle reads alone. Also the binned histogram.
///
/// Reads, not k-mers. The k-mer estimate (the mode of `read_context_histogram`) counts distinct
/// k-mers, and a few percent of shallow reads (contaminants, sequence at 1-3x) bring more distinct
/// k-mers at count 2 than any single count of the nuclear peak holds: on the 2026-10-21 benchmark
/// libraries 176,546 against at most 140,853 (Carex echinata, at 57x), 211,677 against 187,296
/// (Medicago polymorpha) and 4.2 M against a peak spread over 15-30x (Lophophora williamsii). The
/// peak came out at 2x, the organelle threshold at 6x, and about 62% of all Carex reads passed the
/// gate. Most reads of a library are nuclear, so their depth mode is the nuclear depth however few
/// distinct k-mers it has; integer bins would favour the shallow end, where a Poisson peak is
/// narrow (Lophophora: 186,439 reads at median 2, 85-90 thousand at each of 19-24x). The read
/// estimate gives 61x for Carex, 55x for Medicago, 22x for Lophophora and 87x for Nipponbare,
/// where the k-mer estimate was right (84x).
fn nuclear_read_depth(
    medians: &FxHashMap<u32, (u64, u64)>,
    min_genome: u64,
) -> (Option<(u32, u64)>, Vec<(f64, u64)>) {
    let bin = |d: u32| ((d as f64).log2() / DEPTH_BIN).floor() as i64;
    let mut bins: FxHashMap<i64, u64> = FxHashMap::default();
    for (&d, &(reads, _)) in medians.iter().filter(|(&d, _)| d >= MIN_JUDGED_DEPTH) {
        *bins.entry(bin(d)).or_insert(0) += reads;
    }
    let mut histogram: Vec<(f64, u64)> = bins
        .iter()
        .map(|(&b, &n)| (2f64.powf((b as f64 + 0.5) * DEPTH_BIN), n))
        .collect();
    histogram.sort_by(|a, b| a.0.total_cmp(&b.0));
    let raw = |b: i64| bins.get(&b).copied().unwrap_or(0);
    let mut fullest: Vec<i64> = bins.keys().copied().collect();
    fullest.sort_by_key(|&b| {
        std::cmp::Reverse((raw(b - 1) + raw(b) + raw(b + 1), raw(b), std::cmp::Reverse(b)))
    });
    // A rejected high-depth peak must not turn its shoulder into a nuclear peak merely
    // because a wider/deeper window finally represents min_genome bases. Judge actual local
    // maxima, with the same smoothing/tie rule used by depth_peaks.
    let key = |b: i64| (raw(b - 1) + raw(b) + raw(b + 1), raw(b));
    fullest.retain(|&b| {
        // At the censored 3x boundary, the next log bin contains no integer depth.
        // Its smoothed mass includes both 3x and 4x, spuriously outranking a real
        // declining boundary population. Compare the actual integer counts there.
        let boundary = b == bin(MIN_JUDGED_DEPTH)
            && medians.get(&MIN_JUDGED_DEPTH).map_or(0, |v| v.0)
                > medians.get(&(MIN_JUDGED_DEPTH + 1)).map_or(0, |v| v.0);
        boundary || (key(b) >= key(b - 1) && key(b) > key(b + 1))
    });
    for peak in fullest {
        let mut window: Vec<(u32, u64, u64)> = medians
            .iter()
            .filter(|(&d, _)| d >= MIN_JUDGED_DEPTH && (bin(d) - peak).abs() <= 2)
            .map(|(&d, &(reads, bases))| (d, reads, bases))
            .collect();
        window.sort_unstable();
        let total: u64 = window.iter().map(|w| w.1).sum();
        let (mut seen, mut depth) = (0, window[0].0);
        for &(d, reads, _) in &window {
            seen += reads;
            depth = d;
            if 2 * seen >= total {
                break;
            }
        }
        let size = window.iter().map(|w| w.2).sum::<u64>() / u64::from(depth);
        if size >= min_genome {
            return (Some((depth, size)), histogram);
        }
    }
    (None, histogram)
}

/// Context-supported k-mers at count 2 a censored library must hold for `censored_nuclear_depth`
/// (times the sampling scale of 64: 0.64 Mb of twice-seen sequence).
const MIN_CENSORED_PAIRS: u64 = 10_000;

/// The nuclear depth of a library whose read-depth estimate stands at the censoring floor
/// (`MIN_JUDGED_DEPTH`, source "low-depth read boundary"), from the context-supported k-mer
/// histogram of the nuclear pass (`context_supported_keys`): a sequence read at Poisson depth L
/// leaves L^2/2 e^-L of its k-mers at count 2 and L^3/6 e^-L at count 3, so L = 3 n3 / n2 whatever
/// the genome's size. Supported counts, not the raw sketch's: a k-mer counts only where its count
/// lies in the middle half of a carrier read's depths, so a sequencing error that recurs twice
/// in the reads of a deep organelle (count 2 among reads at 100x or more) is left out; in the raw
/// counts such errors add to n2 and lower L, the direction that loosens the gate. Errors seen once
/// do not enter either way; repeats and organelles add more to count 3 than to count 2 and can
/// only raise it.
/// Rounded, at least 1, and returned only below the floor: the read estimate is kept wherever
/// the nucleus is at 3x or deeper, so nothing changes for a library whose nuclear peak is seen.
///
/// The read medians cannot tell 1x from 3x: they are taken over the k-mers seen twice or more
/// (`features_of`), so the reads of a 1x nucleus stand at 2-3 and the estimate at the floor, the
/// organelle threshold at 9x. ld1 depth ladder, nuclear tier 1x (2026-11-26): Potentilla
/// anserina, mitochondrion at 8x, 11 of its ~175 reads passed the gate and the run failed;
/// Carex laevigata, mitochondrion at 12x, 0.33 of 2.77 Mb. Their supported count-2 and count-3
/// k-mers (741,462 and 248,884; 551,751 and 194,202) give 1.01 and 1.06.
fn censored_nuclear_depth(supported: &FxHashMap<u32, u64>) -> CensoredDepth {
    let at = |c| supported.get(&c).copied().unwrap_or(0);
    let (n2, n3) = (at(2), at(3));
    CensoredDepth {
        n2,
        n3,
        ratio_depth: (n2 > 0).then(|| 3.0 * n3 as f64 / n2 as f64),
        depth: poisson_depth_from_pairs(n2, n3),
    }
}

/// The counts `censored_nuclear_depth` judged a censored library by, for `recruit.json`.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct CensoredDepth {
    /// Context-supported distinct sketch k-mers at count 2 and 3.
    pub n2: u64,
    pub n3: u64,
    /// 3 n3 / n2, the Poisson depth they stand for.
    pub ratio_depth: Option<f64>,
    /// The nuclear depth taken (rounded, under the floor), or None: the read estimate stays.
    pub depth: Option<u32>,
}

fn poisson_depth_from_pairs(n2: u64, n3: u64) -> Option<u32> {
    if n2 < MIN_CENSORED_PAIRS {
        return None;
    }
    let depth = ((3.0 * n3 as f64 / n2 as f64).round() as u32).max(1);
    (depth < MIN_JUDGED_DEPTH).then_some(depth)
}

/// Diagnostic only: do not replace an uncertain read peak with the often spurious 2x
/// k-mer peak. Compare disjoint three-bin windows one octave apart; a flat shoulder
/// cannot establish a nuclear peak even when its inferred size clears the size floor.
fn read_peak_shape_supported(depth: u32, histogram: &[(f64, u64)]) -> bool {
    let bin = |d: f64| (d.log2() / DEPTH_BIN).floor() as i64;
    let at = bin(f64::from(depth));
    let mass = |centre: i64| -> u64 {
        histogram.iter().filter(|&&(d, _)| (bin(d) - centre).abs() <= 1)
            .map(|&(_, n)| n).sum()
    };
    let peak = mass(at);
    peak > mass(at - 4) && peak > mass(at + 4)
}

/// Recover a separate low-coverage read population only when the original estimate
/// is an unsupported high shoulder. Integer bins avoid the empty log bins below 8x.
/// Require both adjacent counts to be lower by two count standard errors, and enough
/// bases to represent a nuclear genome. This is a candidate estimate, not a truth call.
fn low_depth_read_peak(
    medians: &FxHashMap<u32, (u64, u64)>,
    selected: u32,
    min_genome: u64,
    histogram: &[(f64, u64)],
) -> Option<(u32, u64)> {
    if read_peak_shape_supported(selected, histogram) {
        return None;
    }
    let count = |d| medians.get(&d).map_or(0, |x| x.0);
    for d in MIN_JUDGED_DEPTH..10 {
        if selected <= 2 * d {
            continue;
        }
        let here = count(d);
        let above_noise = |other: u64| here > other &&
            (here - other) as f64 > 2.0 * ((here + other) as f64).sqrt();
        if !above_noise(count(d - 1)) || !above_noise(count(d + 1)) {
            continue;
        }
        let size = (d - 1..=d + 1)
            .map(|x| medians.get(&x).map_or(0, |v| v.1)).sum::<u64>() / u64::from(d);
        if size >= min_genome {
            return Some((d, size));
        }
    }
    None
}

/// The k-mer error spike is not a genomic mode.
const MIN_SINGLE_COPY_PEAK: u32 = 10;
/// Allow imprecise modes (48/13 = 3.69 fits four) without treating the middle
/// of neighboring copy numbers as integer ratios.
const COPY_RATIO_TOLERANCE: f64 = 1.0 / 3.0;

/// Copy multiples a low peak may stand for. About two is the two-copy spectrum that
/// `extension_nuclear` already handles (Lespedeza; also Musa_hybrid 46/24, Linaria_vulgaris
/// 30/15, Potentilla_sterilis 43/25, Rosa_spinosissima 35/19 and 71/38, ERR18024806 34/18), so a
/// polyploid low peak needs three to eight (alfalfa SRR31693282: 48/13 = 3.69 fits four).
const MIN_LOW_PEAK_COPIES: u32 = 3;
const MAX_LOW_PEAK_COPIES: u32 = 8;

fn copy_multiple(ratio: f64) -> Option<u32> {
    let nearest = ratio.round();
    let copies = f64::from(MIN_LOW_PEAK_COPIES)..=f64::from(MAX_LOW_PEAK_COPIES);
    (copies.contains(&nearest) && (ratio - nearest).abs() <= COPY_RATIO_TOLERANCE)
        .then_some(nearest as u32)
}
const PEAK_SHOULDER_SIGMA: f64 = 2.0;
const VALLEY_HIGH_FRACTION: f64 = 2.0 / 3.0;
const PEAK_TO_VALLEY: f64 = 1.5;
const COLLAPSED_BAND_RADIUS: f64 = 0.25;
const COLLAPSED_MIN_RELATIVE_MASS: f64 = 0.10;

/// The lower mode must be nuclear-sized and resolved from both shoulders, not a tail.
/// The spectrum must also support k-mer mass around the read-median peak. This detects
/// two populations, not which one is single-copy; extension also needs target evidence.
fn candidate_single_copy_peak(
    kmers: &FxHashMap<u32, u64>, mode: u32, read_depth: u32, scale: u64, min_genome: u64,
) -> Option<u32> {
    // The depth bands must be disjoint; detecting them does not imply an integer ratio.
    let ratio_min = (1.0 + COLLAPSED_BAND_RADIUS) / (1.0 - COLLAPSED_BAND_RADIUS);
    if mode < MIN_SINGLE_COPY_PEAK || f64::from(read_depth) <= ratio_min * f64::from(mode) {
        return None;
    }
    // Only a resolved multiple of three to eight copies; ~2x is the two-copy rule's case.
    copy_multiple(f64::from(read_depth) / f64::from(mode))?;
    let count = |depth| kmers.get(&depth).copied().unwrap_or(0);
    // Roughly one count standard deviation on either side; compare disjoint shoulders.
    let radius = f64::from(mode).sqrt() as u32;
    let span = 2 * radius + 1;
    let mass = |centre: u32| (centre.saturating_sub(radius)..=centre.saturating_add(radius))
        .map(count).sum::<u64>();
    let peak = mass(mode);
    let shoulder = mass(mode.saturating_sub(span)).max(mass(mode.saturating_add(span)));
    if peak.saturating_mul(scale) < min_genome || peak <= shoulder
        || (peak - shoulder) as f64 <= PEAK_SHOULDER_SIGMA * (peak as f64 + shoulder as f64).sqrt()
    {
        return None;
    }
    // Compare to a populated valley: an absent low-depth bin alone is not evidence.
    let valley_hi = (VALLEY_HIGH_FRACTION * f64::from(mode)) as u32;
    let valley = (MIN_JUDGED_DEPTH..=valley_hi).map(count).filter(|&n| n > 0).min()?;
    if (count(mode) as f64) < PEAK_TO_VALLEY * valley as f64 {
        return None;
    }
    let band_mass = |centre: u32| {
        let c = f64::from(centre);
        let band = (1.0 - COLLAPSED_BAND_RADIUS) * c..=(1.0 + COLLAPSED_BAND_RADIUS) * c;
        kmers.iter().filter(|&(&d, _)| band.contains(&f64::from(d)))
            .map(|(_, &n)| n).sum::<u64>()
    };
    let low_mass = band_mass(mode);
    (low_mass > 0 && (band_mass(read_depth) as f64) >= COLLAPSED_MIN_RELATIVE_MASS * low_mass as f64)
        .then_some(mode)
}

/// One pass for the nuclear depth: the read-context k-mer histogram (the estimate up to 0.2.1,
/// kept for the report), and the reads and bases at each integer median depth among the reads
/// that can be judged (`min_sampled` sampled k-mers).
type NuclearPass = (FxHashMap<u32, u64>, FxHashMap<u32, (u64, u64)>);

pub type EntryBatches = (
    crossbeam_channel::Receiver<Vec<crate::replay::Entry>>,
    std::thread::JoinHandle<Result<()>>,
);

fn nuclear_read_chunk_len(records: usize) -> usize {
    let workers = rayon::current_num_threads();
    if workers > 16 {
        // An 8 MiB HiFi batch can have only a few hundred long reads. Give each
        // worker a chunk while keeping a floor for very small final batches.
        records.div_ceil(workers).max(4)
    } else {
        (records / (workers * 2).max(1)).max(16)
    }
}

fn nuclear_pass(batches: Batches, sketch: &Sketch, p: &DiscoverParams, threshold: u64) -> Result<NuclearPass> {
    let (rx, reader) = batches;
    let mut supported: Vec<MixHashSet<u64>> =
        (0..N_SHARDS).map(|_| MixHashSet::default()).collect();
    let mut medians: FxHashMap<u32, (u64, u64)> = FxHashMap::default();
    for batch in rx.iter() {
        let chunk_sz = nuclear_read_chunk_len(batch.len());
        let chunks: Vec<(Vec<Vec<u64>>, FxHashMap<u32, (u64, u64)>)> = batch
            .par_chunks(chunk_sz)
            .map(|recs| {
                let mut local_keys = vec![Vec::new(); N_SHARDS];
                let mut local_medians: FxHashMap<u32, (u64, u64)> = FxHashMap::default();
                for r in recs {
                    let keys: Vec<u64> = sampled(&r.seq, p.k, threshold).collect();
                    let median = features_of(&keys, sketch, 0.0)
                        .filter(|f| f.sampled >= p.min_sampled)
                        .map(|f| f.median as u32);
                    if let Some(m) = median {
                        let e = local_medians.entry(m).or_insert((0, 0));
                        e.0 += 1;
                        e.1 += r.seq.len() as u64;
                    }
                    for km in context_supported_keys(keys, sketch) {
                        local_keys[shard_of(km)].push(km);
                    }
                }
                (local_keys, local_medians)
            })
            .collect();
        for (_, local_medians) in &chunks {
            for (&m, &(reads, bases)) in local_medians {
                let e = medians.entry(m).or_insert((0, 0));
                e.0 += reads;
                e.1 += bases;
            }
        }
        supported.par_iter_mut().enumerate().for_each(|(s, set)| {
            for (local_keys, _) in &chunks {
                set.extend(local_keys[s].iter().copied());
            }
        });
    }
    reader.join().expect("reader thread panicked")?;
    let histogram = finalize_nuclear_histogram(&supported, sketch);
    Ok((histogram, medians))
}

/// `nuclear_pass` over cached reads, and with `candidates` the reads that are organelle-like at
/// some organelle threshold (`GateCandidate`), in input order: the pass has each read's sampled
/// depths in hand, and the protein seeds' next pass over every read asked for them again only to
/// compare them with the threshold this pass finds.
fn nuclear_pass_entries(
    batches: EntryBatches,
    sketch: &Sketch,
    p: &DiscoverParams,
    threshold: u64,
    mut candidates: Option<&mut Vec<GateCandidate>>,
    kept_candidates: Option<&mut bool>,
) -> Result<NuclearPass> {
    let (rx, reader) = batches;
    let mut supported: Vec<MixHashSet<u64>> =
        (0..N_SHARDS).map(|_| MixHashSet::default()).collect();
    let mut medians: FxHashMap<u32, (u64, u64)> = FxHashMap::default();
    let mut collect = candidates.is_some() && p.min_high_frac > 0.0;
    let mut first = 0usize;
    for batch in rx.iter() {
        // a candidate's read is numbered in a u32: past that many reads none is kept, and the
        // caller reads the reads again instead (`organelle_like_candidates` is not offered)
        if collect && first + batch.len() > MAX_CANDIDATE_READS {
            collect = false;
            if let Some(all) = candidates.as_deref_mut() {
                *all = Vec::new();
            }
        }
        let chunk_sz = nuclear_read_chunk_len(batch.len());
        let chunks: Vec<(Vec<Vec<u64>>, FxHashMap<u32, (u64, u64)>, Vec<GateCandidate>)> = batch
            .par_chunks(chunk_sz)
            .enumerate()
            .map(|(c, recs)| {
                let mut local_keys = vec![Vec::new(); N_SHARDS];
                let mut local_medians: FxHashMap<u32, (u64, u64)> = FxHashMap::default();
                let mut local_candidates = Vec::new();
                for (j, r) in recs.iter().enumerate() {
                    let keys: Vec<u64> = match &r.packed {
                        Some(packed) => sampled_packed(packed, r.len, p.k, threshold),
                        None => sampled(&r.rec.seq, p.k, threshold).collect(),
                    };
                    let profile = features_and_depths(&keys, sketch, 0.0);
                    let median = profile
                        .as_ref()
                        .map(|(f, _)| f)
                        .filter(|f| f.sampled >= p.min_sampled)
                        .map(|f| f.median as u32);
                    if let Some(m) = median {
                        let e = local_medians.entry(m).or_insert((0, 0));
                        e.0 += 1;
                        e.1 += r.len as u64;
                    }
                    if let (true, Some((f, depths))) = (collect, &profile) {
                        // `passes` but for `high_frac`, which `deep_from` stands for
                        if f.sampled >= p.min_sampled
                            && f.distinct_frac >= p.min_distinct
                            && f.median > 0.0
                            && f.spread <= p.max_spread
                        {
                            if let Some(deep_from) = deep_from(depths, p.min_high_frac) {
                                local_candidates.push(GateCandidate {
                                    read: (first + c * chunk_sz + j) as u32,
                                    median: f.median as u32,
                                    deep_from,
                                });
                            }
                        }
                    }
                    for km in context_supported_keys(keys, sketch) {
                        local_keys[shard_of(km)].push(km);
                    }
                }
                (local_keys, local_medians, local_candidates)
            })
            .collect();
        first += batch.len();
        for (_, local_medians, local_candidates) in &chunks {
            for (&m, &(reads, bases)) in local_medians {
                let e = medians.entry(m).or_insert((0, 0));
                e.0 += reads;
                e.1 += bases;
            }
            if let Some(all) = candidates.as_deref_mut() {
                all.extend_from_slice(local_candidates);
            }
        }
        supported.par_iter_mut().enumerate().for_each(|(s, set)| {
            for (local_keys, _, _) in &chunks {
                set.extend(local_keys[s].iter().copied());
            }
        });
    }
    reader.join().expect("reader thread panicked")?;
    let kept = collect;
    if let Some(flag) = kept_candidates {
        *flag = kept;
    }
    let histogram = finalize_nuclear_histogram(&supported, sketch);
    Ok((histogram, medians))
}

fn finalize_nuclear_histogram(
    supported: &[MixHashSet<u64>],
    sketch: &Sketch,
) -> FxHashMap<u32, u64> {
    (0..N_SHARDS)
        .into_par_iter()
        .map(|s| {
            let mut local: FxHashMap<u32, u64> = FxHashMap::default();
            let counts = &sketch.shards[s].counts;
            for &key in &supported[s] {
                if let Some(&c) = counts.get(&key) {
                    *local.entry(c).or_insert(0) += 1;
                }
            }
            local
        })
        .reduce(FxHashMap::default, |mut a, b| {
            for (k, v) in b {
                *a.entry(k).or_insert(0) += v;
            }
            a
        })
}

/// The gate's view of one read.
#[derive(Debug, Clone, Copy)]
pub struct ReadDepth {
    /// Deep and uniformly deep along the read (`organelle_like`).
    pub organelle_like: bool,
    /// Median sampled k-mer depth (sketch depth; about the read depth for HiFi reads).
    pub median: f64,
    /// Sampled k-mers the depths were judged from.
    pub sampled: usize,
}

/// Detailed sampled k-mer depth profile of a read or assembled contig.
#[derive(Debug, Clone, Copy)]
pub struct DetailedDepth {
    pub sampled: usize,
    pub supported: usize,
    pub distinct_frac: f64,
    pub high_frac: f64,
    pub spread: f64,
    pub q10: f64,
    #[allow(dead_code)]
    pub q1: f64,
    pub median: f64,
    pub q3: f64,
    pub organelle_like: bool,
}

fn detailed_features(
    seq: &[u8],
    sketch: &Sketch,
    p: &DiscoverParams,
    threshold: u64,
    min_depth: f64,
) -> Option<DetailedDepth> {
    let kmers: Vec<u64> = sampled(seq, p.k, threshold).collect();
    if kmers.is_empty() {
        return None;
    }
    let sampled_n = kmers.len();
    let distinct: rustc_hash::FxHashSet<u64> = kmers.iter().copied().collect();
    let distinct_frac = distinct.len() as f64 / sampled_n as f64;
    let mut all_depths: Vec<u32> = kmers
        .iter()
        .map(|km| sketch.count(*km))
        .collect();
    let mut depths: Vec<u32> = all_depths.iter().copied().filter(|&d| d >= 2).collect();
    if depths.is_empty() {
        return (sampled_n >= 10).then_some(DetailedDepth {
            sampled: sampled_n,
            supported: 0,
            distinct_frac,
            high_frac: 0.0,
            spread: f64::INFINITY,
            q10: 0.0,
            q1: 0.0,
            median: 0.0,
            q3: 0.0,
            organelle_like: false,
        });
    }
    all_depths.sort_unstable();
    let q10 = all_depths[((all_depths.len() - 1) as f64 * 0.10).round() as usize] as f64;
    depths.sort_unstable();
    let q = |f: f64| depths[((depths.len() - 1) as f64 * f).round() as usize] as f64;
    let (q1, median, q3) = (q(0.25), q(0.5), q(0.75));
    let high = depths.iter().filter(|&&d| (d as f64) >= min_depth).count();
    let high_frac = high as f64 / depths.len() as f64;
    let spread = if median > 0.0 {
        (q3 - q1) / median
    } else {
        f64::INFINITY
    };
    let organelle_like = sampled_n >= p.min_sampled
        && distinct_frac >= p.min_distinct
        && high_frac >= p.min_high_frac
        && median > 0.0
        && spread <= p.max_spread;
    Some(DetailedDepth {
        sampled: sampled_n,
        supported: depths.len(),
        distinct_frac,
        high_frac,
        spread,
        q10,
        q1,
        median,
        q3,
        organelle_like,
    })
}

impl DepthGate {
    /// Sketch the inputs with `find discover`'s long-read defaults (scale 64, the whole input).
    pub fn long_reads(inputs: &[PathBuf]) -> Result<Self> {
        Self::long_reads_from(|| crate::recruit::read_sequence_batches(inputs), "inputs")
    }

    /// `long_reads` over the batches `source` gives; it is called once per sketch pass.
    pub fn long_reads_from(source: impl Fn() -> Batches, label: &'static str) -> Result<Self> {
        Self::long_reads_with(source, label, MIN_NUCLEAR_GENOME)
    }

    /// `long_reads_from` with the sketch already counted (`GateSketch`, during recruitment's first
    /// pass over the inputs): only the nuclear pass reads `source`.
    pub fn long_reads_from_sketch(
        sketch: GateSketch,
        source: impl Fn() -> Batches,
        label: &'static str,
    ) -> Result<Self> {
        Self::long_reads_with_sketch(Some(sketch.sketch), source, label, MIN_NUCLEAR_GENOME)
    }

    /// `long_reads_from_sketch` reading lazy `Entry` batches so ACGT-only reads stay 2-bit packed.
    pub fn long_reads_from_entries_sketch(
        sketch: GateSketch,
        source: impl Fn() -> EntryBatches,
        label: &'static str,
    ) -> Result<Self> {
        let params = long_read_gate_params();
        let threshold = u64::MAX / params.scale;
        let sketch = sketch.sketch;
        Self::finish_with_nuclear(
            Instant::now(),
            sketch,
            |sk, p| nuclear_pass_entries(source(), sk, p, threshold, None, None),
            params,
            threshold,
            label,
            MIN_NUCLEAR_GENOME,
        )
    }

    /// `long_reads_from_entries_sketch`, and the reads its nuclear pass found organelle-like at
    /// some threshold (`organelle_like_candidates`); `None` when the gate's parameters do not let
    /// a read's deep share be kept as one depth.
    pub fn long_reads_from_entries_sketch_with_candidates(
        sketch: GateSketch,
        source: impl Fn() -> EntryBatches,
        label: &'static str,
    ) -> Result<(Self, Option<Vec<GateCandidate>>)> {
        let params = long_read_gate_params();
        let threshold = u64::MAX / params.scale;
        let sketch = sketch.sketch;
        let mut kept = false;
        let mut candidates = Vec::new();
        let gate = Self::finish_with_nuclear(
            Instant::now(),
            sketch,
            |sk, p| nuclear_pass_entries(source(), sk, p, threshold, Some(&mut candidates), Some(&mut kept)),
            params,
            threshold,
            label,
            MIN_NUCLEAR_GENOME,
        )?;
        Ok((gate, kept.then_some(candidates)))
    }

    /// The reads `profile_entry` calls organelle-like at the gate's organelle threshold as it now
    /// stands (`set_nuclear_depth`, `set_depth_fold`), with their median depths, in input order:
    /// of the candidates this gate's nuclear pass kept.
    pub fn organelle_like_candidates<'a>(
        &'a self,
        candidates: &'a [GateCandidate],
    ) -> impl Iterator<Item = (u32, f64)> + 'a {
        candidates
            .iter()
            .filter(move |c| f64::from(c.deep_from) >= self.organelle_min_depth)
            .map(|c| (c.read, f64::from(c.median)))
    }

    fn long_reads_with(
        source: impl Fn() -> Batches,
        label: &'static str,
        min_genome: u64,
    ) -> Result<Self> {
        Self::long_reads_with_sketch(None, source, label, min_genome)
    }

    fn long_reads_with_sketch(
        sketch: Option<Sketch>,
        source: impl Fn() -> Batches,
        label: &'static str,
        min_genome: u64,
    ) -> Result<Self> {
        let start = Instant::now();
        let params = long_read_gate_params();
        let threshold = u64::MAX / params.scale;
        let sketch = match sketch {
            Some(sketch) => sketch,
            None => build_sketch(source(), &params, threshold)?,
        };
        Self::finish_with_nuclear(
            start,
            sketch,
            |sk, p| nuclear_pass(source(), sk, p, threshold),
            params,
            threshold,
            label,
            min_genome,
        )
    }

    fn finish_with_nuclear(
        start: Instant,
        sketch: Sketch,
        run_nuclear: impl FnOnce(&Sketch, &DiscoverParams) -> Result<NuclearPass>,
        params: DiscoverParams,
        threshold: u64,
        label: &'static str,
        min_genome: u64,
    ) -> Result<Self> {
        let (kmers, medians) = run_nuclear(&sketch, &params)?;
        let kmer_peak = histogram_peak(&kmers);
        let (by_reads, read_depth_histogram) = nuclear_read_depth(&medians, min_genome);
        // No judged depth peak stands for a nuclear genome: the nucleus is below 3x (the k-mer
        // estimate is then right), or the reads are organelle reads only.
        let judged_peak_depth = by_reads.map_or(kmer_peak, |x| x.0);
        let low_peak = by_reads.and_then(|(d, _)|
            low_depth_read_peak(&medians, d, min_genome, &read_depth_histogram));
        let (nuclear, window_bases, nuclear_source) = match low_peak {
            Some((depth, size)) => (depth, size, "low-depth read peak"),
            None => match by_reads {
            Some((depth, size)) => (depth, size, if depth == MIN_JUDGED_DEPTH {
                "low-depth read boundary"
            } else { "reads" }),
            None => {
                let window: u64 = kmers
                    .iter()
                    .filter(|&(&c, _)| 2 * c >= kmer_peak && c <= 2 * kmer_peak)
                    .map(|(_, &n)| n)
                    .sum();
                (kmer_peak, window * params.scale, "kmers")
            }
        },
        };
        // At the censoring floor the read medians say only "3x or less": take the depth from
        // the count-2 and count-3 k-mers instead (`censored_nuclear_depth`).
        let censored = (nuclear_source == "low-depth read boundary").then(|| censored_nuclear_depth(&kmers));
        let (nuclear, nuclear_source) = match censored.and_then(|c| c.depth) {
            Some(depth) => (depth, "low-depth k-mer ratio"),
            None => (nuclear, nuclear_source),
        };
        let single_copy_peak_depth = if nuclear_source == "reads" {
            candidate_single_copy_peak(&kmers, kmer_peak, nuclear, params.scale, min_genome)
        } else {
            None
        };
        let organelle_min = nuclear as f64 * params.depth_fold;
        let nuclear_peak_shape_supported = (nuclear_source == "reads")
            .then(|| read_peak_shape_supported(nuclear, &read_depth_histogram));
        let nuclear_depth_warning = if nuclear_source == "low-depth read boundary" {
            Some("automatic nuclear depth lies at the minimum judged read depth; lower depths are censored, so this boundary estimate is uncertain; use --nuclear-depth or --genome-size when independently known")
        } else if nuclear_source == "low-depth k-mer ratio" {
            Some("automatic nuclear depth is below the minimum judged read depth and was taken from the ratio of k-mers seen three times to those seen twice; the organelle threshold follows it; use --nuclear-depth or --genome-size when independently known")
        } else if low_peak.is_some() {
            Some("automatic nuclear depth uses a separate low-depth integer read peak because the original read estimate was an unsupported shoulder; this candidate is uncertain, inspect recruitment and use --nuclear-depth or --genome-size when independently known")
        } else { (nuclear_peak_shape_supported == Some(false)).then_some(
            "automatic nuclear depth is on a flat or sloping read-depth distribution, not a supported peak; use --nuclear-depth or --genome-size; the conservative threshold is retained, not replaced by the low k-mer peak"
        ) };
        if let Some(warning) = nuclear_depth_warning {
            eprintln!("[ovasm] warning: {warning}");
        }
        let mut integer_read_depth_histogram: Vec<_> = medians.iter()
            .map(|(&depth, &(reads, bases))| (depth, reads, bases)).collect();
        integer_read_depth_histogram.sort_unstable();
        let mut supported_kmer_histogram: Vec<_> = kmers.iter()
            .map(|(&depth, &count)| (depth, count)).collect();
        supported_kmer_histogram.sort_unstable();
        let report = GateReport {
            plant_mitochondrial_band: None,
            source: label,
            sketch_bases: sketch.bases,
            sampled_kmers: sketch.distinct_sampled(),
            nuclear_peak_depth: nuclear,
            organelle_min_depth: organelle_min,
            depth_fold: params.depth_fold,
            nuclear_source,
            nuclear_peak_shape_supported,
            nuclear_depth_warning,
            judged_peak_depth,
            judged_reads:read_depth_histogram.iter().map(|h| h.1).sum(),
            peak_window_bases: window_bases,
            kmer_peak_depth: kmer_peak,
            censored_depth: censored,
            single_copy_peak_depth,
            read_depth_histogram,
            integer_read_depth_histogram,
            supported_kmer_histogram,
            seconds: start.elapsed().as_secs_f64(),
        };
        Ok(Self {
            sketch: Arc::new(sketch),
            threshold,
            nuclear_peak_depth: nuclear,
            organelle_min_depth: organelle_min,
            params,
            report,
        })
    }

    /// Deep and uniformly deep along the whole read: organelle, not a nuclear insertion.
    pub fn organelle_like(&self, seq: &[u8]) -> bool {
        self.profile(seq).is_some_and(|d| d.organelle_like)
    }

    /// Median sampled k-mer depth along the read (sketch depth), if any k-mer was sampled.
    pub fn median_depth(&self, seq: &[u8]) -> Option<f64> {
        self.profile(seq).map(|d| d.median)
    }

    /// For a measured target only: require a resolved copy-number multiple and a gap between
    /// the target's low-depth bound and the high nuclear band's upper edge. The second value
    /// is a floor for relaxed extension, since collapsed nuclear sequence can still match bait.
    pub(crate) fn single_copy_for_extension(&self, target_low: f64) -> Option<(f64, f64)> {
        let low = f64::from(self.report.single_copy_peak_depth?);
        self.copy_ratio()?.1?;
        let high_band_edge = self.collapsed_band_upper();
        (target_low > high_band_edge).then_some((low, high_band_edge))
    }

    pub(crate) fn copy_ratio(&self) -> Option<(f64, Option<u32>)> {
        let low = self.report.single_copy_peak_depth.filter(|&depth| depth != 0)?;
        let ratio = f64::from(self.nuclear_peak_depth) / f64::from(low);
        Some((ratio, copy_multiple(ratio)))
    }

    pub(crate) fn collapsed_band_upper(&self) -> f64 {
        f64::from(self.nuclear_peak_depth) * (1.0 + COLLAPSED_BAND_RADIUS)
    }

    /// The organelle threshold at `fold` times the nuclear peak instead of `discover`'s 3.
    pub fn set_depth_fold(&mut self, fold: f64) {
        self.params.depth_fold = fold;
        self.organelle_min_depth = self.nuclear_peak_depth as f64 * fold;
        self.report.organelle_min_depth = self.organelle_min_depth;
        self.report.depth_fold = fold;
    }

    /// The nuclear peak at `depth` instead of the judged one, the organelle threshold with it.
    /// The reads' median depths stand for the nucleus's single-copy depth only where most of a
    /// read is single-copy: in Lespedeza davurica (allotetraploid, 60% repeats, 238 Mb of A/B
    /// sequence in two copies) they peak at 56x on a 34 Gb library of a 1.26 Gb genome (27x,
    /// the k-mer peak 28x), and the mitochondrion at 72x stood under the threshold.
    pub fn set_nuclear_depth(&mut self, depth: u32, source: &'static str) {
        self.nuclear_peak_depth = depth;
        self.organelle_min_depth = depth as f64 * self.params.depth_fold;
        self.report.nuclear_peak_depth = depth;
        self.report.organelle_min_depth = self.organelle_min_depth;
        self.report.nuclear_source = source;
        self.report.single_copy_peak_depth = None;
        self.report.nuclear_peak_shape_supported = None;
        self.report.nuclear_depth_warning = None;
    }

    /// Full sampled k-mer depth profile using this gate's `organelle_min_depth`.
    #[allow(dead_code)]
    pub fn profile_detailed(&self, seq: &[u8]) -> Option<DetailedDepth> {
        self.profile_detailed_at(seq, self.organelle_min_depth)
    }

    /// Full sampled k-mer depth profile with `high_frac` and `organelle_like` evaluated at `min_depth`.
    pub fn profile_detailed_at(&self, seq: &[u8], min_depth: f64) -> Option<DetailedDepth> {
        detailed_features(seq, &self.sketch, &self.params, self.threshold, min_depth)
    }

    /// Both of the above from one look at the read's sampled k-mers.
    pub fn profile(&self, seq: &[u8]) -> Option<ReadDepth> {
        self.profile_at(seq, self.organelle_min_depth)
    }

    /// `profile` directly from a cached `Entry`, using 2-bit packed k-mers without unpacking ASCII.
    pub fn profile_entry(&self, entry: &crate::replay::Entry) -> Option<ReadDepth> {
        let kmers: Vec<u64> = match &entry.packed {
            Some(packed) => sampled_packed(packed, entry.len, self.params.k, self.threshold),
            None => sampled(&entry.rec.seq, self.params.k, self.threshold).collect(),
        };
        features_of(&kmers, &self.sketch, self.organelle_min_depth).map(|f| ReadDepth {
            organelle_like: passes(&f, &self.params),
            median: f.median,
            sampled: f.sampled,
        })
    }

    /// Sample the same depth profile at a stage-specific threshold, without changing the gate.
    pub(crate) fn profile_at(&self, seq: &[u8], min_depth: f64) -> Option<ReadDepth> {
        features(
            seq,
            &self.sketch,
            &self.params,
            self.threshold,
            min_depth,
        )
        .map(|f| ReadDepth {
            organelle_like: passes(&f, &self.params),
            median: f.median,
            sampled: f.sampled,
        })
    }

    /// `profile` of the read's sampled k-mers that `keep` selects, its deep ones counted from
    /// `deep` up (`organelle_min_depth` in `profile`).
    pub fn profile_of(
        &self,
        seq: &[u8],
        deep: f64,
        keep: impl Fn(u64) -> bool,
    ) -> Option<ReadDepth> {
        let kmers: Vec<u64> = sampled(seq, self.params.k, self.threshold)
            .filter(|&km| keep(km))
            .collect();
        features_of(&kmers, &self.sketch, deep).map(|f| ReadDepth {
            organelle_like: passes(&f, &self.params),
            median: f.median,
            sampled: f.sampled,
        })
    }

    /// Median over the read's sampled k-mer positions of the k-mer's library depth over its copies
    /// in the read (`TandemCheck`), k-mers seen once in the library left out as errors; `None`
    /// with fewer than `MIN_COPY_KMERS` such k-mers. Positions, not distinct k-mers: a read from
    /// a satellite into its unique flank holds the satellite's few k-mers many times and the
    /// flank's once each, and is as much satellite as it has bases of it.
    pub fn copy_depth(&self, seq: &[u8]) -> Option<f64> {
        let kmers: Vec<u64> = sampled(seq, self.params.k, self.threshold).collect();
        let mut copies: FxHashMap<u64, u32> = FxHashMap::default();
        for &km in &kmers {
            *copies.entry(km).or_default() += 1;
        }
        let judged = copies
            .keys()
            .filter(|km| self.sketch.count(**km) >= 2)
            .count();
        if judged < MIN_COPY_KMERS {
            return None;
        }
        let mut ratios: Vec<f64> = kmers
            .iter()
            .filter_map(|km| {
                let d = self.sketch.count(*km);
                (d >= 2).then(|| d as f64 / copies[km] as f64)
            })
            .collect();
        ratios.sort_by(f64::total_cmp);
        Some(ratios[ratios.len() / 2])
    }

    /// Word length of the sketch.
    pub fn k(&self) -> usize {
        self.params.k
    }

    /// Sketch depths of those of `kmers` the sketch samples (0 for a sampled k-mer it never saw).
    pub fn sampled_depths(&self, kmers: &[u64]) -> Vec<u32> {
        kmers
            .iter()
            .filter(|&&km| mix64(km) < self.threshold)
            .map(|km| self.sketch.count(*km))
            .collect()
    }

    /// True if `seq`'s supported sampled k-mers (`d >= 2`) have at least `min_supported` entries
    /// and lie uniformly within `[lo, hi]` (`median in [lo, hi]` and `q90 <= hi`).
    pub fn slice_in_depth_band(
        &self,
        seq: &[u8],
        lo: f64,
        hi: f64,
        min_supported: usize,
    ) -> bool {
        let mut depths: Vec<u32> = sampled(seq, self.params.k, self.threshold)
            .map(|km| self.sketch.count(km))
            .filter(|&d| d >= 2)
            .collect();
        Self::depths_in_band(&mut depths, lo, hi, min_supported)
    }

    fn depths_in_band(depths: &mut [u32], lo: f64, hi: f64, min_supported: usize) -> bool {
        if depths.len() < min_supported.max(1) {
            return false;
        }
        depths.sort_unstable();
        let median = depths[((depths.len() - 1) as f64 * 0.50).round() as usize] as f64;
        let q90 = depths[((depths.len() - 1) as f64 * 0.90).round() as usize] as f64;
        median >= lo && median <= hi && q90 <= hi
    }

    /// True if `seq`'s supported sampled k-mers (`d >= 2`) are uniformly within `[lo, hi]`
    /// (`median in [lo, hi]` and `q90 <= hi`) AND its sampled k-mers hitting `is_pt` (`d >= 2`)
    /// stay at mitochondrial depth (`p90 <= hi`). Rejects mixed `mt + pt` reads whose median
    /// sits at mitochondrial depth while carrying a `d_pt` plastid tail.
    pub fn pt_kmers_at_mt_depth(
        &self,
        seq: &[u8],
        lo: f64,
        hi: f64,
        is_pt: impl Fn(u64) -> bool,
    ) -> bool {
        let mut all_d: Vec<u32> = Vec::new();
        let mut pt_seq: Vec<u32> = Vec::new();
        for km in sampled(seq, self.params.k, self.threshold) {
            let d = self.sketch.count(km);
            if d >= 2 {
                all_d.push(d);
                if is_pt(km) {
                    pt_seq.push(d);
                }
            }
        }
        if !Self::depths_in_band(&mut all_d, lo, hi, 1) {
            return false;
        }
        // Require positive depth evidence on the plastid-marked interval itself (an unmeasured
        // tail must never be accepted merely because the mitochondrial body passed).
        if pt_seq.len() < 3 {
            return false;
        }
        // Reject any localized contiguous high-depth plastid segment even when it is a minority of
        // the sampled plastid positions (reverse-complement invariant via `windows(3)`).
        if pt_seq.windows(3).any(|w| w.iter().all(|&d| d as f64 > hi)) {
            return false;
        }
        pt_seq.sort_unstable();
        let pt_q90 = pt_seq[((pt_seq.len() - 1) as f64 * 0.90).round() as usize] as f64;
        pt_q90 <= hi
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct ClusterOutput {
    pub name: String,
    /// Median sampled k-mer depth in the sketch prefix.
    pub sketch_depth: f64,
    /// Scaled to the full input (sketch depth x total bases / sketch bases).
    pub estimated_depth: f64,
    pub reads: u64,
    pub bases: u64,
    pub sampling_fraction: f64,
    pub kept_reads: u64,
    pub output: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct DiscoverReport {
    pub tool: &'static str,
    pub version: &'static str,
    pub params: DiscoverParams,
    pub inputs: Vec<String>,
    pub sketch_bases: u64,
    pub sketch_kmers: usize,
    pub nuclear_peak_depth: u32,
    pub organelle_min_depth: f64,
    pub reads_scanned: u64,
    pub bases_scanned: u64,
    pub organelle_like_reads: u64,
    pub clusters: Vec<ClusterOutput>,
    pub elapsed_seconds: f64,
    pub peak_rss_mb: Option<f64>,
}

pub fn run(inputs: Vec<PathBuf>, p: DiscoverParams, out_dir: PathBuf) -> Result<DiscoverReport> {
    let start = Instant::now();
    std::fs::create_dir_all(&out_dir)?;
    if p.scale == 0 {
        bail!("--scale must be positive");
    }
    let threshold = u64::MAX / p.scale;
    let sketch = build_sketch(read_batches(&inputs), &p, threshold)?;
    let nuclear = histogram_peak(&read_context_histogram(
        read_batches(&inputs),
        &sketch,
        &p,
        threshold,
    )?);
    let organelle_min = nuclear as f64 * p.depth_fold;
    eprintln!(
        "[ovasm] sketch: {:.2} Gbp, {} sampled k-mers, nuclear peak {}x, organelle threshold {:.0}x (sketch depth)",
        sketch.bases as f64 / 1e9, sketch.distinct_sampled(), nuclear, organelle_min
    );

    let (rx, reader) = read_batches(&inputs);
    let (mut reads, mut bases) = (0u64, 0u64);
    // Organelle-like reads go to disk as they are found, their median depths stay in memory:
    // a plastid at thousands of x is gigabases of reads, more than a laptop holds.
    let candidates_path = out_dir.join(".candidates.fastq");
    let mut candidates_w =
        std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(&candidates_path)?);
    let mut medians: Vec<f64> = Vec::new();
    let mut dump = if p.dump_profiles {
        let mut w = std::io::BufWriter::new(std::fs::File::create(out_dir.join("profiles.tsv"))?);
        use std::io::Write;
        writeln!(
            w,
            "read_id	sampled	distinct_frac	high_frac	spread	median	pass"
        )?;
        Some(w)
    } else {
        None
    };
    for batch in rx {
        reads += batch.len() as u64;
        bases += batch.iter().map(|r| r.seq.len() as u64).sum::<u64>();
        let scored: Vec<(Rec, Option<Features>)> = batch
            .into_par_iter()
            .map(|r| {
                let f = features(&r.seq, &sketch, &p, threshold, organelle_min);
                (r, f)
            })
            .collect();
        for (r, f) in scored {
            let Some(f) = f else { continue };
            let ok = passes(&f, &p);
            if let Some(w) = dump.as_mut() {
                use std::io::Write;
                writeln!(
                    w,
                    "{}	{}	{:.3}	{:.3}	{:.3}	{}	{}",
                    String::from_utf8_lossy(&r.id),
                    f.sampled,
                    f.distinct_frac,
                    f.high_frac,
                    f.spread,
                    f.median,
                    ok as u8
                )?;
            }
            if ok {
                write_rec(&mut candidates_w, &r)?;
                medians.push(f.median);
            }
        }
    }
    if let Some(mut w) = dump {
        use std::io::Write;
        w.flush()?;
    }
    reader.join().expect("reader thread panicked")?;
    {
        use std::io::Write;
        candidates_w.flush()?;
    }
    drop(candidates_w);

    let mut peaks = depth_peaks(&medians, p.min_cluster_reads);
    peaks.sort_by(|a, b| b.partial_cmp(a).unwrap()); // highest depth first (usually plastid)
    let scale_to_full = if sketch.bases > 0 {
        bases as f64 / sketch.bases as f64
    } else {
        1.0
    };
    let fractions: Vec<f64> = peaks
        .iter()
        .map(|peak| match p.target_depth {
            Some(d) if 2f64.powf(*peak) * scale_to_full > d => {
                d / (2f64.powf(*peak) * scale_to_full)
            }
            _ => 1.0,
        })
        .collect();
    let paths: Vec<PathBuf> = (0..peaks.len())
        .map(|i| out_dir.join(format!("cluster{}.fastq", i + 1)))
        .collect();
    let mut writers = paths
        .iter()
        .map(|path| {
            Ok(std::io::BufWriter::with_capacity(
                1 << 20,
                std::fs::File::create(path)?,
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    // (reads, bases, kept reads) per cluster
    let mut tally = vec![(0u64, 0u64, 0u64); peaks.len()];
    if !peaks.is_empty() {
        let mut parser = needletail::parse_fastx_file(&candidates_path)?;
        let mut n = 0usize;
        while let Some(record) = parser.next() {
            let record = record?;
            let lm = medians[n].log2();
            n += 1;
            let i = (0..peaks.len())
                .min_by(|&a, &b| (peaks[a] - lm).abs().total_cmp(&(peaks[b] - lm).abs()))
                .expect("peaks is not empty");
            tally[i].0 += 1;
            tally[i].1 += record.num_bases() as u64;
            if fractions[i] >= 1.0 || unit_hash(record.id(), p.salt) < fractions[i] {
                tally[i].2 += 1;
                write_rec(
                    &mut writers[i],
                    &Rec {
                        id: record.id().to_vec(),
                        seq: record.seq().into_owned(),
                        qual: record.qual().map(<[u8]>::to_vec),
                    },
                )?;
            }
        }
    }
    for w in &mut writers {
        use std::io::Write;
        w.flush()?;
    }
    std::fs::remove_file(&candidates_path)?;
    let mut clusters = Vec::new();
    for (i, peak) in peaks.iter().enumerate() {
        let sketch_depth = 2f64.powf(*peak);
        clusters.push(ClusterOutput {
            name: format!("cluster{}", i + 1),
            sketch_depth,
            estimated_depth: sketch_depth * scale_to_full,
            reads: tally[i].0,
            bases: tally[i].1,
            sampling_fraction: fractions[i],
            kept_reads: tally[i].2,
            output: paths[i].display().to_string(),
        });
    }
    let report = DiscoverReport {
        tool: "ovasm find discover",
        version: env!("CARGO_PKG_VERSION"),
        inputs: inputs.iter().map(|p| p.display().to_string()).collect(),
        sketch_bases: sketch.bases,
        sketch_kmers: sketch.distinct_sampled(),
        nuclear_peak_depth: nuclear,
        organelle_min_depth: organelle_min,
        reads_scanned: reads,
        bases_scanned: bases,
        organelle_like_reads: medians.len() as u64,
        clusters,
        elapsed_seconds: start.elapsed().as_secs_f64(),
        peak_rss_mb: peak_rss_mb(),
        params: p,
    };
    std::fs::write(
        out_dir.join("discover.json"),
        serde_json::to_string_pretty(&report)?,
    )?;
    Ok(report)
}

#[cfg(test)]
#[path = "seedfree_diagnostics.rs"]
mod diagnostic_tests;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_sampling_gives_the_sampled_kmers_of_the_sequence() {
        let mut s = 99u64;
        for len in [0usize, 5, 20, 21, 22, 64, 1000, 20_000] {
            let seq: Vec<u8> = (0..len)
                .map(|_| {
                    s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[((s >> 60) & 3) as usize]
                })
                .collect();
            let mut packed = vec![0u8; len.div_ceil(4)];
            for (i, &b) in seq.iter().enumerate() {
                let code = match b {
                    b'A' => 0u8,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                };
                packed[i / 4] |= code << (2 * (i % 4));
            }
            for scale in [1u64, 4, 64] {
                let threshold = u64::MAX / scale;
                let want: Vec<u64> = sampled(&seq, 21, threshold).collect();
                assert_eq!(sampled_packed(&packed, len, 21, threshold), want, "len {len} scale {scale}");
                assert_eq!(GateSketch::sample_packed(21, threshold, &packed, len), GateSketch::sample(21, threshold, &seq));
                if len >= 1000 && scale == 64 {
                    assert!(!want.is_empty(), "the test samples k-mers");
                }
            }
        }
    }

    #[test]
    fn nuclear_pass_candidates_are_the_organelle_like_reads_at_any_threshold() {
        let dir = std::env::temp_dir().join(format!("ovasm-gate-candidates-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("reads.fq");
        let mut s = 0x5eed_5eed_5eed_5eedu64;
        let mut dna = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[((s >> 60) & 3) as usize]
                })
                .collect()
        };
        // a shallow genome, two deeper ones, reads across a deep and a shallow stretch (deep in
        // part), a tandem array (its k-mers repeat in the read), reads too short to judge, and a
        // read with a letter the cache does not pack
        let (shallow, deep, deeper) = (dna(150_000), dna(6_000), dna(4_000));
        let unit = dna(60);
        let mut reads: Vec<Vec<u8>> = Vec::new();
        for start in (0..shallow.len() - 3_000).step_by(500) {
            reads.push(shallow[start..start + 3_000].to_vec());
        }
        for i in 0..200 {
            let start = (i * 97) % (deep.len() - 2_500);
            reads.push(deep[start..start + 2_500].to_vec());
        }
        for i in 0..400 {
            let start = (i * 53) % (deeper.len() - 2_000);
            reads.push(deeper[start..start + 2_000].to_vec());
        }
        for i in 0..60 {
            let (a, b) = ((i * 71) % 3_000, (i * 911) % 140_000);
            for share in [300usize, 1_000, 1_800, 2_300] {
                reads.push([&deep[a..a + share], &shallow[b..b + 2_500 - share]].concat());
            }
        }
        for _ in 0..30 {
            reads.push(unit.iter().cycle().take(3_000).copied().collect());
        }
        for i in 0..40 {
            reads.push(deep[i * 100..i * 100 + 300 + 30 * i].to_vec());
        }
        let mut odd = deep[1_000..3_500].to_vec();
        odd[1_200] = b'N';
        reads.push(odd);
        let mut fastq = String::new();
        for (i, read) in reads.iter().enumerate() {
            fastq.push_str(&format!("@r{i}\n{}\n+\n{}\n", std::str::from_utf8(read).unwrap(), "I".repeat(read.len())));
        }
        std::fs::write(&fq, fastq).unwrap();
        let (replay, sketch, _) =
            crate::replay::Replay::build_with_gate_sketch(&dir.join("cache"), std::slice::from_ref(&fq)).unwrap();
        let (mut gate, candidates) =
            DepthGate::long_reads_from_entries_sketch_with_candidates(sketch, || replay.batches_lazy(), "test").unwrap();
        let candidates = candidates.expect("the long-read gate keeps candidates");
        assert!(reads.len() <= MAX_CANDIDATE_READS, "the test library is under the candidates' limit");
        let mut sizes = Vec::new();
        for fold in [0.5, 1.5, 3.0, 8.0, 20.0, 60.0, 500.0] {
            gate.set_depth_fold(fold);
            let (rx, reader) = replay.batches_lazy();
            let want: Vec<(u32, f64)> = rx
                .iter()
                .flatten()
                .enumerate()
                .filter_map(|(i, entry)| {
                    let d = gate.profile_entry(&entry)?;
                    d.organelle_like.then_some((i as u32, d.median))
                })
                .collect();
            reader.join().unwrap().unwrap();
            let got: Vec<(u32, f64)> = gate.organelle_like_candidates(&candidates).collect();
            assert_eq!(got, want, "depth fold {fold}");
            sizes.push(want.len());
        }
        sizes.dedup();
        assert!(sizes.len() >= 3, "the thresholds tell different sets of reads apart: {sizes:?}");
        assert!(sizes[0] > 0 && *sizes.last().unwrap() == 0);
        replay.remove().unwrap();
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_library_past_the_candidates_limit_keeps_none_and_its_gate_is_the_same() {
        let dir = std::env::temp_dir().join(format!("ovasm-gate-candidates-limit-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("reads.fq");
        let mut s = 0xfeed_beef_u64;
        let genome: Vec<u8> = (0..30_000)
            .map(|_| {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[((s >> 60) & 3) as usize]
            })
            .collect();
        let mut fastq = String::new();
        for i in 0..(MAX_CANDIDATE_READS + 500) {
            let start = (i * 37) % (genome.len() - 1_500);
            let read = std::str::from_utf8(&genome[start..start + 1_500]).unwrap();
            fastq.push_str(&format!("@x{i}\n{read}\n+\n{}\n", "I".repeat(1_500)));
        }
        std::fs::write(&fq, fastq).unwrap();
        let (replay, sketch, _) =
            crate::replay::Replay::build_with_gate_sketch(&dir.join("cache"), std::slice::from_ref(&fq)).unwrap();
        assert!(replay.total_reads() > MAX_CANDIDATE_READS);
        let (with, candidates) =
            DepthGate::long_reads_from_entries_sketch_with_candidates(sketch, || replay.batches_lazy(), "test").unwrap();
        assert!(candidates.is_none(), "past the limit no candidates are offered");
        let (_, sketch2, _) =
            crate::replay::Replay::build_with_gate_sketch(&dir.join("cache2"), std::slice::from_ref(&fq)).unwrap();
        let without = DepthGate::long_reads_from_entries_sketch(sketch2, || replay.batches_lazy(), "test").unwrap();
        assert_eq!(with.nuclear_peak_depth, without.nuclear_peak_depth);
        assert_eq!(with.organelle_min_depth, without.organelle_min_depth);
        assert_eq!(with.report.read_depth_histogram, without.report.read_depth_histogram);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn nuclear_peak_skips_the_error_spike() {
        let mut raw = Vec::new();
        for i in 0..1000u64 {
            raw.push((i, 1)); // sequencing errors
        }
        for i in 1000..1300u64 {
            raw.push((i, 7)); // nuclear
        }
        for i in 1300..1350u64 {
            raw.push((i, 40)); // organelle
        }
        let sketch = Sketch::from_raw_counts_for_test(raw);
        assert_eq!(nuclear_peak(&sketch), 7);
    }

    #[test]
    fn read_context_rejects_recurrent_errors_without_a_fixed_depth_floor() {
        let mut raw = Vec::new();
        let mut supported = rustc_hash::FxHashSet::default();
        // Three recurrent error keys per read dominate the raw distinct-key mode.
        // Their carrier reads otherwise agree at depth 17.
        for i in 0..100u64 {
            raw.push((i, 17));
        }
        for i in 100..400u64 {
            raw.push((i, 2));
        }
        for i in 400..450u64 {
            raw.push((i, 100)); // organelle: deep, but fewer distinct keys
        }
        let sketch = Sketch::from_raw_counts_for_test(raw);
        assert_eq!(nuclear_peak(&sketch), 2);
        for i in 0..100u64 {
            let mut keys: Vec<_> = (0..20).map(|j| (i + j) % 100).collect();
            keys.extend(100 + i * 3..103 + i * 3);
            supported.extend(context_supported_keys(keys, &sketch));
        }
        supported.extend(context_supported_keys((400..450).collect(), &sketch));
        let mut hist = FxHashMap::default();
        for key in supported {
            *hist.entry(sketch.count(key)).or_insert(0) += 1;
        }
        assert_eq!(histogram_peak(&hist), 17);
        assert!(!hist.contains_key(&2));

        // Truly shallow genomic reads remain usable; count 2 is not an error label.
        let shallow = context_supported_keys((100..400).collect(), &sketch);
        assert_eq!(shallow.len(), 300);
        assert!(context_supported_keys(Vec::new(), &sketch).is_empty());
    }

    #[test]
    fn mix_hasher_and_shard_distribution_are_uniform_on_sampled_kmers() {
        use std::hash::{BuildHasher, Hasher};

        let mut x = 0x1234_5678_9ABC_DEF1u64;
        let seq: Vec<u8> = (0..4_500_000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize]
            })
            .collect();
        let threshold = u64::MAX / 64;
        let sampled_kmers: Vec<u64> = sampled(&seq, 21, threshold).collect();
        assert!(sampled_kmers.len() >= 60_000, "got {}", sampled_kmers.len());

        let mut shard_counts = [0usize; N_SHARDS];
        let mut h2_counts = [0usize; 128];
        let bh = MixBuildHasher;
        for &km in &sampled_kmers {
            assert!(mix64(km) < threshold);
            shard_counts[shard_of(km)] += 1;
            let mut hasher = bh.build_hasher();
            hasher.write_u64(km);
            let h = hasher.finish();
            assert_eq!(h, table_hash(km));
            h2_counts[(h >> 57) as usize] += 1;
        }
        let n = sampled_kmers.len() as f64;
        let shard_mean = n / N_SHARDS as f64;
        for (i, &c) in shard_counts.iter().enumerate() {
            assert!(
                c as f64 > shard_mean * 0.7 && (c as f64) < shard_mean * 1.3,
                "shard {i} skewed: {c} vs mean {shard_mean:.1}"
            );
        }
        let h2_mean = n / 128.0;
        for (i, &c) in h2_counts.iter().enumerate() {
            assert!(
                c as f64 > h2_mean * 0.65 && (c as f64) < h2_mean * 1.35,
                "H2 bucket {i} skewed: {c} vs mean {h2_mean:.1}"
            );
        }

        // Generic bytes path produces distinct well-mixed hashes across tail lengths.
        let mut byte_hashes = std::collections::HashSet::new();
        for len in 0..=24 {
            let buf: Vec<u8> = (0..len)
                .map(|i| (i as u8).wrapping_mul(31).wrapping_add(7))
                .collect();
            let mut hasher = bh.build_hasher();
            hasher.write(&buf);
            assert!(byte_hashes.insert(hasher.finish()));
        }
    }

    #[test]
    fn sharded_sketch_counts_exactly_like_one_map() {
        // Reference: one FxHashMap over the same k-mers, as the sketch was before sharding. Keys
        // recur or not (most once, like read errors) and arrive through both insertion paths.
        let key_of = |i: u64| mix64(i.wrapping_add(1) ^ 0x5555_AAAA_3333_CCCC);
        let mut reads: Vec<Vec<u64>> = Vec::new();
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        for r in 0..3_000u64 {
            let mut read = Vec::new();
            for j in 0..40u64 {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                // a third from a small pool (recurrent), the rest unique to this read (singletons)
                let km = if x % 3 == 0 { key_of(x % 5_000) } else { key_of(1_000_000 + r * 40 + j) };
                read.push(km);
            }
            reads.push(read);
        }
        let mut gate = GateSketch::default();
        for (i, batch) in reads.chunks(250).enumerate() {
            // small batches take the serial path, large ones the parallel sharded one
            let batch: Vec<Vec<u64>> = if i % 2 == 0 { batch.to_vec() } else { batch[..50].to_vec() };
            gate.add(batch, 0);
        }
        let mut expected: FxHashMap<u64, u32> = FxHashMap::default();
        for (i, batch) in reads.chunks(250).enumerate() {
            let batch = if i % 2 == 0 { batch } else { &batch[..50] };
            for read in batch {
                for &km in read {
                    *expected.entry(km).or_insert(0) += 1;
                }
            }
        }
        let sketch = &gate.sketch;
        assert_eq!(sketch.distinct_sampled(), expected.len());
        for (&km, &c) in &expected {
            assert_eq!(sketch.count(km), c, "count of {km:#x}");
        }
        assert!(expected.values().any(|&c| c == 1) && expected.values().any(|&c| c >= 3));
        for i in 0..1_000u64 {
            let unseen = key_of(9_000_000 + i);
            assert_eq!(sketch.count(unseen), expected.get(&unseen).copied().unwrap_or(0));
        }
        let mut hist = std::collections::BTreeMap::new();
        for &c in expected.values() {
            *hist.entry(c).or_insert(0u64) += 1;
        }
        assert_eq!(sketch.raw_histogram(), hist);
    }

    #[test]
    fn the_nuclear_depth_is_the_mode_of_read_depths_in_log_bins() {
        // As in Lophophora williamsii: shallow reads at 2-3x, more of them than at any single
        // depth of a broad nuclear peak at 15-30x, and the organelles far deeper.
        let mut medians: FxHashMap<u32, (u64, u64)> = FxHashMap::default();
        medians.insert(2, (186_000, 186_000 * 12_000));
        medians.insert(3, (91_000, 91_000 * 12_000));
        for d in 15..=30u32 {
            let n = 85_000 - 3_000 * u64::from(d.abs_diff(22));
            medians.insert(d, (n, n * 12_000));
        }
        medians.insert(114, (6_700, 6_700 * 12_000));
        medians.insert(442, (10_000, 10_000 * 12_000));
        let (found, histogram) = nuclear_read_depth(&medians, MIN_NUCLEAR_GENOME);
        let (depth, size) = found.unwrap();
        assert_eq!(depth, 22);
        // the window's reads over that depth: a genome of hundreds of megabases
        assert!(size > 500_000_000, "{size}");
        assert!(histogram.iter().all(|&(centre, _)| centre >= 3.0));
        // nothing judged, or organelle reads alone (a 20 kb plastid at 300x): no nuclear peak
        let none = |m: &[(u32, (u64, u64))]| {
            nuclear_read_depth(&FxHashMap::from_iter(m.iter().copied()), MIN_NUCLEAR_GENOME).0
        };
        assert_eq!(none(&[(2, (10, 10))]), None);
        assert_eq!(none(&[(300, (2000, 2000 * 3000)), (100, (400, 400 * 3000))]), None);
    }

    #[test]
    fn a_high_depth_shoulders_size_does_not_make_it_a_nuclear_peak() {
        // Approximate Lathyrus read-depth bins: a broad repeat-rich high-depth population
        // has no nuclear-sized local peak, but its shoulder at ~85x exceeds 20 Mb.
        let bins: [(u32, u64); 34] = [
            (3,25051),(4,34482),(5,33827),(6,28470),(7,23238),(9,36164),
            (10,29528),(12,24869),(15,21878),(17,37335),(21,23436),(25,26995),
            (29,28726),(35,34336),(41,29439),(49,29503),(59,32098),(70,35794),
            (83,33713),(99,36969),(117,38767),(140,41400),(166,40908),
            (197,41773),(235,41596),(279,44206),(332,45883),(395,45934),
            (470,46188),(558,46141),(664,46430),(790,45357),(939,44129),(1117,43388)
        ];
        let medians = bins.into_iter().map(|(d,n)| (d,(n,n*9000))).collect();
        let (found, _) = nuclear_read_depth(&medians, MIN_NUCLEAR_GENOME);
        let depth = found.unwrap().0;
        assert!(depth < 20, "a shoulder was called a peak: {depth}");
    }

    #[test]
    fn shallow_reads_no_longer_make_the_nuclear_peak() {
        // A 300 kb nuclear genome at 20x beside 3 Mb of a contaminant at 2x: the contaminant holds
        // ten times the distinct k-mers, all at count 2, and so the read-context k-mer peak; the
        // reads are mostly nuclear.
        let genome = |n: usize, seed: u64| -> Vec<u8> {
            let mut x = seed;
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x % 4) as usize]
                })
                .collect()
        };
        let (nuclear, other) = (genome(300_000, 5), genome(3_000_000, 6));
        let mut text = String::new();
        for (tag, g, step) in [("n", &nuclear, 150), ("c", &other, 1500)] {
            for (i, st) in (0..g.len() - 3000).step_by(step).enumerate() {
                text.push_str(&format!(">{tag}{i}\n{}\n", std::str::from_utf8(&g[st..st + 3000]).unwrap()));
            }
        }
        let dir = std::env::temp_dir().join(format!("ovasm-gate-depth-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, text).unwrap();
        // a 300 kb genome stands in for a nuclear one here
        let gate = DepthGate::long_reads_with(|| read_batches(&[fa.clone()]), "inputs", 200_000)
            .unwrap();
        assert_eq!(gate.report.kmer_peak_depth, 2, "the k-mer estimate");
        assert_eq!(gate.report.nuclear_source, "reads");
        assert!(
            (17..=21).contains(&gate.nuclear_peak_depth),
            "{}",
            gate.nuclear_peak_depth
        );
        assert!(gate.organelle_min_depth >= 51.0);
        assert_eq!(gate.report.nuclear_peak_shape_supported, Some(true));
        assert!(gate.report.nuclear_depth_warning.is_none());
        let mut gate = gate;
        gate.set_nuclear_depth(4, "given");
        assert_eq!(gate.report.nuclear_peak_shape_supported, None);
        assert!(gate.report.nuclear_depth_warning.is_none());
        // at the real size floor the 300 kb genome is no nucleus, and the k-mer estimate stands
        let small = DepthGate::long_reads(&[fa]).unwrap();
        assert_eq!(
            (small.nuclear_peak_depth, small.report.nuclear_source),
            (2, "kmers")
        );
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn censored_depth_comes_from_the_count_two_and_three_kmers() {
        // ld1 nuclear tier 1x: Potentilla anserina and Carex laevigata (context-supported counts)
        assert_eq!(poisson_depth_from_pairs(741_462, 248_884), Some(1));
        assert_eq!(poisson_depth_from_pairs(551_751, 194_202), Some(1));
        // 2x: n3 / n2 = 2 / 3
        assert_eq!(poisson_depth_from_pairs(300_000, 200_000), Some(2));
        // at the floor or deeper the read estimate stays
        assert_eq!(poisson_depth_from_pairs(300_000, 300_000), None);
        assert_eq!(poisson_depth_from_pairs(300_000, 900_000), None);
        // never 0, and not from a handful of k-mers
        assert_eq!(poisson_depth_from_pairs(300_000, 10), Some(1));
        assert_eq!(poisson_depth_from_pairs(MIN_CENSORED_PAIRS - 1, 3_000), None);
    }

    /// A 1x nucleus beside a 12x organelle: the read medians stand at the floor, the gate takes
    /// 1x from the k-mer counts and the threshold follows; with the nucleus at 6x nothing changes.
    #[test]
    fn a_censored_library_gets_its_nuclear_depth_from_kmer_counts() {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let nuclear: Vec<u8> = (0..6_000_000).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
        let organelle: Vec<u8> = (0..100_000).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
        let dir = std::env::temp_dir().join(format!("ovasm-gate-censored-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut library = |depth: usize, name: &str| {
            let mut text = String::new();
            for (tag, g, d) in [("n", &nuclear, depth), ("o", &organelle, 12)] {
                for i in 0..g.len() * d / 10_000 {
                    let st = (next() % (g.len() - 10_000) as u64) as usize;
                    text.push_str(&format!(">{tag}{i}\n{}\n", std::str::from_utf8(&g[st..st + 10_000]).unwrap()));
                }
            }
            let fa = dir.join(name);
            std::fs::write(&fa, text).unwrap();
            fa
        };
        let (shallow, resolved) = (library(1, "shallow.fa"), library(6, "resolved.fa"));
        // a 6 Mb genome stands in for a nuclear one here
        let gate = DepthGate::long_reads_with(|| read_batches(&[shallow.clone()]), "inputs", 150_000).unwrap();
        assert_eq!(
            (gate.report.nuclear_source, gate.nuclear_peak_depth, gate.organelle_min_depth),
            ("low-depth k-mer ratio", 1, 3.0),
            "{:?}", gate.report.integer_read_depth_histogram
        );
        assert_eq!(gate.report.nuclear_peak_depth, 1);
        assert!(gate.report.nuclear_depth_warning.is_some_and(|w| w.contains("ratio of k-mers")));
        assert_eq!(gate.report.judged_peak_depth, MIN_JUDGED_DEPTH, "the read estimate, kept for the report");
        let c = gate.report.censored_depth.expect("the counts are reported");
        assert_eq!(c.depth, Some(1));
        assert!(c.n2 >= MIN_CENSORED_PAIRS && c.ratio_depth.is_some_and(|r| r < 1.5), "{c:?}");
        let gate = DepthGate::long_reads_with(|| read_batches(&[resolved.clone()]), "inputs", 150_000).unwrap();
        assert_eq!(gate.report.nuclear_source, "reads");
        assert!((6..=8).contains(&gate.nuclear_peak_depth), "{}", gate.nuclear_peak_depth);
        assert_eq!(gate.organelle_min_depth, 3.0 * f64::from(gate.nuclear_peak_depth));
        assert!(gate.report.nuclear_depth_warning.is_none());
        assert!(gate.report.censored_depth.is_none(), "not judged away from the floor");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn censored_integer_boundary_is_not_displaced_by_an_empty_log_bin() {
        // Exact old Polytrichum formosum low-bin counts; synthetic uniform lengths
        // here only exercise the genome-size gate, not a claim of full data replay.
        let medians = FxHashMap::from_iter([(3,3789u64),(4,1513),(5,872),(6,627),(7,548)]
            .into_iter().map(|(d,n)| (d,(n,n*14000))));
        assert_eq!(nuclear_read_depth(&medians, MIN_NUCLEAR_GENOME).0,
            Some((3, (3789 + 1513) * 14000 / 3)));
        assert_eq!(nuclear_read_depth(&medians, 1_000_000_000).0, None);
        // A rising lower edge does not qualify as a declining boundary.
        let rising = FxHashMap::from_iter([(3,100u64),(4,200),(5,300),(6,200),(7,100)]
            .into_iter().map(|(d,n)| (d,(n,n*1000000))));
        assert_ne!(nuclear_read_depth(&rising, MIN_NUCLEAR_GENOME).0.unwrap().0, 3);
    }

    /// Operational diagnostic: the gate always sees the manifest's complete library;
    /// candidate reads only select which profiles are emitted, never the sketch input.
    #[test]
    #[ignore = "full-library depth audit; requires OVASM_DEPTH_AUDIT_MANIFEST"]
    fn audit_candidates_against_full_library_depth() {
        use std::io::Write;
        let manifest_path = std::env::var("OVASM_DEPTH_AUDIT_MANIFEST").unwrap();
        let manifest: serde_json::Value = serde_json::from_slice(
            &std::fs::read(manifest_path).unwrap()).unwrap();
        let inputs: Vec<PathBuf> = serde_json::from_value(manifest["inputs"].clone()).unwrap();
        let candidates: Vec<PathBuf> = serde_json::from_value(manifest["candidates"].clone()).unwrap();
        let wanted: std::collections::HashSet<String> = serde_json::from_value(
            manifest["candidate_ids"].clone()).unwrap();
        assert!(!inputs.is_empty() && !wanted.is_empty());
        let out = PathBuf::from(manifest["out"].as_str().unwrap());
        std::fs::create_dir(&out).unwrap();
        rayon::ThreadPoolBuilder::new().num_threads(8).build_global().unwrap();
        eprintln!("full-library depth audit: building gate from {} complete input files", inputs.len());
        let gate = if let Some(cache_dir) = manifest["completed_cache"].as_str() {
            let cache = crate::replay::Replay::audit_completed_cache(
                std::path::Path::new(cache_dir)).unwrap();
            eprintln!("using independently retained and verified complete input cache: {cache_dir}");
            let gate = DepthGate::long_reads_from(|| cache.sequences(), "verified complete input cache").unwrap();
            assert_eq!(gate.report.sketch_bases, manifest["expected_input_bases"].as_u64().unwrap());
            gate
        } else {
            DepthGate::long_reads(&inputs).unwrap()
        };
        std::fs::write(out.join("gate.json"), serde_json::to_vec_pretty(&gate.report).unwrap()).unwrap();
        let own = manifest["target_depth"].as_f64().unwrap();
        let floor = own * 0.5;
        let mut writer = std::io::BufWriter::new(std::fs::File::create(out.join("profiles.jsonl")).unwrap());
        let (rx, reader) = read_batches(&candidates);
        let mut found = std::collections::HashSet::new();
        for batch in rx.iter() {
            for rec in batch {
                let name = String::from_utf8_lossy(&rec.id).split_whitespace().next().unwrap().to_string();
                if !wanted.contains(&name) { continue; }
                found.insert(name.clone());
                let f = features(&rec.seq, &gate.sketch, &gate.params, gate.threshold, gate.organelle_min_depth);
                let profile = f.as_ref().map(|f| serde_json::json!({
                    "sampled":f.sampled,"median":f.median,"distinct_fraction":f.distinct_frac,
                    "global_high_fraction":f.high_frac,"spread":f.spread,
                    "global_organelle_like":passes(f,&gate.params),
                    "passes_target_floor":f.median >= floor,
                    "passes_leftover_depth_range":f.median >= floor && f.median <= own*2.0,
                    "sample_count_ok":f.sampled >= gate.params.min_sampled,
                    "distinct_fraction_ok":f.distinct_frac >= gate.params.min_distinct,
                    "global_high_fraction_ok":f.high_frac >= gate.params.min_high_frac,
                    "spread_ok":f.spread <= gate.params.max_spread
                }));
                writeln!(writer,"{}",serde_json::json!({"read":name,"length":rec.seq.len(),
                    "target_depth":own,"target_floor":floor,"global_threshold":gate.organelle_min_depth,
                    "profile":profile})).unwrap();
            }
        }
        reader.join().unwrap().unwrap();
        writer.flush().unwrap();
        let missing: Vec<_> = wanted.difference(&found).collect();
        std::fs::write(out.join("summary.json"),serde_json::to_vec_pretty(&serde_json::json!({
            "manifest":manifest,"gate_source":"complete library inputs, not candidates",
            "requested":wanted.len(),"found":found.len(),"missing":missing,
            "note":"depth predicates only; no claim of physical nuclear or organelle origin"
        })).unwrap()).unwrap();
        assert!(missing.is_empty(), "candidate IDs missing from the specified files");
    }

    #[test]
    fn exact_lathyrus_integer_histogram_selects_five_without_manual_depth() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../tests/fixtures/lathyrus-nuclear-depth.json")).unwrap();
        let rows: Vec<(u32, u64, u64)> = serde_json::from_value(
            fixture["integer_read_depth_histogram"].clone()).unwrap();
        let medians = FxHashMap::from_iter(rows.into_iter().map(|(d,n,b)| (d,(n,b))));
        let (chosen, histogram) = nuclear_read_depth(&medians, MIN_NUCLEAR_GENOME);
        assert_eq!(chosen, Some((5, 212_305_806)));
        assert_eq!(low_depth_read_peak(&medians, 5, MIN_NUCLEAR_GENOME, &histogram), None);
        assert!(read_peak_shape_supported(5, &histogram));
    }

    #[test]
    fn lathyrus_recorded_histogram_does_not_support_the_85x_estimate() {
        // Same ERR13245275 input as the 2026-11-03 validation, not simulated counts.
        let histogram = [
            (3.0844216508158815, 25051),
            (4.362030930661031, 34482),
            (5.187358218604039, 33827),
            (6.168843301631763, 28470),
            (7.33603234563737, 23238),
            (8.724061861322062, 36164),
            (10.374716437208077, 29528),
            (12.337686603263526, 24869),
            (14.67206469127474, 21878),
            (17.448123722644123, 37335),
            (20.749432874416154, 23436),
            (24.675373206527052, 26995),
            (29.34412938254948, 28726),
            (34.896247445288246, 34336),
            (41.49886574883231, 29439),
            (49.350746413054104, 29503),
            (58.68825876509896, 32098),
            (69.79249489057649, 35794),
            (82.99773149766462, 33713),
            (98.70149282610821, 36969),
            (117.37651753019792, 38767),
            (139.58498978115298, 41400),
            (165.99546299532923, 40908),
            (197.40298565221642, 41773),
            (234.75303506039583, 41596),
            (279.16997956230597, 44206),
            (331.99092599065847, 45883),
            (394.80597130443283, 45934),
            (469.50607012079166, 46188),
            (558.3399591246119, 46141),
            (663.9818519813169, 46430),
            (789.6119426088657, 45357),
            (939.0121402415833, 44129),
            (1116.6799182492239, 43388),
            (1327.9637039626339, 39353),
            (1579.2238852177313, 35078),
            (1878.0242804831666, 29379),
            (2233.3598364984477, 27528),
            (2655.9274079252677, 23939),
            (3158.4477704354626, 22484),
            (3756.0485609663333, 19743),
            (4466.7196729968955, 33986),
            (5311.8548158505355, 78083),
            (6316.895540870925, 15576),
            (7512.097121932667, 14972),
            (8933.439345993791, 7127),
            (10623.709631701071, 11988),
            (12633.79108174185, 1089),
            (15024.194243865333, 566),
            (17866.878691987582, 170),
            (21247.419263402142, 276),
            (25267.5821634837, 99),
            (30048.388487730666, 625),
            (35733.757383975164, 69),
            (42494.838526804284, 1),
            (50535.1643269674, 329),
            (60096.77697546133, 2),
            (71467.51476795033, 428),
            (169979.35410721714, 52)
        ];
        assert!(!read_peak_shape_supported(85, &histogram));
    }

    #[test]
    fn unsupported_high_shoulder_uses_a_resolved_integer_low_peak() {
        // These bins each contain one integer: exact Lathyrus read counts, unlike
        // the merged bins at 8x and above. No Oatk sequence or target length enters.
        let medians = FxHashMap::from_iter([(3,25051u64),(4,34482),(5,33827),(6,28470),(7,23238)]
            .into_iter().map(|(d,n)| (d,(n,n*9000))));
        let flat: Vec<_> = (8..40).map(|b| (2f64.powf((b as f64+0.5)*DEPTH_BIN),30000)).collect();
        assert_eq!(low_depth_read_peak(&medians,85,MIN_NUCLEAR_GENOME,&flat).map(|x| x.0),Some(4));
        assert_eq!(low_depth_read_peak(&medians,4,MIN_NUCLEAR_GENOME,&flat),None);
        assert_eq!(low_depth_read_peak(&medians,85,1_000_000_000,&flat),None);
        let high: Vec<_> = (8..40).map(|b| (2f64.powf((b as f64+0.5)*DEPTH_BIN),
            if (24..=26).contains(&b) {90000} else {30000})).collect();
        assert_eq!(low_depth_read_peak(&medians,85,MIN_NUCLEAR_GENOME,&high),None);
        let noise = FxHashMap::from_iter([(3,(10000,90000000)),(4,(10001,90009000)),(5,(10000,90000000))]);
        assert_eq!(low_depth_read_peak(&noise,85,MIN_NUCLEAR_GENOME,&flat),None);
        for increasing in [false, true] {
            let monotonic = FxHashMap::from_iter((2..12u32).map(|d| {
                let n = if increasing {u64::from(d)*10000} else {u64::from(12-d)*10000};
                (d,(n,n*9000))
            }));
            assert_eq!(low_depth_read_peak(&monotonic,85,MIN_NUCLEAR_GENOME,&flat),None);
        }
    }

    #[test]
    fn a_flat_or_sloping_read_distribution_is_not_a_supported_peak() {
        let histogram = |counts: &[u64]| counts.iter().enumerate()
            .map(|(i, &n)| (2f64.powf((20.5 + i as f64) * DEPTH_BIN), n))
            .collect::<Vec<_>>();
        assert!(!read_peak_shape_supported(85, &histogram(&[30; 13])));
        assert!(!read_peak_shape_supported(85, &histogram(&[20,21,22,23,24,25,26,27,28,29,30,31,32])));
        assert!(read_peak_shape_supported(85, &histogram(&[10,10,10,20,40,60,40,20,10,10,10,10,10])));
    }

    #[test]
    fn polyploid_spectrum_retains_both_peaks_and_global_threshold() {
        let mut x = 5u64;
        let mut genome = |n| (0..n).map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x % 4) as usize] as char
        }).collect::<String>();
        let dir = std::env::temp_dir().join(format!("ovasm-two-peaks-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let path = dir.join("reads.fa");
        let mut reads = String::new();
        for (i, (seq, copies)) in [(genome(60_000), 13), (genome(5_000), 5), (genome(6_000), 48),
            (genome(6_000), 48), (genome(6_000), 48), (genome(6_000), 80)].into_iter().enumerate() {
            for copy in 0..copies {
                reads.push_str(&format!(">{i}-{copy}\n{seq}\n"));
            }
        }
        std::fs::write(&path, reads).unwrap();
        let mut gate = DepthGate::long_reads_with(|| read_batches(std::slice::from_ref(&path)),
            "inputs", 16_000).unwrap();
        assert_eq!(gate.report.nuclear_source, "reads");
        assert_eq!(gate.report.judged_peak_depth, 48);
        assert_eq!(gate.report.kmer_peak_depth, 13);
        assert_eq!(gate.report.single_copy_peak_depth, Some(13));
        assert_eq!(gate.nuclear_peak_depth, 48);
        assert_eq!(gate.organelle_min_depth, 144.0);
        gate.set_depth_fold(4.0);
        assert_eq!(gate.organelle_min_depth, 192.0);
        assert_eq!(gate.report.single_copy_peak_depth, Some(13));
        gate.set_nuclear_depth(48, "given");
        assert_eq!(gate.report.single_copy_peak_depth, None);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn copy_ratios_fit_triploids_through_octoploids() {
        for copies in 3..=8 {
            assert_eq!(copy_multiple(f64::from(copies)), Some(copies));
        }
        assert_eq!(copy_multiple(48.0 / 13.0), Some(4));
        for ratio in [1.0, 2.0, 2.5, 3.5, 8.5, 9.0] {
            assert_eq!(copy_multiple(ratio), None);
        }
        // Two-copy spectra stay with `extension_nuclear`.
        for (read, low) in [(46, 24), (30, 15), (43, 25), (35, 19), (71, 38), (34, 18)] {
            assert_eq!(copy_multiple(f64::from(read) / f64::from(low)), None, "{read}/{low}");
        }
    }

    #[test]
    fn two_copy_ratio_is_not_a_low_peak() {
        // A resolved mode at 24x with high-band mass: 46/24 (Musa_hybrid) is two copies.
        let mut hist: FxHashMap<u32, u64> = (3..=40)
            .map(|d| (d, if (17..=31).contains(&d) { 500 } else { 100 }))
            .collect();
        hist.insert(46, 1000);
        hist.insert(72, 1000);
        let estimate = |reads| candidate_single_copy_peak(&hist, 24, reads, 64, 100_000);
        assert_eq!(estimate(46), None);
        // The same spectrum is a low peak at three copies.
        assert_eq!(estimate(72), Some(24));
    }

    #[test]
    fn polyploid_low_mode_requires_two_resolved_populations() {
        let mut hist = FxHashMap::from_iter([(5, 80), (10, 400), (11, 450), (12, 490),
            (13, 500), (14, 490), (15, 450), (16, 400), (20, 300), (48, 400)]);
        let estimate = |hist: &FxHashMap<u32, u64>, reads| candidate_single_copy_peak(hist, 13, reads, 64, 100_000);
        assert_eq!(estimate(&hist, 48), Some(13));
        assert_eq!(estimate(&hist, 13), None);
        assert_eq!(estimate(&hist, 26), None); // No high-band mass around 26x yet.
        hist.insert(26, 400);
        // Two copies (26/13) are not a polyploid low peak even with high-band mass.
        assert_eq!(estimate(&hist, 26), None);
        hist.remove(&26);
        // Three copies with high-band mass (48 lies in 39x's band).
        assert_eq!(estimate(&hist, 39), Some(13));
        assert_eq!(candidate_single_copy_peak(&hist, 13, 48, 64, 1_000_000), None);
        hist.insert(5, 350);
        assert_eq!(estimate(&hist, 48), None);
        hist.insert(5, 80);
        hist.extend((17..=23).map(|d| (d, 453)));
        assert_eq!(estimate(&hist, 48), None);
        for d in 17..=23 { hist.remove(&d); }
        hist.remove(&48);
        assert_eq!(estimate(&hist, 48), None);
    }

    #[test]
    fn histogram_peak_breaks_ties_toward_the_lower_depth() {
        let hist = FxHashMap::from_iter([(3, 100), (7, 100), (30, 20)]);
        assert_eq!(histogram_peak(&hist), 3);
        assert_eq!(histogram_peak(&FxHashMap::default()), 1);
    }

    #[test]
    fn depth_gate_clone_shares_sketch_and_adjusts_thresholds_independently() {
        let seq: Vec<u8> = (0..10_000usize)
            .map(|i| b"ACGT"[(i.wrapping_mul(1103515245).wrapping_add(12345) >> 16) % 4])
            .collect();
        let dir = std::env::temp_dir().join(format!("ovasm-gate-clone-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let mut body = String::new();
        for i in 0..20 {
            body.push_str(&format!(">r{i}\n{}\n", std::str::from_utf8(&seq).unwrap()));
        }
        std::fs::write(&fa, body).unwrap();
        let g1 = DepthGate::long_reads(&[fa]).unwrap();
        let mut g2 = g1.clone();
        assert!(Arc::ptr_eq(&g1.sketch, &g2.sketch));
        let orig_min = g1.organelle_min_depth;
        g2.set_nuclear_depth(10, "cloned_override");
        g2.set_depth_fold(2.5);
        assert_eq!(g1.organelle_min_depth, orig_min);
        assert_eq!(g2.organelle_min_depth, 25.0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn profile_detailed_handles_zero_one_x_and_mixed_flanks() {
        let mut x = 77u64;
        let mut rnd = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 33) as usize % 4]
                })
                .collect()
        };
        let high_seq = rnd(8_000);
        let zero_seq = rnd(8_000);
        let dir = std::env::temp_dir().join(format!("ovasm-gate-det-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let mut body = String::new();
        for i in 0..40 {
            body.push_str(&format!(">h{i}\n{}\n", std::str::from_utf8(&high_seq).unwrap()));
        }
        body.push_str(&format!(">z0\n{}\n", std::str::from_utf8(&zero_seq).unwrap()));
        std::fs::write(&fa, body).unwrap();
        let gate = DepthGate::long_reads(&[fa]).unwrap();
        // Pure 1x read returns None in profile(), Some(DetailedDepth { supported: 0, ... }) in profile_detailed()
        assert!(gate.profile(&zero_seq).is_none());
        let z = gate.profile_detailed(&zero_seq).expect("0-1x must return DetailedDepth");
        assert!(z.sampled >= 10);
        assert_eq!(z.supported, 0);
        assert_eq!(z.median, 0.0);
        assert_eq!(z.q10, 0.0);
        assert!(!z.organelle_like);
        // Mixed 75% 40x + 25% 1x contig: q10 <= 1.0 across all sampled positions, median reflects 40x
        let mixed: Vec<u8> = [&high_seq[..6_000], &zero_seq[..2_000]].concat();
        let m = gate.profile_detailed_at(&mixed, 30.0).unwrap();
        assert!(m.q10 <= 1.0, "expected q10 <= 1.0 on mixed 1x flank, got {}", m.q10);
        assert!(m.median >= 30.0, "expected median >= 30x, got {}", m.median);
        assert!(gate.profile_detailed_at(&high_seq, 30.0).unwrap().organelle_like);
        assert!(!gate.profile_detailed_at(&high_seq, 50.0).unwrap().organelle_like);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn two_depth_populations_give_two_peaks() {
        let mut medians = vec![40.0; 300];
        medians.extend(vec![240.0; 800]);
        medians.extend([35.0, 45.0, 250.0, 230.0]);
        let mut peaks = depth_peaks(&medians, 20);
        peaks.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert_eq!(peaks.len(), 2, "{peaks:?}");
        assert!((2f64.powf(peaks[0]) - 40.0).abs() < 10.0);
        assert!((2f64.powf(peaks[1]) - 240.0).abs() < 60.0);
    }

    #[test]
    fn pt_kmers_at_mt_depth_requires_pt_samples_and_rejects_local_high_depth_tail() {
        let dir = std::env::temp_dir().join(format!("ovasm-pt-depth-c3b-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let seq_gen = |len: usize, mut s: u64| -> Vec<u8> {
            (0..len)
                .map(|_| {
                    s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[((s >> 60) & 3) as usize]
                })
                .collect()
        };
        let body = seq_gen(8_000, 301);
        let tail_low = seq_gen(4_000, 302);
        let tail_high = seq_gen(1_500, 303);
        let tail_unmeasured = seq_gen(1_500, 304);
        let fa = dir.join("reads.fa");
        let mut text = String::new();
        for i in 0..20 {
            text.push_str(&format!(">b{i}\n{}\n", std::str::from_utf8(&body).unwrap()));
        }
        for i in 0..20 {
            text.push_str(&format!(">tl{i}\n{}\n", std::str::from_utf8(&tail_low).unwrap()));
        }
        for i in 0..120 {
            text.push_str(&format!(">th{i}\n{}\n", std::str::from_utf8(&tail_high).unwrap()));
        }
        std::fs::write(&fa, text).unwrap();
        let gate = DepthGate::long_reads(&[fa]).unwrap();

        let body_kmers: rustc_hash::FxHashSet<u64> = sampled(&body, gate.params.k, gate.threshold).collect();
        // No plastid samples in sketch -> must return false (C3b #3)
        let r_unmeasured: Vec<u8> = [body.as_slice(), tail_unmeasured.as_slice()].concat();
        assert!(
            !gate.pt_kmers_at_mt_depth(&r_unmeasured, 10.0, 40.0, |km| !body_kmers.contains(&km)),
            "unmeasured plastid tail must not pass pt_kmers_at_mt_depth"
        );

        // Uniform mt-depth plastid interval -> must pass
        let r_low: Vec<u8> = [body.as_slice(), tail_low.as_slice()].concat();
        assert!(
            gate.pt_kmers_at_mt_depth(&r_low, 10.0, 40.0, |km| !body_kmers.contains(&km)),
            "well-sampled mt-depth plastid interval must pass"
        );

        // Minority localized 120x plastid tail at end of 20x plastid interval -> must fail on both strands (C3b #4)
        let r_mixed: Vec<u8> = [body.as_slice(), tail_low.as_slice(), tail_high.as_slice()].concat();
        assert!(
            !gate.pt_kmers_at_mt_depth(&r_mixed, 10.0, 40.0, |km| !body_kmers.contains(&km)),
            "localized high-depth plastid tail must fail even below global q90"
        );
        let r_mixed_rc: Vec<u8> = crate::evidence::revcomp(&r_mixed);
        assert!(
            !gate.pt_kmers_at_mt_depth(&r_mixed_rc, 10.0, 40.0, |km| !body_kmers.contains(&km)),
            "reverse complement must match rejection"
        );
        std::fs::remove_dir_all(&dir).ok();
    }
}
