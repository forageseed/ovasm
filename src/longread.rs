//! `ovasm run ont` and `ovasm run hybrid`: noisy long reads (ONT, PacBio CLR), alone or with the
//! sample's short reads, in to organelle graph and molecules out.
//!
//! Noisy reads cannot extend a bait by themselves: their error k-mers are short random words that
//! the nuclear genome holds too, so `find recruit --preset ont` takes one pass and never extends
//! (see its `--iterations`). The flow extends from corrected reads instead:
//!
//! 1. one recruitment pass with the seeds (`find recruit --preset ont`, k 21: at k 15 the built-in
//!    seed library's k-mers hit every read by chance, see `RECRUIT_K`);
//! 2. self-correction of each organelle's reads (`assemble correct`, k 17 then 25; high-error
//!    reads such as PacBio CLR recruit with wider bait blocks and correct from k 15, see
//!    `HIGH_ERROR_MAX_Q`);
//! 3. further rounds (`--recruit-rounds`): the round's reads and its partly covered ones (a 2 kb
//!    block of the bait, see `split_partial`), corrected together, join the seeds as bait
//!    (`find recruit --seed-reads`), so the reads that reach past the seeds, the sample's own
//!    intergenic sequence, are recruited; a round that adds less than `ROUND_GROWTH` of the
//!    bases is not used and ends the rounds. The last round's reads, corrected on their own
//!    (without the partly covered reads, which hold the NUMTs), are the ones assembled;
//! 4. `run hybrid` only: the corrected long reads seed one pass over the short reads (`find
//!    recruit --preset sr --seed-reads`, mates together), and the last round's long reads are
//!    corrected again with those short reads (`assemble correct --short-reads`, then self rounds
//!    for what they do not cover). The short reads cannot come first: without the sample's own
//!    long-read sequence as bait, seeds recruit short reads of the conserved genes only;
//! 5. the corrected reads go through the HiFi stages as target reads (`run hifi --read-set
//!    target`: sparse graph at the automatic k with the k ladder, evidence, unringing, unified
//!    graph, chromosomes, `check assess`);
//! 6. `run hybrid` only: the short reads check the same graph as well (`evidence.short.json`,
//!    short-read adjacency), beside the corrected long reads' `evidence.json`.
//!
//! Every stage leaves its usual report; `summary.json` is that of `run hifi` with
//! `read_type: ont | ont_hybrid` and a `long_read` record of the rounds, corrections and short
//! reads.

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsString;
use std::fs;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use serde_json::{json, Map, Value};

use crate::pipeline::{
    self, evidence_argv, read_json, write_json, Argv, Mode, OrganelleChoice, ReadSet, ReadType,
    MIN_RECRUITED_BASES,
};
use crate::bait::BaitSet;
use crate::kmer::CanonicalKmers;
use crate::recruit::{classify, peak_rss_mb, Call, ClassifyParams};
use crate::seed_detect::Profile;

/// k of long-read recruitment. `find recruit --preset ont` defaults to 15, which with the
/// built-in seed library (tens of Mb of k-mers, a twentieth of all 15-mers) covers every read
/// by chance: ZM4's ONT library (CRR2374622, R10.4.1) gave 61 Gb of "plastid" reads out of 131 Gb.
/// At 21 a chance hit is a hundred thousand times rarer, and a read of 5% error still keeps a
/// third of its 21-mers.
pub const RECRUIT_K: usize = 21;

/// High-error long reads: PacBio CLR subreads (`m<movie>/<zmw>/<start>_<end>` names) or reads whose
/// qualities put the effective Phred Q below `HIGH_ERROR_MAX_Q` (an error rate above 8%). At ~13%
/// error a read keeps `0.87^21` = 5% of its 21-mers, and the ONT recruitment (bait blocks over 80%
/// of a read, gaps up to 200 bp) took 6% of Nipponbare CLR's (SRR3743363) mitochondrial reads,
/// about 15x of a 240x library: correction then had too little to build on and the mitochondrion
/// came out as 7 pieces of 0.3-1.4 kb. ONT R9 (Nipponbare SRR25241091: Q 12.2-13.4) stays on the
/// ONT settings.
pub const HIGH_ERROR_MAX_Q: f64 = 11.0;

/// Reads looked at to decide `high_error` (the first ones of the first readable file).
const HIGH_ERROR_SAMPLE: usize = 2000;

/// Recruitment of high-error reads: a read is the target's when bait blocks bridged across
/// `HIGH_ERROR_BLOCK_GAP` cover `HIGH_ERROR_MIN_COVER` of it, with any share of its k-mers hitting
/// (`--min-hit-frac 0.01`). k stays 21, where chance hits of the seed library are rare. On
/// Nipponbare CLR this recruited 20% of the mitochondrial reads (13,818 reads, 34 Mb, 88% of them
/// mitochondrial) where the ONT settings took 6%; the hit-fraction floor alone changes nothing
/// (0.05 to 0.005: the same 289 reads of a 400k-read sample), the cover and the gap do.
pub const HIGH_ERROR_MIN_COVER: f64 = 0.5;
pub const HIGH_ERROR_BLOCK_GAP: usize = 400;
pub const HIGH_ERROR_MIN_HIT_FRAC: f64 = 0.01;
pub const HIGH_ERROR_PARTIAL_MIN_BLOCK: usize = 800;
pub const HIGH_ERROR_MAX_RECRUIT_ROUNDS: usize = 5;

/// Self-correction k of high-error reads (`assemble correct --k`, in order). At k 17 a read of 13%
/// error keeps 9% of its k-mers error-free, and on those 13,818 reads (~90x) the first round's
/// solid count settled on a high-copy peak (71) and kept 5 Mb of 34; from k 15 it kept 30 Mb at
/// 96.8% identity to the gold (13 kept more but at 92.2%).
pub const HIGH_ERROR_CORRECT_K: [usize; 2] = [15, 25];
/// Switch large high-error self-correction inputs (`>= 150 Mb` after depth capping) from `k = 15`
/// to `k = 17` to avoid 15-mer saturation while keeping `k = 15` below 150 Mb.
pub const HIGH_ERROR_LARGE_CORRECT_BASES: u64 = 150_000_000;
pub const HIGH_ERROR_LARGE_CORRECT_K: [usize; 2] = [17, 25];
/// Stricter partial-read depth floor and per-round partial cap relative to recruited bases on
/// `high_error` round >= 2 so large nuclear/repeat partial pools cannot dilute clean recruited reads.
pub const HIGH_ERROR_R2_PARTIAL_DEPTH_SHARE: f64 = 0.50;
pub const HIGH_ERROR_R2_PARTIAL_MAX_SHARE: f64 = 0.25;
/// Upper `p95` k-mer count ceiling (multiples of target `p95`) for `high_error` partial reads so
/// high-copy nuclear repeats cannot enter bait sets, plus min recruited count for own `p95` trust.
pub const HIGH_ERROR_R1_PARTIAL_MAX_P95_FOLD: f64 = 2.5;
pub const HIGH_ERROR_R2_PARTIAL_MAX_P95_FOLD: f64 = 3.5;
pub const HIGH_ERROR_OWN_P95_MIN_READS: usize = 500;
/// Multi-read high-copy repeat bait filter & correction/recruitment defaults for high-error CLR.
const HIGH_ERROR_BAIT_MAX_COPY_FOLD: f64 = 3.5;
const HIGH_ERROR_BAIT_MIN_HIGH_COPY: f64 = 200.0;
const HIGH_ERROR_BAIT_PEAK_FRACTION: f64 = 0.15;
const HIGH_ERROR_EARLY_SEED_PEAK_FRACTION: f64 = 0.10;
const HIGH_ERROR_LATE_SEED_ROUND: usize = 4;
pub const HIGH_ERROR_RECRUIT_MAX_BASES: u64 = 800_000_000;
/// Bimodal high-copy repeat outlier thresholds for `high_error` `cap_depth`.
const HIGH_ERROR_BIMODAL_P95_RATIO: f64 = 4.5;
const HIGH_ERROR_SEVERE_BIMODAL_P95_RATIO: f64 = 6.5;
const HIGH_ERROR_BIMODAL_DROP_P95_FOLD: f64 = 4.5;
const HIGH_ERROR_UNIMODAL_DROP_P95_FOLD: f64 = 6.0;
/// Round-to-round runaway / dilution guard for high-error CLR recruitment (`round >= 3`):
/// reject capped rounds where either a `>= 250 Mb` pool surges `>= 2.5x` (`< 50%` kept) or an
/// already `>= 500 Mb` pool surges `>= 2.0x` (`< 60%` kept), keeping the clean previous round.
const HIGH_ERROR_RUNAWAY_MIN_ROUND: usize = 3;
const HIGH_ERROR_RUNAWAY_MIN_PREV_BASES: u64 = 250_000_000;
const HIGH_ERROR_RUNAWAY_GROWTH_FOLD: f64 = 2.5;
const HIGH_ERROR_LATE_RUNAWAY_MIN_PREV_BASES: u64 = 500_000_000;
const HIGH_ERROR_LATE_RUNAWAY_GROWTH_FOLD: f64 = 2.0;

/// Why `long` reads are high-error (`HIGH_ERROR_MAX_Q`), if they are: PacBio subread names in at
/// least half of the reads looked at, qualities that are Phred 0 at every base, or a mean error of
/// their qualities above Q 11. PacBio Sequel subreads carry no base qualities, and SRA writes them
/// as '!' under its own read names (cucumber SRR12474143: `@SRR12474143.1 1/1`, all '!'); no ONT or
/// HiFi FASTQ has that. One other value at every base (FASTA turned FASTQ, often 'I') and reads
/// without qualities say nothing.
fn high_error(long: &[PathBuf]) -> Result<Option<String>> {
    let Some(path) = long.iter().find(|p| p.is_file() && fs::metadata(p).map_or(false, |m| m.len() > 0)) else {
        return Ok(None);
    };
    let (mut n, mut subread_names) = (0usize, 0usize);
    let (mut qual_bases, mut err_sum) = (0u64, 0.0f64);
    let mut q_hist = [0u64; 128];
    let mut observe = |id: &[u8], qual: Option<&[u8]>| {
        n += 1;
        if is_subread_name(id) {
            subread_names += 1;
        }
        if let Some(q) = qual {
            for &b in q {
                q_hist[(b & 0x7f) as usize] += 1;
                err_sum += 10f64.powf(-(b.saturating_sub(33) as f64) / 10.0);
            }
            qual_bases += q.len() as u64;
        }
        n < HIGH_ERROR_SAMPLE
    };
    if crate::methylation::is_bam_path(path) {
        crate::methylation::visit_unfiltered_bam_recs(path, |r| Ok(observe(&r.id, r.qual.as_deref())))?;
    } else {
        let mut reader = needletail::parse_fastx_file(path)
            .with_context(|| format!("cannot read {}", path.display()))?;
        while let Some(record) = reader.next() {
            let record = record.with_context(|| format!("malformed record in {}", path.display()))?;
            if !observe(record.id(), record.qual()) {
                break;
            }
        }
    }
    if n == 0 {
        return Ok(None);
    }
    if subread_names * 2 >= n {
        return Ok(Some(format!(
            "{subread_names} of {n} reads named as PacBio subreads (m<movie>/<zmw>/<start>_<end>)"
        )));
    }
    let uniform = q_hist.iter().copied().max().unwrap_or(0).saturating_mul(1000) >= qual_bases.saturating_mul(999);
    if qual_bases > 0 && q_hist[b'!' as usize].saturating_mul(1000) >= qual_bases.saturating_mul(999) {
        return Ok(Some(format!(
            "Phred 0 qualities at every base of {n} reads (PacBio subreads without base qualities)"
        )));
    }
    if qual_bases > 0 && !uniform {
        let q = -10.0 * (err_sum / qual_bases as f64).max(1e-10).log10();
        if q < HIGH_ERROR_MAX_Q {
            return Ok(Some(format!("effective Phred Q {q:.2} < {HIGH_ERROR_MAX_Q} over {n} reads")));
        }
    }
    Ok(None)
}

/// `m<movie>/<zmw>/<start>_<end>` (a PacBio subread), the name's first word.
fn is_subread_name(id: &[u8]) -> bool {
    let word = id.split(|&b| b == b' ' || b == b'\t').next().unwrap_or(&[]);
    let parts: Vec<&[u8]> = word.split(|&b| b == b'/').collect();
    let digits = |x: &[u8]| !x.is_empty() && x.iter().all(u8::is_ascii_digit);
    parts.len() == 3
        && parts[0].first() == Some(&b'm')
        && digits(parts[1])
        && parts[2]
            .split(|&b| b == b'_')
            .collect::<Vec<_>>()
            .as_slice()
            .len()
            == 2
        && parts[2].split(|&b| b == b'_').all(digits)
}

/// The k of corrected noisy reads' graph is `ASSEMBLE_K_HIGH` unless the graph at `ASSEMBLE_K_LOW`
/// holds `ASSEMBLE_K_GROWTH` times its sequence or more, which means the higher k lost sequence to
/// errors the correction left (Nipponbare ONT: 273 kb at 201, 405 kb at 101, of 376 kb; ZM4 ONT:
/// 299.7 kb at 201, 300.2 kb at 101).
pub const ASSEMBLE_K_R10: usize = 501;
pub const ASSEMBLE_K_HIGH: usize = 201;
pub const ASSEMBLE_K_LOW: usize = 101;
pub const ASSEMBLE_K_GROWTH: f64 = 1.10;

fn parse_assemble_k(s: &str) -> Result<usize, String> {
    let k: usize = s.parse().map_err(|_| format!("{s:?} is not a number"))?;
    if crate::assemble::K_LADDER.contains(&k) {
        Ok(k)
    } else {
        Err(format!("k must be one of {:?}", crate::assemble::K_LADDER))
    }
}

/// A recruitment round that adds less than this share of the previous round's bases is not
/// used, and ends the rounds.
pub const ROUND_GROWTH: f64 = 0.05;

#[derive(Clone, Copy, clap::ValueEnum)]
enum OvseedProfile {
    Ont,
    Clr,
}

#[derive(clap::Args)]
pub struct LongOptions {
    /// Use R10 original reads to phase clusters of allelic bubbles in the corrected-read graph.
    #[arg(long)]
    resolve_pooled_haplotypes: bool,
    /// Organelle to assemble; `both` recruits once and assembles each into <out>/<organelle>/.
    #[arg(long, value_enum)]
    organelle: OrganelleChoice,
    /// Output directory: what `run hifi` writes (assembly.gfa, evidence.json, molecules.fasta,
    /// organelle.gfa, summary.json ...), plus recruit/round<N>/ and correct/round<N>/ (and
    /// recruit/short/, correct/hybrid/ for `run hybrid`).
    #[arg(long)]
    out: PathBuf,
    /// whole-genome: recruit the organelle's reads first. target: the long reads are the
    /// organelle's already and are only corrected (one organelle; `run hybrid` still recruits
    /// the short reads).
    #[arg(long, value_enum, default_value_t = ReadSet::WholeGenome)]
    read_set: ReadSet,
    /// Seed FASTA as ORGANELLE=PATH (repeat for more files); a bare PATH seeds the --organelle.
    /// Without --seeds the built-in seed library of --lineage is used, written to <out>/seeds/.
    /// Both organelles are seeded unless --single-seed, so that each claims its own reads.
    #[arg(long = "seeds")]
    seeds: Vec<String>,
    /// Experimental .ovseed marker pack for first-round bait from whole-genome FASTQ or FASTA.
    #[arg(long)]
    ovseed: Option<PathBuf>,
    #[command(flatten)]
    ovseed_protein: crate::seed_detect_cli::first_round::ProteinOptions,
    /// .ovseed long-read chemistry. Explicit CLR uses DNA symbols. Hybrid keeps DNA symbols.
    #[arg(long, value_enum, requires = "ovseed")]
    ovseed_profile: Option<OvseedProfile>,
    /// Built-in seed library: landplants (mitochondrion and plastid), metazoa or fungi
    /// (mitochondrion only).
    #[arg(short = 'x', long, value_enum, default_value_t = crate::seeddb::Lineage::Landplants)]
    lineage: crate::seeddb::Lineage,
    /// Recruit one organelle without seeding the other (not advised).
    #[arg(long)]
    single_seed: bool,
    /// Recruitment rounds over the long reads: 1 recruits with the seeds only; each further
    /// round adds the previous round's corrected reads to the bait (each round reads the whole
    /// input again). Rounds stop early once one adds less than a twentieth of the bases.
    /// Defaults to 2 (5 for high-error PacBio CLR reads).
    #[arg(long)]
    recruit_rounds: Option<usize>,
    /// k of long-read recruitment (`find recruit --k`); see `longread::RECRUIT_K`.
    #[arg(long, default_value_t = RECRUIT_K)]
    recruit_k: usize,
    /// Keep at most about this many recruited long-read bases per organelle, which bounds the
    /// time and memory of correction (it holds the reads in memory); 0 for no cap. Defaults to
    /// 400 Mb (800 Mb for high-error PacBio CLR reads).
    #[arg(long)]
    recruit_max_bases: Option<u64>,
    /// k the graph of the corrected reads starts at (odd, one of 1001, 701, 501, 351, 251, 201,
    /// 151, 101); it steps down as `run hifi` does when the molecules explain under half of the
    /// graph. Default: 201, or 101 when the graph at 101 holds a tenth more sequence than at 201
    /// (`choose_assemble_k`). Corrected noisy reads keep errors that repeat across reads (ONT
    /// homopolymers), and at the HiFi default of 1001 their graph breaks (Nipponbare ONT, 600x:
    /// 1 of 16 junctions at 1001, 9 at 201, 11 at 101).
    #[arg(long, value_parser = parse_assemble_k)]
    assemble_k: Option<usize>,
    /// fast or standard, as for `run hifi` (standard: downsampled replicates of the corrected
    /// reads).
    #[arg(long, value_enum, default_value_t = Mode::Fast)]
    mode: Mode,
    /// Salt of every random draw.
    #[arg(long, default_value_t = 0)]
    salt: u64,
    /// Sample name in the unified graph (segment names, PanSN paths).
    #[arg(long, default_value = "sample")]
    sample: String,
    /// Profile organelle base modifications (`CG`/`CHG`/`CHH` 5mC and `6mA`) and NUMT/NUPT separation from modBAM inputs.
    #[arg(long)]
    methylation: bool,
    /// Explicit modBAM file(s) with `MM`/`ML` tags for `--methylation` when `--reads` are FASTQ/FASTA.
    #[arg(long = "methylation-bam")]
    methylation_bam: Vec<PathBuf>,
    /// Maximum per-read CG 5mC fraction allowed during BAM read ingestion (e.g. 0.40 to drop hypermethylated NUMTs/NUPTs).
    #[arg(long)]
    max_read_methylation: Option<f64>,
    #[arg(short = 't', long, value_parser = clap::value_parser!(u16).range(1..=256))]
    threads: Option<u16>,
    /// Set by `run_ont` / `run_hybrid`: `run ont` defaults to `Auto` (`R10` phased overlap EC on
    /// R10 FASTQ, `Legacy` otherwise); `run hybrid` always uses `Legacy`.
    #[arg(skip = crate::r10_correct::OntChemistry::Auto)]
    chemistry: crate::r10_correct::OntChemistry,
}

impl LongOptions {
    fn recruit_rounds(&self, high_error: bool) -> usize {
        self.recruit_rounds
            .unwrap_or(if high_error { HIGH_ERROR_MAX_RECRUIT_ROUNDS } else { 2 })
    }

    fn effective_recruit_max_bases(&self, high_error: bool) -> u64 {
        self.recruit_max_bases
            .unwrap_or(if high_error { HIGH_ERROR_RECRUIT_MAX_BASES } else { 400_000_000 })
    }
}

#[derive(clap::Args)]
pub struct OntArgs {
    /// Long read files (ONT or PacBio CLR; FASTQ/FASTA, optionally .gz, or BAM); repeat for several.
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// ONT error-correction chemistry: `auto` selects hifiasm-style phased overlap correction on
    /// R10 FASTQ reads and preserves the `k = 17, 25` solid-kmer dBG scheme for R9, CLR, and FASTA.
    #[arg(
        long,
        value_enum,
        default_value_t = crate::r10_correct::OntChemistry::Auto,
        conflicts_with = "r10"
    )]
    chemistry: crate::r10_correct::OntChemistry,
    /// Shorthand for `--chemistry r10` (ONT R10.4 / Simplex phased overlap error correction).
    #[arg(long)]
    r10: bool,
    #[command(flatten)]
    options: LongOptions,
}

#[derive(clap::Args)]
pub struct HybridArgs {
    /// Long read files of the sample (ONT or PacBio CLR); repeat for several.
    #[arg(long = "long", required = true)]
    long: Vec<PathBuf>,
    /// Short read files of the same sample (Illumina, whole-genome or organelle reads); repeat
    /// for several, e.g. both mates.
    #[arg(long = "short", required = true)]
    short: Vec<PathBuf>,
    /// Keep at most about this many recruited short-read bases per organelle (they are held in
    /// memory for the hybrid correction); 0 for no cap.
    #[arg(long, default_value_t = 1_000_000_000)]
    short_max_bases: u64,
    #[command(flatten)]
    options: LongOptions,
}

/// The short reads of `run hybrid`.
struct Short<'a> {
    reads: &'a [PathBuf],
    max_bases: u64,
}

fn log(message: &str) {
    eprintln!("[ovasm] run: {message}");
}

pub fn run_ont(mut args: OntArgs) -> Result<()> {
    let out = args.options.out.clone();
    crate::run_log::record(&out, || {
        let started = Instant::now();
        args.options.chemistry = crate::r10_correct::OntChemistry::resolve(args.chemistry, args.r10);
        let report = run(&args.reads, None, &args.options);
        finish(report, &args.options, started)
    })
}

pub fn run_hybrid(mut args: HybridArgs) -> Result<()> {
    let out = args.options.out.clone();
    crate::run_log::record(&out, || {
        let started = Instant::now();
        args.options.chemistry = crate::r10_correct::OntChemistry::Legacy;
        let short = Short {
            reads: &args.short,
            max_bases: args.short_max_bases,
        };
        let report = run(&args.long, Some(short), &args.options);
        finish(report, &args.options, started)
    })
}

fn finish(report: Result<Value>, o: &LongOptions, started: Instant) -> Result<()> {
    crate::result::write(&o.out, &report, started.elapsed().as_secs_f64())?;
    let report = report?;
    eprintln!(
        "[ovasm] run: summary -> {}; peak RSS {}",
        o.out.join("summary.json").display(),
        report["peak_rss_mb"]
            .as_f64()
            .map_or("n/a".into(), |m| format!("{m:.0} MB"))
    );
    Ok(())
}

/// ORGANELLE=PATH (or a bare PATH for the single --organelle) into seed files per organelle.
fn seed_map(specs: &[String], single: Option<&str>) -> Result<BTreeMap<String, Vec<PathBuf>>> {
    let mut seeds: BTreeMap<String, Vec<PathBuf>> = BTreeMap::new();
    for spec in specs {
        let (name, path) = match (spec.split_once('='), single) {
            (Some((name, path)), _) => (name, path),
            (None, Some(organelle)) => (organelle, spec.as_str()),
            (None, None) => {
                bail!("--seeds must be ORGANELLE=PATH with --organelle both, got {spec:?}")
            }
        };
        if name != "mitochondrion" && name != "plastid" {
            bail!("--seeds: organelle must be mitochondrion or plastid, got {name:?}");
        }
        if !Path::new(path).is_file() {
            bail!("seed FASTA not found: {path}");
        }
        seeds.entry(name.to_string()).or_default().push(path.into());
    }
    Ok(seeds)
}

fn validate(long: &[PathBuf], short: Option<&Short>, o: &LongOptions) -> Result<()> {
    for r in long.iter().chain(short.map_or(&[][..], |s| s.reads)) {
        if !r.is_file() {
            bail!("reads not found: {} (a FASTQ/FASTA file, optionally .gz)", r.display());
        }
    }
    if o.recruit_rounds == Some(0) {
        bail!("--recruit-rounds must be at least 1");
    }
    if !(13..=crate::kmer::MAX_K).contains(&o.recruit_k) {
        bail!("--recruit-k must be between 13 and {}", crate::kmer::MAX_K);
    }
    if o.read_set == ReadSet::Target && o.organelle == OrganelleChoice::Both {
        bail!(
            "--read-set target takes the long reads of one organelle; run mitochondrion and \
             plastid each on their own reads"
        );
    }
    if o.ovseed.is_some() {
        if o.read_set != ReadSet::WholeGenome {
            bail!("--ovseed requires --read-set whole-genome");
        }
        if long.iter().any(|path| crate::methylation::is_bam_path(path)) {
            bail!("--ovseed requires FASTQ or FASTA long reads");
        }
    }
    Ok(())
}

/// A partly covered read joins its target's bait only when its depth is at least this share of
/// the depth of the reads the target recruited. ZM4's ONT: the plastid seed is close, so the
/// mitochondrial reads holding plastid-derived (MTPT) stretches fitted the plastid better than
/// the distant mitochondrial seeds, and as the plastid's partly covered reads (976, 118 Mb) made
/// its bait 1.3 M k-mers for a 125 kb genome; those reads are at the mitochondrion's depth, a
/// twentieth of the plastid's. A read that reaches past its own target's bait is at its depth.
pub const PARTIAL_DEPTH_SHARE: f64 = 0.25;

/// k of the depth comparison: short enough for a read with 5-10% errors to keep many k-mers.
const DEPTH_K: usize = 17;

/// A target that recruited nothing has no depth to compare with; its partly covered reads are
/// compared with one another instead. Its own reads overlap one another (they hold a few kb of
/// one small genome), a NUMT read's nuclear flank is single-copy among them, so the reference is
/// this quantile of their depths, the organelle's reads. ZM4's ONT, 38 Gb: 481 ungated partly
/// covered mitochondrial reads as bait made 199,750 of the 400,000 reads of round 2 partly
/// covered (21 Gb, two hours of `find recruit`'s source candidates).
pub const SELF_DEPTH_QUANTILE: f64 = 0.9;

/// Reads go into `assemble correct` down to this depth (median count of their `DEPTH_K`-mers,
/// below read depth by the errors). Deeper, systematic errors recur in enough reads to pass the
/// solid count: ZM4's plastid at about 3,000x (400 Mb, the `--recruit-max-bases` cap) had a
/// solid peak of 17 at k 25 against 1,074 at 1,000x, took 2.4 hours to correct, and as bait
/// held 370,000 k-mers for a 125 kb genome.
pub const CORRECT_MAX_DEPTH: f64 = 300.0;

/// Target depth cap before self-correction for high-error (PacBio CLR) reads.
pub const HIGH_ERROR_CORRECT_MAX_DEPTH: f64 = 280.0;

fn read_seqs(path: &Path) -> Result<Vec<Vec<u8>>> {
    let mut out = Vec::new();
    let meta = fs::metadata(path).with_context(|| format!("cannot access {}", path.display()))?;
    anyhow::ensure!(meta.is_file(), "not a regular file: {}", path.display());
    if meta.len() == 0 { return Ok(out); }
    let mut reader = needletail::parse_fastx_file(path)
        .with_context(|| format!("cannot read {}", path.display()))?;
    while let Some(record) = reader.next() {
        out.push(record.with_context(|| format!("malformed record in {}", path.display()))?.seq().into_owned());
    }
    Ok(out)
}

/// An eighth of the canonical `DEPTH_K`-mers of `seq`, chosen by hash (the same in every read).
fn depth_kmers(seq: &[u8]) -> impl Iterator<Item = u64> + '_ {
    CanonicalKmers::new(seq, DEPTH_K)
        .map(|(_, kmer)| kmer)
        .filter(|kmer| kmer.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 61 == 0)
}

/// Per read, the median count of its `depth_kmers` among all of `seqs` (`None` for a read too
/// short to hold one).
fn read_depths(seqs: &[&[u8]]) -> Vec<Option<u32>> {
    use rayon::prelude::*;
    let mut counts: rustc_hash::FxHashMap<u64, u32> = Default::default();
    for seq in seqs {
        for kmer in depth_kmers(seq) {
            *counts.entry(kmer).or_insert(0) += 1;
        }
    }
    seqs.par_iter()
        .map(|seq| {
            let mut c: Vec<u32> = depth_kmers(seq).map(|kmer| counts[&kmer]).collect();
            if c.is_empty() {
                return None;
            }
            let mid = c.len() / 2;
            Some(*c.select_nth_unstable(mid).1)
        })
        .collect()
}

/// Noise floor `thr` for high-error `depth_kmers` counts: `round(0.25 * q25(p95 >= 3)).max(3)`
/// so pure-noise reads (`p95 < 3`) and a high-copy majority repeat cannot blind 1x organelle reads.
fn noisy_kmer_threshold(seqs: &[&[u8]], counts: &rustc_hash::FxHashMap<u64, u32>) -> u32 {
    use rayon::prelude::*;
    let mut p95s: Vec<u32> = seqs
        .par_iter()
        .filter_map(|seq| {
            let mut all: Vec<u32> = depth_kmers(seq)
                .filter_map(|kmer| counts.get(&kmer).copied())
                .collect();
            if all.is_empty() {
                return None;
            }
            let idx = all.len() * 95 / 100;
            let p95 = *all.select_nth_unstable(idx).1;
            (p95 >= 3).then_some(p95)
        })
        .collect();
    if p95s.is_empty() {
        return 3;
    }
    let q10_idx = ((p95s.len() - 1) as f64 * 0.10) as usize;
    let q25_idx = ((p95s.len() - 1) as f64 * 0.25) as usize;
    let q75_idx = ((p95s.len() - 1) as f64 * 0.75) as usize;
    let q10 = *p95s.select_nth_unstable(q10_idx).1 as f64;
    let q25 = *p95s.select_nth_unstable(q25_idx).1 as f64;
    let q75 = *p95s.select_nth_unstable(q75_idx).1 as f64;
    let anchor = if q10 >= 5.0 && q75 > q10 * HIGH_ERROR_SEVERE_BIMODAL_P95_RATIO {
        q10
    } else {
        q25
    };
    ((0.25 * anchor).round() as u32).max(3)
}

/// Minimum dataset-level solid k-mer survival share used by `read_depths_noisy` (`cap_depth`)
/// so noisy or chimeric tails cannot inflate `1 / global_share`.
const MIN_GLOBAL_SOLID_SHARE: f64 = 0.10;

/// Per read, the raw median count of its `depth_kmers` above `noisy_kmer_threshold`, its fraction
/// of solid `depth_kmers` (`solid.len() / all.len()`), and its 95th-percentile raw count (`p95`).
fn read_depths_noisy_stats(seqs: &[&[u8]]) -> (Vec<Option<u32>>, Vec<f64>, Vec<Option<u32>>) {
    use rayon::prelude::*;
    let mut counts: rustc_hash::FxHashMap<u64, u32> = Default::default();
    for seq in seqs {
        for kmer in depth_kmers(seq) {
            *counts.entry(kmer).or_insert(0) += 1;
        }
    }
    let thr = noisy_kmer_threshold(seqs, &counts);
    let stats: Vec<(Option<u32>, f64, Option<u32>)> = seqs
        .par_iter()
        .map(|seq| {
            let mut all: Vec<u32> = depth_kmers(seq).map(|kmer| counts[&kmer]).collect();
            if all.is_empty() {
                return (None, 0.0, None);
            }
            let mut solid: Vec<u32> = all.iter().copied().filter(|&c| c >= thr).collect();
            if solid.is_empty() && thr == 3 {
                solid = all.iter().copied().filter(|&c| c >= 2).collect();
            }
            let p95_idx = all.len() * 95 / 100;
            let p95 = *all.select_nth_unstable(p95_idx).1;
            let min_solid = if all.len() >= 16 { 2 } else { 1 };
            if solid.len() < min_solid {
                return (None, 0.0, Some(p95));
            }
            let mid = solid.len() / 2;
            let median = *solid.select_nth_unstable(mid).1;
            let share = solid.len() as f64 / all.len() as f64;
            (Some(median), share, Some(p95))
        })
        .collect();
    let mut medians = Vec::with_capacity(stats.len());
    let mut shares = Vec::with_capacity(stats.len());
    let mut p95s = Vec::with_capacity(stats.len());
    for (m, sh, p95) in stats {
        medians.push(m);
        shares.push(sh);
        p95s.push(p95);
    }
    (medians, shares, p95s)
}

/// Dataset-level quantile of valid solid shares (from reads with `med.is_some()`).
fn share_quantile(meds: &[Option<u32>], shares: &[f64], quantile: f64) -> Option<f64> {
    let mut valid: Vec<f64> = meds
        .iter()
        .zip(shares.iter())
        .filter_map(|(m, &sh)| m.is_some().then_some(sh))
        .collect();
    if valid.is_empty() {
        return None;
    }
    let i = ((valid.len() - 1) as f64 * quantile) as usize;
    valid.select_nth_unstable_by(i, f64::total_cmp);
    Some(valid[i])
}

fn scale_noisy_depths(raw_medians: &[Option<u32>], shares: &[f64]) -> Vec<Option<u32>> {
    let global_share = share_quantile(raw_medians, shares, 0.75)
        .unwrap_or(MIN_GLOBAL_SOLID_SHARE)
        .max(MIN_GLOBAL_SOLID_SHARE);
    raw_medians
        .iter()
        .map(|m| m.map(|v| (v as f64 / global_share).round().min(u32::MAX as f64) as u32))
        .collect()
}

/// Per read, its depth for high-error reads (`cap_depth`): each read's raw `median(solid)`
/// divided by a single dataset-level `global_share` (p75 of solid k-mer shares, clamped `>= 0.10`),
/// preventing per-read `1 / share` blowup on partial or chimeric reads.
#[cfg(test)]
fn read_depths_noisy(seqs: &[&[u8]]) -> Vec<Option<u32>> {
    let (raw_medians, shares, _) = read_depths_noisy_stats(seqs);
    scale_noisy_depths(&raw_medians, &shares)
}

/// The `quantile` (0 to 1) of the known depths.
fn depth_quantile(depths: &[Option<u32>], quantile: f64) -> Option<f64> {
    let mut d: Vec<u32> = depths.iter().flatten().copied().collect();
    if d.is_empty() {
        return None;
    }
    let i = ((d.len() - 1) as f64 * quantile) as usize;
    Some(*d.select_nth_unstable(i).1 as f64)
}

/// Which of the `partial` reads are at the depth of the `recruited` ones: a read's depth is the
/// median count of its k-mers among both sets, and it is kept when that is at least
/// `PARTIAL_DEPTH_SHARE` of the recruited reads' median depth. Nothing recruited (a seed that
/// covers no read by 80%): of the `SELF_DEPTH_QUANTILE` of the partly covered reads' own depths.
pub fn at_target_depth(recruited: &[Vec<u8>], partial: &[&[u8]]) -> Vec<bool> {
    at_target_depth_with(recruited, partial, false)
}

/// Depth filter with optional high-error (`read_depths_noisy_stats`) estimation.
pub fn at_target_depth_with(recruited: &[Vec<u8>], partial: &[&[u8]], high_error: bool) -> Vec<bool> {
    at_target_depth_keep(
        recruited,
        partial,
        high_error,
        PARTIAL_DEPTH_SHARE,
        high_error.then_some(HIGH_ERROR_R1_PARTIAL_MAX_P95_FOLD),
    )
    .0
}

#[cfg(test)]
fn at_target_depth_share(
    recruited: &[Vec<u8>],
    partial: &[&[u8]],
    high_error: bool,
    min_share: f64,
    max_p95_fold: Option<f64>,
) -> Vec<bool> {
    at_target_depth_keep(recruited, partial, high_error, min_share, max_p95_fold).0
}

/// Returns `(keep, dropped_low_depth, dropped_high_p95)`.
fn at_target_depth_keep(
    recruited: &[Vec<u8>],
    partial: &[&[u8]],
    high_error: bool,
    min_share: f64,
    max_p95_fold: Option<f64>,
) -> (Vec<bool>, usize, usize) {
    let all: Vec<&[u8]> =
        recruited.iter().map(Vec::as_slice).chain(partial.iter().copied()).collect();
    if high_error {
        // Compare raw `median(solid)` directly (library error survival cancels), require at
        // least `PARTIAL_DEPTH_SHARE` of the reference solid fraction to reject chimeras, and cap
        // high-copy outlier `p95` repeats when `target_p95 >= 5`.
        let (meds, shares, p95s) = read_depths_noisy_stats(&all);
        let (own_m, their_m) = meds.split_at(recruited.len());
        let (own_s, their_s) = shares.split_at(recruited.len());
        let (own_p95, their_p95) = p95s.split_at(recruited.len());
        let (target, ref_share) = match depth_quantile(own_m, 0.5) {
            Some(t) => (t, share_quantile(own_m, own_s, 0.5)),
            None => match depth_quantile(their_m, SELF_DEPTH_QUANTILE) {
                Some(t) => (t, share_quantile(their_m, their_s, SELF_DEPTH_QUANTILE)),
                None => return (vec![true; partial.len()], 0, 0),
            },
        };
        let own_valid = own_p95.iter().flatten().count();
        let target_p95 = (own_valid >= HIGH_ERROR_OWN_P95_MIN_READS)
            .then(|| depth_quantile(own_p95, 0.5))
            .flatten();
        let (mut dropped_low, mut dropped_high) = (0usize, 0usize);
        let keep = their_m
            .iter()
            .zip(their_s.iter())
            .zip(their_p95.iter())
            .map(|((d, &sh), &p95)| {
                let low_ok = d.is_some_and(|d| d as f64 >= min_share * target)
                    && ref_share.is_none_or(|rs| sh >= PARTIAL_DEPTH_SHARE * rs);
                let high_ok = !target_p95.zip(max_p95_fold).is_some_and(|(tp, fold)| {
                    tp >= 5.0 && p95.is_some_and(|p| p as f64 > fold * tp)
                });
                if !low_ok {
                    dropped_low += 1;
                } else if !high_ok {
                    dropped_high += 1;
                }
                low_ok && high_ok
            })
            .collect();
        return (keep, dropped_low, dropped_high);
    }
    let depths = read_depths(&all);
    let (own, theirs) = depths.split_at(recruited.len());
    let target = depth_quantile(own, 0.5).or_else(|| depth_quantile(theirs, SELF_DEPTH_QUANTILE));
    let Some(target) = target else {
        return (vec![true; partial.len()], 0, 0);
    };
    let mut dropped_low = 0usize;
    let keep = theirs
        .iter()
        .map(|d| {
            let ok = d.is_some_and(|d| d as f64 >= min_share * target);
            if !ok {
                dropped_low += 1;
            }
            ok
        })
        .collect();
    (keep, dropped_low, 0)
}

/// Filter partly covered reads assigned to target `t` against competing organelles that are >2x
/// deeper after normalizing each target's k-mer counts by `1 / sampling_fraction`.
///
/// When `plastid` is capped by `--recruit-max-bases` (e.g. `sampling_fraction = 0.216` on
/// Nipponbare ONT), raw counts in `plastid.fastq` understate true plastid depth nearly fivefold,
/// while noisy pure-plastid reads with an error cluster can fall just under `min_cover` on the
/// plastid seed and match a mitochondrial MTPT block (`Call::NumtCandidate(mitochondrion)`).
/// Conversely, a genuine mitochondrial read crossing an MTPT boundary (`2.5 kb mt_own + 6 kb MTPT`)
/// also has its whole-read median k-mer inside the MTPT at plastid depth, so a whole-read median
/// comparison alone would discard real crossing reads.
///
/// A read whose normalized median depth in a deeper target `u` exceeds `2 * max(med_t, ref_t)` is
/// therefore kept iff it carries a gap-bridged `>= min_own_block` span of `depth_kmers` (`>= 8`
/// sampled k-mers) that stand at target `t`'s own depth (`>= PARTIAL_DEPTH_SHARE * ref_t`) and
/// are NOT shared with any >2x deeper target `u` (`norm_u < PARTIAL_DEPTH_SHARE * ref_t` and
/// `2 * norm_u < norm_t`). Pure donor leaks have zero target-unique blocks; genuine crossing reads
/// carry their target-unique flank and are preserved.
pub fn filter_cross_organelle_partials(
    recruited: &[Vec<Vec<u8>>],
    sampling_fractions: &[f64],
    partial: &[(&[u8], usize)],
    min_own_block: usize,
) -> Vec<bool> {
    filter_cross_organelle_partials_with(recruited, sampling_fractions, partial, min_own_block, false)
}

/// Cross-organelle partial filter with optional high-error noise thresholding (`noisy_kmer_threshold`).
pub fn filter_cross_organelle_partials_with(
    recruited: &[Vec<Vec<u8>>],
    sampling_fractions: &[f64],
    partial: &[(&[u8], usize)],
    min_own_block: usize,
    high_error: bool,
) -> Vec<bool> {
    use rayon::prelude::*;
    let n = recruited.len();
    if n <= 1 || partial.is_empty() {
        return vec![true; partial.len()];
    }
    let scales: Vec<f64> = (0..n)
        .map(|t| {
            let f = sampling_fractions.get(t).copied().unwrap_or(1.0).clamp(1e-6, 1.0);
            1.0 / f
        })
        .collect();
    let mut counts: Vec<rustc_hash::FxHashMap<u64, u32>> = vec![Default::default(); n];
    let mut ref_depth: Vec<Option<f64>> = vec![None; n];
    let mut thrs: Vec<u32> = vec![2; n];

    // 1. Build clean count maps from recruited reads for every target that recruited reads.
    for t in 0..n {
        if recruited[t].is_empty() {
            continue;
        }
        for seq in &recruited[t] {
            for km in depth_kmers(seq) {
                *counts[t].entry(km).or_insert(0) += 1;
            }
        }
        let thr = if high_error {
            let refs: Vec<&[u8]> = recruited[t].iter().map(Vec::as_slice).collect();
            noisy_kmer_threshold(&refs, &counts[t])
        } else {
            2
        };
        thrs[t] = thr;
        let own_meds: Vec<Option<u32>> = recruited[t]
            .par_iter()
            .map(|seq| {
                let mut c: Vec<u32> = depth_kmers(seq)
                    .filter_map(|km| counts[t].get(&km).copied().filter(|&v| v >= thr))
                    .collect();
                if c.is_empty() && high_error && thr == 3 {
                    c = depth_kmers(seq)
                        .filter_map(|km| counts[t].get(&km).copied().filter(|&v| v >= 2))
                        .collect();
                }
                if c.is_empty() {
                    return None;
                }
                let mid = c.len() / 2;
                Some(*c.select_nth_unstable(mid).1)
            })
            .collect();
        ref_depth[t] = depth_quantile(&own_meds, 0.5).map(|d| d * scales[t]);
    }

    // 2. Fallback for a target that recruited 0 full reads in round 1 (distant multi-species seed):
    // count its partial candidates over k-mers absent from already-recruited competing organelles.
    for t in 0..n {
        if !recruited[t].is_empty() {
            continue;
        }
        let mine: Vec<&[u8]> = partial
            .iter()
            .filter_map(|&(seq, u)| (u == t).then_some(seq))
            .collect();
        if mine.is_empty() {
            continue;
        }
        for seq in &mine {
            for km in depth_kmers(seq) {
                let in_other = (0..n).any(|u| {
                    u != t
                        && !recruited[u].is_empty()
                        && counts[u].get(&km).copied().unwrap_or(0) >= thrs[u]
                });
                if !in_other {
                    *counts[t].entry(km).or_insert(0) += 1;
                }
            }
        }
        let thr = if high_error {
            noisy_kmer_threshold(&mine, &counts[t])
        } else {
            2
        };
        thrs[t] = thr;
        let meds: Vec<Option<u32>> = mine
            .par_iter()
            .map(|seq| {
                let mut c: Vec<u32> = depth_kmers(seq)
                    .filter_map(|km| counts[t].get(&km).copied().filter(|&v| v >= thr))
                    .collect();
                if c.is_empty() && high_error && thr == 3 {
                    c = depth_kmers(seq)
                        .filter_map(|km| counts[t].get(&km).copied().filter(|&v| v >= 2))
                        .collect();
                }
                if c.is_empty() {
                    return None;
                }
                let mid = c.len() / 2;
                Some(*c.select_nth_unstable(mid).1)
            })
            .collect();
        ref_depth[t] = depth_quantile(&meds, SELF_DEPTH_QUANTILE).filter(|&d| d > 0.0);
    }

    let gap_limit = (min_own_block / 3).max(400);
    partial
        .par_iter()
        .map(|&(seq, t)| {
            if t >= n {
                return false;
            }
            let Some(rt) = ref_depth[t].filter(|&d| d > 0.0) else {
                return true;
            };
            let solid_med = |u: usize, min_hits: usize| -> Option<f64> {
                let thr_u = thrs[u];
                let mut c: Vec<u32> = depth_kmers(seq)
                    .filter_map(|km| counts[u].get(&km).copied().filter(|&v| v >= thr_u))
                    .collect();
                if c.len() < min_hits {
                    return None;
                }
                let mid = c.len() / 2;
                Some(*c.select_nth_unstable(mid).1 as f64 * scales[u])
            };
            let med_t = solid_med(t, 4).unwrap_or(0.0);
            let dominated = (0..n).any(|u| {
                u != t
                    && ref_depth[u].is_some_and(|ru| ru > 2.0 * rt)
                    && solid_med(u, 8).is_some_and(|mu| mu > 2.0 * med_t.max(rt))
            });
            if !dominated {
                return true;
            }
            // Rescue genuine crossing reads that carry a >= min_own_block target-unique flank.
            let thr_t = thrs[t];
            let (mut start, mut last_end, mut hits) = (0usize, 0usize, 0usize);
            for (pos, km) in CanonicalKmers::new(seq, DEPTH_K) {
                if km.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 61 != 0 {
                    continue;
                }
                let raw_t = counts[t].get(&km).copied().unwrap_or(0);
                let nt = raw_t as f64 * scales[t];
                let donor_shared = (0..n).any(|u| {
                    u != t
                        && ref_depth[u].is_some_and(|ru| ru > 2.0 * rt)
                        && {
                            let nu = counts[u].get(&km).copied().unwrap_or(0) as f64 * scales[u];
                            nu > 2.0 * rt && nu > 2.0 * nt
                        }
                });
                if donor_shared {
                    // Donor-shared stretches break target-unique runs so scattered SNPs inside a
                    // diverged MTPT cannot chain across conserved donor sequence (e.g. NUMT+MTPT).
                    hits = 0;
                    continue;
                }
                let own_only = raw_t >= thr_t
                    && nt >= PARTIAL_DEPTH_SHARE * rt
                    && (0..n).all(|u| {
                        if u == t || !ref_depth[u].is_some_and(|ru| ru > 2.0 * rt) {
                            return true;
                        }
                        let nu = counts[u].get(&km).copied().unwrap_or(0) as f64 * scales[u];
                        nu < PARTIAL_DEPTH_SHARE * rt && nu * 2.0 < nt
                    });
                if !own_only {
                    continue;
                }
                if hits == 0 || pos > last_end + gap_limit {
                    start = pos;
                    hits = 1;
                } else {
                    hits += 1;
                }
                last_end = pos + DEPTH_K;
                if last_end - start >= min_own_block && hits >= 8 {
                    return true;
                }
            }
            false
        })
        .collect()
}

/// Short tandem repeats masked out of corrected reads used as bait: a run of at least this many
/// bases of period 1 to `TANDEM_MAX_PERIOD`. Microsatellites occur all over the nuclear genome,
/// so their k-mers in a bait recruit nuclear reads that are mostly microsatellite: ZM4's ONT at
/// 12 Gb recruited two such reads into the mitochondrion's 81 in round 2, and after hybrid
/// correction their (GA)n set the depth of the automatic k (23,504 at k 1001), which left the
/// graph without a segment. The run is one recruitment k-mer (`RECRUIT_K`): correction leaves
/// errors in a long microsatellite, which cut it into runs of 20 to 30 bases, and each of those
/// still held a k-mer of pure repeat.
pub const TANDEM_MIN_RUN: usize = RECRUIT_K;
const TANDEM_MAX_PERIOD: usize = 6;

/// Where `seq` repeats itself at a period of 1 to `TANDEM_MAX_PERIOD` for `TANDEM_MIN_RUN` bases or
/// more, as N.
fn mask_tandem_with_period(seq: &mut [u8], max_period: usize) -> usize {
    let mut mask = vec![false; seq.len()];
    for p in 1..=max_period {
        let mut start = 0;
        for i in 0..=seq.len().saturating_sub(p) {
            let same = i + p < seq.len()
                && seq[i].eq_ignore_ascii_case(&seq[i + p])
                && seq[i] != b'N'
                && seq[i] != b'n';
            if !same {
                // seq[start..i + p] repeats at period p
                if i + p - start >= TANDEM_MIN_RUN && i > start {
                    mask[start..i + p].iter_mut().for_each(|m| *m = true);
                }
                start = i + 1;
            }
        }
    }
    let mut n = 0;
    for (b, m) in seq.iter_mut().zip(mask) {
        if m && *b != b'N' && *b != b'n' {
            *b = b'N';
            n += 1;
        }
    }
    n
}

/// Where `seq` repeats itself at a period of 1 to `TANDEM_MAX_PERIOD` for `TANDEM_MIN_RUN` bases or
/// more, as N.
pub fn mask_tandem(seq: &mut [u8]) -> usize {
    mask_tandem_with_period(seq, TANDEM_MAX_PERIOD)
}

/// Mask short tandem repeats (`1..=12` bp, e.g. 7 bp plant telomeres), imperfect homopolymer
/// windows (`>= 80%` single base across 40 bp windows, step 10), and intra-read `21-mer` repeats
/// occurring `>= 3` times within the read. Returns `(masked_bases, keep_record)`.
fn mask_tandem_high_error(seq: &mut [u8]) -> (usize, bool) {
    let mut masked = mask_tandem_with_period(seq, 12);
    if seq.len() >= 20 {
        let mut mask = vec![false; seq.len()];
        let mut pos = 0usize;
        loop {
            let end = (pos + 40).min(seq.len());
            let mut counts = [0usize; 4];
            let mut valid = 0usize;
            for &b in &seq[pos..end] {
                match b {
                    b'A' | b'a' => { counts[0] += 1; valid += 1; }
                    b'C' | b'c' => { counts[1] += 1; valid += 1; }
                    b'G' | b'g' => { counts[2] += 1; valid += 1; }
                    b'T' | b't' => { counts[3] += 1; valid += 1; }
                    _ => {}
                }
            }
            let max_base = counts.into_iter().max().unwrap_or(0);
            if valid >= 20 && max_base * 100 >= 80 * valid {
                mask[pos..end].fill(true);
            }
            if end == seq.len() {
                break;
            }
            pos += 10;
        }
        for (b, m) in seq.iter_mut().zip(mask) {
            if m && *b != b'N' && *b != b'n' {
                *b = b'N';
                masked += 1;
            }
        }
    }
    let mut kcounts: rustc_hash::FxHashMap<u64, u32> = Default::default();
    for (_, km) in CanonicalKmers::new(seq, RECRUIT_K) {
        *kcounts.entry(km).or_insert(0) += 1;
    }
    let mut diff = vec![0i32; seq.len() + 1];
    for (pos, km) in CanonicalKmers::new(seq, RECRUIT_K) {
        if kcounts.get(&km).copied().unwrap_or(0) >= 3 {
            diff[pos] += 1;
            diff[pos + RECRUIT_K] -= 1;
        }
    }
    let mut cov = 0i32;
    for i in 0..seq.len() {
        cov += diff[i];
        if cov > 0 && seq[i] != b'N' && seq[i] != b'n' {
            seq[i] = b'N';
            masked += 1;
        }
    }
    let (unmasked_bases, longest_unmasked) = unmasked_stats(seq);
    let mut seen = rustc_hash::FxHashSet::default();
    let mut total_valid = 0usize;
    for (_, km) in CanonicalKmers::new(seq, RECRUIT_K) {
        total_valid += 1;
        seen.insert(km);
    }
    let distinctness = if total_valid == 0 {
        0.0
    } else {
        seen.len() as f64 / total_valid as f64
    };
    let keep = longest_unmasked >= 300 && unmasked_bases >= 300 && total_valid > 0 && distinctness >= 0.50;
    if !keep {
        masked += unmasked_bases;
    }
    (masked, keep)
}

/// `src` (FASTA or FASTQ) to the FASTA `dst` with its short tandem repeats masked
/// (`mask_tandem`); the bases masked.
fn mask_tandem_fasta(src: &Path, dst: &Path) -> Result<u64> {
    let mut w = BufWriter::new(fs::File::create(dst)?);
    let mut masked = 0u64;
    if src.is_file() && fs::metadata(src)?.len() > 0 {
        let mut reader = needletail::parse_fastx_file(src)
            .with_context(|| format!("cannot read {}", src.display()))?;
        while let Some(record) = reader.next() {
            let record = record.with_context(|| format!("malformed record in {}", src.display()))?;
            let mut seq = record.seq().into_owned();
            masked += mask_tandem(&mut seq) as u64;
            w.write_all(b">")?;
            w.write_all(record.id())?;
            w.write_all(b"
")?;
            w.write_all(&seq)?;
            w.write_all(b"
")?;
        }
    }
    w.flush()?;
    Ok(masked)
}

fn unmasked_stats(seq: &[u8]) -> (usize, usize) {
    let mut unmasked_bases = 0usize;
    let mut longest_unmasked = 0usize;
    let mut cur_run = 0usize;
    for &b in seq.iter() {
        if matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't') {
            unmasked_bases += 1;
            cur_run += 1;
            longest_unmasked = longest_unmasked.max(cur_run);
        } else {
            cur_run = 0;
        }
    }
    (unmasked_bases, longest_unmasked)
}

/// High-error variant of `mask_tandem_fasta`: Pass 1 masks per-read nuclear satellites, telomeres,
/// low-complexity homopolymers, and >=3x intra-read repeats (`mask_tandem_high_error`); Pass 2 counts
/// canonical 21-mers across surviving reads via a Bloom pre-filter and masks inter-read high-copy
/// nuclear repeats (> max(3.5 * ref_depth, 200)) when safe guards hold. Returns `(masked_bases, any_kept)`.
fn mask_tandem_high_error_fasta(src: &Path, dst: &Path) -> Result<(u64, bool)> {
    let mut w = BufWriter::new(fs::File::create(dst)?);
    let mut masked = 0u64;
    let mut surviving: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let mut pass1_dropped = 0usize;
    if src.is_file() && fs::metadata(src)?.len() > 0 {
        let mut reader = needletail::parse_fastx_file(src)
            .with_context(|| format!("cannot read {}", src.display()))?;
        while let Some(record) = reader.next() {
            let record = record.with_context(|| format!("malformed record in {}", src.display()))?;
            let mut seq = record.seq().into_owned();
            let (m, keep) = mask_tandem_high_error(&mut seq);
            masked += m as u64;
            if keep {
                surviving.push((record.id().to_vec(), seq));
            } else {
                pass1_dropped += 1;
            }
        }
    }
    if surviving.is_empty() {
        w.flush()?;
        return Ok((masked, false));
    }
    let mut bloom = crate::correct::Bloom::new(29);
    let mut counts: rustc_hash::FxHashMap<u64, u32> = Default::default();
    for (_, seq) in &surviving {
        for (_, km) in CanonicalKmers::new(seq, RECRUIT_K) {
            if bloom.insert(km) {
                counts.entry(km).or_insert(0);
            }
        }
    }
    drop(bloom);
    for (_, seq) in &surviving {
        for (_, km) in CanonicalKmers::new(seq, RECRUIT_K) {
            if let Some(c) = counts.get_mut(&km) {
                *c = c.saturating_add(1);
            }
        }
    }
    let mut hist = vec![0u64; 4098];
    for &c in counts.values() {
        hist[(c as usize).min(4097)] += 1;
    }
    let valley = crate::correct::valley_and_peak_hist(&hist).0;
    let min_solid = valley.max(10);
    let mut solid_counts: Vec<u32> = counts.values().copied().filter(|&c| c >= min_solid).collect();
    let pass2 = if solid_counts.len() >= 10_000 {
        let mid = solid_counts.len() / 2;
        let ref_depth = *solid_counts.select_nth_unstable(mid).1 as f64;
        let ceil = (ref_depth * HIGH_ERROR_BAIT_MAX_COPY_FOLD).max(HIGH_ERROR_BAIT_MIN_HIGH_COPY);
        let under_ceil = solid_counts.iter().filter(|&&c| (c as f64) <= ceil).count();
        if under_ceil * 2 >= solid_counts.len() {
            let high_copy_kmers = counts.values().filter(|&&c| (c as f64) > ceil).count();
            Some((ref_depth, ceil, high_copy_kmers))
        } else {
            None
        }
    } else {
        None
    };

    let mut kept = 0u64;
    let mut pass2_masked_reads = 0usize;
    let mut pass2_masked_bases = 0u64;
    let mut pass2_dropped_reads = 0usize;
    for (id, mut seq) in surviving {
        let mut keep = true;
        if let Some((_, ceil, high_copy_kmers)) = pass2 {
            if high_copy_kmers > 0 {
                let mut diff = vec![0i32; seq.len() + 1];
                for (pos, km) in CanonicalKmers::new(&seq, RECRUIT_K) {
                    if counts.get(&km).is_some_and(|&c| (c as f64) > ceil) {
                        diff[pos] += 1;
                        diff[pos + RECRUIT_K] -= 1;
                    }
                }
                let mut cov = 0i32;
                let mut read_masked = 0usize;
                for i in 0..seq.len() {
                    cov += diff[i];
                    if cov > 0 && seq[i] != b'N' && seq[i] != b'n' {
                        seq[i] = b'N';
                        read_masked += 1;
                    }
                }
                if read_masked > 0 {
                    pass2_masked_reads += 1;
                    pass2_masked_bases += read_masked as u64;
                    masked += read_masked as u64;
                }
                let (unmasked_bases, longest_unmasked) = unmasked_stats(&seq);
                if longest_unmasked < 300 || unmasked_bases < 300 {
                    masked += unmasked_bases as u64;
                    pass2_dropped_reads += 1;
                    keep = false;
                }
            }
        }
        if keep {
            w.write_all(b">")?;
            w.write_all(&id)?;
            w.write_all(b"
")?;
            w.write_all(&seq)?;
            w.write_all(b"
")?;
            kept += 1;
        }
    }
    w.flush()?;
    if let Some((ref_depth, ceil, high_copy_kmers)) = pass2 {
        log(&format!(
            "high-copy bait mask ({}): valley={valley}, solid_21mers={}, ref_depth={ref_depth:.1},              ceil={ceil:.1}, high_copy_21mers={high_copy_kmers}, masked {pass2_masked_bases} bases across              {pass2_masked_reads} reads, dropped {pass2_dropped_reads} short remnants (pass1_dropped={pass1_dropped})",
            src.display(),
            solid_counts.len()
        ));
    }
    Ok((masked, kept > 0))
}

/// A number in [0, 1) for a read name and a salt, uniform over the names of real runs: FNV-1a over
/// the name, then the splitmix64 finaliser. Samples the reads a share is kept of (`cap_depth`,
/// the partial reads' cap). `recruit::unit_hash` does not do this for Nanopore names
/// (`SRR25241091.96/1 <uuid> length=37207`): over the 32,383 reads of Nipponbare ONT's plastid
/// its values lay in [0, 0.3), so keeping a share of 0.16 kept 75% of the reads, the plastid
/// went into correction at 2,240x and its graph came out empty.
fn read_share(id: &[u8], salt: u64) -> f64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in id {
        h = (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3);
    }
    let mut z = h ^ salt.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    (z >> 11) as f64 / (1u64 << 53) as f64
}

/// `reads` down to `CORRECT_MAX_DEPTH`: when their median depth (see `read_depths`) is above it,
/// the reads whose id hashes below the share are written to `out` and it is returned in their
/// place. Also the record of it: depth, kept share, reads and bases kept.
fn write_fastx_record(
    w: &mut BufWriter<fs::File>,
    id: &[u8],
    seq: &[u8],
    qual: Option<&[u8]>,
) -> Result<()> {
    if let Some(q) = qual.filter(|q| q.len() == seq.len()) {
        w.write_all(b"@")?;
        w.write_all(id)?;
        w.write_all(b"\n")?;
        w.write_all(seq)?;
        w.write_all(b"\n+\n")?;
        w.write_all(q)?;
        w.write_all(b"\n")?;
    } else {
        w.write_all(b">")?;
        w.write_all(id)?;
        w.write_all(b"\n")?;
        w.write_all(seq)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

fn cap_depth(reads: &[PathBuf], out: &Path, salt: u64, high_error: bool) -> Result<(Vec<PathBuf>, Value)> {
    let mut records: Vec<(Vec<u8>, Vec<u8>, Option<Vec<u8>>)> = Vec::new();
    for path in reads {
        if !path.is_file() || fs::metadata(path)?.len() == 0 {
            continue;
        }
        crate::recruit::for_each_rec(path, |rec| {
            records.push((rec.id, rec.seq, rec.qual));
        })?;
    }
    let seqs = records.iter().map(|r| r.1.as_slice()).collect::<Vec<_>>();
    if high_error {
        return cap_depth_high_error(reads, &records, &seqs, out, salt);
    }
    let depths = read_depths(&seqs);
    let cap = CORRECT_MAX_DEPTH;
    let depth = depth_quantile(&depths, 0.5);
    let Some(d) = depth.filter(|&d| d > cap) else {
        let total_bases: u64 = seqs.iter().map(|s| s.len() as u64).sum();
        return Ok((
            reads.to_vec(),
            json!({"depth": depth, "kept_fraction": 1.0, "bases": total_bases}),
        ));
    };
    let fraction = cap / d;
    // `run ont --read-set target` caps before anything else has made the correction folder
    if let Some(dir) = out.parent() {
        fs::create_dir_all(dir)?;
    }
    let mut w = BufWriter::new(fs::File::create(out)?);
    let (mut n, mut b) = (0u64, 0u64);
    for (id, seq, qual) in records.iter().filter(|r| read_share(&r.0, salt) < fraction) {
        write_fastx_record(&mut w, id, seq, qual.as_deref())?;
        n += 1;
        b += seq.len() as u64;
    }
    w.flush()?;
    log(&format!(
        "reads for {} at depth {d:.0}: correcting {n} of {} ({:.1} Mb), down to depth {cap:.0}",
        out.display(),
        records.len(),
        b as f64 / 1e6
    ));
    Ok((
        vec![out.to_path_buf()],
        json!({"depth": d, "kept_fraction": fraction, "kept_reads": n, "kept_bases": b,
               "reads": path_str(out)}),
    ))
}

/// Bimodal-safe depth capping for high-error reads: drops extreme high-copy `p95` repeat
/// outliers first, then applies one uniform `cap / depth` fraction across surviving reads so
/// `1x:2x` plastid IR copy ratios stay intact.
fn cap_depth_high_error(
    reads: &[PathBuf],
    records: &[(Vec<u8>, Vec<u8>, Option<Vec<u8>>)],
    seqs: &[&[u8]],
    out: &Path,
    salt: u64,
) -> Result<(Vec<PathBuf>, Value)> {
    let (raw_medians, shares, p95s) = read_depths_noisy_stats(seqs);
    let depths = scale_noisy_depths(&raw_medians, &shares);
    let valid_p95s: Vec<Option<u32>> = raw_medians
        .iter()
        .zip(p95s.iter())
        .map(|(m, &p)| m.and(p))
        .collect();
    let p95_q10_valid = depth_quantile(&valid_p95s, 0.10);
    let p95_q25 = depth_quantile(&p95s, 0.25);
    let p95_q50 = depth_quantile(&p95s, 0.50);
    let p95_q75 = depth_quantile(&p95s, 0.75);
    let bimodal_anchor = p95_q25
        .zip(p95_q75)
        .and_then(|(lo, hi)| (lo >= 5.0 && hi > lo * HIGH_ERROR_BIMODAL_P95_RATIO).then_some(lo))
        .or_else(|| {
            p95_q10_valid.zip(p95_q75).and_then(|(lo, hi)| {
                (lo >= 5.0 && hi > lo * HIGH_ERROR_SEVERE_BIMODAL_P95_RATIO).then_some(lo)
            })
        });
    let p95_bimodal = bimodal_anchor.is_some();
    let drop_p95_ceiling = if let Some(anchor) = bimodal_anchor {
        let low_p95: Vec<Option<u32>> = p95s
            .iter()
            .map(|&p| p.filter(|&v| (v as f64) <= 2.0 * anchor))
            .collect();
        let low_p95_med = depth_quantile(&low_p95, 0.50).unwrap_or(anchor);
        Some(low_p95_med * HIGH_ERROR_BIMODAL_DROP_P95_FOLD)
    } else if let Some(med) = p95_q50.filter(|&m| m >= 5.0) {
        Some(med * HIGH_ERROR_UNIMODAL_DROP_P95_FOLD)
    } else {
        None
    };
    let mut keep_mask: Vec<bool> = p95s
        .iter()
        .map(|&p| drop_p95_ceiling.is_none_or(|ceil| p.is_none_or(|v| (v as f64) <= ceil)))
        .collect();
    let kept_count = keep_mask.iter().filter(|&&k| k).count();
    let mut dropped_high_copy = seqs.len().saturating_sub(kept_count);
    if kept_count * 10 < seqs.len() {
        keep_mask.fill(true);
        dropped_high_copy = 0;
    }
    let surviving_depths: Vec<Option<u32>> = depths
        .iter()
        .zip(keep_mask.iter())
        .filter_map(|(&d, &keep)| keep.then_some(d))
        .collect();
    let cap = HIGH_ERROR_CORRECT_MAX_DEPTH;
    let depth = depth_quantile(&surviving_depths, 0.5);
    if dropped_high_copy == 0 && depth.is_none_or(|d| d <= cap) {
        let total_bases: u64 = seqs.iter().map(|s| s.len() as u64).sum();
        return Ok((
            reads.to_vec(),
            json!({
                "depth": depth,
                "kept_fraction": 1.0,
                "bases": total_bases,
                "dropped_high_copy": 0,
            }),
        ));
    }
    let fraction = depth.map_or(1.0, |d| if d > cap { cap / d } else { 1.0 });
    if let Some(dir) = out.parent() {
        fs::create_dir_all(dir)?;
    }
    let mut w = BufWriter::new(fs::File::create(out)?);
    let (mut n, mut b) = (0u64, 0u64);
    for ((id, seq, qual), &keep) in records.iter().zip(keep_mask.iter()) {
        if !keep {
            continue;
        }
        if fraction < 1.0 && read_share(id, salt) >= fraction {
            continue;
        }
        write_fastx_record(&mut w, id, seq, qual.as_deref())?;
        n += 1;
        b += seq.len() as u64;
    }
    w.flush()?;
    if dropped_high_copy > 0 {
        log(&format!(
            "reads for {}: dropped {dropped_high_copy} of {} high-copy outlier reads (p95 ceiling {:.1}, {})",
            out.display(),
            records.len(),
            drop_p95_ceiling.unwrap_or(0.0),
            if p95_bimodal { "bimodal" } else { "unimodal" }
        ));
    }
    if let Some(d) = depth.filter(|&d| d > cap) {
        log(&format!(
            "reads for {} at depth {d:.0}: correcting {n} of {} ({:.1} Mb), down to depth {cap:.0}",
            out.display(),
            records.len(),
            b as f64 / 1e6
        ));
    } else {
        log(&format!(
            "reads for {} at depth {:.0}: correcting {n} of {} ({:.1} Mb) after high-copy filtering",
            out.display(),
            depth.unwrap_or(0.0),
            records.len(),
            b as f64 / 1e6
        ));
    }
    Ok((
        vec![out.to_path_buf()],
        json!({
            "depth": depth,
            "kept_fraction": fraction,
            "kept_reads": n,
            "kept_bases": b,
            "reads": path_str(out),
            "dropped_high_copy": dropped_high_copy,
        }),
    ))
}

/// `find recruit --preset ont`'s classification: a read is the target's when the bait covers
/// 80% of it, partly covered (a NUMT candidate) when it holds a 2 kb block of the bait.
fn ont_params() -> ClassifyParams {
    ClassifyParams {
        min_cover: 0.8,
        min_hit_frac: 0.05,
        numt_min_block: 2000,
        block_gap: 200,
        min_distinct: 0.0,
    }
}

fn high_error_params() -> ClassifyParams {
    ClassifyParams {
        min_cover: HIGH_ERROR_MIN_COVER,
        min_hit_frac: HIGH_ERROR_MIN_HIT_FRAC,
        numt_min_block: HIGH_ERROR_PARTIAL_MIN_BLOCK,
        block_gap: HIGH_ERROR_BLOCK_GAP,
        min_distinct: 0.0,
    }
}

/// The partly covered reads of a recruitment pass (`numt_candidates.fastq`) by the target whose
/// bait they fit best, the bait rebuilt as the pass had it; at most about `max_bases` (0: all)
/// per target. A read that reaches past its target's bait is recruited only when the bait covers
/// 80% of it, so the reads past a bait's edge are a fifth of the depth there and fall below the
/// solid count of correction and of `--seed-reads`; with the partly covered ones the depth
/// stays for kilobases. NUMT reads are among them, at nuclear depth, so their flanks stay out of
/// the solid k-mers. Per target: (FASTA, reads, bases).
fn effective_partial_max_bases(
    max_bases: u64,
    recruited_bases: u64,
    high_error_later_round: bool,
) -> u64 {
    if !(high_error_later_round && recruited_bases > 0) {
        return max_bases;
    }
    let cap = (recruited_bases as f64 * HIGH_ERROR_R2_PARTIAL_MAX_SHARE)
        .round()
        .max(1.0) as u64;
    if max_bases > 0 { max_bases.min(cap) } else { cap }
}

#[allow(clippy::too_many_arguments)]
fn split_partial(
    dir: &Path,
    k: usize,
    seeds: &BTreeMap<String, Vec<PathBuf>>,
    seed_reads: &[(String, PathBuf)],
    max_bases: u64,
    salt: u64,
    high_error: bool,
    round: usize,
) -> Result<BTreeMap<String, (PathBuf, u64, u64)>> {
    let mut bait = BaitSet::new(k);
    bait.high_error = high_error;
    for (name, paths) in seeds {
        let t = bait.target(name)?;
        for p in paths {
            bait.add_seed_file(t, p)?;
        }
    }
    for (name, p) in seed_reads {
        let t = bait.target(name)?;
        bait.add_seed_reads(t, p, 3)?;
    }
    bait.prepare_lookup();
    let params = if high_error { high_error_params() } else { ont_params() };
    let path = dir.join("numt_candidates.fastq");
    let mut calls: Vec<(Vec<u8>, Vec<u8>, Option<Vec<u8>>, usize)> = Vec::new();
    let mut bases = vec![0u64; bait.targets.len()];
    let meta = fs::metadata(&path).with_context(|| format!("cannot access {}", path.display()))?;
    anyhow::ensure!(meta.is_file(), "not a regular file: {}", path.display());
    if meta.len() > 0 {
        let mut reader = needletail::parse_fastx_file(&path)
            .with_context(|| format!("cannot read {}", path.display()))?;
        while let Some(record) = reader.next() {
            let record =
                record.with_context(|| format!("malformed record in {}", path.display()))?;
            let seq = record.seq();
            if let (Call::NumtCandidate(t), _) = classify(&seq, &bait, &params) {
                calls.push((
                    record.id().to_vec(),
                    seq.into_owned(),
                    record.qual().map(|q| q.to_vec()),
                    t,
                ));
            }
        }
    }
    // only reads at the depth of what their target recruited (see `at_target_depth`)
    let high_error_later_round = high_error && round >= 2;
    let mut recruited_all: Vec<Vec<Vec<u8>>> = Vec::with_capacity(bait.targets.len());
    let mut recruited_bases: Vec<u64> = Vec::with_capacity(bait.targets.len());
    for (t, target) in bait.targets.iter().enumerate() {
        let recruited = read_seqs(&dir.join(format!("{}.fastq", target.name)))?;
        let rb: u64 = recruited.iter().map(|s| s.len() as u64).sum();
        recruited_bases.push(rb);
        let idx: Vec<usize> = (0..calls.len()).filter(|&i| calls[i].3 == t).collect();
        let min_share = if high_error_later_round && !recruited.is_empty() {
            HIGH_ERROR_R2_PARTIAL_DEPTH_SHARE
        } else {
            PARTIAL_DEPTH_SHARE
        };
        let max_p95_fold = high_error.then_some(if high_error_later_round {
            HIGH_ERROR_R2_PARTIAL_MAX_P95_FOLD
        } else {
            HIGH_ERROR_R1_PARTIAL_MAX_P95_FOLD
        });
        let (keep, dropped_low, dropped_high) = at_target_depth_keep(
            &recruited,
            &idx.iter().map(|&i| calls[i].1.as_slice()).collect::<Vec<_>>(),
            high_error,
            min_share,
            max_p95_fold,
        );
        if dropped_low > 0 {
            log(&format!(
                "{dropped_low} of {} partly covered {} reads are below {:.0}% of its recruited \
                 reads' depth (another organelle's or nuclear) and are left out",
                idx.len(),
                target.name,
                min_share * 100.0
            ));
        }
        if dropped_high > 0 {
            log(&format!(
                "{dropped_high} of {} partly covered {} reads exceed the high-copy p95 ceiling \
                 ({:.1}x) and are left out",
                idx.len(),
                target.name,
                max_p95_fold.unwrap_or(0.0)
            ));
        }
        for (&i, k) in idx.iter().zip(keep) {
            if !k {
                calls[i].3 = usize::MAX;
            }
        }
        recruited_all.push(recruited);
    }
    if bait.targets.len() > 1 {
        let report_path = dir.join("recruit.json");
        let report_json = report_path.is_file().then(|| read_json(&report_path)).transpose()?;
        let fractions: Vec<f64> = bait
            .targets
            .iter()
            .map(|target| {
                report_json
                    .as_ref()
                    .and_then(|r| target_output(r, &target.name).ok())
                    .and_then(|o| o["sampling_fraction"].as_f64())
                    .unwrap_or(1.0)
            })
            .collect();
        let active: Vec<usize> = (0..calls.len()).filter(|&i| calls[i].3 != usize::MAX).collect();
        let active_refs: Vec<(&[u8], usize)> = active
            .iter()
            .map(|&i| (calls[i].1.as_slice(), calls[i].3))
            .collect();
        let keep_cross = filter_cross_organelle_partials_with(
            &recruited_all,
            &fractions,
            &active_refs,
            params.numt_min_block,
            high_error,
        );
        let mut dropped_by_target = vec![0usize; bait.targets.len()];
        let mut before_by_target = vec![0usize; bait.targets.len()];
        for (&i, keep) in active.iter().zip(keep_cross) {
            let t = calls[i].3;
            before_by_target[t] += 1;
            if !keep {
                dropped_by_target[t] += 1;
                calls[i].3 = usize::MAX;
            }
        }
        for (t, target) in bait.targets.iter().enumerate() {
            if dropped_by_target[t] > 0 {
                log(&format!(
                    "{} of {} partly covered {} reads stand at another deeper organelle's \
                     normalized depth without a {} bp {}-unique flank and are left out",
                    dropped_by_target[t],
                    before_by_target[t],
                    target.name,
                    params.numt_min_block,
                    target.name
                ));
            }
        }
    }
    for c in &calls {
        if c.3 != usize::MAX {
            bases[c.3] += c.1.len() as u64;
        }
    }
    let mut out = BTreeMap::new();
    for (t, target) in bait.targets.iter().enumerate() {
        let target_max_bases = effective_partial_max_bases(
            max_bases,
            recruited_bases[t],
            high_error_later_round,
        );
        let fraction = if target_max_bases > 0 && bases[t] > target_max_bases {
            target_max_bases as f64 / bases[t] as f64
        } else {
            1.0
        };
        let fasta = dir.join(format!("{}.partial.fasta", target.name));
        let mut w = BufWriter::new(fs::File::create(&fasta)?);
        let (mut n, mut b) = (0u64, 0u64);
        for (id, seq, qual, _) in calls.iter().filter(|c| c.3 == t) {
            if fraction < 1.0 && read_share(id, salt) >= fraction {
                continue;
            }
            write_fastx_record(&mut w, id, seq, qual.as_deref())?;
            n += 1;
            b += seq.len() as u64;
        }
        w.flush()?;
        if n > 0 {
            out.insert(target.name.clone(), (fasta, n, b));
        }
    }
    Ok(out)
}

/// The output of `organelle` in a `recruit.json`.
fn target_output<'a>(report: &'a Value, organelle: &str) -> Result<&'a Value> {
    let index = report["targets"]
        .as_array()
        .into_iter()
        .flatten()
        .position(|t| t["name"] == organelle)
        .with_context(|| format!("recruit.json has no target {organelle}"))?;
    Ok(&report["outputs"][index])
}

/// Compare full recruited bases, not the cap-limited pool passed to correction. Like the
/// in-recruit guard, this applies only when the round's depth gate resolved a low single-copy
/// peak (`low_peak`), and only on exact anchor breadth from both rounds: a missing
/// `seed_anchor_kmers` (more reads than the depth sample) is no evidence against growth.
fn round_exceeds_anchor_support(previous: Option<&Value>, current: &Value, low_peak: bool) -> bool {
    if !low_peak {
        return false;
    }
    let Some(previous) = previous else { return false };
    let Some(old) = previous["recruited_bases"].as_u64() else { return false };
    let Some(new) = current["recruited_bases"].as_u64() else { return false };
    if !crate::recruit::excessive_recruit_growth(old, new) {
        return false;
    }
    let (Some(a), Some(b)) = (previous["seed_anchor_kmers"].as_u64(), current["seed_anchor_kmers"].as_u64()) else {
        return false;
    };
    !crate::recruit::anchor_growth_supports(old, new, a as usize, b as usize)
}

/// Whether a recruitment round is worth using after one that recruited `previous` bases.
pub fn round_grew(previous: Option<u64>, now: u64) -> bool {
    match previous {
        None => true,
        Some(p) => now > p && now as f64 >= p as f64 * (1.0 + ROUND_GROWTH),
    }
}

/// High-error `--extend-peak-fraction` by recruitment round: rounds `<= 3` (using R1/R2 bait)
/// retain tenth-of-peak k-mers so low-depth and unseeded intergenic organelle stretches expand;
/// rounds `>= 4` (using R3+ bait) tighten to `SEED_PEAK_FRACTION` (`0.25`) so low-count tails
/// cannot pull in dispersed nuclear repeats.
pub fn high_error_seed_peak_fraction(round: usize) -> f64 {
    if round < HIGH_ERROR_LATE_SEED_ROUND {
        HIGH_ERROR_EARLY_SEED_PEAK_FRACTION
    } else {
        crate::bait::SEED_PEAK_FRACTION
    }
}

/// Whether a high-error recruitment round is a nuclear-repeat runaway (`round >= 3`, capped at
/// `--recruit-max-bases`): either a `>= 250 Mb` pool surges `>= 2.5x` with `< 50%` kept bases, or
/// an already `>= 500 Mb` pool surges `>= 2.0x` with `< 60%` kept bases.
pub fn round_runaway(
    high_error: bool,
    round: usize,
    previous: Option<u64>,
    recruited_bases: u64,
    kept_bases: u64,
    at_cap: bool,
) -> bool {
    let Some(prev) = previous else { return false };
    if !(high_error && at_cap && round >= HIGH_ERROR_RUNAWAY_MIN_ROUND) {
        return false;
    }
    let severe_dilution = prev >= HIGH_ERROR_RUNAWAY_MIN_PREV_BASES
        && recruited_bases as f64 >= prev as f64 * HIGH_ERROR_RUNAWAY_GROWTH_FOLD
        && kept_bases.saturating_mul(2) < recruited_bases;
    let late_doubling_dilution = prev >= HIGH_ERROR_LATE_RUNAWAY_MIN_PREV_BASES
        && recruited_bases as f64 >= prev as f64 * HIGH_ERROR_LATE_RUNAWAY_GROWTH_FOLD
        && kept_bases.saturating_mul(5) < recruited_bases.saturating_mul(3);
    severe_dilution || late_doubling_dilution
}

fn seed_spec(name: &str, path: &Path) -> OsString {
    let mut spec = OsString::from(format!("{name}="));
    spec.push(path);
    spec
}

/// `assemble correct` of `reads` into `fasta` (and its report beside it): self-correction, or
/// hybrid with `short` (then the self rounds of `assemble correct`'s default); the reads down to
/// `CORRECT_MAX_DEPTH` first (see `cap_depth`).
/// `ks`: the correction k of high-error reads (`HIGH_ERROR_CORRECT_K`), empty otherwise; it also
/// has their depth measured by `read_depths_noisy`.
fn select_high_error_correct_ks(ks: &[usize], bases: u64) -> Vec<usize> {
    if ks == HIGH_ERROR_CORRECT_K.as_slice() && bases >= HIGH_ERROR_LARGE_CORRECT_BASES {
        HIGH_ERROR_LARGE_CORRECT_K.to_vec()
    } else {
        ks.to_vec()
    }
}

fn correct(
    reads: &[PathBuf],
    short: Option<&Path>,
    chemistry: crate::r10_correct::OntChemistry,
    ks: &[usize],
    high_error: bool,
    peak_fraction: Option<f64>,
    local_depth: bool,
    fasta: &Path,
    salt: u64,
) -> Result<Value> {
    let stage = crate::metrics::StageGuard::start("long_read_correction");
    let json = fasta.with_extension("json");
    let (reads, depth_cap) =
        cap_depth(reads, &fasta.with_extension("capped.fasta"), salt, !ks.is_empty())?;
    let post_cap_bases = depth_cap["kept_bases"]
        .as_u64()
        .or_else(|| depth_cap["bases"].as_u64())
        .unwrap_or(0);
    let effective_ks = select_high_error_correct_ks(ks, post_cap_bases);
    let mut argv = Argv::new("assemble correct")
        .each("--reads", &reads)
        .opt("--out", fasta)
        .opt("--out-json", &json);
    if let Some(s) = short {
        argv = argv.opt("--short-reads", s);
    } else {
        argv = argv.opt("--chemistry", chemistry.as_arg());
        if let Some(pf) = peak_fraction {
            argv = argv.opt("--peak-fraction", pf.to_string());
        }
        for k in &effective_ks {
            argv = argv.opt("--k", k.to_string());
        }
        if local_depth && !ks.is_empty() {
            argv = argv.arg("--local-depth");
        }
    }
    if high_error {
        argv = argv.arg("--high-error");
    }
    argv.run()?;
    let report = read_json(&json)?;
    let last = report["rounds"].as_array().and_then(|r| r.last()).cloned();
    let count = last.as_ref().and_then(|l| l["reads_out"].as_u64())
        .ok_or_else(|| anyhow::anyhow!("correction report has no valid final reads_out: {}", json.display()))?;
    if short.is_none() { require_self_correction(count, fasta)?; }
    let mut out = json!({
        "reads": path_str(fasta),
        "report": path_str(&json),
        "chemistry": report["chemistry"],
        "hybrid": short.is_some(),
        "depth_cap": depth_cap,
        "rounds": report["rounds"].as_array().map(|r| r.iter().map(|x| json!({
            "k": x["k"],
            "hybrid": x["hybrid"],
            "solid_peak": x["solid_peak"],
            "reads_out": x["reads_out"],
        })).collect::<Vec<_>>()),
        "reads_out": last.as_ref().map(|l| l["reads_out"].clone()),
        "bases_out": last.as_ref().map(|l| l["stats"]["bases_out"].clone()),
        "seconds": report["elapsed_seconds"],
    });
    if !report["r10"].is_null() {
        out["r10"] = report["r10"].clone();
    }
    stage.finish_with(json!({
        "output": out["reads"],
        "chemistry": out["chemistry"],
        "reads_out": count,
        "bases_out": out["bases_out"],
        "rounds": out["rounds"],
    }));
    Ok(out)
}

fn correction_output_usable(count: u64, fasta: &Path) -> Result<bool> {
    let bytes = std::fs::metadata(fasta)?.len();
    Ok(count > 0 && bytes > 0)
}

fn require_self_correction(count: u64, fasta: &Path) -> Result<()> {
    if !correction_output_usable(count, fasta)? {
        anyhow::bail!("self-correction produced no reads: {}; assembly cannot continue", fasta.display());
    }
    Ok(())
}

fn use_hybrid_correction(count: u64, fasta: &Path, self_corrected: &Path, report: &mut Value) -> Result<bool> {
    if correction_output_usable(count, fasta)? { return Ok(true); }
    log("hybrid correction produced no reads; retaining self-corrected reads");
    report["fallback"] = json!({"reason": "hybrid correction produced no reads", "reads": path_str(self_corrected)});
    Ok(false)
}

fn path_str(p: &Path) -> String {
    p.display().to_string()
}

/// Per organelle: its reads so far, or why it has none.
struct Reads {
    /// Uncorrected long reads of the organelle (the last recruitment round that grew).
    raw: Vec<PathBuf>,
    /// Bait of the next round: those reads and the partly covered ones, corrected.
    bait: Option<PathBuf>,
    /// The reads that are assembled: `raw`, corrected (hybrid in `run hybrid`).
    corrected: PathBuf,
    kept: Option<(u64, u64)>,
    /// A used round reached `--recruit-max-bases`: later rounds cannot add to what is kept, so
    /// they are not used for it and it gets no bait of reads.
    capped: bool,
    rounds: Vec<Value>,
    corrections: Vec<Value>,
    short: Value,
}

fn run(long: &[PathBuf], short: Option<Short>, o: &LongOptions) -> Result<Value> {
    let t0 = Instant::now();
    validate(long, short.as_ref(), o)?;
    if let Some(n) = o.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n as usize)
            .build_global()?;
    }
    let cache = if short.is_none() && o.methylation {
        let inputs: Vec<_> = long.iter().chain(&o.methylation_bam)
            .filter(|p| crate::methylation::is_bam_path(p))
            .cloned().collect();
        if inputs.is_empty() {
            None
        } else {
            Some(crate::methylation::prepare_modbam_cache(&inputs, &o.out, &o.out)?)
        }
    } else {
        None
    };
    let report = run_with_pool(long, short, o, t0);
    if let Some(cache) = cache {
        cache.write_receipt()?;
    }
    report
}

fn run_with_pool(long: &[PathBuf], short: Option<Short>, o: &LongOptions, t0: Instant) -> Result<Value> {
    let pipeline_name = if short.is_some() { "hybrid" } else { "ont" };
    crate::run_log::detail(format_args!(
        "[ovasm:run] {pipeline_name} | {:?} | {:?} | {:?} mode | lineage: {} | threads: {} | long-read input files: {} | short-read input files: {}",
        o.read_set, o.organelle, o.mode, o.lineage.name(), rayon::current_num_threads(),
        long.len(), short.as_ref().map_or(0, |s| s.reads.len())
    ));
    // `run ont` only: `run hybrid` corrects with the short reads
    let high_error = if short.is_none() { high_error(long)? } else { None };
    let recruit_rounds = o.recruit_rounds(high_error.is_some());
    if let Some(why) = &high_error {
        log(&format!(
            "high-error long reads ({why}): recruitment with bait cover {HIGH_ERROR_MIN_COVER} \
             across {HIGH_ERROR_BLOCK_GAP} bp gaps, legacy self-correction from k {:?} \
             (up to {recruit_rounds} recruit rounds)",
            HIGH_ERROR_CORRECT_K
        ));
    }
    let self_chemistry = if short.is_some() || high_error.is_some() {
        crate::r10_correct::OntChemistry::Legacy
    } else {
        o.chemistry
    };
    let correct_ks: &[usize] = if high_error.is_some() { &HIGH_ERROR_CORRECT_K } else { &[] };
    let organelles: &[&'static str] = match o.organelle {
        OrganelleChoice::Mitochondrion => &["mitochondrion"],
        OrganelleChoice::Plastid => &["plastid"],
        OrganelleChoice::Both => &["mitochondrion", "plastid"],
    };
    let single = (organelles.len() == 1).then(|| organelles[0]);
    let mut seeds = seed_map(&o.seeds, single)?;
    fs::create_dir_all(&o.out)?;
    // with --read-set target too: the seeds are also the assembly's depth reference
    // (`pipeline::run` passes the first, as `choose_assemble_k` does). Without one the node depth
    // of corrected noisy reads is their error nodes' (Nipponbare ONT plastid: 8x where the
    // sequence stood at 430x, min count 1, 833 unitigs, 46% explained)
    if let Some(pack) = &o.ovseed {
        crate::seed_detect_cli::fill_ovseed_bootstraps(
            pack, &mut seeds, &o.out.join("seeds"), single, o.single_seed, o.lineage,
        )?;
    }
    let builtin = crate::seeddb::fill_missing(
        &mut seeds,
        &o.out.join("seeds"),
        single,
        o.single_seed,
        o.lineage,
    )?;
    {
        if !builtin.is_empty() {
            log(&format!(
                "no --seeds for {}: using the built-in {} seed library {}",
                builtin.iter().cloned().collect::<Vec<_>>().join(" and "),
                o.lineage.name(),
                o.lineage.version()
            ));
        }
    }

    let mut reads: BTreeMap<&'static str, Result<Reads>> = BTreeMap::new();
    let mut files = BTreeMap::new();
    let mut recruitment_stages = Vec::new();
    let recruitment_stage = if single.is_some() { "organelle_recruitment" } else { "shared_recruitment" };
    match o.read_set {
        ReadSet::Target => {
            let organelle = organelles[0];
            log(&format!("correcting the supplied {organelle} long reads"));
            let fasta = o.out.join(format!("correct/{organelle}.fasta"));
            let mut c = correct(long, None, self_chemistry, correct_ks, high_error.is_some(), None, true, &fasta, o.salt)?;
            c["purpose"] = "assembly".into();
            reads.insert(
                organelle,
                Ok(Reads {
                    raw: long.to_vec(),
                    bait: None,
                    corrected: fasta,
                    kept: None,
                    capped: false,
                    rounds: Vec::new(),
                    corrections: vec![c],
                    short: Value::Null,
                }),
            );
        }
        ReadSet::WholeGenome => {
            let mut guard_manifest = None;
            let first_round_baits = if let Some(pack) = &o.ovseed {
                let directory = o.out.join("ovseed-first-round");
                let targets: Vec<_> = organelles.iter().copied()
                    .filter(|target| seeds.contains_key(*target))
                    .collect();
                let explicit = o.ovseed_profile.map(|profile| match profile {
                    OvseedProfile::Ont => Profile::Ont,
                    OvseedProfile::Clr => Profile::Clr,
                });
                let profile = crate::seed_detect_cli::first_round::long_profile(
                    long, short.is_some(), explicit,
                )?;
                if o.ovseed_protein.ovseed_compete_kingdoms {
                    anyhow::ensure!(matches!(profile, Profile::Ont) && short.is_none() && high_error.is_none(),
                        "cross-kingdom competition requires pure ONT reads at the ordinary ONT quality threshold; CLR/hybrid and higher-error reads are unsupported");
                    log("ONT cross-kingdom guard is intended for R10 simplex; unresolved noisy loci do not veto reads");
                }
                let baits = if matches!(profile, Profile::Ont) && short.is_none() {
                    log("preparing .ovseed whole-read protein bait for the first ONT round");
                    crate::seed_detect_cli::first_round::prepare_protein(
                        pack, long, &targets, &directory, o.recruit_k, profile, o.lineage, o.ovseed_protein,
                    )?
                } else {
                    if o.ovseed_protein.ovseed_genetic_code.is_some() || o.ovseed_protein.ovseed_no_early_stop {
                        bail!(".ovseed protein options apply only to the HiFi and pure ONT paths");
                    }
                    log("preparing .ovseed DNA symbol bait for the first CLR or hybrid round");
                    crate::seed_detect_cli::first_round::prepare(
                        pack, long, &targets, &directory, o.recruit_k, profile,
                    )?
                };
                files.insert("ovseed_first_round".into(), path_str(&directory.join("report.json")));
                if o.ovseed_protein.ovseed_compete_kingdoms {
                    let path = directory.join(crate::seed_detect_cli::first_round::GUARD_EXCLUSIONS);
                    if path.is_file() {
                        files.insert("ovseed_guard_exclusions".into(), path_str(&path));
                        guard_manifest = Some(path);
                    }
                    files.insert("ovseed_guard_report".into(), path_str(&directory.join("guard-report.json")));
                }
                baits
            } else {
                Vec::new()
            };
            for round in 1..=recruit_rounds {
                let dir = o.out.join("recruit").join(format!("round{round}"));
                // the corrected reads that grew in the round before, as bait
                let mut seed_reads: Vec<(String, PathBuf)> = reads
                    .iter()
                    .filter_map(|(name, r)| {
                        r.as_ref().ok()?.bait.clone().map(|b| (name.to_string(), b))
                    })
                    .collect();
                let symbolic = round == 1 && !first_round_baits.is_empty();
                if symbolic {
                    seed_reads.extend(first_round_baits.iter().cloned());
                }
                log(&format!(
                    "long-read recruitment round {round}: {}",
                    if symbolic {
                        "seeds and .ovseed sample reads"
                    } else if seed_reads.is_empty() {
                        "seeds"
                    } else {
                        "seeds and the corrected reads of the round before"
                    }
                ));
                let mut argv = Argv::new("find recruit")
                    .opt("--out", &dir)
                    .opt("--preset", "ont")
                    .opt("--k", o.recruit_k.to_string())
                    .opt("--iterations", "1")
                    .arg("--report-seed-coverage")
                    .opt("--salt", o.salt.to_string())
                    .each("--reads", long);
                if let Some(guard) = &guard_manifest {
                    argv = argv.opt("--read-source-exclusions", guard);
                }
                let max_bases = o.effective_recruit_max_bases(high_error.is_some());
                if max_bases > 0 {
                    argv = argv.opt("--max-bases", max_bases.to_string());
                }
                if high_error.is_some() {
                    argv = argv
                        .opt("--min-cover", HIGH_ERROR_MIN_COVER.to_string())
                        .opt("--block-gap", HIGH_ERROR_BLOCK_GAP.to_string())
                        .opt("--min-hit-frac", HIGH_ERROR_MIN_HIT_FRAC.to_string())
                        .opt("--numt-min-block", HIGH_ERROR_PARTIAL_MIN_BLOCK.to_string())
                        .opt("--min-distinct", "0.30")
                        .opt("--extend-peak-fraction", high_error_seed_peak_fraction(round).to_string())
                        .arg("--high-error");
                }
                let effective_max_meth = o.max_read_methylation.or_else(|| {
                    if !o.methylation {
                        return None;
                    }
                    crate::methylation::auto_ingest_max_cg_methylation(long, o.lineage).map(
                        |(cutoff, regime)| {
                            if round == 1 {
                                log(&format!(
                                    "methylation pre-recruitment filter: regime={regime}, auto max-read-methylation={cutoff:.2}"
                                ));
                            }
                            cutoff
                        },
                    )
                });
                if let Some(m) = effective_max_meth {
                    argv = argv.opt("--max-read-methylation", m.to_string());
                }
                for (name, paths) in &seeds {
                    for p in paths {
                        argv = argv.opt("--seed", seed_spec(name, p));
                    }
                }
                for (name, p) in &seed_reads {
                    argv = argv.opt("--seed-reads", seed_spec(name, p));
                }
                let stage = crate::metrics::StageGuard::start(recruitment_stage);
                argv.run()?;
                recruitment_stages.push(stage.finish_with(json!({"read_type": "long", "round": round})));
                files.insert(format!("recruitment_round{round}"), path_str(&dir.join("recruit.json")));
                let report = read_json(&dir.join("recruit.json"))?;
                let mut grown = Vec::new();
                let mut capped = Vec::new();
                for &organelle in organelles {
                    if matches!(reads.get(organelle), Some(Err(_))) {
                        continue;
                    }
                    let out = target_output(&report, organelle)?;
                    let n = |key: &str| out[key].as_u64().unwrap_or(0);
                    let before = reads.get(organelle).and_then(|r| r.as_ref().ok());
                    let previous = before.and_then(|r| r.rounds.iter().rev().find(|x| x["used"] == true));
                    let was_capped = before.is_some_and(|r| r.capped);
                    let growth_stopped = before.is_some_and(|r| r.rounds.iter().any(|x| x["growth_guard"] == true));
                    let low_peak = report["depth_gate"]["single_copy_peak_depth"].is_u64();
                    let rejected = !was_capped && !growth_stopped
                        && round_exceeds_anchor_support(previous, out, low_peak);
                    if rejected {
                        log(&format!(
                            "{organelle} round {round} rejected: recruited bases {} -> {} exceed the {}x growth limit without matching original-seed coverage ({} -> {}); retaining the last accepted round",
                            previous.and_then(|r| r["recruited_bases"].as_u64()).unwrap_or(0),
                            n("recruited_bases"), crate::recruit::MAX_RECRUIT_BASE_GROWTH,
                            previous.and_then(|r| r["seed_anchor_kmers"].as_u64()).unwrap_or(0),
                            n("seed_anchor_kmers"),
                        ));
                    }
                    let raw_cap = out["sampled_by"] == "max_bases";
                    let runaway = !was_capped
                        && round_runaway(
                            high_error.is_some(),
                            round,
                            previous.and_then(|r| r["recruited_bases"].as_u64()),
                            n("recruited_bases"),
                            n("kept_bases"),
                            raw_cap,
                        );
                    if runaway {
                        log(&format!(
                            "round {round} runaway guard triggered for {organelle}: recruited {} Mb                              (vs {} Mb previous, kept {} Mb under --recruit-max-bases); keeping                              previous round and stopping expansion",
                            n("recruited_bases") / 1_000_000,
                            previous.and_then(|r| r["recruited_bases"].as_u64()).unwrap_or(0) / 1_000_000,
                            n("kept_bases") / 1_000_000,
                        ));
                    }
                    let grew = !was_capped && !growth_stopped && !rejected && !runaway
                        && round_grew(previous.and_then(|r| r["recruited_bases"].as_u64()), n("recruited_bases"));
                    let at_cap = grew && raw_cap;
                    let mut entry = json!({
                        "round": round,
                        "bait": if symbolic && first_round_baits.iter().any(|(s, _)| s == organelle) {
                            "seeds + .ovseed sample reads"
                        } else if seed_reads.iter().any(|(s, _)| s == organelle) {
                            "seeds + corrected reads"
                        } else {
                            "seeds"
                        },
                        "recruited_reads": n("recruited_reads"),
                        "recruited_bases": n("recruited_bases"),
                        "seed_anchor_kmers": out["seed_anchor_kmers"].clone(),
                        "growth_guard": rejected || growth_stopped,
                        "kept_reads": n("kept_reads"),
                        "kept_bases": n("kept_bases"),
                        "sampled_by": out["sampled_by"],
                        "used": grew,
                        "capped_before": was_capped,
                        "seconds": report["elapsed_seconds"],
                    });
                    if runaway {
                        entry["runaway_rejected"] = true.into();
                    }
                    let raw = vec![dir.join(format!("{organelle}.fastq"))];
                    let kept = Some((n("kept_reads"), n("kept_bases")));
                    match reads.get_mut(organelle) {
                        Some(Ok(r)) => {
                            r.rounds.push(entry);
                            if grew {
                                (r.raw, r.kept, r.capped) = (raw, kept, at_cap);
                            } else if runaway {
                                // Stop further expansion while preserving clean `r.raw`, `r.kept`, and `r.bait`.
                                r.capped = true;
                            }
                        }
                        // kept even with no read covered by 80%: with a multi-species seed library
                        // a mitochondrial ONT read rarely is (ZM4: none in 12 Gb), and the partly
                        // covered reads alone give the next round's bait
                        _ => {
                            reads.insert(
                                organelle,
                                Ok(Reads {
                                    raw,
                                    bait: None,
                                    corrected: PathBuf::new(),
                                    kept,
                                    capped: at_cap,
                                    rounds: vec![entry],
                                    corrections: Vec::new(),
                                    short: Value::Null,
                                }),
                            );
                        }
                    }
                    if at_cap {
                        capped.push(organelle);
                    } else if grew {
                        grown.push(organelle);
                    }
                }
                if !capped.is_empty() && round < recruit_rounds {
                    log(&format!(
                        "round {round} reached --recruit-max-bases for {}: its reads are kept and \
                         later rounds are not used for it",
                        capped.join(" and ")
                    ));
                }
                if grown.is_empty() {
                    if round < recruit_rounds {
                        log(&format!(
                            "round {round}: no organelle below --recruit-max-bases gained {:.0}% \
                             of its bases; the reads of each one's last used round are assembled",
                            ROUND_GROWTH * 100.0
                        ));
                    }
                    break;
                }
                if round == recruit_rounds {
                    break;
                }
                // bait of the next round: this round's reads and the partly covered ones, which
                // reach past the bait at organelle depth, corrected together
                let partial = split_partial(
                    &dir,
                    o.recruit_k,
                    &seeds,
                    &seed_reads,
                    o.effective_recruit_max_bases(high_error.is_some()),
                    o.salt,
                    high_error.is_some(),
                    round,
                )?;
                for organelle in grown {
                    let Some(Ok(r)) = reads.get_mut(organelle) else { continue };
                    let mut inputs =
                        if r.kept.is_some_and(|k| k.1 > 0) { r.raw.clone() } else { Vec::new() };
                    if let Some((p, n, _)) = partial.get(organelle) {
                        log(&format!(
                            "self-correcting the {organelle} long reads of round {round} with \
                             {n} partly covered reads, as bait for the next round"
                        ));
                        inputs.push(p.clone());
                    }
                    if inputs.is_empty() {
                        continue;
                    }
                    let fasta = o.out.join(format!("correct/round{round}/{organelle}.bait.fasta"));
                    let result = (|| -> Result<(Value, Option<PathBuf>)> {
                        let bait_peak_fraction = high_error.is_some().then_some(HIGH_ERROR_BAIT_PEAK_FRACTION);
                        let mut c = correct(&inputs, None, self_chemistry, correct_ks, high_error.is_some(), bait_peak_fraction, round == 1, &fasta, o.salt)?;
                        c["purpose"] = "bait".into();
                        c["partial_reads"] = partial.get(organelle).map(|x| x.1).into();
                        let masked = fasta.with_extension("masked.fasta");
                        let (masked_bases, any_kept) = if high_error.is_some() {
                            mask_tandem_high_error_fasta(&fasta, &masked)?
                        } else {
                            (mask_tandem_fasta(&fasta, &masked)?, true)
                        };
                        c["tandem_masked_bases"] = masked_bases.into();
                        Ok((c, any_kept.then_some(masked)))
                    })();
                    match result {
                        Ok((c, masked)) => { r.bait = masked; r.corrections.push(c); }
                        Err(e) => { reads.insert(organelle, Err(e.context("bait correction"))); }
                    }
                }
                // A capped organelle (e.g. plastid reaching --recruit-max-bases in round 1) keeps
                // this round's uniform sample for assembly, but must also self-correct its own
                // sample-specific bait before later rounds run: otherwise round 2 competes a
                // sample-specific mitochondrial bait (holding exact sample MTPTs) against only
                // multi-species plastid seeds, causing thousands of pure plastid reads over MTPTs
                // to defect into mitochondrion and overwrite mitochondrial MTPT alleles.
                for &organelle in &capped {
                    let Some(Ok(r)) = reads.get_mut(organelle) else { continue };
                    if r.bait.is_some() || r.kept.map_or(0, |k| k.1) < MIN_RECRUITED_BASES {
                        continue;
                    }
                    log(&format!(
                        "self-correcting the {organelle} long reads to assemble, and as competitive bait for the next round"
                    ));
                    let fasta = o.out.join(format!("correct/{organelle}.fasta"));
                    let result = (|| -> Result<(Value, Option<PathBuf>)> {
                        let mut c = correct(&r.raw, None, self_chemistry, correct_ks, high_error.is_some(), None, true, &fasta, o.salt)?;
                        c["purpose"] = "assembly".into();
                        let masked = fasta.with_extension("masked.fasta");
                        let (masked_bases, any_kept) = if high_error.is_some() {
                            mask_tandem_high_error_fasta(&fasta, &masked)?
                        } else {
                            (mask_tandem_fasta(&fasta, &masked)?, true)
                        };
                        c["tandem_masked_bases"] = masked_bases.into();
                        Ok((c, any_kept.then_some(masked)))
                    })();
                    match result {
                        Ok((c, masked)) => {
                            r.corrected = fasta;
                            r.bait = masked;
                            r.corrections.push(c);
                        }
                        Err(e) => {
                            reads.insert(organelle, Err(e.context("self correction for assembly")));
                        }
                    }
                }
            }
            let mut guarded_correction = false;
            if let (Some(manifest), Some(Ok(mito))) = (&guard_manifest, reads.get_mut("mitochondrion")) {
                if let Some(pool) = mito.raw.first() {
                    // Review the last used round, which can precede the last attempted
                    // round. Never use rescued originals to train later bait.
                    let stage = crate::metrics::StageGuard::start("guard_ont_final_pool");
                    let selected = pool.parent().expect("round outputs have a parent");
                    let output = selected.join("mitochondrion.guard.fastq");
                    let mut bait_shape = BaitSet::new(o.recruit_k);
                    for name in seeds.keys() { bait_shape.target(name)?; }
                    let mut guard = crate::read_admission::Exclusions::load(manifest, &bait_shape)?;
                    let (before_reads, before_bases) = mito.kept.unwrap_or_default();
                    let cap = o.effective_recruit_max_bases(false);
                    let added = guard.admit_selected_ont_flanks(long, pool, &selected.join("numt_candidates.fastq"),
                        &output, (cap > 0).then(|| cap.saturating_sub(before_bases)))?;
                    let receipt = selected.join("mitochondrion.guard-flanks.json");
                    write_json(&receipt, &json!(guard.report(&bait_shape, false)))?;
                    files.insert("ovseed_ont_guard_flanks".into(), path_str(&receipt));
                    if added.reads > 0 {
                        log(&format!("read-backed ONT mitochondrial flank review admitted {} originals ({} bp) after all baiting", added.reads, added.bases));
                        files.insert("ovseed_ont_guard_pool".into(), path_str(&output));
                        mito.raw = vec![output];
                        mito.kept = Some((before_reads + added.reads, before_bases + added.bases));
                        mito.corrected = PathBuf::new();
                        guarded_correction = true;
                    }
                    recruitment_stages.push(stage.finish_with(json!({"admitted_reads": added.reads, "admitted_bp": added.bases})));
                }
            }
            for (&organelle, entry) in reads.iter_mut() {
                let Ok(r) = entry else { continue };
                let bases = r.kept.map_or(0, |k| k.1);
                if bases < MIN_RECRUITED_BASES {
                    *entry = Err(anyhow::anyhow!(
                        "only {bases} bases of {organelle} long reads were recruited (at least \
                         {MIN_RECRUITED_BASES} are needed) after {} round(s): the seeds may be \
                         too distant for noisy reads; give closer seeds or more --recruit-rounds",
                        r.rounds.len()
                    ));
                    continue;
                }
                if !r.corrected.as_os_str().is_empty() {
                    continue;
                }
                log(&format!("self-correcting the {organelle} long reads to assemble"));
                let fasta = if guarded_correction && organelle == "mitochondrion" {
                    o.out.join("correct/mitochondrion.guard.fasta")
                } else {
                    o.out.join(format!("correct/{organelle}.fasta"))
                };
                match correct(&r.raw, None, self_chemistry, correct_ks, high_error.is_some(), None, true, &fasta, o.salt) {
                    Ok(mut c) => { c["purpose"] = "assembly".into(); r.corrected = fasta; r.corrections.push(c); }
                    Err(e) => { *entry = Err(e.context("self correction for assembly")); }
                }
            }
        }
    }

    if let Some(s) = &short {
        let dir = o.out.join("recruit/short");
        log("recruiting short reads with the corrected long reads");
        let mut argv = Argv::new("find recruit")
            .opt("--out", &dir)
            .opt("--preset", "sr")
            .opt("--iterations", "1")
            .arg("--mates-together")
            .opt("--salt", o.salt.to_string())
            .each("--reads", s.reads);
        if s.max_bases > 0 {
            argv = argv.opt("--max-bases", s.max_bases.to_string());
        }
        let mut baited = 0;
        for (name, entry) in &mut reads {
            if let Ok(r) = entry {
                let masked = r.corrected.with_extension("masked.fasta");
                match mask_tandem_fasta(&r.corrected, &masked) {
                    Ok(_) => { argv = argv.opt("--seed-reads", seed_spec(name, &masked)); baited += 1; }
                    Err(e) => { *entry = Err(e.context("masking corrected reads for short-read bait")); }
                }
            }
        }
        // an organelle without corrected reads (the competing one) claims its short reads by its seeds
        for (name, paths) in &seeds {
            if !matches!(reads.get(name.as_str()), Some(Ok(_))) {
                for p in paths {
                    argv = argv.opt("--seed", seed_spec(name, p));
                }
            }
        }
        if baited > 0 {
            let stage = crate::metrics::StageGuard::start(recruitment_stage);
            argv.run()?;
            recruitment_stages.push(stage.finish_with(json!({"read_type": "short"})));
            files.insert("short_read_recruitment".into(), path_str(&dir.join("recruit.json")));
            let report = read_json(&dir.join("recruit.json"))?;
            for &organelle in organelles {
                let Some(Ok(r)) = reads.get_mut(organelle) else { continue };
                let out = target_output(&report, organelle)?;
                let kept = out["kept_bases"].as_u64().unwrap_or(0);
                r.short = json!({
                    "reads": path_str(&dir.join(format!("{organelle}.fastq"))),
                    "recruited_reads": out["recruited_reads"],
                    "recruited_bases": out["recruited_bases"],
                    "kept_reads": out["kept_reads"],
                    "kept_bases": kept,
                    "sampled_by": out["sampled_by"],
                    "seconds": report["elapsed_seconds"],
                });
                if kept < MIN_RECRUITED_BASES {
                    log(&format!(
                        "only {kept} short-read bases of the {organelle}: its long reads keep their self-correction"
                    ));
                    continue;
                }
                log(&format!("correcting the {organelle} long reads with its short reads"));
                let fasta = o.out.join("correct/hybrid").join(format!("{organelle}.fasta"));
                let result = (|| -> Result<(Value, bool)> {
                    let mut c = correct(
                        &r.raw,
                        Some(&dir.join(format!("{organelle}.fastq"))),
                        crate::r10_correct::OntChemistry::Legacy,
                        &[],
                        false,
                        None,
                        false,
                        &fasta,
                        o.salt,
                    )?;
                    c["purpose"] = "assembly".into();
                    let n = c["reads_out"].as_u64().ok_or_else(|| anyhow::anyhow!("invalid hybrid reads_out"))?;
                    let use_corrected = use_hybrid_correction(n, &fasta, &r.corrected, &mut c)?;
                    Ok((c, use_corrected))
                })();
                match result {
                    Ok((c, use_corrected)) => { if use_corrected { r.corrected = fasta; } r.corrections.push(c); }
                    Err(e) => { reads.insert(organelle, Err(e.context("hybrid correction"))); }
                }
            }
        }
    }

    let mut results = Map::new();
    let mut failed = Vec::new();
    for &organelle in organelles {
        let dir = if single.is_some() { o.out.clone() } else { o.out.join(organelle) };
        let result = reads
            .remove(organelle)
            .unwrap_or_else(|| Err(anyhow::anyhow!("no reads of the {organelle}")))
            .and_then(|r| {
                assemble(o, long, organelle, &r, &dir, &seeds, &builtin, files.clone(), pipeline_name, high_error.as_deref(), t0)
            });
        match result {
            Ok(report) => {
                results.insert(organelle.into(), report);
            }
            Err(e) if single.is_some() => return Err(e),
            Err(e) => {
                let message = format!("{e:#}");
                log(&format!("{organelle} failed: {message}"));
                results.insert(organelle.into(), json!({"error": message}));
                failed.push(organelle);
            }
        }
    }
    if let Some(organelle) = single {
        return Ok(results.remove(organelle).expect("the one organelle"));
    }
    let recruit_profile = (!recruitment_stages.is_empty()).then(|| json!({
        "elapsed_seconds": recruitment_stages.iter().map(|r| r.elapsed_seconds).sum::<f64>(),
        "stages": recruitment_stages,
    }));
    let report = json!({
        "backend": "ovasm",
        "pipeline": pipeline_name,
        "organelles": results,
        "recruit_profile": recruit_profile,
        "cross_organelle_candidates": crate::retained::cross_organelle(&o.out, &o.out, crate::kmer::MAX_K)?,
        "failed": failed,
        "elapsed_seconds": t0.elapsed().as_secs_f64(),
        "peak_rss_mb": peak_rss_mb(),
    });
    write_json(&o.out.join("summary.json"), &report)?;
    if !failed.is_empty() {
        bail!(
            "{} failed (see {}); the other organelle's results are in its directory",
            failed.join(" and "),
            o.out.join("summary.json").display()
        );
    }
    Ok(report)
}

/// k of the graph of corrected `reads`: `ASSEMBLE_K_HIGH`, or `ASSEMBLE_K_LOW` when its graph holds
/// `ASSEMBLE_K_GROWTH` times the sequence of the higher k's (see there). Each probe is one
/// `assemble graph` pass over the reads, written beside the graph and removed.
fn choose_assemble_k(
    reads: &Path,
    dir: &Path,
    depth_reference: Option<&Path>,
    is_r10: bool,
    high_error: bool,
) -> Result<usize> {
    let length = |k: usize| -> Result<f64> {
        let (gfa, json) = (
            dir.join(format!("probe-k{k}.gfa")),
            dir.join(format!("probe-k{k}.json")),
        );
        let mut probe = Argv::new("assemble graph")
            .opt("--reads", reads)
            .opt("--k", k.to_string())
            .opt("--out", &gfa)
            .opt("--out-json", &json);
        // the depth the assembly itself uses: without it the nodes' plain median counts the
        // error nodes of noisy reads (21x on Nipponbare ONT against 370x on the seeds' own
        // nodes), the minimum count falls to 3 and both graphs fill with noise
        if let Some(reference) = depth_reference {
            probe = probe.opt("--depth-reference", reference);
        }
        if high_error {
            probe = probe.arg("--high-error");
        }
        probe.run()?;
        let total = read_json(&json)?["total_length"].as_f64().unwrap_or(0.0);
        for f in [&gfa, &json, &gfa.with_extension("cleaning.fa")] {
            let _ = std::fs::remove_file(f);
        }
        Ok(total)
    };
    let (high, low) = (length(ASSEMBLE_K_HIGH)?, length(ASSEMBLE_K_LOW)?);
    let mut k = pick_assemble_k(high, low);
    if is_r10 && k == ASSEMBLE_K_HIGH {
        let r10_len = length(ASSEMBLE_K_R10)?;
        if r10_len > 0.0 && high < ASSEMBLE_K_GROWTH * r10_len {
            k = ASSEMBLE_K_R10;
        }
        log(&format!(
            "graph of {} bp at k {ASSEMBLE_K_R10}, {} bp at k {ASSEMBLE_K_HIGH}, {} bp at k {ASSEMBLE_K_LOW}: starting at k {k}",
            r10_len as u64, high as u64, low as u64
        ));
    } else {
        log(&format!(
            "graph of {} bp at k {ASSEMBLE_K_HIGH}, {} bp at k {ASSEMBLE_K_LOW}: starting at k {k}",
            high as u64, low as u64
        ));
    }
    Ok(k)
}

/// `ASSEMBLE_K_LOW` when its graph (`low` bases) holds `ASSEMBLE_K_GROWTH` times the sequence of
/// the higher k's (`high`), else `ASSEMBLE_K_HIGH`; a higher k with no graph is not preferred.
fn pick_assemble_k(high: f64, low: f64) -> usize {
    if low > 0.0 && (high <= 0.0 || low >= ASSEMBLE_K_GROWTH * high) {
        ASSEMBLE_K_LOW
    } else {
        ASSEMBLE_K_HIGH
    }
}

/// The HiFi stages on one organelle's corrected reads, then its summary with the long-read
/// record (and the short-read evidence of `run hybrid`).
#[allow(clippy::too_many_arguments)]
fn assemble(
    o: &LongOptions,
    long: &[PathBuf],
    organelle: &str,
    r: &Reads,
    dir: &Path,
    seeds: &BTreeMap<String, Vec<PathBuf>>,
    builtin: &BTreeSet<String>,
    mut files: BTreeMap<String, String>,
    pipeline_name: &str,
    high_error: Option<&str>,
    t0: Instant,
) -> Result<Value> {
    let timer = crate::metrics::StageGuard::start(format!("{organelle}:corrected_assembly"));
    let organelle_choice = match organelle {
        "mitochondrion" => OrganelleChoice::Mitochondrion,
        _ => OrganelleChoice::Plastid,
    };
    let own_seeds: BTreeMap<String, Vec<PathBuf>> = seeds
        .get(organelle)
        .map(|s| (organelle.to_string(), s.clone()))
        .into_iter()
        .collect();
    let used_r10 = pipeline_name == "ont"
        && r.corrections
            .iter()
            .rev()
            .find(|c| c["purpose"] == "assembly")
            .is_some_and(|c| c["chemistry"] == "r10");
    let assemble_k = match o.assemble_k {
        Some(k) => k,
        None => choose_assemble_k(
            &r.corrected,
            dir,
            own_seeds.get(organelle).and_then(|v| v.first()).map(PathBuf::as_path),
            used_r10,
            high_error.is_some(),
        )?,
    };
    log(&format!("assembling the corrected {organelle} reads from k {assemble_k}"));
    let phase = if o.resolve_pooled_haplotypes && used_r10 {
        crate::assemble::PooledPhaseInput::R10(&r.raw)
    } else {
        if o.resolve_pooled_haplotypes {
            log("read-backed pooled resolution requires R10 correction; graph diagnosis remains available");
        }
        crate::assemble::PooledPhaseInput::Off
    };
    let mut summary = pipeline::run_with_pooled(&pipeline::RunConfig {
        recover_small_mitochondrion: false,
        reads: vec![r.corrected.clone()],
        high_error: high_error.is_some(),
        organelle: organelle_choice,
        out: dir.to_path_buf(),
        read_type: ReadType::Hifi,
        read_set: ReadSet::Target,
        seeds: own_seeds,
        ovseed: None,
        ovseed_protein: Default::default(),
        builtin_seeds: builtin.clone(),
        seed_source_audits: Default::default(),
        read_admission_manifest: None,
        read_source_exclusions: None,
        seed_lineage: o.lineage,
        recruit: pipeline::RecruitBy::Seeds,
        recruit_depth: None,
        recruit_cache: None,
        auto_recruit_cache: false,
        gated_recruit: false,
        recruit_gate_fold: None,
        recruit_nuclear_depth: None,
        recruit_genome_size: None,
        assemble_k: Some(assemble_k),
        recruit_max_depth: None,
        recruit_max_bases: None,
        recruit_iterations: None,
        read_context: None,
        single_seed: true,
        mode: o.mode,
        replicates: 3,
        max_replicates: crate::replicate::MAX_REPLICATES,
        replicate_depth: None,
        salt: o.salt,
        sample: o.sample.clone(),
        component_panel: None,
        prune_gene_free: false,
        other_organelle_filter: false,
        shallow_seeds: false,
        depth_reference: Default::default(),
        methylation: o.methylation,
        methylation_bam: if !o.methylation_bam.is_empty() {
            o.methylation_bam.clone()
        } else {
            long.iter().filter(|p| crate::methylation::is_bam_path(p)).cloned().collect()
        },
        max_read_methylation: o.max_read_methylation,
        recover_mito_paths: false,
        shared_depth_gate: None,
        shared_replay: None,
        placeholder_recruit_qualities: false,
    }, phase)?;
    // homopolymer runs from the reads (see `hp_polish`): the molecules the stages wrote are kept
    // beside as molecules.unpolished.fasta. With short reads of the sample (`run hybrid`) those
    // judge the runs: they read homopolymers right, and the hybrid correction has already set
    // the runs they cover; the uncorrected long reads would set them back to their own systematic
    // lengths (code audit 11-15: 11 homopolymer differences written into the plastid). A run the
    // short reads do not reach `MIN_OBSERVATIONS` times stays as the hybrid correction left it.
    let molecules = dir.join("molecules.fasta");
    let short_for_polish = r.short["reads"]
        .as_str()
        .filter(|_| r.short["kept_bases"].as_u64().unwrap_or(0) >= MIN_RECRUITED_BASES)
        .map(PathBuf::from);
    let (polish_reads, polish_with) = match short_for_polish {
        Some(sr) => (vec![sr], "short reads"),
        None => (r.raw.clone(), "uncorrected reads"),
    };
    let polish = if molecules.exists() && used_r10 {
        json!({
            "reads_used": "r10 phased consensus",
            "skipped": true,
        })
    } else if molecules.exists() {
        log(&format!("polishing the homopolymer runs of the {organelle} molecules with the {polish_with}"));
        let unpolished = dir.join("molecules.unpolished.fasta");
        fs::rename(&molecules, &unpolished)?;
        let rep = crate::hp_polish::polish(&unpolished, &polish_reads, &molecules, crate::hp_polish::MIN_OBSERVATIONS)?;
        let (added, removed) = rep.molecules.iter().fold((0, 0), |a, m| (a.0 + m.bases_added, a.1 + m.bases_removed));
        log(&format!(
            "{} runs judged from {} reads; {} bases added, {} removed",
            rep.molecules.iter().map(|m| m.runs_judged).sum::<usize>(),
            rep.reads_placed,
            added,
            removed
        ));
        files.insert("unpolished_molecules".into(), path_str(&unpolished));
        let mut v = serde_json::to_value(&rep)?;
        v["reads_used"] = polish_with.into();
        v
    } else {
        Value::Null
    };
    if o.resolve_pooled_haplotypes && used_r10 && molecules.exists() {
        crate::pooled_phase::resolve_molecules(dir, &molecules, &r.raw, true, &mut summary)?;
    }
    let mut short_evidence = Value::Null;
    if let Some(sr) = r.short["reads"].as_str() {
        let sr = PathBuf::from(sr);
        if r.short["kept_bases"].as_u64().unwrap_or(0) >= MIN_RECRUITED_BASES {
            log(&format!("checking the {organelle} graph against its short reads"));
            let out = dir.join("evidence.short.json");
            evidence_argv(&dir.join("assembly.gfa"), &[sr], &out, ReadType::Sr).run()?;
            let e = read_json(&out)?;
            files.insert("short_read_evidence".into(), path_str(&out));
            short_evidence = json!({
                "links": e["links"].as_array().map_or(0, Vec::len),
                "links_supported": e["links_supported"],
                "adjacency_supported_links": e["adjacency_supported_links"],
            });
        }
    }
    // --read-set target loads them too, for the depth reference only
    let seed_info = json!({
        "source": if builtin.contains(organelle) { "builtin" } else { "custom" },
        "files": seeds.get(organelle).map(|v| v.iter().map(|p| path_str(p)).collect::<Vec<_>>()),
        "used_for": if o.read_set == ReadSet::Target { "depth_reference" } else { "recruitment_and_depth_reference" },
    });
    let s = summary.as_object_mut().context("summary.json is not an object")?;
    s.insert(
        "read_set".into(),
        match o.read_set {
            ReadSet::WholeGenome => "whole_genome",
            ReadSet::Target => "target_reads",
        }
        .into(),
    );
    s.insert("read_type".into(), if pipeline_name == "hybrid" { "ont_hybrid" } else { "ont" }.into());
    s.insert("seed_database".into(), seed_info);
    s.insert("recruited_reads".into(), r.kept.map(|k| k.0).into());
    s.insert("recruited_bases".into(), r.kept.map(|k| k.1).into());
    s.insert(
        "long_read".into(),
        json!({
            "pipeline": pipeline_name,
            "recruit_k": o.recruit_k,
            "high_error": high_error.map(|why| json!({
                "reason": why,
                "min_cover": HIGH_ERROR_MIN_COVER,
                "block_gap": HIGH_ERROR_BLOCK_GAP,
                "min_hit_frac": HIGH_ERROR_MIN_HIT_FRAC,
                "correct_k": HIGH_ERROR_CORRECT_K,
            })),
            "rounds": r.rounds,
            "raw_reads": r.raw.iter().map(|p| path_str(p)).collect::<Vec<_>>(),
            "corrections": r.corrections,
            "assembled_reads": path_str(&r.corrected),
            "short_reads": r.short,
        }),
    );
    s.insert("short_read_evidence".into(), short_evidence);
    s.insert("homopolymer_polish".into(), polish);
    let timing = timer.finish();
    s.insert("assembly_wall_seconds".into(), timing.elapsed_seconds.into());
    s.insert("assembly_cpu_seconds".into(), timing.cpu_seconds.into());
    s.insert("assembly_sampled_rss_mib".into(), timing.stage_peak_rss_mb.into());
    s.insert("total_elapsed_seconds".into(), t0.elapsed().as_secs_f64().into());
    s.insert("peak_rss_mb".into(), peak_rss_mb().into());
    if let Some(Value::Object(f)) = s.get_mut("files") {
        for (k, v) in files {
            f.entry(k).or_insert(v.into());
        }
        f.insert("corrected_reads".into(), path_str(&r.corrected).into());
    }
    write_json(&dir.join("summary.json"), &summary)?;
    Ok(summary)
}

#[cfg(test)]
mod tests {
    #[test]
    fn empty_correction_is_not_usable() {
        let p = std::env::temp_dir().join(format!("ovasm-empty-correction-{}", std::process::id()));
        std::fs::write(&p, b"").unwrap();
        assert!(!super::correction_output_usable(0, &p).unwrap());
        assert!(!super::correction_output_usable(1, &p).unwrap());
        std::fs::write(&p, b">r\nACGT\n").unwrap();
        assert!(!super::correction_output_usable(0, &p).unwrap());
        assert!(super::correction_output_usable(1, &p).unwrap());
        assert!(super::require_self_correction(0, &p).unwrap_err().to_string().contains("self-correction produced no reads"));
        let mut report = serde_json::json!({});
        assert!(!super::use_hybrid_correction(0, &p, &p, &mut report).unwrap());
        assert_eq!(report["fallback"]["reason"], "hybrid correction produced no reads");
        assert!(super::use_hybrid_correction(1, &p, &p, &mut serde_json::json!({})).unwrap());
        std::fs::remove_file(&p).unwrap();
        assert!(super::require_self_correction(0, &p).is_err());
        assert!(super::require_self_correction(1, &p).is_err());
        assert!(super::use_hybrid_correction(0, &p, &p, &mut serde_json::json!({})).is_err());
        assert!(super::use_hybrid_correction(1, &p, &p, &mut serde_json::json!({})).is_err());
    }

    #[test]
    fn a_read_share_follows_its_fraction_for_nanopore_and_other_read_names() {
        // names as the SRA writes Nanopore reads, a plain counter, and Illumina-like names
        let formats: [fn(u64) -> String; 3] = [
            |i| {
                let x = i.wrapping_mul(0x9E37_79B9_7F4A_7C15);
                format!(
                    "SRR25241091.{}/1 {:08x}-{:04x}-{:04x}-{:04x}-{:012x} length={}",
                    96 + 7 * i,
                    x >> 32,
                    (x >> 16) & 0xffff,
                    x & 0xffff,
                    (x >> 8) & 0xffff,
                    x >> 4,
                    500 + (x >> 40) % 30_000
                )
            },
            |i| format!("read{i}"),
            |i| format!("A00123:45:HXXXXDSXX:1:{}:{}:{} 1:N:0:ACGT", 1101 + i % 4, i % 30_000, i / 4),
        ];
        for f in formats {
            let ids: Vec<Vec<u8>> = (0..40_000u64).map(|i| f(i).into_bytes()).collect();
            for fraction in [0.12, 0.16, 0.5] {
                let kept = ids.iter().filter(|id| read_share(id, 0) < fraction).count() as f64;
                let share = kept / ids.len() as f64;
                assert!((share - fraction).abs() < 0.02, "{share} kept for {fraction}");
            }
        }
        // the three real names the shortfall was seen on
        for (id, salt) in [
            ("SRR25241091.96/1 38fdbf00-5340-417f-a18c-139e14d2055a length=37207", 0),
            ("SRR25241091.291/1 bf1054c5-a549-4c41-9b8e-7d95d46366d0 length=33228", 0),
        ] {
            let v = read_share(id.as_bytes(), salt);
            assert!((0.0..1.0).contains(&v));
        }
        assert_ne!(read_share(b"a", 0), read_share(b"a", 1), "the salt changes the draw");
    }

    #[test]
    fn the_lower_k_is_chosen_only_when_the_higher_one_lost_sequence() {
        // Nipponbare ONT: 321,855 bp at 201, 404,510 at 101; ZM4 ONT: 299,707 and 300,178
        assert_eq!(pick_assemble_k(321_855.0, 404_510.0), ASSEMBLE_K_LOW);
        assert_eq!(pick_assemble_k(299_707.0, 300_178.0), ASSEMBLE_K_HIGH);
        assert_eq!(pick_assemble_k(100.0, 111.0), ASSEMBLE_K_LOW, "over a tenth more counts");
        assert_eq!(pick_assemble_k(100.0, 109.0), ASSEMBLE_K_HIGH);
        assert_eq!(pick_assemble_k(0.0, 500.0), ASSEMBLE_K_LOW, "recover the nonempty graph");
        assert_eq!(pick_assemble_k(0.0, 0.0), ASSEMBLE_K_HIGH);
        assert_eq!(pick_assemble_k(500.0, 0.0), ASSEMBLE_K_HIGH);
    }

    use super::*;
    use clap::Parser;

    fn tmpdir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("ovasm-longread-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 11
        }
        fn unit(&mut self) -> f64 {
            self.next() as f64 / (1u64 << 53) as f64
        }
        fn base(&mut self) -> u8 {
            // top bits: the low bits of an LCG repeat with a short period
            b"ACGT"[(self.next() >> 51) as usize]
        }
    }

    fn seq(n: usize, seed: u64) -> Vec<u8> {
        let mut r = Rng(seed);
        (0..n).map(|_| r.base()).collect()
    }

    /// `truth` with substitutions, insertions and deletions at `rate`.
    fn noisy(truth: &[u8], rate: f64, rng: &mut Rng) -> Vec<u8> {
        let mut out = Vec::with_capacity(truth.len() + truth.len() / 10);
        for &b in truth {
            let x = rng.unit();
            if x < rate / 3.0 {
                out.push(rng.base());
            } else if x < 2.0 * rate / 3.0 {
                out.push(b);
                out.push(rng.base());
            } else if x >= rate {
                out.push(b);
            }
        }
        out
    }

    /// Reads of `len` from the circular `genome` every `step` bases, both strands, with errors.
    fn long_reads(genome: &[u8], len: usize, step: usize, rate: f64, tag: &str, rng: &mut Rng) -> Vec<(String, Vec<u8>)> {
        let circ = [genome, &genome[..len]].concat();
        (0..genome.len())
            .step_by(step)
            .enumerate()
            .map(|(i, st)| {
                let r = noisy(&circ[st..st + len], rate, rng);
                let r = if i % 2 == 1 { crate::evidence::revcomp(&r) } else { r };
                (format!("{tag}{i}"), r)
            })
            .collect()
    }

    fn fasta(path: &Path, records: &[(String, Vec<u8>)]) {
        let text: String = records
            .iter()
            .map(|(id, s)| format!(">{id}\n{}\n", std::str::from_utf8(s).unwrap()))
            .collect();
        fs::write(path, text).unwrap();
    }

    /// A 30 kb mitochondrion at 60x, a 20 kb plastid at 150x and 400 kb of nucleus at 1x, as
    /// 8 kb reads with `rate` errors; the mitochondrial seed lacks 10,000-14,000. Round one
    /// recruits the reads the seed covers by 80%, reaching 1.6 kb into the gap from each side,
    /// and leaves 800 bp without a read; round two's bait reaches that far, and the reads across
    /// what is left (covered 86%) come in.
    struct Sample {
        mito: Vec<u8>,
        plastid: Vec<u8>,
        long: PathBuf,
        mt_seed: PathBuf,
        pt_seed: PathBuf,
    }

    fn sample(dir: &Path, rate: f64) -> Sample {
        let (mito, plastid, nuclear) = (seq(30_000, 11), seq(20_000, 22), seq(400_000, 33));
        let mut rng = Rng(44);
        let mut reads = long_reads(&mito, 8000, 130, rate, "m", &mut rng);
        reads.extend(long_reads(&plastid, 8000, 53, rate, "p", &mut rng));
        reads.extend((0..nuclear.len() - 8000).step_by(8000).enumerate().map(|(i, st)| {
            (format!("n{i}"), noisy(&nuclear[st..st + 8000], rate, &mut rng))
        }));
        let long = dir.join("long.fa");
        fasta(&long, &reads);
        let (mt_seed, pt_seed) = (dir.join("mt.fa"), dir.join("pt.fa"));
        fasta(
            &mt_seed,
            &[
                ("mt_a".into(), mito[..10_000].to_vec()),
                ("mt_b".into(), mito[14_000..].to_vec()),
            ],
        );
        fasta(&pt_seed, &[("pt".into(), plastid.clone())]);
        Sample { mito, plastid, long, mt_seed, pt_seed }
    }

    fn options(args: &[&str]) -> LongOptions {
        #[derive(Parser)]
        struct Wrap {
            #[command(flatten)]
            o: LongOptions,
        }
        Wrap::try_parse_from(std::iter::once("t").chain(args.iter().copied())).unwrap().o
    }

    fn molecules(dir: &Path) -> Vec<Vec<u8>> {
        let text = fs::read_to_string(dir.join("molecules.fasta")).unwrap();
        text.split('>')
            .filter(|r| !r.is_empty())
            .map(|r| r.lines().skip(1).collect::<String>().into_bytes())
            .collect()
    }

    /// Share of the 31-mers of `m` that are in the circular `genome` (either strand).
    fn contained(m: &[u8], genome: &[u8]) -> f64 {
        let circ = [genome, &genome[..31]].concat();
        let mut set = rustc_hash::FxHashSet::default();
        for s in [circ.clone(), crate::evidence::revcomp(&circ)] {
            for w in s.windows(31) {
                set.insert(w.to_vec());
            }
        }
        let n = m.windows(31).count();
        m.windows(31).filter(|w| set.contains(*w)).count() as f64 / n.max(1) as f64
    }

    fn assert_genome(dir: &Path, genome: &[u8], what: &str) {
        let s = read_json(&dir.join("summary.json")).unwrap();
        assert_eq!(s["molecules"], json!(1), "{what}: {s}");
        assert_eq!(s["circular"], json!([true]), "{what}");
        let len = s["lengths"][0].as_u64().unwrap() as i64;
        assert!((len - genome.len() as i64).abs() <= 20, "{what}: {len} bp");
        let m = &molecules(dir)[0];
        assert!(contained(m, genome) > 0.99, "{what}: {:.4}", contained(m, genome));
    }

    #[test]
    fn partly_covered_reads_at_another_depth_are_left_out() {
        // recruited: a 20 kb genome at 50x; partial: 10 reads of it, 10 of a genome seen once
        let (a, other) = (seq(20_000, 5), seq(60_000, 6));
        let circ = [a.as_slice(), &a[..4000]].concat();
        let recruited: Vec<Vec<u8>> = (0..20_000).step_by(80).map(|s| circ[s..s + 4000].to_vec()).collect();
        let mut partial: Vec<&[u8]> = (0..10).map(|i| &circ[i * 1500..i * 1500 + 4000]).collect();
        partial.extend((0..10).map(|i| &other[i * 6000..i * 6000 + 4000]));
        let keep = at_target_depth(&recruited, &partial);
        assert_eq!(keep, [vec![true; 10], vec![false; 10]].concat());
    }

    #[test]
    fn with_nothing_recruited_the_partly_covered_reads_are_compared_with_one_another() {
        // 40 reads of a 20 kb genome every 500 bp (8x among themselves), and 10 NUMT reads:
        // 1.5 kb of it in 2.5 kb of a single-copy nuclear flank
        let (a, other) = (seq(20_000, 5), seq(60_000, 6));
        let circ = [a.as_slice(), &a[..4000]].concat();
        let mut partial: Vec<Vec<u8>> = (0..40).map(|i| circ[i * 500..i * 500 + 4000].to_vec()).collect();
        partial.extend((0..10).map(|i| {
            [&a[i * 1500..i * 1500 + 1500], &other[i * 6000..i * 6000 + 2500]].concat()
        }));
        let refs: Vec<&[u8]> = partial.iter().map(Vec::as_slice).collect();
        assert_eq!(at_target_depth(&[], &refs), [vec![true; 40], vec![false; 10]].concat());
        // all of one depth: all kept
        assert_eq!(at_target_depth(&[], &refs[..40]), vec![true; 40]);
        assert_eq!(at_target_depth(&[], &[]), Vec::<bool>::new());
    }

    #[test]
    fn short_tandem_repeats_are_masked_and_the_rest_is_kept() {
        let flank = seq(200, 9);
        let ga = b"GA".repeat(20);
        let mut s = [flank.as_slice(), &ga, &flank, b"C", &b"T".repeat(32), b"C", &flank].concat();
        let n = mask_tandem(&mut s);
        assert_eq!(n, 40 + 32, "{}", String::from_utf8_lossy(&s));
        assert_eq!(&s[..200], flank.as_slice());
        assert!(s[200..240].iter().all(|&b| b == b'N'));
        assert_eq!(&s[240..440], flank.as_slice());
        // runs shorter than a recruitment k-mer stay
        let mut t = [flank.as_slice(), b"C", &b"GA".repeat(10), b"C", &flank].concat();
        assert_eq!(mask_tandem(&mut t), 0);
        // period 6
        let mut u = [flank.as_slice(), &b"ACGTTG".repeat(5), &flank].concat();
        assert!((30..=36).contains(&mask_tandem(&mut u)));
    }

    #[test]
    fn a_microsatellite_in_the_bait_does_not_bring_in_nuclear_microsatellite_reads() {
        // (GA)n in the mitochondrion's seed gap, so only round 2's bait of reads holds it, and 30
        // nuclear reads that are mostly (GA)n
        let dir = tmpdir("ga");
        let mut s = sample(&dir, 0.05);
        let ga = b"GA".repeat(30);
        s.mito.splice(12_000..12_000, ga.iter().copied());
        let mut rng = Rng(45);
        let mut reads = long_reads(&s.mito, 8000, 130, 0.05, "m", &mut rng);
        reads.extend(long_reads(&s.plastid, 8000, 53, 0.05, "p", &mut rng));
        let nuclear = seq(400_000, 33);
        reads.extend((0..30).map(|i| {
            let r = [&nuclear[i * 9000..i * 9000 + 1000], b"GA".repeat(3500).as_slice()].concat();
            (format!("g{i}"), noisy(&r, 0.02, &mut rng))
        }));
        fasta(&s.long, &reads);
        let out = dir.join("out");
        let mt = format!("mitochondrion={}", s.mt_seed.display());
        let pt = format!("plastid={}", s.pt_seed.display());
        let o = options(&["--organelle", "mitochondrion", "--out", out.to_str().unwrap(), "--seeds", &mt, "--seeds", &pt]);
        let m = run(&[s.long.clone()], None, &o).unwrap();
        let recruited = fs::read_to_string(out.join("recruit/round2/mitochondrion.fastq")).unwrap();
        assert!(!recruited.lines().any(|l| l.starts_with("@g")), "nuclear (GA)n reads recruited");
        assert!(m["long_read"]["corrections"][0]["tandem_masked_bases"].as_u64().unwrap() > 40);
        assert_genome(&out, &s.mito, "mitochondrion with a microsatellite");
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn deep_reads_are_corrected_down_to_the_depth_cap() {
        let dir = tmpdir("cap");
        let g = seq(5_000, 7);
        let circ = [g.as_slice(), &g[..2000]].concat();
        let deep: Vec<(String, Vec<u8>)> =
            (0..5000).step_by(5).map(|s| (format!("r{s}"), circ[s..s + 2000].to_vec())).collect();
        let path = dir.join("deep.fa");
        fasta(&path, &deep);
        let (reads, cap) = cap_depth(&[path.clone()], &dir.join("capped.fa"), 0, false).unwrap();
        assert_eq!(reads, vec![dir.join("capped.fa")]);
        let depth = cap["depth"].as_f64().unwrap();
        assert!((350.0..=400.0).contains(&depth), "{cap}");
        let n = cap["kept_reads"].as_u64().unwrap() as f64;
        let expected = 1000.0 * CORRECT_MAX_DEPTH / depth;
        assert!((n - expected).abs() < 0.15 * expected, "{n} reads kept, {expected} expected");
        assert_eq!(read_seqs(&reads[0]).unwrap().len() as f64, n);
        // shallow reads go in as they are
        fasta(&path, &deep.iter().step_by(20).cloned().collect::<Vec<_>>());
        let (reads, cap) = cap_depth(&[path.clone()], &dir.join("capped2.fa"), 0, false).unwrap();
        assert_eq!(reads, vec![path]);
        assert_eq!(cap["kept_fraction"], json!(1.0));
        assert!(!dir.join("capped2.fa").exists());
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn an_organelle_at_the_recruitment_cap_takes_no_further_round() {
        // the plastid's 3 Mb of reads pass a 2.5 Mb cap in round 1; the mitochondrion's seed gap
        // still needs round 2
        let dir = tmpdir("capped");
        let s = sample(&dir, 0.05);
        let out = dir.join("out");
        let mt = format!("mitochondrion={}", s.mt_seed.display());
        let pt = format!("plastid={}", s.pt_seed.display());
        let o = options(&[
            "--organelle", "both", "--out", out.to_str().unwrap(), "--seeds", &mt, "--seeds", &pt,
            "--recruit-max-bases", "2500000",
        ]);
        let report = run(&[s.long.clone()], None, &o).unwrap();
        assert_eq!(report["failed"], json!([]));
        let p = read_json(&out.join("plastid/summary.json")).unwrap();
        let rounds = p["long_read"]["rounds"].as_array().unwrap();
        assert_eq!(rounds[0]["sampled_by"], "max_bases", "{rounds:?}");
        assert_eq!(rounds[0]["used"], json!(true));
        assert_eq!(rounds[1]["used"], json!(false));
        assert_eq!(rounds[1]["capped_before"], json!(true));
        assert_eq!(rounds[1]["bait"], "seeds + corrected reads", "competitive read bait for a capped organelle");
        let purposes: Vec<&Value> =
            p["long_read"]["corrections"].as_array().unwrap().iter().map(|c| &c["purpose"]).collect();
        assert_eq!(purposes, [&json!("assembly")]);
        assert!(p["long_read"]["assembled_reads"].as_str().unwrap().ends_with("correct/plastid.fasta"));
        assert_genome(&out.join("plastid"), &s.plastid, "capped plastid");
        let m = read_json(&out.join("mitochondrion/summary.json")).unwrap();
        assert_eq!(m["long_read"]["rounds"][1]["used"], json!(true));
        assert_genome(&out.join("mitochondrion"), &s.mito, "mitochondrion beside a capped plastid");
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn round_growth_uses_untouched_seed_coverage_and_uncapped_bases() {
        let pass = |bases: u64, anchors: u64| json!({
            "recruited_bases": bases, "seed_anchor_kmers": anchors, "kept_bases": 725_190_000,
        });
        let before = pass(725_190_000, 1000);
        let jump = pass(3_756_220_000, 1000);
        assert!(!round_exceeds_anchor_support(None, &jump, true));
        assert!(round_exceeds_anchor_support(Some(&before), &jump, true));
        assert!(round_exceeds_anchor_support(Some(&before), &pass(3_756_220_000, 1100), true));
        assert!(!round_exceeds_anchor_support(Some(&before), &pass(3_756_220_000, 1500), true));
        assert!(!round_exceeds_anchor_support(Some(&pass(0, 0)), &pass(1, 1), true));
        // Without a low single-copy peak the outer loop is unguarded, as before the policy.
        assert!(!round_exceeds_anchor_support(Some(&before), &jump, false));
        // A capped round reports no breadth: not evidence against growth.
        let unmeasured = json!({ "recruited_bases": 3_756_220_000u64, "seed_anchor_kmers": null });
        assert!(!round_exceeds_anchor_support(Some(&before), &unmeasured, true));
    }

    #[test]
    fn a_round_is_used_only_when_it_adds_a_twentieth() {
        assert!(round_grew(None, 0));
        assert!(round_grew(Some(1000), 1050));
        assert!(!round_grew(Some(1000), 1049));
        assert!(!round_grew(Some(1000), 900));
        assert!(!round_grew(Some(0), 0), "nothing twice");
        assert!(round_grew(Some(0), 1));
    }

    #[test]
    fn a_bait_correction_failure_does_not_discard_the_other_organelle() {
        let dir = tmpdir("bait-isolation");
        let s = sample(&dir, 0.05);
        let out = dir.join("out");
        // A directory at the output FASTA path forces an I/O failure only for MT.
        fs::create_dir_all(out.join("correct/round1/mitochondrion.bait.fasta")).unwrap();
        let mt = format!("mitochondrion={}", s.mt_seed.display());
        let pt = format!("plastid={}", s.pt_seed.display());
        let o = options(&["--organelle", "both", "--out", out.to_str().unwrap(), "--seeds", &mt, "--seeds", &pt]);
        let err = run(&[s.long.clone()], None, &o).unwrap_err();
        assert!(format!("{err:#}").contains("mitochondrion failed"));
        let summary = read_json(&out.join("summary.json")).unwrap();
        assert_eq!(summary["failed"], json!(["mitochondrion"]));
        assert!(summary["organelles"]["mitochondrion"]["error"].as_str().unwrap().contains("bait correction"));
        assert!(out.join("plastid/summary.json").is_file());
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn assembly_correction_failure_is_isolated_with_and_without_short_reads() {
        for hybrid in [false, true] {
            let dir = tmpdir(if hybrid { "hybrid-isolation" } else { "self-isolation" });
            let s = sample(&dir, 0.05);
            let out = dir.join("out");
            let blocked = if hybrid { "correct/hybrid/mitochondrion.fasta" } else { "correct/mitochondrion.fasta" };
            fs::create_dir_all(out.join(blocked)).unwrap();
            let mt = format!("mitochondrion={}", s.mt_seed.display());
            let pt = format!("plastid={}", s.pt_seed.display());
            let o = options(&["--organelle", "both", "--out", out.to_str().unwrap(), "--seeds", &mt, "--seeds", &pt]);
            let (s1, s2) = (dir.join("short_1.fa"), dir.join("short_2.fa"));
            let mut a = Vec::new(); let mut b = Vec::new();
            for (tag, genome) in [("m", &s.mito), ("p", &s.plastid)] {
                let circ = [genome.as_slice(), &genome[..400]].concat();
                for (i, st) in (0..genome.len()).step_by(20).enumerate() {
                    let f = &circ[st..st+400];
                    a.push((format!("{tag}{i}"), f[..150].to_vec()));
                    b.push((format!("{tag}{i}"), crate::evidence::revcomp(&f[250..])));
                }
            }
            fasta(&s1, &a); fasta(&s2, &b);
            let short_files = [s1, s2];
            let short = hybrid.then_some(Short { reads: &short_files, max_bases: 0 });
            let err = run(&[s.long.clone()], short, &o).unwrap_err();
            assert!(format!("{err:#}").contains("mitochondrion failed"));
            let summary = read_json(&out.join("summary.json")).unwrap();
            assert_eq!(summary["failed"], json!(["mitochondrion"]));
            let reason = summary["organelles"]["mitochondrion"]["error"].as_str().unwrap();
            assert!(reason.contains(if hybrid { "hybrid correction" } else { "self correction for assembly" }), "{reason}");
            assert!(out.join("plastid/summary.json").is_file());
            fs::remove_dir_all(&dir).ok();
        }
    }

    #[test]
    fn missing_and_nonfile_recruit_outputs_are_errors_but_empty_files_are_valid() {
        let dir = tmpdir("required_recruit_outputs");
        let p = dir.join("numt_candidates.fastq");
        let seeds = BTreeMap::new();
        assert!(read_seqs(&p).is_err());
        assert!(split_partial(&dir, 21, &seeds, &[], 0, 1, false, 1).is_err());
        fs::create_dir(&p).unwrap();
        assert!(read_seqs(&p).is_err());
        assert!(split_partial(&dir, 21, &seeds, &[], 0, 1, false, 1).is_err());
        fs::remove_dir(&p).unwrap();
        fs::write(&p, b"").unwrap();
        assert!(read_seqs(&p).unwrap().is_empty());
        assert!(split_partial(&dir, 21, &seeds, &[], 0, 1, false, 1).unwrap().is_empty());
        assert!(split_partial(&dir, 21, &seeds, &[], 0, 1, true, 1).unwrap().is_empty());
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn hybrid_masking_failure_is_isolated() {
        let dir = tmpdir("hybrid_mask_failure");
        let s = sample(&dir, 0.05);
        let out = dir.join("out");
        fs::create_dir_all(out.join("correct/mitochondrion.masked.fasta")).unwrap();
        let mt = format!("mitochondrion={}", s.mt_seed.display());
        let pt = format!("plastid={}", s.pt_seed.display());
        let o = options(&["--organelle", "both", "--out", out.to_str().unwrap(), "--seeds", &mt, "--seeds", &pt]);
        let s1 = dir.join("short.fa");
        let short_reads = vec![("s0".to_string(), s.plastid[..150].to_vec())];
        fasta(&s1, &short_reads);
        let short_files = [s1];
        let err = run(&[s.long.clone()], Some(Short { reads: &short_files, max_bases: 0 }), &o).unwrap_err();
        assert!(format!("{err:#}").contains("mitochondrion failed"));
        let report = read_json(&out.join("summary.json")).unwrap();
        assert_eq!(report["failed"], json!(["mitochondrion"]));
        assert!(report["organelles"]["mitochondrion"]["error"].as_str().unwrap().contains("masking corrected reads"));
        assert!(out.join("plastid/summary.json").is_file());
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn noisy_long_reads_give_both_organelles_and_the_second_round_closes_the_seed_gap() {
        let dir = tmpdir("ont");
        let s = sample(&dir, 0.05);
        let out = dir.join("out");
        let mt = format!("mitochondrion={}", s.mt_seed.display());
        let pt = format!("plastid={}", s.pt_seed.display());
        let o = options(&["--organelle", "both", "--out", out.to_str().unwrap(), "--seeds", &mt, "--seeds", &pt]);
        let report = run(&[s.long.clone()], None, &o).unwrap();
        assert_eq!(report["failed"], json!([]));
        assert_genome(&out.join("mitochondrion"), &s.mito, "mitochondrion");
        assert_genome(&out.join("plastid"), &s.plastid, "plastid");
        let m = read_json(&out.join("mitochondrion/summary.json")).unwrap();
        assert_eq!(m["read_type"], "ont");
        assert_eq!(m["read_set"], "whole_genome");
        assert_eq!(m["seed_database"]["source"], "custom");
        let rounds = m["long_read"]["rounds"].as_array().unwrap();
        assert_eq!(rounds.len(), 2);
        assert_eq!(rounds[1]["used"], json!(true), "the reads across the gap came in round 2");
        assert!(rounds[1]["recruited_bases"].as_u64() > rounds[0]["recruited_bases"].as_u64());
        assert!(m["long_read"]["assembled_reads"].as_str().unwrap().ends_with("correct/mitochondrion.fasta"));
        // nothing nuclear was recruited: a read every 130 bp of a 30 kb genome
        assert!(m["recruited_reads"].as_u64().unwrap() <= 231, "{}", m["recruited_reads"]);
        assert_eq!(m["short_read_evidence"], Value::Null);
        assert!(out.join("mitochondrion/assessment.json").is_file());
        assert!(out.join("summary.json").is_file());
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_seed_of_genes_only_covers_no_read_and_the_partly_covered_reads_take_over() {
        // the mitochondrial seed is five 2.5 kb "genes" every 6 kb: no 8 kb read is 80% seed
        // (a multi-species library and a plant mitochondrion; ZM4's ONT: none in 12 Gb)
        let dir = tmpdir("genes");
        let s = sample(&dir, 0.05);
        let genes: Vec<(String, Vec<u8>)> = (0..5)
            .map(|i| (format!("gene{i}"), s.mito[i * 6000..i * 6000 + 2500].to_vec()))
            .collect();
        fasta(&s.mt_seed, &genes);
        let out = dir.join("out");
        let mt = format!("mitochondrion={}", s.mt_seed.display());
        let pt = format!("plastid={}", s.pt_seed.display());
        let o = options(&["--organelle", "mitochondrion", "--out", out.to_str().unwrap(), "--seeds", &mt, "--seeds", &pt]);
        let m = run(&[s.long.clone()], None, &o).unwrap();
        let rounds = m["long_read"]["rounds"].as_array().unwrap();
        assert_eq!(rounds[0]["recruited_reads"], json!(0), "{rounds:?}");
        assert!(rounds[1]["recruited_reads"].as_u64().unwrap() > 200, "{rounds:?}");
        assert_eq!(m["long_read"]["corrections"][0]["purpose"], "bait");
        assert!(m["long_read"]["corrections"][0]["partial_reads"].as_u64().unwrap() > 200);
        assert_genome(&out, &s.mito, "mitochondrion from genes");
        // with one round there is nothing to assemble, and the run says why
        let o = options(&[
            "--organelle", "mitochondrion", "--out", dir.join("out1").to_str().unwrap(), "--seeds", &mt,
            "--seeds", &pt, "--recruit-rounds", "1",
        ]);
        let e = run(&[s.long.clone()], None, &o).unwrap_err().to_string();
        assert!(e.contains("more --recruit-rounds"), "{e}");
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn one_round_leaves_the_seed_gap_open() {
        let dir = tmpdir("ont1");
        let s = sample(&dir, 0.05);
        let out = dir.join("out");
        let mt = format!("mitochondrion={}", s.mt_seed.display());
        let pt = format!("plastid={}", s.pt_seed.display());
        let o = options(&[
            "--organelle", "mitochondrion", "--out", out.to_str().unwrap(), "--seeds", &mt,
            "--seeds", &pt, "--recruit-rounds", "1",
        ]);
        let m = run(&[s.long.clone()], None, &o).unwrap();
        assert_eq!(m["long_read"]["rounds"].as_array().unwrap().len(), 1);
        assert_ne!(m["circular"], json!([true]), "no read crosses 11,600-12,400: {m}");
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn high_error_reads_are_recognised_by_subread_names_or_quality() {
        let dir = std::env::temp_dir().join(format!("ovasm-high-error-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let write = |name: &str, recs: &[(String, String)]| {
            let p = dir.join(name);
            let mut w = fs::File::create(&p).unwrap();
            for (id, q) in recs {
                let seq = "ACGT".repeat(q.len() / 4 + 1)[..q.len()].to_string();
                writeln!(w, "@{id}\n{seq}\n+\n{q}").unwrap();
            }
            p
        };
        let q = |c: char, n: usize| std::iter::repeat(c).take(n).collect::<String>();
        // PacBio RS II subreads, qualities all '!'... still CLR by name
        let clr: Vec<_> = (0..50).map(|i| (format!("m150707_013206_42199_c100823782550000001823176011241540_s1_p0/{i}/0_{}", 800 + i), q('!', 40))).collect();
        assert!(high_error(&[write("clr.fq", &clr)]).unwrap().unwrap().contains("subreads"));
        // Q 9 noise (CLR/early ONT): high-error; Q 13 (ONT R9): not; one value everywhere (FASTA as FASTQ): not
        let mixed = |a: char, b: char| (0..50).map(|i| (format!("read{i}"), format!("{}{}", q(a, 20), q(b, 20)))).collect::<Vec<_>>();
        assert!(high_error(&[write("q9.fq", &mixed('&', '/'))]).unwrap().is_some()); // Q 5 and Q 14
        assert!(high_error(&[write("q13.fq", &mixed('.', '.'))]).unwrap().is_none()); // uniform Q 13
        assert!(high_error(&[write("q13b.fq", &mixed('-', '/'))]).unwrap().is_none()); // Q 12 and 14
        assert!(high_error(&[write("i.fq", &mixed('I', 'I'))]).unwrap().is_none());
        // Sequel subreads through SRA: SRA names, every quality '!'
        let sra: Vec<_> = (0..50).map(|i| (format!("SRR12474143.{i} {i}/1"), q('!', 40))).collect();
        assert!(high_error(&[write("sra.fq", &sra)]).unwrap().unwrap().contains("Phred 0"));
        let fa = dir.join("r.fa");
        fs::write(&fa, ">r1\nACGTACGT\n").unwrap();
        assert!(high_error(&[fa]).unwrap().is_none());
        assert!(is_subread_name(b"m54006_160523_011311/4194370/0_12039 RQ=0.8"));
        assert!(!is_subread_name(b"m54006_160523_011311/4194370/ccs"));
        assert!(!is_subread_name(b"SRR3743363.1"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn hybrid_reads_correct_with_the_short_reads_and_check_the_graph_with_both() {
        let dir = tmpdir("hybrid");
        let s = sample(&dir, 0.08);
        // 2 x 150 bp pairs of 400 bp fragments, every 20 bp of each genome; nuclear ones every 400
        let mut m1 = Vec::new();
        let mut m2 = Vec::new();
        for (tag, g, step) in [("m", &s.mito, 20), ("p", &s.plastid, 20)] {
            let circ = [g.as_slice(), &g[..400]].concat();
            for (i, st) in (0..g.len()).step_by(step).enumerate() {
                let f = &circ[st..st + 400];
                m1.push((format!("{tag}{i}"), f[..150].to_vec()));
                m2.push((format!("{tag}{i}"), crate::evidence::revcomp(&f[250..])));
            }
        }
        let (s1, s2) = (dir.join("short_1.fa"), dir.join("short_2.fa"));
        fasta(&s1, &m1);
        fasta(&s2, &m2);
        let out = dir.join("out");
        let mt = format!("mitochondrion={}", s.mt_seed.display());
        let pt = format!("plastid={}", s.pt_seed.display());
        let o = options(&["--organelle", "mitochondrion", "--out", out.to_str().unwrap(), "--seeds", &mt, "--seeds", &pt]);
        let short = Short { reads: &[s1, s2], max_bases: 0 };
        run(&[s.long.clone()], Some(short), &o).unwrap();
        assert_genome(&out, &s.mito, "hybrid mitochondrion");
        let m = read_json(&out.join("summary.json")).unwrap();
        assert_eq!(m["read_type"], "ont_hybrid");
        let corrections = m["long_read"]["corrections"].as_array().unwrap();
        assert_eq!(corrections.last().unwrap()["hybrid"], json!(true));
        // by path components: the separator is the platform's
        let assembled = Path::new(m["long_read"]["assembled_reads"].as_str().unwrap());
        assert!(assembled.ends_with(Path::new("hybrid").join("mitochondrion.fasta")));
        assert!(m["long_read"]["short_reads"]["kept_reads"].as_u64().unwrap() >= 2 * 1400);
        // the homopolymer runs are judged from the short reads, not the uncorrected long ones
        assert_eq!(m["homopolymer_polish"]["reads_used"], "short reads");
        assert!(out.join("evidence.short.json").is_file());
        assert!(m["short_read_evidence"]["links"].as_u64().is_some());
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn target_reads_of_both_organelles_and_zero_rounds_are_refused() {
        let dir = tmpdir("refuse");
        let reads = dir.join("r.fa");
        fasta(&reads, &[("r".into(), seq(1000, 1))]);
        let out = dir.join("out");
        let o = options(&["--organelle", "both", "--out", out.to_str().unwrap(), "--read-set", "target"]);
        assert!(run(&[reads.clone()], None, &o).unwrap_err().to_string().contains("one organelle"));
        let o = options(&["--organelle", "plastid", "--out", out.to_str().unwrap(), "--recruit-rounds", "0"]);
        assert!(run(&[reads], None, &o).unwrap_err().to_string().contains("at least 1"));
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn cross_organelle_partial_filter_drops_downsampled_donor_leaks_and_rescues_crossing_reads() {
        // Mito (12 kb) and plastid (16 kb) share a 5 kb MTPT; plastid is 20x deeper in the WGS
        // library (600x vs 30x) but downsampled to sampling_fraction = 0.2 (120x raw in file).
        let mut mito = seq(12_000, 901);
        let mut plastid = seq(16_000, 902);
        let mtpt = seq(5_000, 903);
        mito[4_000..9_000].copy_from_slice(&mtpt);
        plastid[5_000..10_000].copy_from_slice(&mtpt);
        for p in (4_060..8_940).step_by(120) {
            mito[p] = if mito[p] == b'A' { b'C' } else { b'A' };
        }
        let tile_noisy = |g: &[u8], step: usize, len: usize, seed0: u64| -> Vec<Vec<u8>> {
            let circ = [g, &g[..len]].concat();
            (0..g.len())
                .step_by(step)
                .enumerate()
                .map(|(i, st)| noisy(&circ[st..st + len], 0.05, &mut Rng(seed0 + i as u64)))
                .collect()
        };
        let mt_rec = tile_noisy(&mito, 100, 3_000, 1_000); // ~30x
        let pt_rec = tile_noisy(&plastid, 25, 3_000, 5_000); // ~120x raw, fraction 0.2 => ~600x true

        // 1) Pure plastid read spanning plastid + MTPT (7 kb), misassigned to mito (0): must drop.
        let pure_pt = noisy(&plastid[3_500..10_500], 0.05, &mut Rng(9_001));
        // 2) Genuine crossing mito read: 2.8 kb mt_own + 4.5 kb MTPT (median k-mer sits in MTPT!): must rescue!
        let crossing_mt = noisy(&mito[1_200..8_500], 0.05, &mut Rng(9_002));
        // 3) Pure mt_own read (4 kb): must keep.
        let pure_mt = noisy(&mito[0..4_000], 0.05, &mut Rng(9_003));
        // 4) NUMT + MTPT read: 2.8 kb nuclear + 4.5 kb MTPT: must drop!
        let mut numt_mtpt = seq(2_800, 999);
        numt_mtpt.extend_from_slice(&mito[4_000..8_500]);
        let numt_mtpt = noisy(&numt_mtpt, 0.05, &mut Rng(9_004));

        let partial = [
            (pure_pt.as_slice(), 0usize),
            (crossing_mt.as_slice(), 0usize),
            (pure_mt.as_slice(), 0usize),
            (numt_mtpt.as_slice(), 0usize),
        ];
        let keep = filter_cross_organelle_partials(
            &[mt_rec, pt_rec],
            &[1.0, 0.2],
            &partial,
            2_000,
        );
        assert_eq!(keep, vec![false, true, true, false], "keep={keep:?}");
    }

    #[test]
    fn ont_r10_fastq_auto_runs_phased_overlap_ec_while_hybrid_keeps_legacy() {
        let dir = tmpdir("ont_r10_e2e");
        // 24 kb circular mitochondrion carrying two 1.8 kb diverged repeat copies (6 SNPs apart)
        // and 3 forward-strand CpG methylation hotspots, sequenced as R10.4.1 FASTQ (~1.2% noise).
        let mut mito = seq(24_000, 3_101);
        let copy1 = seq(1_800, 3_102);
        let mut copy2 = copy1.clone();
        for &p in &[200usize, 500, 800, 1_100, 1_400, 1_650] {
            copy2[p] = if copy2[p] == b'A' { b'G' } else { b'A' };
        }
        mito[2_000..3_800].copy_from_slice(&copy1);
        mito[13_000..14_800].copy_from_slice(&copy2);
        for &mp in &[6_000usize, 10_000, 19_000] {
            mito[mp] = b'C';
            mito[mp + 1] = b'G';
        }

        let plastid = seq(16_000, 3_103);
        let mut rng = Rng(3_104);
        let sim_fastq = |genome: &[u8], len: usize, step: usize, tag: &str, meth: &[usize], rng: &mut Rng| -> String {
            let circ = [genome, &genome[..len]].concat();
            let mut buf = String::new();
            for (i, st) in (0..genome.len()).step_by(step).enumerate() {
                let is_fwd = i % 3 != 0;
                let mut truth = circ[st..st + len].to_vec();
                if is_fwd {
                    for &mp in meth {
                        for off in [mp, mp + genome.len()] {
                            if off >= st && off < st + len && rng.unit() < 0.70 {
                                truth[off - st] = b'T';
                            }
                        }
                    }
                }
                let (mut s, mut q) = (Vec::with_capacity(len + 32), Vec::with_capacity(len + 32));
                for &b in &truth {
                    let u = rng.unit();
                    if u < 0.006 {
                        let alt = if b == b'A' { b'C' } else { b'A' };
                        s.push(alt);
                        q.push(b'+'); // Q10
                    } else if u < 0.010 {
                        s.push(b);
                        q.push(b'9'); // Q24
                        s.push(b);
                        q.push(b','); // Q11
                    } else if u < 0.012 {
                        continue;
                    } else {
                        s.push(b);
                        q.push(b'9'); // Q24
                    }
                }
                if !is_fwd {
                    s = crate::evidence::revcomp(&s);
                    q.reverse();
                }
                buf.push_str(&format!(
                    "@{tag}{i}\n{}\n+\n{}\n",
                    std::str::from_utf8(&s).unwrap(),
                    std::str::from_utf8(&q).unwrap()
                ));
            }
            buf
        };

        let fq_path = dir.join("r10.fastq");
        let mut fq = sim_fastq(&mito, 6_000, 100, "m", &[6_000, 10_000, 19_000], &mut rng);
        fq.push_str(&sim_fastq(&plastid, 6_000, 120, "p", &[], &mut rng));
        fs::write(&fq_path, fq).unwrap();

        let (mt_seed, pt_seed) = (dir.join("mt_seed.fa"), dir.join("pt_seed.fa"));
        fasta(
            &mt_seed,
            &[
                ("mt_a".into(), mito[..8_000].to_vec()),
                ("mt_b".into(), mito[11_000..].to_vec()),
            ],
        );
        fasta(&pt_seed, &[("pt".into(), plastid.clone())]);

        let out_ont = dir.join("out_ont");
        let mt_arg = format!("mitochondrion={}", mt_seed.display());
        let pt_arg = format!("plastid={}", pt_seed.display());
        let o = options(&[
            "--organelle",
            "mitochondrion",
            "--out",
            out_ont.to_str().unwrap(),
            "--seeds",
            &mt_arg,
            "--seeds",
            &pt_arg,
        ]);
        run(&[fq_path.clone()], None, &o).unwrap();
        assert_genome(&out_ont, &mito, "R10 mitochondrion");
        let m = read_json(&out_ont.join("summary.json")).unwrap();
        let corrs = m["long_read"]["corrections"].as_array().unwrap();
        assert!(corrs.iter().all(|c| c["chemistry"] == "r10"), "{corrs:?}");
        assert_eq!(m["k"], json!(ASSEMBLE_K_R10));
        assert_eq!(m["homopolymer_polish"]["reads_used"], "r10 phased consensus");
        let mol = &molecules(&out_ont)[0];
        assert_eq!(mol.len(), mito.len());
        assert_eq!(contained(&mito, mol), 1.0, "exact 24 kb circular reconstruction");
        assert_eq!(contained(&copy1, mol), 1.0, "copy1 homogenized");
        assert_eq!(contained(&copy2, mol), 1.0, "copy2 homogenized");

        // Verify `run hybrid` on the exact same R10 FASTQ preserves `legacy` EC!
        let (s1, s2) = (dir.join("sr_1.fa"), dir.join("sr_2.fa"));
        let mut a = Vec::new();
        let mut b = Vec::new();
        let circ = [mito.as_slice(), &mito[..400]].concat();
        for (i, st) in (0..mito.len()).step_by(20).enumerate() {
            let f = &circ[st..st + 400];
            a.push((format!("s{i}"), f[..150].to_vec()));
            b.push((format!("s{i}"), crate::evidence::revcomp(&f[250..])));
        }
        fasta(&s1, &a);
        fasta(&s2, &b);
        let out_hyb = dir.join("out_hyb");
        let o_hyb = options(&[
            "--organelle",
            "mitochondrion",
            "--out",
            out_hyb.to_str().unwrap(),
            "--seeds",
            &mt_arg,
            "--seeds",
            &pt_arg,
        ]);
        let short_arr = [s1, s2];
        run(&[fq_path], Some(Short { reads: &short_arr, max_bases: 0 }), &o_hyb).unwrap();
        let mh = read_json(&out_hyb.join("summary.json")).unwrap();
        let hyb_corrs = mh["long_read"]["corrections"].as_array().unwrap();
        assert!(hyb_corrs.iter().all(|c| c["chemistry"] == "legacy"), "{hyb_corrs:?}");

        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn read_depths_noisy_and_cap_depth_handle_deep_and_shallow_clr() {
        let dir = tmpdir("clr_cap");
        let g = seq(5_000, 701);
        let circ = [g.as_slice(), &g[..2_000]].concat();
        let mut rng = Rng(702);

        let mut deep: Vec<(String, Vec<u8>)> = Vec::with_capacity(3_750);
        for i in 0..3_750usize {
            let st = (i * 2) % g.len();
            let mut r = noisy(&circ[st..st + 2_000], 0.13, &mut rng);
            let bucket = (i / 10) as u64;
            let err = seq(20, 9_000 + bucket);
            if r.len() > 200 {
                r[50..70].copy_from_slice(&err);
            }
            deep.push((format!("m1/{i}/0_2000"), r));
        }
        let deep_refs: Vec<&[u8]> = deep.iter().map(|r| r.1.as_slice()).collect();
        let est = read_depths_noisy(&deep_refs);
        let med = depth_quantile(&est, 0.5).unwrap();
        assert!(
            (1_000.0..=2_200.0).contains(&med),
            "1,500x CLR depth must not collapse to recurrent error tail: med={med}"
        );
        let deep_path = dir.join("deep_clr.fa");
        fasta(&deep_path, &deep);
        let (reads, cap) = cap_depth(&[deep_path], &dir.join("capped_clr.fa"), 0, true).unwrap();
        assert_eq!(reads, vec![dir.join("capped_clr.fa")]);
        let kept_frac = cap["kept_fraction"].as_f64().unwrap();
        assert!((kept_frac - HIGH_ERROR_CORRECT_MAX_DEPTH / cap["depth"].as_f64().unwrap()).abs() < 1e-6);
        assert!(kept_frac < 0.30, "expected downsampling to ~280x, kept_fraction={kept_frac}");

        let shallow: Vec<(String, Vec<u8>)> = (0..100usize)
            .map(|i| {
                let st = (i * 50) % g.len();
                (format!("m1/{i}/0_2000"), noisy(&circ[st..st + 2_000], 0.13, &mut rng))
            })
            .collect();
        let shallow_path = dir.join("shallow_clr.fa");
        fasta(&shallow_path, &shallow);
        let (s_reads, s_cap) = cap_depth(&[shallow_path.clone()], &dir.join("capped_shallow.fa"), 0, true).unwrap();
        assert_eq!(s_reads, vec![shallow_path]);
        assert_eq!(s_cap["kept_fraction"], json!(1.0));
        assert!(!dir.join("capped_shallow.fa").exists());

        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn mask_tandem_high_error_drops_satellite_and_telomere_preserves_2_copy_repeat() {
        let dir = tmpdir("clr_mask");
        let sat177 = seq(177, 811).repeat(30);
        let tel_f = b"TTTAGGG".repeat(200);
        let tel_r = b"CCCTAAA".repeat(200);
        let mut imp_hp = b"C".repeat(400);
        for i in (5..400).step_by(8) {
            imp_hp[i] = b'A';
        }
        let rep2k = seq(2_000, 812);
        let org = [
            seq(2_000, 813),
            rep2k.clone(),
            seq(2_000, 814),
            rep2k,
            seq(2_000, 815),
        ]
        .concat();

        let src = dir.join("bait.fa");
        let dst = dir.join("bait.masked.fa");
        // Noisy satellite leaving scattered <=120 bp unmasked islands totaling >300 bp must still drop.
        let mut noisy_sat = sat177.clone();
        for (idx, off) in (100..2000).step_by(350).enumerate() {
            let island = seq(120, 820 + idx as u64);
            noisy_sat[off..off + 120].copy_from_slice(&island);
        }
        fasta(
            &src,
            &[
                ("sat177".into(), sat177),
                ("noisy_sat".into(), noisy_sat),
                ("tel_f".into(), tel_f),
                ("tel_r".into(), tel_r),
                ("imp_hp".into(), imp_hp),
                ("org_2copy".into(), org.clone()),
            ],
        );
        let (masked_bases, any_kept) = mask_tandem_high_error_fasta(&src, &dst).unwrap();
        assert!(any_kept);
        assert!(masked_bases > 5_000);
        let kept = read_seqs(&dst).unwrap();
        assert_eq!(kept.len(), 1, "only genuine organelle read should remain");
        assert_eq!(kept[0], org, "2-copy 2 kb repeat in genuine read must remain unmasked");

        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn high_error_defaults_to_five_recruit_rounds_while_ont_keeps_two() {
        let o = options(&["--organelle", "both", "--out", "/tmp/x"]);
        assert_eq!(o.recruit_rounds(false), 2);
        assert_eq!(o.recruit_rounds(true), 5);
        let o3 = options(&["--organelle", "both", "--out", "/tmp/x", "--recruit-rounds", "3"]);
        assert_eq!(o3.recruit_rounds(false), 3);
        assert_eq!(o3.recruit_rounds(true), 3);
        let o0 = options(&["--organelle", "both", "--out", "/tmp/x", "--recruit-rounds", "0"]);
        let dir = tmpdir("val0");
        let f = dir.join("r.fa");
        fs::write(&f, ">r\nACGT\n").unwrap();
        assert!(validate(&[f], None, &o0).is_err());
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn select_high_error_correct_ks_switches_at_150_mb_and_keeps_ont_empty() {
        assert!(select_high_error_correct_ks(&[], 500_000_000).is_empty());
        assert_eq!(
            select_high_error_correct_ks(&HIGH_ERROR_CORRECT_K, 129_600_000),
            vec![15, 25]
        );
        assert_eq!(
            select_high_error_correct_ks(&HIGH_ERROR_CORRECT_K, 150_000_000),
            vec![17, 25]
        );
        assert_eq!(
            select_high_error_correct_ks(&HIGH_ERROR_CORRECT_K, 288_000_000),
            vec![17, 25]
        );
    }

    #[test]
    fn effective_partial_max_bases_caps_high_error_later_rounds_only() {
        assert_eq!(effective_partial_max_bases(400_000_000, 1_700_000, false), 400_000_000);
        assert_eq!(effective_partial_max_bases(0, 230_000_000, false), 0);
        assert_eq!(effective_partial_max_bases(400_000_000, 0, true), 400_000_000);
        assert_eq!(effective_partial_max_bases(400_000_000, 230_000_000, true), 57_500_000);
        assert_eq!(effective_partial_max_bases(20_000_000, 230_000_000, true), 20_000_000);
    }

    #[test]
    fn high_error_partial_depth_rejects_low_share_chimeras_without_share_inflation() {
        // 150x 12 kb organelle CLR + 15%-organelle chimeric nuclear reads (1.8 kb org + 10.2 kb nuc).
        let g = seq(12_000, 911);
        let nuc = seq(200_000, 912);
        let mut rng = Rng(913);
        let recruited: Vec<Vec<u8>> = (0..150)
            .map(|_| noisy(&g, 0.13, &mut rng))
            .collect();
        let mut partial: Vec<Vec<u8>> = (0..10)
            .map(|_| noisy(&g, 0.13, &mut rng))
            .collect();
        for i in 0..10 {
            let mut ch = g[..1_800].to_vec();
            ch.extend_from_slice(&nuc[i * 15_000..i * 15_000 + 10_200]);
            partial.push(noisy(&ch, 0.13, &mut rng));
        }
        let partial_refs: Vec<&[u8]> = partial.iter().map(Vec::as_slice).collect();
        let keep = at_target_depth_share(
            &recruited,
            &partial_refs,
            true,
            HIGH_ERROR_R2_PARTIAL_DEPTH_SHARE,
            Some(HIGH_ERROR_R2_PARTIAL_MAX_P95_FOLD),
        );
        assert_eq!(keep[..10], vec![true; 10], "genuine organelle partials must survive");
        assert!(keep[10..].iter().all(|&k| !k), "15%-organelle chimeras must be rejected: {keep:?}");
    }

    #[test]
    fn read_depths_noisy_keeps_120x_clr_mt_uncapped_and_caps_1500x_pt() {
        let dir = tmpdir("clr_120x_vs_1500x");
        let g = seq(10_000, 921);
        let circ = [g.as_slice(), &g[..2_000]].concat();
        let mut rng = Rng(922);
        // 120x noisy MT-like pool (including 25% nuclear-chimera partials) must stay <= 280x.
        let mut mt_reads: Vec<(String, Vec<u8>)> = (0..600)
            .map(|i| {
                let st = (i * 16) % g.len();
                (format!("m1/{i}/0_2000"), noisy(&circ[st..st + 2_000], 0.13, &mut rng))
            })
            .collect();
        let nuc = seq(400_000, 923);
        for i in 0..200 {
            let mut ch = g[..400].to_vec();
            ch.extend_from_slice(&nuc[i * 1_600..i * 1_600 + 1_600]);
            mt_reads.push((format!("m1/c{i}/0_2000"), noisy(&ch, 0.13, &mut rng)));
        }
        let mt_path = dir.join("mt_120x.fa");
        fasta(&mt_path, &mt_reads);
        let (mt_out, mt_cap) = cap_depth(&[mt_path.clone()], &dir.join("mt_capped.fa"), 0, true).unwrap();
        assert_eq!(mt_out, vec![mt_path], "120x CLR MT + chimeras must not be downsampled: {mt_cap}");
        assert_eq!(mt_cap["kept_fraction"], json!(1.0));
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn noisy_kmer_threshold_ignores_noise_reads_and_resists_high_copy_majority() {
        let mut rng = Rng(931);
        let org = seq(2_000, 932);
        let rep = seq(2_000, 933);
        let mut seqs: Vec<Vec<u8>> = Vec::new();
        // ~33% 1x organelle (80 reads -> p95 ~25), ~67% high-copy repeat (200 reads -> p95 ~250), plus noise reads.
        for _ in 0..80 {
            seqs.push(noisy(&org, 0.12, &mut rng));
        }
        for _ in 0..200 {
            seqs.push(noisy(&rep, 0.12, &mut rng));
        }
        for i in 0..40 {
            seqs.push(seq(2_000, 10_000 + i));
        }
        let refs: Vec<&[u8]> = seqs.iter().map(Vec::as_slice).collect();
        let mut counts: rustc_hash::FxHashMap<u64, u32> = Default::default();
        for s in &refs {
            for km in depth_kmers(s) {
                *counts.entry(km).or_insert(0) += 1;
            }
        }
        let thr = noisy_kmer_threshold(&refs, &counts);
        assert!(
            thr <= 8,
            "q25(p95>=3) must stay low enough not to blind 1x organelle reads: thr={thr}"
        );
    }

    #[test]
    fn at_target_depth_share_drops_high_copy_repeats_and_keeps_1x_2x_ir() {
        let mut rng = Rng(941);
        let sc = seq(2_000, 942);
        let ir = seq(2_000, 943);
        let rep = seq(500, 944);
        let rep10: Vec<u8> = rep.repeat(10);

        // Case A (< 500 recruited reads): E6-3 must NOT enforce the upper p95 ceiling on small R1 sets.
        let mut rec_small: Vec<Vec<u8>> = (0..120).map(|_| noisy(&sc, 0.12, &mut rng)).collect();
        for _ in 0..80 {
            rec_small.push(noisy(&ir, 0.12, &mut rng));
        }
        let mut part_small: Vec<Vec<u8>> = Vec::new();
        for _ in 0..60 {
            part_small.push(noisy(&sc, 0.12, &mut rng));
        }
        for _ in 0..280 {
            part_small.push(noisy(&ir, 0.12, &mut rng));
        }
        for _ in 0..120 {
            part_small.push(noisy(&rep10, 0.12, &mut rng));
        }
        let part_small_refs: Vec<&[u8]> = part_small.iter().map(Vec::as_slice).collect();
        let keep_small = at_target_depth_share(
            &rec_small,
            &part_small_refs,
            true,
            PARTIAL_DEPTH_SHARE,
            Some(HIGH_ERROR_R1_PARTIAL_MAX_P95_FOLD),
        );
        assert!(
            keep_small.iter().all(|&k| k),
            "upper p95 ceiling must not fire when recruited_valid < 500: {keep_small:?}"
        );

        // Case B (>= 500 recruited reads): 1x SC and 2x IR partials survive <= 3.5x while >3.5x high-copy repeats drop.
        let mut rec_big: Vec<Vec<u8>> = (0..350).map(|_| noisy(&sc, 0.12, &mut rng)).collect();
        for _ in 0..200 {
            rec_big.push(noisy(&ir, 0.12, &mut rng));
        }
        let mut part_big: Vec<Vec<u8>> = (0..40).map(|_| noisy(&sc, 0.12, &mut rng)).collect();
        for _ in 0..560 {
            part_big.push(noisy(&ir, 0.12, &mut rng));
        }
        for _ in 0..300 {
            part_big.push(noisy(&rep10, 0.12, &mut rng));
        }
        let part_big_refs: Vec<&[u8]> = part_big.iter().map(Vec::as_slice).collect();
        let keep_big = at_target_depth_share(
            &rec_big,
            &part_big_refs,
            true,
            HIGH_ERROR_R2_PARTIAL_DEPTH_SHARE,
            Some(HIGH_ERROR_R2_PARTIAL_MAX_P95_FOLD),
        );
        assert!(
            keep_big[..40].iter().all(|&k| k),
            "1x SC partials (>=500 rec) must survive"
        );
        assert!(
            keep_big[40..600].iter().all(|&k| k),
            "2x IR partials (>=500 rec) must survive <= 3.5x ceiling"
        );
        assert!(
            keep_big[600..].iter().all(|&k| !k),
            "high-copy repeat partials (>=500 rec) must be dropped"
        );
    }

    #[test]
    fn cap_depth_high_error_preserves_unimodal_ir_ratio_and_strips_bimodal_repeat() {
        let dir = tmpdir("clr_e5_cap");
        let mut rng = Rng(951);
        let sc = seq(2_000, 952);
        let ir = seq(2_000, 953);

        // Test 1: Unimodal 1x+2x IR above 280x -> uniform downsampling, dropped_high_copy=0, ~2:1 IR:SC kept.
        let mut uni_reads: Vec<(String, Vec<u8>)> = Vec::new();
        for i in 0..800 {
            uni_reads.push((format!("sc/{i}/0_2000"), noisy(&sc, 0.12, &mut rng)));
        }
        for i in 0..1_600 {
            uni_reads.push((format!("ir/{i}/0_2000"), noisy(&ir, 0.12, &mut rng)));
        }
        let uni_path = dir.join("uni_ir.fa");
        fasta(&uni_path, &uni_reads);
        let (uni_out, uni_cap) = cap_depth(&[uni_path], &dir.join("uni_capped.fa"), 0, true).unwrap();
        assert_eq!(uni_cap["dropped_high_copy"], json!(0));
        let (mut n_sc, mut n_ir) = (0usize, 0usize);
        crate::recruit::for_each_rec(&uni_out[0], |rec| {
            if rec.id.starts_with(b"sc/") {
                n_sc += 1;
            } else if rec.id.starts_with(b"ir/") {
                n_ir += 1;
            }
        })
        .unwrap();
        let ratio = n_ir as f64 / n_sc.max(1) as f64;
        assert!(
            (1.6..=2.4).contains(&ratio),
            "unimodal IR:SC ratio (~2.0) must be preserved uniformly: n_sc={n_sc}, n_ir={n_ir}, ratio={ratio:.2}"
        );

        // Test 2: Bimodal 10x repeat (67%) + 1x organelle (33% at <=280x) -> repeat stripped, 1x kept whole.
        let rep = seq(2_000, 954);
        let rep4 = [rep.as_slice(), rep.as_slice(), rep.as_slice(), rep.as_slice()].concat();
        let mut bi_reads: Vec<(String, Vec<u8>)> = Vec::new();
        for i in 0..160 {
            bi_reads.push((format!("org/{i}/0_2000"), noisy(&sc, 0.12, &mut rng)));
        }
        for i in 0..320 {
            bi_reads.push((format!("rep/{i}/0_8000"), noisy(&rep4, 0.12, &mut rng)));
        }
        let bi_path = dir.join("bi.fa");
        fasta(&bi_path, &bi_reads);
        let (bi_out, bi_cap) = cap_depth(&[bi_path], &dir.join("bi_capped.fa"), 0, true).unwrap();
        assert!(
            bi_cap["dropped_high_copy"].as_u64().unwrap() >= 300,
            "bimodal 10x repeat cluster must be stripped: {bi_cap}"
        );
        assert_eq!(bi_cap["kept_fraction"], json!(1.0), "1x organelle reads must stay uncapped: {bi_cap}");
        let (mut kept_org, mut kept_rep) = (0usize, 0usize);
        crate::recruit::for_each_rec(&bi_out[0], |rec| {
            if rec.id.starts_with(b"org/") {
                kept_org += 1;
            } else if rec.id.starts_with(b"rep/") {
                kept_rep += 1;
            }
        })
        .unwrap();
        assert_eq!(kept_org, 160, "all 160 1x organelle reads must survive");
        assert!(kept_rep <= 20, "high-copy repeat must be eliminated: kept_rep={kept_rep}");

        // Test 3: Severe 80% repeat majority (160 org + 640 high-copy rep -> q25 enters repeat cloud)
        // must still detect bimodal distribution via valid q10 vs q75 instead of collapsing to unimodal.
        let mut sev_reads: Vec<(String, Vec<u8>)> = Vec::new();
        for i in 0..160 {
            sev_reads.push((format!("org/{i}/0_2000"), noisy(&sc, 0.12, &mut rng)));
        }
        for i in 0..640 {
            sev_reads.push((format!("rep/{i}/0_8000"), noisy(&rep4, 0.12, &mut rng)));
        }
        let sev_path = dir.join("sev_bi.fa");
        fasta(&sev_path, &sev_reads);
        let (sev_out, sev_cap) = cap_depth(&[sev_path], &dir.join("sev_bi_capped.fa"), 0, true).unwrap();
        assert!(
            sev_cap["dropped_high_copy"].as_u64().unwrap() >= 600,
            "80% repeat majority must still be detected as bimodal and stripped: {sev_cap}"
        );
        assert_eq!(sev_cap["kept_fraction"], json!(1.0), "1x organelle reads must not be subsampled under repeat flood: {sev_cap}");
        let (mut sev_org, mut sev_rep) = (0usize, 0usize);
        crate::recruit::for_each_rec(&sev_out[0], |rec| {
            if rec.id.starts_with(b"org/") {
                sev_org += 1;
            } else if rec.id.starts_with(b"rep/") {
                sev_rep += 1;
            }
        })
        .unwrap();
        assert_eq!(sev_org, 160, "all 160 1x organelle reads must survive under 80% repeat majority");
        assert!(sev_rep <= 30, "80% repeat majority must be stripped: sev_rep={sev_rep}");

        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn mask_tandem_high_error_fasta_masks_high_copy_only_and_honors_guards() {
        let dir = tmpdir("clr_e6_bait_mask");
        let org = seq(12_000, 961);
        let rep = seq(1_000, 962);

        // Test 1: >= 10,000 solid 21-mers (~15x ref_depth -> ceil=200) + 280x high-copy 1 kb repeat.
        let mut records: Vec<(String, Vec<u8>)> = Vec::new();
        for i in 0..15 {
            records.push((format!("org_{i}"), org.clone()));
        }
        // Chimeric MT+high-copy read (1000 bp unique >= 300 -> must survive with repeat N-masked)
        let mut chimera_long = seq(1_000, 963);
        chimera_long.extend_from_slice(&rep);
        records.push(("chimera_long".into(), chimera_long));
        // Short remnant (200 bp unique < 300 + 1000 bp repeat -> must be dropped after masking)
        let mut chimera_short = seq(200, 964);
        chimera_short.extend_from_slice(&rep);
        records.push(("chimera_short".into(), chimera_short));
        // High-copy repeat body (~260x > ceil=200, plus 250 copies of a distinct flank -> wait:
        // keep 270 copies of `rep` so count > 200 without exceeding 50% of solid 21-mers!)
        for i in 0..270 {
            records.push((format!("rep_{i}"), rep.clone()));
        }
        let src = dir.join("bait.fa");
        let dst = dir.join("bait.masked.fa");
        fasta(&src, &records);
        let (masked_bases, any_kept) = mask_tandem_high_error_fasta(&src, &dst).unwrap();
        assert!(any_kept);
        assert!(masked_bases > 250_000, "expected high-copy repeat bases masked, got {masked_bases}");
        let mut out_seqs: std::collections::BTreeMap<String, Vec<u8>> = Default::default();
        crate::recruit::for_each_rec(&dst, |rec| {
            out_seqs.insert(String::from_utf8_lossy(&rec.id).into_owned(), rec.seq);
        })
        .unwrap();
        assert!(out_seqs.contains_key("org_0"), "organelle reads <= ceil must survive");
        assert!(!out_seqs["org_0"].contains(&b'N'), "organelle sequence must remain unmasked");
        assert!(out_seqs.contains_key("chimera_long"), "chimera with >=300 bp unmasked flank must survive");
        assert_eq!(out_seqs["chimera_long"][..900].iter().filter(|&&b| b == b'N').count(), 0);
        assert!(out_seqs["chimera_long"][1_020..].iter().all(|&b| b == b'N'), "high-copy tail must be masked");
        assert!(!out_seqs.contains_key("chimera_short"), "short <300 bp remnant after masking must drop");
        assert!(!out_seqs.contains_key("rep_0"), "pure high-copy repeat reads must drop");

        // Test 2: < 10,000 solid 21-mers guard must leave high-copy sequence unmasked.
        let small_org = seq(4_000, 965);
        let mut small_recs: Vec<(String, Vec<u8>)> = (0..15).map(|i| (format!("s_{i}"), small_org.clone())).collect();
        for i in 0..270 {
            small_recs.push((format!("sr_{i}"), rep.clone()));
        }
        let small_src = dir.join("small.fa");
        let small_dst = dir.join("small.masked.fa");
        fasta(&small_src, &small_recs);
        let (small_masked, small_kept) = mask_tandem_high_error_fasta(&small_src, &small_dst).unwrap();
        assert!(small_kept);
        assert_eq!(small_masked, 0, "<10,000 solid 21-mer guard must skip Pass 2 masking");

        // Test 3: Uniform high-depth (>=250x) single-copy organelle must stay unmasked (<= 3.5 * ref_depth).
        let uni_org = seq(12_000, 966);
        let uni_recs: Vec<(String, Vec<u8>)> = (0..250).map(|i| (format!("u_{i}"), uni_org.clone())).collect();
        let uni_src = dir.join("uni.fa");
        let uni_dst = dir.join("uni.masked.fa");
        fasta(&uni_src, &uni_recs);
        let (uni_masked, uni_kept) = mask_tandem_high_error_fasta(&uni_src, &uni_dst).unwrap();
        assert!(uni_kept);
        assert_eq!(uni_masked, 0, "uniform 250x organelle must remain unmasked");

        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn effective_recruit_max_bases_defaults_to_800m_for_high_error_and_respects_override() {
        let def = options(&["--organelle", "both", "--out", "/tmp/x"]);
        assert_eq!(def.effective_recruit_max_bases(false), 400_000_000);
        assert_eq!(def.effective_recruit_max_bases(true), 800_000_000);

        let custom = options(&["--organelle", "both", "--out", "/tmp/x", "--recruit-max-bases", "123456"]);
        assert_eq!(custom.effective_recruit_max_bases(false), 123_456);
        assert_eq!(custom.effective_recruit_max_bases(true), 123_456);

        let uncapped = options(&["--organelle", "both", "--out", "/tmp/x", "--recruit-max-bases", "0"]);
        assert_eq!(uncapped.effective_recruit_max_bases(false), 0);
        assert_eq!(uncapped.effective_recruit_max_bases(true), 0);
    }

    #[test]
    fn round_runaway_guards_diluted_clr_explosion_without_blocking_valid_growth() {
        // Cucumber local3 R4 explosion (725 Mb -> 3,756 Mb, kept 21.3%), R4 over-expansion
        // (341 Mb -> 1,645 Mb, kept 48.6%), and Cucumber R5 rDNA doubling (732 Mb -> 1,506 Mb, kept 53.1%) are rejected.
        assert!(round_runaway(true, 4, Some(725_200_000), 3_756_200_000, 800_000_000, true));
        assert!(round_runaway(true, 4, Some(341_500_000), 1_645_600_000, 801_000_000, true));
        assert!(round_runaway(true, 3, Some(300_000_000), 1_800_000_000, 800_000_000, true));
        assert!(round_runaway(true, 5, Some(732_100_000), 1_505_700_000, 800_000_000, true));
        // Legitimate Cucumber local2 R3 (prev < 250 Mb, kept ~73%), df736bb R4 (2.31x, kept ~74%),
        // and tightened R5 completion (732 Mb -> 1,162 Mb, kept ~69%) remain allowed.
        assert!(!round_runaway(true, 3, Some(239_800_000), 1_093_600_000, 800_000_000, true));
        assert!(!round_runaway(true, 4, Some(471_400_000), 1_086_900_000, 800_000_000, true));
        assert!(!round_runaway(true, 5, Some(732_100_000), 1_161_700_000, 800_000_000, true));
        // R1->R2 growth from sparse seeds, non-capped growth, and standard ONT/HiFi must not trigger.
        assert!(!round_runaway(true, 2, Some(34_000_000), 176_400_000, 176_400_000, false));
        assert!(!round_runaway(true, 2, Some(300_000_000), 3_000_000_000, 800_000_000, true));
        assert!(!round_runaway(false, 4, Some(725_200_000), 3_756_200_000, 800_000_000, true));

        assert_eq!(high_error_seed_peak_fraction(2), 0.10);
        assert_eq!(high_error_seed_peak_fraction(3), 0.10);
        assert_eq!(high_error_seed_peak_fraction(4), crate::bait::SEED_PEAK_FRACTION);
        assert_eq!(high_error_seed_peak_fraction(5), crate::bait::SEED_PEAK_FRACTION);
    }
}
