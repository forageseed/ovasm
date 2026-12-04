//! Inspect a bounded input prefix and invoke the ordinary explicit command.

use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{bail, ensure, Context, Result};
use clap::{ArgGroup, Parser, ValueEnum};
use serde::Serialize;

use crate::pipeline::{Mode, OrganelleChoice, ReadSet};
use crate::r10_correct::{probe_platform, PlatformEvidence};
use crate::recruit::Rec;
use crate::seed_detect_cli::auto_lineage::{Probe, Score, V5, V5_NAME};
use crate::seeddb::Lineage;

const PLATFORM_READS: usize = 2048;
const PLATFORM_TOTAL_READS: usize = 4096;
const PLATFORM_BASES: usize = 48 << 20;
// Sparse organelle reads in a large HiFi library may supply the second
// independent lineage observation after the first 512 Mb.
const LONG_LINEAGE_BASES: usize = 640_000_000;
const LONG_LINEAGE_READS: usize = 200_000;
const SHORT_LINEAGE_BASES: usize = 64_000_000;
const SHORT_LINEAGE_READS: usize = 400_000;
const LINEAGE_BATCH_BASES: usize = 256 << 10;
const LINEAGE_BATCH_READS: usize = 2048;

#[derive(Clone, Copy, Default)]
enum LineageChoice {
    #[default]
    Auto,
    Explicit(Lineage),
}

fn parse_lineage(value: &str) -> Result<LineageChoice, String> {
    if value.eq_ignore_ascii_case("auto") {
        Ok(LineageChoice::Auto)
    } else {
        Lineage::from_str(value, true).map(LineageChoice::Explicit)
    }
}

#[derive(clap::Args)]
#[command(group(ArgGroup::new("inputs").args(["reads", "long", "short"]).multiple(true).required(true)))]
pub(crate) struct Args {
    /// FASTQ, FASTA, BAM or uBAM reads of one sample.
    #[arg(short = 'i', long, num_args = 1..)]
    reads: Vec<PathBuf>,
    /// Long-read inputs when listing a hybrid sample by library.
    #[arg(long, num_args = 1..)]
    long: Vec<PathBuf>,
    /// Short-read inputs including both mates when available.
    #[arg(long, num_args = 1..)]
    short: Vec<PathBuf>,
    /// Output directory for auto-dispatch.json and the selected pipeline.
    #[arg(short = 'o', long)]
    out: PathBuf,
    /// Override the automatically selected organelle target.
    #[arg(short = 'G', long, value_enum)]
    organelle: Option<OrganelleChoice>,
    /// Lineage: auto, landplants, metazoa, fungi, chlorophyta, rhodophyta,
    /// stramenopiles, alveolata or amoebozoa_other.
    #[arg(short = 'x', short_alias = 'l', long, default_value = "auto", value_parser = parse_lineage)]
    lineage: LineageChoice,
    /// Use a supplied marker pack in the selected assembly pipeline.
    #[arg(long)]
    ovseed: Option<PathBuf>,
    /// Seed FASTA as ORGANELLE=PATH. Supplying seeds bypasses lineage inference.
    #[arg(short = 'S', long)]
    seeds: Vec<OsString>,
    /// Disable automatic profiling and filtering from BAM modification tags.
    #[arg(long)]
    no_methylation: bool,
    /// Whole-genome or already target-only reads.
    #[arg(long, value_enum)]
    read_set: Option<ReadSet>,
    /// Assemble once or also run the standard replicates.
    #[arg(long, value_enum)]
    mode: Option<Mode>,
    /// Sample name in the assembly graph.
    #[arg(short = 'p', long)]
    sample: Option<String>,
    /// Salt for pipeline sampling.
    #[arg(long)]
    salt: Option<u64>,
    /// Recruit only the requested organelle's seed.
    #[arg(long)]
    single_seed: bool,
    /// Number of assembly threads.
    #[arg(short = 't', short_alias = 'T', long, value_parser = clap::value_parser!(u16).range(1..=256))]
    threads: Option<u16>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
enum Size {
    Short,
    Long,
    Intermediate,
}

impl Size {
    fn from_median(bp: usize) -> Self {
        match bp {
            0..=599 => Self::Short,
            2000.. => Self::Long,
            _ => Self::Intermediate,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
enum Route { Hifi, Ont, Short, Hybrid }

impl Route {
    fn word(self) -> &'static str {
        match self { Self::Hifi => "hifi", Self::Ont => "ont", Self::Short => "short", Self::Hybrid => "hybrid" }
    }
}

#[derive(Serialize)]
struct InputEvidence {
    path: PathBuf,
    reads_examined: usize,
    bases_examined: usize,
    median_read_bp: usize,
    size: Size,
    bam: bool,
    records_with_mod_tags: usize,
    chemistry: PlatformEvidence,
}

struct Sample {
    info: InputEvidence,
    prefix: Vec<Rec>,
}

#[derive(Default, Serialize)]
struct LineageEvidence {
    source: &'static str,
    selected: Option<&'static str>,
    scores: Vec<Score>,
    pack_sha256: Option<String>,
    reads_examined: usize,
    bases_examined: usize,
    early_stop: bool,
    seconds: f64,
}

#[derive(Serialize)]
struct Receipt<'a> {
    schema: &'static str,
    inputs: Vec<&'a InputEvidence>,
    platform_seconds: f64,
    lineage: LineageEvidence,
    route: Option<Route>,
    organelle: Option<String>,
    short_pair_confirmed: Option<bool>,
    modbam: bool,
    methylation_enabled: bool,
    ovseed: Option<PathBuf>,
    warnings: Vec<String>,
    resolved_argv: Vec<String>,
    error: Option<String>,
}

impl<'a> Receipt<'a> {
    fn new(samples: &'a [Sample], platform_seconds: f64) -> Self {
        Self {
            schema: "ovasm.auto-dispatch.v1", inputs: samples.iter().map(|s| &s.info).collect(),
            platform_seconds, lineage: LineageEvidence::default(), route: None, organelle: None,
            short_pair_confirmed: None, modbam: samples.iter().any(|s| s.info.records_with_mod_tags > 0),
            methylation_enabled: false, ovseed: None, warnings: Vec::new(),
            resolved_argv: Vec::new(), error: None,
        }
    }
}

fn visit(path: &Path, mods: bool, mut record: impl FnMut(Rec, bool) -> Result<bool>) -> Result<()> {
    if crate::methylation::is_bam_path(path) {
        return crate::methylation::stream_original_bam(path, mods, |r| {
            let tagged = r.mm.is_some_and(|mm| !mm.is_empty()) && r.ml.is_some_and(|ml| !ml.is_empty());
            record(Rec { id: r.name, seq: r.seq, qual: r.qual }, tagged)
        });
    }
    let mut reader = needletail::parse_fastx_file(path)?;
    while let Some(r) = reader.next() {
        let r = r?;
        if !record(Rec { id: r.id().to_vec(), seq: r.seq().into_owned(), qual: r.qual().map(<[u8]>::to_vec) }, false)? {
            break;
        }
    }
    Ok(())
}

fn sample(path: &Path, max_reads: usize, max_bases: usize) -> Result<Sample> {
    let mut prefix = Vec::new();
    let mut bases = 0;
    let mut records_with_mod_tags = 0;
    visit(path, true, |rec, tagged| {
        bases += rec.seq.len();
        records_with_mod_tags += usize::from(tagged);
        prefix.push(rec);
        Ok(prefix.len() < max_reads && bases < max_bases)
    }).with_context(|| format!("probing {}", path.display()))?;
    let mut lengths: Vec<_> = prefix.iter().map(|r| r.seq.len()).collect();
    ensure!(!lengths.is_empty(), "{} contains no reads", path.display());
    let mid = lengths.len() / 2;
    let median_read_bp = *lengths.select_nth_unstable(mid).1;
    Ok(Sample {
        info: InputEvidence {
            path: path.to_path_buf(), reads_examined: prefix.len(), bases_examined: bases,
            median_read_bp, size: Size::from_median(median_read_bp),
            bam: crate::methylation::is_bam_path(path), records_with_mod_tags,
            chemistry: probe_platform(&prefix),
        },
        prefix,
    })
}

fn platform(long: &[&Sample], short: &[&Sample], warnings: &mut Vec<String>) -> Result<Route> {
    if long.is_empty() {
        return Ok(Route::Short);
    }
    if !short.is_empty() {
        return Ok(Route::Hybrid);
    }
    let mut any_hifi = false;
    let mut any_ont = false;
    for s in long {
        let (hifi, reason, uncertain) = s.info.chemistry.hifi();
        any_hifi |= hifi;
        any_ont |= !hifi;
        if uncertain {
            warnings.push(format!("{}: {reason}", s.info.path.display()));
        }
    }
    ensure!(!(any_hifi && any_ont), "the long-read files have different platform evidence; run each library separately or choose an explicit pipeline");
    Ok(if any_hifi { Route::Hifi } else { Route::Ont })
}

fn pair_confirmed(short: &[&Sample]) -> Option<bool> {
    let [left, right] = short else { return None };
    let mut tested = 0;
    let mut matching = 0;
    for (a, b) in left.prefix.iter().zip(&right.prefix).take(512) {
        let (a_id, a_mate) = pair_id(&a.id);
        let (b_id, b_mate) = pair_id(&b.id);
        tested += 1;
        matching += usize::from(a_id == b_id && (a_mate.is_none() || b_mate.is_none() || a_mate != b_mate));
    }
    Some(tested > 0 && matching * 5 >= tested * 4)
}

fn pair_id(id: &[u8]) -> (&[u8], Option<u8>) {
    let mut tokens = id.split(|b| b.is_ascii_whitespace()).filter(|t| !t.is_empty());
    let name = tokens.next().unwrap_or(id);
    for (suffix, mate) in [(b"/1", 1), (b"/2", 2)] {
        if let Some(prefix) = name.strip_suffix(suffix) {
            return (prefix, Some(mate));
        }
    }
    let mate = tokens.next().and_then(|token| match token {
        [b'1', b':', ..] => Some(1),
        [b'2', b':', ..] => Some(2),
        _ => None,
    });
    (name, mate)
}

fn infer(samples: &[Sample], route: Route, result: &mut LineageEvidence) -> Result<Lineage> {
    let started = Instant::now();
    let mut probe = Probe::new(route != Route::Short, route == Route::Hifi)?;
    let (max_reads, max_bases) = if route == Route::Short {
        (SHORT_LINEAGE_READS, SHORT_LINEAGE_BASES)
    } else {
        (LONG_LINEAGE_READS, LONG_LINEAGE_BASES)
    };
    result.source = "v5_probe";
    result.pack_sha256 = Some(probe.library_sha256.clone());
    let mut sampled = vec![0; samples.len()];
    loop {
        let mut batch = Vec::new();
        for (sample, i) in samples.iter().zip(&mut sampled) {
            let mut file_bases = 0;
            let mut file_reads = 0;
            while let Some(rec) = sample.prefix.get(*i) {
                if result.reads_examined >= max_reads || result.bases_examined + rec.seq.len() > max_bases {
                    break;
                }
                batch.push(rec.seq.as_slice());
                *i += 1;
                result.reads_examined += 1;
                result.bases_examined += rec.seq.len();
                file_bases += rec.seq.len();
                file_reads += 1;
                if file_bases >= LINEAGE_BATCH_BASES / samples.len() || file_reads >= LINEAGE_BATCH_READS / samples.len() {
                    break;
                }
            }
        }
        if batch.is_empty() {
            break;
        }
        probe.observe(&batch);
        if probe.select(true).is_some() {
            result.early_stop = true;
            break;
        }
    }

    if !result.early_stop {
        for (i, (sample, skip)) in samples.iter().zip(sampled).enumerate() {
            if result.bases_examined >= max_bases || result.reads_examined >= max_reads {
                break;
            }
            // Share the additional probe among files. In particular, do not spend
            // the entire allowance on read 1 of a paired short-read library.
            let files_left = samples.len() - i;
            let stop_reads = result.reads_examined + (max_reads - result.reads_examined).div_ceil(files_left);
            let stop_bases = result.bases_examined + (max_bases - result.bases_examined).div_ceil(files_left);
            let mut seen = 0;
            let mut batch = Vec::<Vec<u8>>::new();
            let mut batch_bases = 0;
            visit(&sample.info.path, false, |rec, _| {
                seen += 1;
                if seen <= skip {
                    return Ok(true);
                }
                if result.reads_examined >= stop_reads || result.bases_examined + rec.seq.len() > stop_bases {
                    return Ok(false);
                }
                result.reads_examined += 1;
                result.bases_examined += rec.seq.len();
                batch_bases += rec.seq.len();
                batch.push(rec.seq);
                if batch_bases >= LINEAGE_BATCH_BASES || batch.len() >= LINEAGE_BATCH_READS {
                    probe.observe(&batch.iter().map(Vec::as_slice).collect::<Vec<_>>());
                    batch.clear();
                    batch_bases = 0;
                    result.early_stop = samples.len() == 1 && probe.select(true).is_some();
                }
                Ok(!result.early_stop && result.reads_examined < stop_reads)
            })?;
            if !batch.is_empty() {
                probe.observe(&batch.iter().map(Vec::as_slice).collect::<Vec<_>>());
            }
            if result.early_stop {
                break;
            }
        }
    }
    result.scores = probe.ranking();
    result.seconds = started.elapsed().as_secs_f64();
    probe.select(false).context("lineage evidence is insufficient or ambiguous; specify --lineage <name> (see auto-dispatch.json for the eight scores)")
}

fn default_organelle(lineage: Lineage) -> OrganelleChoice {
    match lineage {
        Lineage::Metazoa | Lineage::Fungi | Lineage::Alveolata => OrganelleChoice::Mitochondrion,
        _ => OrganelleChoice::Both,
    }
}

fn v5_file(out: &Path) -> Result<PathBuf> {
    let path = out.join(format!("auto-{V5_NAME}"));
    if path.exists() {
        ensure!(fs::read(&path)? == V5, "{} differs from the bundled v5 pack", path.display());
    } else {
        fs::write(&path, V5)?;
    }
    Ok(path)
}

fn value_name<T: ValueEnum>(value: T) -> String {
    value.to_possible_value().expect("CLI enum value").get_name().to_owned()
}

fn push(argv: &mut Vec<OsString>, flag: &str, value: impl Into<OsString>) {
    argv.push(flag.into());
    argv.push(value.into());
}

fn plan(args: &Args, samples: &[Sample], receipt: &mut Receipt<'_>) -> Result<Vec<OsString>> {
    let mut long = Vec::new();
    let mut short = Vec::new();
    for s in samples {
        let path = &s.info.path;
        let size = s.info.size;
        if size == Size::Intermediate || (args.long.contains(path) && size != Size::Long)
            || (args.short.contains(path) && size != Size::Short)
        {
            bail!("{} has median length {} bp and no matching auto route; check the read library or choose an explicit command", path.display(), s.info.median_read_bp);
        }
        match size { Size::Long => long.push(s), _ => short.push(s) }
    }
    receipt.short_pair_confirmed = pair_confirmed(&short);
    if receipt.short_pair_confirmed == Some(false) {
        receipt.warnings.push("the two short files did not show consistent mate IDs; the short-read pipeline will use its normal read-name evidence rules".into());
    }
    let route = platform(&long, &short, &mut receipt.warnings)?;
    receipt.route = Some(route);

    let lineage = match args.lineage {
        LineageChoice::Explicit(lineage) => { receipt.lineage.source = "argument"; lineage }
        LineageChoice::Auto if !args.seeds.is_empty() => { receipt.lineage.source = "custom_seeds"; Lineage::default() }
        LineageChoice::Auto => infer(samples, route, &mut receipt.lineage)?,
    };
    receipt.lineage.selected = Some(lineage.name());
    let organelle = args.organelle.unwrap_or_else(|| if receipt.lineage.source == "custom_seeds" {
        OrganelleChoice::Mitochondrion
    } else {
        default_organelle(lineage)
    });
    let organelle = value_name(organelle);
    receipt.organelle = Some(organelle.clone());
    let methylation = receipt.modbam && !args.no_methylation && matches!(route, Route::Hifi | Route::Ont);
    receipt.methylation_enabled = methylation;

    let ovseed = match &args.ovseed {
        Some(pack) => Some(pack.clone()),
        None if !lineage.has_builtin() => Some(v5_file(&args.out)?),
        None => None,
    };
    receipt.ovseed = ovseed.clone();
    let mut argv = vec!["ovasm".into(), "run".into(), route.word().into()];
    for s in &long {
        push(&mut argv, if route == Route::Hybrid { "--long" } else { "--reads" }, s.info.path.as_os_str());
    }
    for s in &short {
        push(&mut argv, if route == Route::Hybrid { "--short" } else { "--reads" }, s.info.path.as_os_str());
    }
    push(&mut argv, "--out", args.out.as_os_str());
    push(&mut argv, "--lineage", lineage.name());
    push(&mut argv, "--organelle", organelle);
    for seed in &args.seeds { push(&mut argv, "--seeds", seed); }
    if let Some(pack) = ovseed {
        push(&mut argv, "--ovseed", pack);
        if route == Route::Short && receipt.short_pair_confirmed == Some(true) {
            argv.push("--ovseed-paired".into());
        }
    }
    if let Some(threads) = args.threads { push(&mut argv, "--threads", threads.to_string()); }
    if let Some(read_set) = args.read_set { push(&mut argv, "--read-set", value_name(read_set)); }
    if let Some(mode) = args.mode { push(&mut argv, "--mode", value_name(mode)); }
    if let Some(sample) = &args.sample { push(&mut argv, "--sample", sample); }
    if let Some(salt) = args.salt { push(&mut argv, "--salt", salt.to_string()); }
    if args.single_seed { argv.push("--single-seed".into()); }
    if methylation { argv.push("--methylation".into()); }
    receipt.resolved_argv = argv.iter().map(|v| v.to_string_lossy().into_owned()).collect();
    Ok(argv)
}

pub(crate) fn run(args: Args) -> Result<()> {
    fs::create_dir_all(&args.out).with_context(|| format!("creating {}", args.out.display()))?;
    eprintln!("[ovasm] auto: probing read libraries");
    let pool = rayon::ThreadPoolBuilder::new().num_threads(usize::from(args.threads.unwrap_or(4).min(4))).build()?;
    let started = Instant::now();
    let files: Vec<_> = args.reads.iter().chain(&args.long).chain(&args.short).collect();
    let max_reads = (PLATFORM_TOTAL_READS / files.len()).clamp(1, PLATFORM_READS);
    let max_bases = PLATFORM_BASES / files.len();
    let samples = pool.install(|| files.iter().map(|file| sample(file, max_reads, max_bases))
        .collect::<Result<Vec<_>>>());
    let mut receipt = Receipt::new(samples.as_deref().unwrap_or(&[]), started.elapsed().as_secs_f64());
    let command = match &samples {
        Ok(samples) => pool.install(|| plan(&args, samples, &mut receipt))
            .and_then(|argv| crate::Cli::try_parse_from(argv).map(|cli| cli.command).map_err(Into::into)),
        Err(e) => Err(anyhow::anyhow!("{e:#}")),
    };
    if let Err(err) = &command { receipt.error = Some(format!("{err:#}")); }
    let data = serde_json::to_value(&receipt)?;
    eprintln!("[ovasm] auto: {data}");
    crate::pipeline::write_json(&args.out.join("auto-dispatch.json"), &data)?;
    drop(receipt);
    drop(samples);
    drop(pool);
    crate::dispatch(command?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn arguments(extra: &[&str]) -> Args {
        let cli = crate::Cli::try_parse_from(["ovasm", "run", "auto", "-o", "out"].into_iter().chain(extra.iter().copied())).unwrap();
        let crate::Command::Run(crate::RunCommand::Auto(args)) = cli.command else { panic!("auto subcommand") };
        args
    }

    fn fixture_sample(path: &str, bp: usize, id: &[u8]) -> Sample {
        let prefix = vec![Rec { id: id.into(), seq: vec![b'A'; bp], qual: None }];
        Sample {
            info: InputEvidence {
                path: path.into(), reads_examined: 1, bases_examined: bp, median_read_bp: bp,
                size: Size::from_median(bp), bam: false, records_with_mod_tags: 0,
                chemistry: probe_platform(&prefix),
            },
            prefix,
        }
    }

    #[test]
    fn mixed_library_sizes_route_to_hybrid_and_preserve_pairs() -> Result<()> {
        let args = arguments(&["--long", "long.fq", "--short", "r1.fq", "r2.fq", "--lineage", "landplants"]);
        let samples = [fixture_sample("long.fq", 3000, b"long"),
            fixture_sample("r1.fq", 150, b"short/1"), fixture_sample("r2.fq", 150, b"short/2")];
        let mut receipt = Receipt::new(&samples, 0.0);
        let argv = plan(&args, &samples, &mut receipt)?;
        assert!(matches!(crate::Cli::try_parse_from(argv)?.command,
            crate::Command::Run(crate::RunCommand::Hybrid(_))));
        assert_eq!(receipt.short_pair_confirmed, Some(true));
        assert_eq!(receipt.organelle.as_deref(), Some("both"));
        Ok(())
    }

    #[test]
    fn fasta_without_shared_kmers_warns_and_resolves_to_ont() -> Result<()> {
        let args = arguments(&["-i", "reads.fasta", "--lineage", "metazoa"]);
        let mut fixture = fixture_sample("reads.fasta", 3000, b"fasta");
        fixture.info.chemistry.solid_21mer_fraction = 0.72;
        fixture.info.chemistry.solid_21mer_peak = 12;
        let samples = [fixture];
        let mut receipt = Receipt::new(&samples, 0.0);
        let argv = plan(&args, &samples, &mut receipt)?;
        assert!(matches!(crate::Cli::try_parse_from(argv)?.command,
            crate::Command::Run(crate::RunCommand::Ont(_))));
        assert!(receipt.warnings[0].contains("inconclusive HiFi solidity"));
        assert_eq!(receipt.lineage.source, "argument");
        assert_eq!(receipt.lineage.selected, Some("metazoa"));
        assert_eq!(receipt.organelle.as_deref(), Some("mitochondrion"));
        Ok(())
    }

    fn test_bam(path: &Path, tags: bool) -> Result<()> {
        let mut writer = flate2::write::GzEncoder::new(fs::File::create(path)?, flate2::Compression::fast());
        writer.write_all(b"BAM\x01\0\0\0\0\0\0\0\0")?;
        let mut rec = vec![0; 32];
        rec[8] = 4; // read-name length including the terminator
        rec[14] = 4; // unmapped
        rec[16..20].copy_from_slice(&2000_u32.to_le_bytes());
        rec.extend_from_slice(b"bam\0");
        rec.extend([0x24; 1000]);
        rec.extend([24; 2000]);
        if tags {
            rec.extend_from_slice(b"MMZC+m,0;\0MLBC\x01\0\0\0\xff");
        }
        writer.write_all(&(rec.len() as u32).to_le_bytes())?;
        writer.write_all(&rec)?;
        writer.finish()?;
        Ok(())
    }

    #[test]
    fn only_tagged_bam_enables_methylation_and_user_can_disable_it() -> Result<()> {
        let dir = std::env::temp_dir().join(format!("ovasm-auto-bam-{}", std::process::id()));
        fs::create_dir(&dir)?;
        let plain = dir.join("plain.bam");
        let tagged = dir.join("modified.ubam");
        test_bam(&plain, false)?;
        test_bam(&tagged, true)?;
        for (path, tagged, opt_out) in [(&plain, false, false), (&tagged, true, false), (&tagged, true, true)] {
            let mut options = vec!["-i", path.to_str().unwrap(), "--lineage", "fungi", "-G", "mt"];
            if opt_out { options.push("--no-methylation"); }
            let args = arguments(&options);
            let samples = [sample(path, 16, 20_000)?];
            let mut receipt = Receipt::new(&samples, 0.0);
            let argv = plan(&args, &samples, &mut receipt)?;
            assert_eq!(receipt.modbam, tagged);
            assert_eq!(receipt.methylation_enabled, tagged && !opt_out);
            assert_eq!(argv.iter().any(|arg| arg == "--methylation"), tagged && !opt_out);
            crate::Cli::try_parse_from(argv)?;
        }
        fs::remove_file(plain)?;
        fs::remove_file(tagged)?;
        fs::remove_dir(dir)?;
        Ok(())
    }
}
