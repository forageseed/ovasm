//! ovasm: OrganelleVerse organelle assembler. `ovasm <module> <command>`: run (short, hifi, ont,
//! hybrid), find, assemble, check, solve, pan.

macro_rules! eprintln {
    () => { $crate::run_log::emit(format_args!("")) };
    ($($arg:tt)*) => { $crate::run_log::emit(format_args!($($arg)*)) };
}

mod assemble;
mod auto_route;
mod assembly_report;
mod assess;
mod bait;
mod bgzf;
mod chromosomes;
mod close;
mod components;
mod cross_molecule_addback;
mod correct;
mod evidence;
mod exact_placements;
mod frontier;
mod gpu;
mod genotype;
mod graph_end_addback;
mod hp_polish;
mod span_fill;
mod tile_polish;
mod hpc;
mod identify;
mod junction_support;
mod junctions;
mod kmer;
mod label;
mod linearize;
mod low_copy;
mod longread;
mod master;
mod metrics;
mod methylation;
mod ovseed_recruit;
mod pan;
mod pan_external;
mod pan_backend;
mod pan_cohort;
mod pan_posterior;
mod panel;
mod phase;
mod plastid_layout;
mod pooled_phase;
mod protein_seed;
mod pipeline;
mod primary;
mod r10_correct;
mod read_admission;
mod read_context;
mod read_model;
mod reconstruct;
mod recruit;
mod repeat_check;
mod result;
mod run_log;
mod replay;
mod replicate;
mod repeat_depth;
mod retained;
mod seed_detect;
mod seed_detect_cli;
mod seed_source;
mod seeddb;
mod seedfree;
mod thread_evidence;
mod tip_rescue;
mod uncertain;
mod unify;
mod unzip;

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "ovasm", version, about = "OrganelleVerse organelle assembler", after_help = RUN_EXAMPLES)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// One step: reads in, organelle graph and molecules out, by data type.
    #[command(subcommand)]
    Run(RunCommand),
    /// Find the organelle's reads in sequencing data.
    #[command(subcommand)]
    Find(FindCommand),
    /// Scan explicit seed marker packs.
    #[command(subcommand)]
    Seedlib(SeedlibCommand),
    /// Assemble organelle reads into a graph.
    #[command(subcommand)]
    Assemble(AssembleCommand),
    /// Check an assembly graph against the reads.
    #[command(subcommand)]
    Check(CheckCommand),
    /// Resolve sequences and chromosomes from a checked graph.
    #[command(subcommand)]
    Solve(SolveCommand),
    /// Pangenome graphs of many samples, and samples reconstructed against them.
    #[command(subcommand)]
    Pan(PanCommand),
}

/// Examples shown with `ovasm --help` and `ovasm run hifi --help`.
const RUN_EXAMPLES: &str = "\
Examples:
  ovasm run hifi -i reads.fq.gz -o out -x animal -t 16             animal mitochondrion (-G mt is the default)
  ovasm run hifi -i reads.fq.gz -o out -x 2 -t 16                  fungal mitochondrion (-x 0/1/2 as PMAT2)
  ovasm run hifi -i a.fq.gz b.fq.gz -o out -G all -g 1.2g -t 16    land plant, both organelles
  ovasm run hifi -i reads.fq.gz -o out -G pt -S pt=my_seed.fa      own seed sequence
  ovasm run short -i r1.fq.gz r2.fq.gz -o out -G pt -t 16           Illumina reads
Output: <out>/result.json (status, molecules, files, time, memory; --json prints it),
<out>/molecules.fasta, <out>/organelle.gfa, <out>/summary.json (everything).
`ovasm run hifi -h`: the everyday options; `--help`: all of them.";

#[derive(Subcommand)]
enum RunCommand {
    /// Detect the read platform, lineage and organelle, then run the matching pipeline.
    Auto(auto_route::Args),
    /// Illumina short reads.
    ///
    /// Find, assemble on a dense graph (every k-mer a node, k from the
    /// read length, no retry), check, solve.
    Short(RunArgs),
    /// PacBio HiFi reads (the main mode).
    ///
    /// Find, assemble on a sparse graph at the automatic k, retried at the next
    /// smaller k of 1001, 701, 501, 351, 251, 201, 151, 101 until the molecules add up to at
    /// least half of the graph's length (when no k does, the attempt that comes closest is kept
    /// and summary.json says k_accepted: false), check, solve; --mode standard adds downsampled
    /// replicates.
    #[command(after_help = RUN_EXAMPLES)]
    Hifi(RunArgs),
    /// Noisy long reads (ONT, PacBio CLR).
    ///
    /// One recruitment pass with the seeds (k 21, never
    /// extended from raw reads), self-correction, further rounds baited by the corrected reads
    /// (--recruit-rounds), then the HiFi stages on the corrected reads (`run hifi --read-set
    /// target`: sparse graph, k ladder, check, solve, assess).
    Ont(longread::OntArgs),
    /// Long reads with short reads of the same sample.
    ///
    /// --long ONT/CLR, --short Illumina): the
    /// long reads are recruited and self-corrected as in `run ont`, seed the short reads'
    /// recruitment, are corrected again with those short reads (hybrid correction, then self
    /// rounds), go through the HiFi stages, and the graph is checked against both: evidence.json
    /// (corrected long reads) and evidence.short.json (short reads).
    Hybrid(longread::HybridArgs),
}

#[derive(Subcommand)]
enum SeedlibCommand {
    /// Detect markers in FASTA, FASTQ or BAM.
    Detect(seed_detect_cli::DetectArgs),
    /// Inspect the exact first-round protein bait without running recruitment or assembly.
    Prepare(seed_detect_cli::first_round::PrepareArgs),
}

#[derive(Subcommand)]
enum FindCommand {
    /// Recruit mitochondrial/plastid reads from whole-genome sequencing data by seeds.
    Recruit(RecruitArgs),
    /// Seed-free discovery: find organelle reads by k-mer depth, split them into depth clusters.
    Discover(DiscoverArgs),
    /// Say which organelle each set of reads (e.g. a `find discover` cluster) comes from, by
    /// conserved mitochondrial and plastid proteins; no reference genome needed.
    Classify(PanelArgs),
    /// Seeds from the sample's own reads: organelle-like reads (by depth) split into depth
    /// clusters, a cluster called mitochondrion or plastid by its conserved proteins, its
    /// gene-bearing reads cropped to their genes; for species far from every seed library.
    ProteinSeeds(ProteinSeedArgs),
    /// Exact literal placement protocol for the source-audit adapter.
    #[command(hide = true)]
    ExactPlacements(ExactPlacementArgs),
    /// Assemble each read cluster and label unitigs mitochondrion or plastid by gene content;
    /// write the labelled unitigs as the sample's own seeds.
    Label(LabelArgs),
}

#[derive(Subcommand)]
enum AssembleCommand {
    /// Self-correct noisy organelle reads (ONT, CLR) against their own solid k-mers.
    Correct(CorrectArgs),
    /// Set the homopolymer run lengths of assembled molecules (FASTA) to the most frequent call
    /// of the uncorrected noisy reads (`run ont` and `run hybrid` do it to their molecules).
    Polish(PolishArgs),
    /// Set the short stretches of HiFi molecules (FASTA) that most of the reads hold otherwise to
    /// what they hold, tile by tile (`run hifi` does it after the homopolymer polish).
    TilePolish(TilePolishArgs),
    /// Assemble HiFi organelle reads on a closed-syncmer sparse de Bruijn graph (GFA out).
    Graph(AssembleArgs),
    /// Keep the connected components of an assembly graph that are the target organelle (by
    /// conserved proteins and depth); for graphs of reads found by `find discover`.
    Filter(ComponentsArgs),
    /// Rewrite a backend's assembly graph as OV-GFA v1: blunt links, PanSN paths, common tags.
    Unify(UnifyArgs),
}

#[derive(clap::Args)]
struct PolishArgs {
    /// Molecules to polish (FASTA; `circular=true` in a header marks a circle).
    #[arg(long)]
    molecules: PathBuf,
    /// Uncorrected long reads of the organelle (repeat the flag for several files).
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// Fewest observations for a run to be judged.
    #[arg(long, default_value_t = hp_polish::MIN_OBSERVATIONS)]
    min_observations: u32,
    /// The shallow HiFi polish of `run`: every read, and a judged run changes only where the
    /// error model and the lower median of its calls agree.
    #[arg(long)]
    shallow: bool,
    #[arg(long)]
    threads: Option<usize>,
    /// Polished molecules (FASTA).
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    out_json: PathBuf,
}

#[derive(clap::Args)]
struct TilePolishArgs {
    /// Molecules (FASTA; `circular=true` in a header marks a circle).
    #[arg(long)]
    molecules: PathBuf,
    /// The organelle's HiFi reads (repeat the flag for several files).
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    out_json: PathBuf,
}

fn tile_polish_cmd(args: TilePolishArgs) -> Result<()> {
    let r = tile_polish::polish(&args.molecules, &args.reads, &args.out)?;
    eprintln!("[ovasm] tile polish: {} of {} tiles read, {} edits", r.tiles_read, r.tiles, r.edits.len());
    for e in &r.edits {
        eprintln!("[ovasm]   {} {}: {:?} -> {:?} ({} of {} reads; {} the old)", e.molecule, e.at, e.from, e.to, e.holding_new, e.reads, e.holding_old);
    }
    std::fs::write(&args.out_json, serde_json::to_string_pretty(&r)?)?;
    Ok(())
}

fn polish(args: PolishArgs) -> Result<()> {
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new().num_threads(n).build_global()?;
    }
    let r = if args.shallow {
        hp_polish::polish_shallow(&args.molecules, &args.reads, &args.out, args.min_observations, None)?.0
    } else {
        hp_polish::polish(&args.molecules, &args.reads, &args.out, args.min_observations)?
    };
    for m in &r.molecules {
        eprintln!(
            "[ovasm] polish {}: {} -> {} bp; {} of {} runs judged, {} lengthened (+{} bp), {} shortened (-{} bp)",
            m.name, m.length_before, m.length_after, m.runs_judged, m.runs, m.runs_lengthened, m.bases_added,
            m.runs_shortened, m.bases_removed
        );
    }
    eprintln!("[ovasm] polish: {} of {} reads placed, {} observations; {:.1}s", r.reads_placed, r.reads, r.observations, r.elapsed_seconds);
    std::fs::write(&args.out_json, serde_json::to_string_pretty(&r)?)?;
    Ok(())
}

#[derive(Subcommand)]
enum CheckCommand {
    /// Read support for every link, branch and repeat pairing of an assembly graph (GFA).
    Evidence(EvidenceArgs),
    /// Check original-read support for two-copy repeats in finished organelle paths.
    Repeats(repeat_check::Args),
    /// Count the complete reads that walk entry -> node -> exit through every repeat node of a
    /// graph. Diagnostic only: the graph is never changed.
    Unzip(UnzipArgs),
    /// Evidence an assembly's own run already holds, no other tool: single-copy depth, copy
    /// number against the molecules' walks, shallow sequence, reads behind every junction used,
    /// graph and read-backed complexity, panel genes per molecule, plastid LSC/SSC/IR.
    Assess(AssessArgs),
    /// Organelle base-modification profiling (`CG`/`CHG`/`CHH` 5mC and `6mA`) and NUMT/NUPT separation from modBAMs.
    Methylation(methylation::MethylationArgs),
}

#[derive(clap::Args)]
struct AssessArgs {
    /// The assembly graph the evidence and linearization are about.
    #[arg(long)]
    gfa: PathBuf,
    #[arg(long)]
    evidence: PathBuf,
    #[arg(long)]
    linearization: PathBuf,
    /// chromosomes.json (`solve chromosomes`): repeat calls and the chromosome count.
    #[arg(long)]
    chromosomes: Option<PathBuf>,
    /// The molecules' FASTA: the built-in panel's genes on each molecule.
    #[arg(long)]
    molecules: Option<PathBuf>,
    #[arg(long, value_parser = ["mitochondrion", "plastid"])]
    organelle: String,
    #[arg(long = "out-json")]
    out_json: PathBuf,
}

fn assess(args: AssessArgs) -> Result<()> {
    let read = |p: &PathBuf| -> Result<serde_json::Value> {
        Ok(serde_json::from_str(&std::fs::read_to_string(p).with_context(|| {
            format!("cannot read {}", p.display())
        })?)?)
    };
    let chromosomes = args.chromosomes.as_ref().map(read).transpose()?;
    let panel = panel::Panel::embedded(6, &[])?;
    let report = assess::assess(
        &assess::Inputs {
            gfa: &args.gfa,
            evidence: &read(&args.evidence)?,
            linearization: &read(&args.linearization)?,
            chromosomes: chromosomes.as_ref(),
            molecules_fasta: args.molecules.as_deref(),
            organelle: &args.organelle,
        },
        Some(&panel),
    )?;
    std::fs::write(&args.out_json, serde_json::to_string_pretty(&report)?)
        .with_context(|| format!("cannot write {}", args.out_json.display()))?;
    eprintln!("[ovasm] assess: {}", assess::summary(&report));
    Ok(())
}

#[derive(clap::Args)]
struct PlastidLayoutArgs {
    /// Plastid molecules (FASTA; records whose header says circular=true are laid out).
    #[arg(long)]
    fasta: PathBuf,
    /// Output FASTA (may be the input: rewritten in place).
    #[arg(long)]
    out: PathBuf,
}

#[derive(Subcommand)]
enum SolveCommand {
    /// Representative linear (or circular) sequence through read-supported phased paths.
    Linearize(LinearizeArgs),
    /// Circular plastid molecules of a FASTA in the conventional layout (LSC, IRb, SSC, IRa from
    /// the LSC's first base; rbcL forward, psbA reverse; SSC with ndhF reverse), as `run` and
    /// `pan reconstruct` write them; linear records are copied unchanged. Prints a JSON report.
    PlastidLayout(PlastidLayoutArgs),
    /// Export a depth-constrained primary path and unplaced graph segments per component.
    /// These assembly records are not certificates of physical chromosome count.
    Primary(PrimaryArgs),
    /// How many chromosomes the molecules are, and which are conformations of one (recombination
    /// across a repeat with reads for both pairings): a JSON report; annotates the molecules'
    /// FASTA headers and the organelle GFA's paths, sequences unchanged.
    Chromosomes(ChromosomesArgs),
    /// The configuration of an assembly graph that a reference graph's panel supports best among
    /// those the reads rank alike, as `pan reconstruct` takes it, from files a reconstruction
    /// left (no reads): its molecules and the panel's support of every junction.
    PanConfiguration(PanConfigurationArgs),
    /// The gap of a single molecule between the ends of its longest anchor, rebuilt from the HiFi
    /// reads across it where the graph laid it at another length or left the molecule linear
    /// (as `run hifi` does before the homopolymer polish). Writes `--out` only when it is rebuilt.
    SpanFill(SpanFillArgs),
}

#[derive(clap::Args)]
struct SpanFillArgs {
    /// Molecules (FASTA) of `solve linearize`.
    #[arg(long)]
    molecules: PathBuf,
    /// The graph the molecules were laid through.
    #[arg(long)]
    gfa: PathBuf,
    /// The `solve linearize` report (its anchors).
    #[arg(long)]
    linearization: PathBuf,
    /// The organelle's HiFi reads (repeat the flag for several files).
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    out_json: PathBuf,
}

fn span_fill_cmd(args: SpanFillArgs) -> Result<()> {
    let lin: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&args.linearization)?)?;
    let anchors = span_fill::anchors_of(&args.gfa, &lin)?;
    let r = span_fill::fill(&args.molecules, &anchors, &args.reads, &args.out)?;
    if let Some(r) = &r {
        eprintln!("[ovasm] span fill: {} (anchor {} {} bp, trimmed {}; reads across {:?})", r.reason, r.anchor, r.anchor_length, r.anchor_trimmed, r.spanning_gaps);
    }
    std::fs::write(&args.out_json, serde_json::to_string_pretty(&r)?)?;
    Ok(())
}

#[derive(clap::Args)]
struct PanConfigurationArgs {
    /// The individual's assembly graph (`<organelle>/de-novo/assembly.gfa` of a reconstruction).
    #[arg(long)]
    gfa: PathBuf,
    /// The `check evidence` report of that graph (`de-novo/evidence.json`).
    #[arg(long)]
    evidence: PathBuf,
    /// Species reference graph of `ovasm pan merge`; walks of the sample itself are left out.
    #[arg(long)]
    reference: PathBuf,
    /// The individual's `genotypes.tsv` against that graph (`<organelle>/genotypes.tsv`):
    /// tells which panel run is its closest relative. Without it the runs count alike.
    #[arg(long)]
    genotypes: Option<PathBuf>,
    /// PanSN sample of the individual.
    #[arg(long)]
    sample: String,
    #[arg(long)]
    out_fasta: PathBuf,
    #[arg(long)]
    out_json: PathBuf,
}

fn pan_configuration(args: PanConfigurationArgs) -> Result<()> {
    let report = reconstruct::choose_configuration(&reconstruct::ChooseConfig {
        gfa: args.gfa,
        evidence: args.evidence,
        reference: args.reference,
        genotypes: args.genotypes,
        sample: args.sample,
        out_fasta: args.out_fasta,
        out_json: args.out_json,
    })?;
    let cover = &report["pan_posterior"]["cover"];
    eprintln!(
        "[ovasm] pan-configuration: {} panel runs, rho {:.3}; {} of {} open anchor ends decided by the panel, expected share of correct ends {:.3}, {} configurations rank as well",
        report["pan_posterior"]["panel_runs"],
        report["pan_posterior"]["junction_conservation_rho"].as_f64().unwrap_or(f64::NAN),
        cover["ends_decided_by_panel"],
        cover["open_ends"],
        cover["expected_correct_fraction"].as_f64().unwrap_or(f64::NAN),
        cover["equally_good_configurations"]
    );
    Ok(())
}

#[derive(Subcommand)]
enum PanCommand {
    /// Import PGGB GFA or minigraph rGFA as a validated reconstruction reference.
    Import(PanImportArgs),
    /// Build a graph using PGGB or minigraph and normalize it for reconstruction.
    Build(PanBuildArgs),
    /// Merge samples' OV-GFA graphs into one pangenome graph, keeping every configuration path.
    Merge(PanArgs),
    /// Reconstruct one WGS sample using all paths of mitochondrial and plastid reference graphs.
    Reconstruct(ReconstructArgs),
    /// Closest reference genomes of an assembly by k-mer containment (organelle and species).
    Identify(IdentifyArgs),
    /// Retain exact MT/PT sharing evidence from an existing both-organelle assembly.
    Sharing(SharingArgs),
    /// Summarize many samples' `pan reconstruct` runs on one panel: cohort graph with each
    /// sample's read-decided paths, segment presence, site genotypes (VCF), junction
    /// configuration frequencies (reads vs panel) and each sample's nearest panel run.
    Cohort(PanCohortArgs),
}

#[derive(clap::Args)]
struct PanCohortArgs {
    /// Tab-separated: sample<TAB>pan reconstruct output directory, one sample a line.
    #[arg(long)]
    samples: PathBuf,
    /// Output directory: <organelle>/{cohort.gfa,presence.tsv,presence.calls.tsv,
    /// genotypes.tsv,genotypes.vcf,junctions.tsv,nearest.tsv} and cohort.json.
    #[arg(long)]
    out: PathBuf,
    /// mitochondrion, plastid or both.
    #[arg(long, default_value = "both")]
    organelle: String,
    /// ORGANELLE=GFA: the panel graph, when the runs' reference.json does not name one.
    #[arg(long = "reference")]
    references: Vec<String>,
    /// Table with sample, read_length_median and optionally data_limited (a runs directory's
    /// summary.tsv): short-read samples are left out of the cohort's frequencies.
    #[arg(long)]
    sample_info: Option<PathBuf>,
    /// Shortest median read length that counts in frequencies (with --sample-info).
    #[arg(long, default_value_t = pan_cohort::MIN_READ_LENGTH)]
    min_read_length: f64,
}

#[derive(clap::Args)]
struct ChromosomesArgs {
    /// The assembly graph the evidence and linearization are about.
    #[arg(long)]
    gfa: PathBuf,
    #[arg(long)]
    evidence: PathBuf,
    #[arg(long)]
    linearization: PathBuf,
    /// molecules.fasta: its headers get chromosome=, conformation= and share= (in place).
    #[arg(long)]
    molecules: Option<PathBuf>,
    /// organelle.gfa: its representative paths get CH:i: and CF:i: tags (in place).
    #[arg(long = "organelle-gfa")]
    organelle_gfa: Option<PathBuf>,
    /// The organelle's seed FASTA files: a component without their sequence that is far
    /// shallower than the main one is possibly nuclear or contamination.
    #[arg(long = "seeds")]
    seeds: Vec<PathBuf>,
    /// Whole-library k-mer depth of each segment (segment<TAB>depth); without it, the kept
    /// reads' depth (dp). Either way a component at twice or half the main one's depth is
    /// source_pending (counted only in the range's maximum).
    #[arg(long)]
    depths: Option<PathBuf>,
    /// Do not deliver molecules whose components are free of the main one, without seed
    /// sequence, without a circle and with no segment of this many bp: they move from --molecules to
    /// molecules.withheld.fasta beside it (`chromosomes::withhold`). Short-read runs pass
    /// `WITHHOLD_READS` read lengths.
    #[arg(long = "withhold-under")]
    withhold_under: Option<usize>,
    /// Do not deliver apart a circle that shares its component with a longer molecule and is
    /// shorter than this many bp or has fewer than 3 reads across its closing junction
    /// (`chromosomes::withhold_subcircles`); runs pass one median read length.
    #[arg(long = "min-subcircle")]
    min_subcircle: Option<usize>,
    #[arg(long = "out-json")]
    out_json: PathBuf,
}

fn chromosomes(args: ChromosomesArgs) -> Result<()> {
    let read = |p: &PathBuf| -> Result<serde_json::Value> {
        Ok(serde_json::from_str(&std::fs::read_to_string(p).with_context(|| {
            format!("cannot read {}", p.display())
        })?)?)
    };
    let depths = match &args.depths {
        Some(p) => {
            let mut d = std::collections::BTreeMap::new();
            for line in std::fs::read_to_string(p)?.lines() {
                let mut f = line.split_whitespace();
                if let (Some(s), Some(v)) = (f.next(), f.next().and_then(|v| v.parse::<f64>().ok())) {
                    d.insert(s.to_string(), v);
                }
            }
            Some(d)
        }
        None => None,
    };
    let seeds = if args.seeds.is_empty() {
        None
    } else {
        Some(chromosomes::seed_kmers(&args.seeds)?)
    };
    let mut report = chromosomes::call(
        &args.gfa,
        &read(&args.evidence)?,
        &read(&args.linearization)?,
        depths.as_ref(),
        seeds.as_ref(),
    )?;
    if let Some(bp) = args.withhold_under {
        chromosomes::withhold(&mut report, bp);
    }
    if let Some(bp) = args.min_subcircle {
        chromosomes::withhold_subcircles(&mut report, &args.gfa, &read(&args.evidence)?, &read(&args.linearization)?, bp)?;
    }
    if let Some(p) = args.molecules.as_ref().filter(|p| p.exists()) {
        chromosomes::annotate_fasta(p, &report)?;
        if !report.withheld.is_empty() {
            chromosomes::split_withheld(p, &p.with_file_name("molecules.withheld.fasta"), &report)?;
        }
    }
    if let Some(p) = args.organelle_gfa.as_ref().filter(|p| p.exists()) {
        chromosomes::annotate_gfa(p, &report)?;
        chromosomes::drop_withheld_gfa(p, &report)?;
    }
    if !report.withheld.is_empty() || report.excluded.iter().any(|e| e.withheld) {
        let to = args.out_json.with_file_name("components.withheld.fasta");
        chromosomes::write_withheld_segments(&args.gfa, &to, &report)?;
    }
    std::fs::write(&args.out_json, serde_json::to_string_pretty(&report)? + "\n")?;
    match report.count {
        Some(n) => eprintln!("[ovasm] chromosomes: {n}"),
        None if report.fragmented_components => eprintln!(
            "[ovasm] chromosome count unresolved; represented graph groups: {} to {} ({})",
            report.range.0,
            report.range.1,
            report.reasons.join("; ")
        ),
        None => eprintln!(
            "[ovasm] chromosomes: {} to {} ({})",
            report.range.0,
            report.range.1,
            report.reasons.join("; ")
        ),
    }
    Ok(())
}

#[derive(clap::Args)]
struct SharingArgs {
    #[arg(long)]
    assembly: PathBuf,
    #[arg(long)]
    out: PathBuf,
    /// Exact word length; divergent homology and transfer direction are not inferred.
    #[arg(long, default_value_t = 31)]
    k: usize,
}

#[derive(clap::Args)]
struct PanImportArgs {
    #[arg(long)]
    input: PathBuf,
    /// Optional file containing additional validated GFA P/W walks.
    #[arg(long)]
    extra_paths: Option<PathBuf>,
    #[arg(long)]
    out: PathBuf,
    #[arg(long, default_value = "external")]
    sample: String,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum PanBackendChoice { Pggb, Minigraph }

#[derive(clap::Args)]
struct PanBuildArgs {
    #[arg(long, value_enum)]
    backend: PanBackendChoice,
    /// One assembly per sample, SAMPLE=FASTA; first is the minigraph backbone.
    #[arg(long = "assembly", required = true)]
    assemblies: Vec<String>,
    #[arg(long)]
    out: PathBuf,
    #[arg(long, default_value = "external")]
    sample: String,
    #[arg(long, default_value_t = 8)]
    threads: usize,
    /// Executable path; otherwise resolve the selected backend on PATH.
    #[arg(long)]
    executable: Option<PathBuf>,
}

fn build_external_pan(args: PanBuildArgs) -> Result<()> {
    let inputs = args.assemblies.iter().map(|s| {
        let (name, path) = s.split_once('=').context("--assembly requires SAMPLE=FASTA")?;
        Ok((name.to_string(), PathBuf::from(path)))
    }).collect::<Result<Vec<_>>>()?;
    pan_backend::run(&pan_backend::Config {
        backend: match args.backend { PanBackendChoice::Pggb => pan_backend::Backend::Pggb, PanBackendChoice::Minigraph => pan_backend::Backend::Minigraph },
        inputs, out: args.out, threads: args.threads, executable: args.executable, sample: args.sample,
    })?;
    Ok(())
}

#[derive(clap::Args)]
struct ReconstructArgs {
    /// Target WGS read files, including both paired FASTQ mates.
    #[arg(
        long = "reads",
        required_unless_present = "target_reads",
        conflicts_with = "target_reads"
    )]
    reads: Vec<PathBuf>,
    /// Already recruited target files as ORGANELLE=PATH; both organelles required.
    /// Explicit target-input mode preserves an earlier recruitment without rescanning WGS.
    #[arg(long = "target-reads", conflicts_with = "target_depth")]
    target_reads: Vec<String>,
    /// Recruited HiFi reads from the target individual as ORGANELLE=PATH.
    /// These are direct target evidence, not a panel prior; CLR is not supported here.
    #[arg(long = "target-hifi")]
    target_hifi: Vec<String>,
    /// Exploratory mean log(1 + count) target-HiFi ranking; not a posterior.
    #[arg(long, requires = "target_hifi")]
    target_hifi_strength: bool,
    /// Experimental deep bubble protection as ORGANELLE=FRACTION in (0, 1].
    /// Can retain errors and nuclear homologs; default disabled.
    #[arg(long = "experimental-deep-bubble-fraction")]
    experimental_deep_bubble_fraction: Vec<String>,
    /// Recruited HiFi reads as ORGANELLE=SAMPLE=PATH; repeat for prior samples.
    #[arg(long = "prior-reads")]
    prior_reads: Vec<String>,
    /// Blunt reference pan GFA as mitochondrion=PATH or plastid=PATH; both required.
    #[arg(long = "reference", required = true)]
    references: Vec<String>,
    #[arg(long)]
    sample: String,
    #[arg(long)]
    out: PathBuf,
    /// Optional resource cap: kept bases / stored reference graph bases (each node once).
    /// This basis is neither eight genomes summed nor certified physical genome size.
    #[arg(long)]
    target_depth: Option<f64>,
    #[arg(long, default_value_t = 0)]
    salt: u64,
    #[arg(long)]
    threads: Option<usize>,
    /// Recruit from the reference graphs alone, without first walking the individual's
    /// sequence that no reference path holds on the WGS k-mer counts.
    #[arg(long)]
    no_frontier: bool,
    /// Memory of that walk's k-mer count table, in GiB (rounded down to a power of two).
    #[arg(long, default_value_t = 4.0)]
    frontier_memory_gib: f64,
    /// Recruit as before the panel recruited once: twenty passes of open-ended extension instead
    /// of a few passes that only reach past the panel's edges with a bound on what the bait may
    /// grow by (about twice the time).
    #[arg(long)]
    iterative_recruitment: bool,
}

fn reconstruct(args: ReconstructArgs) -> Result<()> {
    if !(args.frontier_memory_gib >= 1.0 / 1024.0) {
        bail!("frontier memory must be at least 1 MiB");
    }
    // two bytes a counter
    let slots_log2 = ((args.frontier_memory_gib * (1u64 << 30) as f64 / 2.0).log2().floor() as u32).min(34);
    let mut references = std::collections::BTreeMap::new();
    for spec in args.references {
        let (o, p) = spec
            .split_once('=')
            .context("reference must be ORGANELLE=GFA")?;
        if !["mitochondrion", "plastid"].contains(&o)
            || references.insert(o.to_string(), PathBuf::from(p)).is_some()
        {
            bail!("give one mitochondrial and one plastid reference GFA");
        }
    }
    let mut target_reads = std::collections::BTreeMap::<String, Vec<PathBuf>>::new();
    for spec in args.target_reads {
        let (o, p) = spec
            .split_once('=')
            .context("target reads must be ORGANELLE=PATH")?;
        if !["mitochondrion", "plastid"].contains(&o) {
            bail!("invalid target organelle {o}");
        }
        target_reads
            .entry(o.to_string())
            .or_default()
            .push(PathBuf::from(p));
    }
    let mut target_hifi = std::collections::BTreeMap::<String, Vec<PathBuf>>::new();
    for spec in args.target_hifi {
        let (o, p) = spec.split_once('=').context("target HiFi must be ORGANELLE=PATH")?;
        if !["mitochondrion", "plastid"].contains(&o) || p.is_empty() { bail!("invalid target HiFi organelle or path"); }
        target_hifi.entry(o.to_string()).or_default().push(PathBuf::from(p));
    }
    let mut experimental_deep_bubble_fraction = std::collections::BTreeMap::new();
    for spec in args.experimental_deep_bubble_fraction {
        let (o, v) = spec.split_once('=').context("experimental deep bubble fraction must be ORGANELLE=FRACTION")?;
        let f: f64 = v.parse().context("invalid experimental deep bubble fraction")?;
        if !["mitochondrion", "plastid"].contains(&o) || !(f > 0.0 && f <= 1.0) || experimental_deep_bubble_fraction.insert(o.to_string(), f).is_some() {
            bail!("give each organelle at most once with a fraction in (0, 1]");
        }
    }
    let mut prior_reads = std::collections::BTreeMap::<String, std::collections::BTreeMap<String, Vec<PathBuf>>>::new();
    for spec in args.prior_reads {
        let (organelle, rest) = spec.split_once('=').context("prior reads must be ORGANELLE=SAMPLE=PATH")?;
        let (sample, path) = rest.split_once('=').context("prior reads must be ORGANELLE=SAMPLE=PATH")?;
        if !["mitochondrion", "plastid"].contains(&organelle) || sample.is_empty() || sample == args.sample || path.is_empty() || !sample.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.')) {
            bail!("invalid prior sample, organelle, path, or target sample used as its own prior");
        }
        prior_reads.entry(organelle.to_string()).or_default().entry(sample.to_string()).or_default().push(PathBuf::from(path));
    }
    if let Some(n) = args.threads {
        if n == 0 {
            bail!("threads must be positive");
        }
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    reconstruct::run(&reconstruct::Config {
        reads: args.reads,
        target_reads,
        target_hifi,
        target_hifi_strength: args.target_hifi_strength,
        experimental_deep_bubble_fraction,
        prior_reads,
        references,
        sample: args.sample,
        out: args.out,
        target_depth: args.target_depth,
        salt: args.salt,
        frontier: (!args.no_frontier).then(|| frontier::Params {
            slots_log2,
            ..Default::default()
        }),
        one_shot_recruitment: !args.iterative_recruitment,
    })?;
    Ok(())
}

#[derive(clap::Args)]
struct IdentifyArgs {
    /// Assembled sequences (FASTA), e.g. `molecules.fasta` from `ovasm solve linearize`.
    #[arg(long)]
    query: PathBuf,
    /// Reference set as NAME=PATH (one genome per record); repeat for several sets.
    #[arg(long = "reference", required = true)]
    references: Vec<String>,
    #[arg(long, default_value_t = 21)]
    k: usize,
    /// Output JSON report.
    #[arg(long)]
    out: PathBuf,
}

fn identify(args: IdentifyArgs) -> Result<()> {
    if !(1..=kmer::MAX_K).contains(&args.k) {
        bail!("--k must be between 1 and {}", kmer::MAX_K);
    }
    let references = args
        .references
        .iter()
        .map(|spec| {
            let (name, path) = spec
                .split_once('=')
                .with_context(|| format!("--reference must be NAME=PATH, got {spec:?}"))?;
            Ok((name.to_string(), PathBuf::from(path)))
        })
        .collect::<Result<Vec<_>>>()?;
    let r = identify::run(&args.query, &references, args.k, &args.out)?;
    if let Some(best) = r.references.first() {
        eprintln!(
            "[ovasm] {} bp, {} k-mers; closest {} ({}): containment {:.3}, identity ~{:.4}",
            r.query_length,
            r.query_kmers,
            best.id,
            best.set,
            best.containment,
            best.estimated_identity
        );
    }
    Ok(())
}

#[derive(clap::Args)]
struct RunArgs {
    /// Use original long reads to select coherent pooled haplotypes within supported phase blocks.
    #[arg(long)]
    resolve_pooled_haplotypes: bool,
    /// Reads: FASTQ/FASTA, optionally .gz; several files after one -i, or -i repeated.
    ///
    /// Read files (FASTQ/FASTA, optionally .gz); repeat for several.
    #[arg(short = 'i', long = "reads", required = true, num_args = 1..)]
    reads: Vec<PathBuf>,
    /// Organelle: mt (default), pt or all (both), as PMAT2 -G.
    ///
    /// Organelle to assemble; `both` recruits once and assembles each into <out>/<organelle>/.
    #[arg(short = 'G', long, value_enum, default_value = "mitochondrion")]
    organelle: pipeline::OrganelleChoice,
    /// Output directory; result.json there says how the run went.
    ///
    /// Output directory: assembly.gfa/json, evidence.json, linearization.json, molecules.fasta
    /// (when there is a molecule), organelle.gfa/json (OV-GFA v1), summary.json; recruit/ and
    /// discover/ for whole-genome reads; replicates/ in standard mode.
    #[arg(short = 'o', long)]
    out: PathBuf,
    /// Set by the subcommand: `run hifi` or `run short`.
    #[arg(skip = pipeline::ReadType::Hifi)]
    read_type: pipeline::ReadType,
    /// whole-genome: recruit the organelle's reads first (stops when fewer than 100 kb are
    /// found). target: the reads are the organelle's already and are assembled as given.
    #[arg(long, value_enum, default_value_t = pipeline::ReadSet::WholeGenome, hide_short_help = true)]
    read_set: pipeline::ReadSet,
    /// Seed FASTA as mt=PATH or pt=PATH (a bare PATH seeds -G); default: built-in seeds of -x.
    ///
    /// Seed FASTA as ORGANELLE=PATH (mitochondrion=mt.fa, plastid=pt.fa; repeat for more
    /// files); a bare PATH seeds the --organelle. Optional: an organelle without --seeds uses
    /// the built-in seed library of --lineage (seeddb/, compiled in), written to <out>/seeds/.
    /// Both organelles are always seeded unless --single-seed, so that each claims its own reads.
    #[arg(short = 'S', long = "seeds")]
    seeds: Vec<String>,
    /// Experimental .ovseed marker pack for additional initial bait from whole-genome FASTQ or FASTA.
    #[arg(long)]
    ovseed: Option<PathBuf>,
    #[command(flatten)]
    ovseed_protein: seed_detect_cli::first_round::ProteinOptions,
    /// Audit JSON as ORGANELLE=PATH for one retained FASTA supplied with --seeds.
    #[arg(long = "seed-source-audit")]
    seed_source_audits: Vec<String>,
    /// Admit exact original records with independently supplied source evidence in seed recruitment.
    #[arg(long)]
    read_admission_manifest: Option<PathBuf>,
    /// SHA-bound original records prohibited from contributing to a named target during seed recruitment.
    #[arg(long)]
    read_source_exclusions: Option<PathBuf>,
    /// Lineage: plant (default), animal or fungi; 0/1/2 as PMAT2 -x. Sets seeds, protein panel, genetic code.
    ///
    /// Built-in seed library for organelles without --seeds: landplants (mitochondrion and
    /// plastid; includes Arabidopsis thaliana), metazoa or fungi (mitochondrion only: use
    /// --organelle mitochondrion).
    #[arg(short = 'x', short_alias = 'l', long, value_enum, default_value_t = seeddb::Lineage::Landplants)]
    lineage: seeddb::Lineage,
    /// Protein seeds from the sample's own reads (the default for HiFi whole-genome reads).
    ///
    /// HiFi whole-genome reads: seed each organelle without --seeds from the sample's own reads
    /// first (`ovasm find protein-seeds`, written to <out>/protein-seeds/): depth clusters called
    /// by their conserved proteins (the --lineage protein panel and genetic code), under the same
    /// depth-gate options. An organelle without a called cluster falls back to the --lineage
    /// seed library. The default for every lineage; --no-protein-seeds turns it off.
    #[arg(short = 'P', long)]
    protein_seeds: bool,
    /// No protein seeds: seed from the --lineage seed library only.
    #[arg(long, conflicts_with = "protein_seeds", hide_short_help = true)]
    no_protein_seeds: bool,
    /// Protein panel for the protein seeds; default: the built-in panel of --lineage.
    #[arg(long, hide_short_help = true)]
    protein_seed_panel: Option<PathBuf>,
    /// Report paired protein gene sets during the HiFi whole-genome protein seed scan.
    #[arg(long)]
    protein_gene_set_audit: bool,
    /// How the HiFi protein seed scan samples depth clusters.
    #[arg(long, value_enum, default_value_t = protein_seed::SampleOrder::Legacy)]
    protein_sample_order: protein_seed::SampleOrder,
    /// Print result.json (the run's outcome for scripts and agents) on standard output too.
    #[arg(long, hide_short_help = true)]
    json: bool,
    /// How whole-genome reads are recruited: seeds; discover (no seeds: depth clusters called
    /// by their organelle proteins, HiFi only); both (seed reads plus the clusters called as
    /// the target, each read once). With discovery each assembly graph first loses the
    /// components that are not the target organelle (`ovasm assemble filter`; assembly.filtered.gfa,
    /// components.json), and the later stages work on the kept ones.
    #[arg(long, value_enum, default_value_t = pipeline::RecruitBy::Seeds, hide_short_help = true)]
    recruit: pipeline::RecruitBy,
    /// Downsample seed-recruited reads to about this depth (recruited bases / seed length).
    /// Right for a single close reference (the desktop runner uses 150 for a custom seed);
    /// leave unset for a multi-species seed database, whose summed length is no genome size.
    #[arg(long, hide_short_help = true)]
    recruit_depth: Option<f64>,
    /// New scratch directory for lossless recruitment input replay (disk space required).
    /// Without it, HiFi recruitment caches the reads in <out>/recruit/input-cache when that
    /// disk has room (a quarter of a byte per base and the read names), so that passes after the
    /// first, and the depth sketch, read the cache instead of decompressing the input again.
    #[arg(long, hide_short_help = true)]
    recruit_cache: Option<PathBuf>,
    /// Never cache the reads for recruitment (see --recruit-cache).
    #[arg(long, conflicts_with = "recruit_cache", hide_short_help = true)]
    no_recruit_cache: bool,
    /// Keep the recruitment intermediates of a finished run: recruit/numt_candidates.fastq, the
    /// read pools of recruit/source_candidates/ and the passes' files (tens of GB on a large
    /// library). By default a run whose status is complete or partial removes those it recorded
    /// after writing its results and lists them in summary.json (intermediates_removed); the
    /// recruited reads (recruit/<organelle>.fastq), every report and every smaller file stay, and
    /// a failed or no_molecule run keeps everything.
    #[arg(long)]
    keep_intermediates: bool,
    /// Keep the HiFi recruitment cache (the reads' packed sequences and their qualities) in up
    /// to this many GiB of memory instead of on disk: the passes and the final outputs then read
    /// no file, for that much more peak memory (15.5 held the reads of up to ~15 GB of
    /// .fastq.gz and runs peaked at 17-19 GB). 0, the default, keeps the cache on disk. The
    /// results are the same either way. OVASM_REPLAY_TOTAL_RAM_MB and OVASM_REPLAY_RAM_MB
    /// (megabytes; all, and the sequences' share) override it; OVASM_REPLAY_RAM_MB alone raises
    /// the total to 31/22 of it when that is more. With --placeholder-qualities no qualities are
    /// held, and the cache is written to disk for the later steps that reread it: a disk too
    /// full for it then stops the run with that error.
    #[arg(long, default_value_t = 0.0, value_name = "GiB", hide_short_help = true)]
    ram_cache_gb: f64,
    /// Write placeholder FASTQ qualities ('I', Phred Q40) for the recruited reads instead of
    /// restoring the input qualities, which saves the final .fastq.gz pass when HiFi recruitment
    /// reads its cache. The qualities are placeholder values (Q40): do not use the recruited
    /// FASTQ for any downstream quality-aware analysis. Off by default.
    #[arg(long, conflicts_with = "keep_recruit_qualities", hide_short_help = true)]
    placeholder_qualities: bool,
    /// Restore the original Phred qualities in the recruited FASTQ. This is the default; the
    /// flag is kept for compatibility.
    #[arg(long, hide_short_help = true)]
    keep_recruit_qualities: bool,
    /// Downsample each organelle's recruited reads to about this read depth before assembly
    /// (HiFi: their median depth in the depth sketch; short reads: the organelle's k-mer depth
    /// as a read depth); 0 keeps every read.
    #[arg(long, default_value_t = 250.0, hide_short_help = true)]
    recruit_max_depth: f64,
    /// Keep at most about this many recruited bases per organelle, which bounds the memory of
    /// assembly whatever recruitment found; 0 for no cap. Short reads too: a plastid at a
    /// seventh of a library (WL354: 35 M reads, 5.3 Gb) went to assembly whole. Assembly memory follows the nuclear
    /// sequence among the reads, not their bases: 4.3 Gb of Medicago polymorpha plastid reads
    /// took 2.5 GB, 8.5 Gb of mostly nuclear Carex echinata "plastid" reads 309 GB. A billion
    /// bases still holds the largest mitochondrial genome (11 Mb) at 90x.
    #[arg(long, default_value_t = 1_000_000_000, hide_short_help = true)]
    recruit_max_bases: u64,
    /// HiFi: the depth gate's organelle threshold for seed recruitment, in multiples of the
    /// nuclear peak depth (`find recruit --gate-fold`; default 3). Extension already lowers it
    /// for an organelle shallower than that but deeper than the nucleus.
    #[arg(long, conflicts_with = "no_extend_gate", hide_short_help = true)]
    extend_gate_fold: Option<f64>,
    /// HiFi: the depth gate's nuclear peak, given instead of judged from the reads' median
    /// depths (`find recruit --nuclear-depth`), which stand two copies deep in a repeat-rich or
    /// polyploid genome.
    #[arg(long, conflicts_with_all = ["no_extend_gate", "genome_size"], hide_short_help = true)]
    nuclear_depth: Option<u32>,
    /// Nuclear genome size (k/m/g, e.g. 1.26g), as PMAT2 -g; estimated from the reads if not given.
    ///
    /// HiFi: the nuclear genome's collapsed size for the depth gate (`find recruit
    /// --genome-size`): all subgenomes of an allopolyploid (1C), one set of an autopolyploid;
    /// bases, or with k, m or g (1.26g).
    #[arg(short = 'g', long, value_parser = parse_genome_size, conflicts_with = "no_extend_gate")]
    genome_size: Option<u64>,
    /// HiFi: recruit without the depth gate (`find recruit` without --extend-gate --bootstrap),
    /// as up to 0.2.1. On a species far from the seed library extension can then run into the
    /// nucleus (Carex echinata: 8.5 Gb of "plastid" reads); --recruit-max-bases still bounds what
    /// goes on to assembly.
    #[arg(long, hide_short_help = true)]
    no_extend_gate: bool,
    /// Seed recruitment: most scanning passes (`ovasm find recruit --iterations`). Default: 60 for
    /// HiFi reads, whose gated recruitment grows a large mitochondrion by a few tens of kilobases
    /// a pass (see pipeline::GATED_RECRUIT_PASSES); `find recruit`'s own default otherwise. A target
    /// stops as soon as it stops growing, so the limit only costs time where one is incomplete.
    #[arg(long, hide_short_help = true)]
    recruit_iterations: Option<usize>,
    /// Checked complete original-read nuclear alignments (ovasm.whole-read-context.v1).
    #[arg(long, hide_short_help = true)]
    read_context: Option<PathBuf>,
    /// Recruit one organelle without a seed for the other (not advised: mitochondrial seeds
    /// alone can extend into the plastid genome).
    #[arg(long, hide_short_help = true)]
    single_seed: bool,
    /// Mode: fast (default), or standard: also downsampled replicates per junction.
    ///
    /// fast: assemble once. standard: also assemble downsampled replicates of the recruited
    /// reads and report, per junction of the full-depth graph, the share of replicates that
    /// reproduce it (summary.json, replicates/junctions.tsv, rs:f/rn:i on organelle.gfa
    /// links). Replicates take half of the reads (at most 100x) and need 30x each, so a full
    /// depth of 60x; below that, and for short reads, the run falls back to fast and says so.
    #[arg(long, value_enum, default_value_t = pipeline::Mode::Fast, hide_short_help = true)]
    mode: pipeline::Mode,
    /// Replicates drawn before the stopping rule applies (1-5). Further ones are drawn until
    /// the junction set was the same in three replicates in a row, or --max-replicates.
    #[arg(long, default_value_t = 3, hide_short_help = true)]
    replicates: usize,
    #[arg(long, default_value_t = replicate::MAX_REPLICATES, hide_short_help = true)]
    max_replicates: usize,
    /// Depth of each replicate instead of half the full depth (at most half of it).
    #[arg(long, hide_short_help = true)]
    replicate_depth: Option<f64>,
    /// Salt of every random draw: recruitment downsampling uses it, replicate i uses salt + i.
    #[arg(long, default_value_t = 0, hide_short_help = true)]
    salt: u64,
    /// Sample name in the output graph (segment names, PanSN paths).
    ///
    /// Sample name in the unified graph (segment names, PanSN paths).
    #[arg(short = 'p', long, default_value = "sample")]
    sample: String,
    /// Protein panel FASTA (headers `class|gene|species`) of the component filter that
    /// graphs of discovered reads (--recruit discover|both) go through; default: the
    /// built-in panel. See `ovasm assemble filter`.
    #[arg(long, hide_short_help = true)]
    component_panel: Option<PathBuf>,
    /// Profile organelle base modifications (`CG`/`CHG`/`CHH` 5mC, `6mA`) and filter NUMTs/NUPTs from modBAM inputs.
    #[arg(long, hide_short_help = true)]
    methylation: bool,
    /// Explicit modBAM file(s) with `MM`/`ML` tags for `--methylation` when `--reads` are FASTQ/FASTA.
    #[arg(long = "methylation-bam", hide_short_help = true)]
    methylation_bam: Vec<PathBuf>,
    /// Maximum per-read CG 5mC fraction allowed during BAM read ingestion (e.g. 0.40 to drop hypermethylated NUMTs/NUPTs).
    #[arg(long, hide_short_help = true)]
    max_read_methylation: Option<f64>,
    /// Recover read-supported mitochondrial paths in complex land-plant HiFi assemblies.
    #[arg(long, hide_short_help = true)]
    recover_mito_paths: bool,
    /// Threads (default: all cores); -T as PMAT2.
    #[arg(short = 't', short_alias = 'T', long, value_parser = clap::value_parser!(u16).range(1..=256))]
    threads: Option<u16>,
}

/// Longest median read length that `run hifi` takes for short reads (`route_short_reads`).
/// Short-read platforms give at most 2 x 300 bp (MiSeq) and 400 bp (DNBSEQ single-end); HiFi
/// reads are a few kilobases at the least (the PMAT2 benchmark's animal and fungal read sets
/// hold reads of about 12 kb on average: Rutpela maculata ERR9284046, 61 Mb in 5,217 reads).
const SHORT_READ_MAX_MEDIAN: usize = 1_000;

/// `run hifi` on short reads assembles them as `run short` does. The sparse HiFi graph samples
/// closed syncmers and goes no lower than k 101 (`K_LADDER`), so a 150 bp read gives it one or
/// two samples and no edge: PMAT2 benchmark, Lepiota venenata SRR30015126 (filed on ENA as
/// "PacBio RS" subreads, in fact DNBSEQ 2 x 150 bp, read names E250003777L1C001R..., every
/// read 150 bp): `run hifi` recruited 1,809 reads and failed with "no k gave the mitochondrion
/// reads an assembly graph" (k 101: 102 distinct k-mers, no unitig), while PMAT2, an overlap
/// assembler, put the same kind of reads together at ~414x. The dense graph of `run short`
/// takes every k-mer and k from the read length.
fn route_short_reads(args: &mut RunArgs) -> Result<()> {
    let median = assemble::median_read_length(&args.reads)?;
    if median > SHORT_READ_MAX_MEDIAN {
        return Ok(());
    }
    if args.extend_gate_fold.is_some()
        || args.nuclear_depth.is_some()
        || args.genome_size.is_some()
        || args.no_extend_gate
    {
        bail!(
            "the reads are short (median {median} bp of the first 10,000 reads of {}), not HiFi: \
             assemble them with `ovasm run short`; --extend-gate-fold, --nuclear-depth, \
             --genome-size and --no-extend-gate set the HiFi depth gate and do not apply",
            args.reads[0].display()
        );
    }
    eprintln!(
        "[ovasm] run: the reads are short (median {median} bp of the first 10,000 reads of {}), \
         not HiFi: assembling them as `ovasm run short` does (dense graph, k from the read length)",
        args.reads[0].display()
    );
    if args.protein_seeds {
        eprintln!(
            "[ovasm] run: --protein-seeds seeds HiFi reads only: seeding the short reads from the --lineage seed library"
        );
        args.protein_seeds = false;
    }
    args.read_type = pipeline::ReadType::Sr;
    Ok(())
}

/// Recruitment passes from shallow protein seeds (whole-read scan, no depth gate; see `run`):
/// every further pass extends into the nucleus.
const PROTEIN_SEED_PASSES: usize = 1;
/// The same for animals and fungi: seeds are genes +- 2 kb, and in a small mitochondrion whose
/// genes sit apart (long control regions, fungal introns and intergenic stretches) the first pass
/// misses part of the molecule. PMAT2 benchmark, one pass: Rhizopus microsporus 186 reads standing
/// for 29 kb of 43 kb, Ganoderma resinaceum 60 of 87 kb, Bibio marci 13 of 16 kb, each assembled
/// into one linear piece; the nucleotide-seeded run of Rhizopus reached the whole 43 kb at pass 2
/// and stopped there (bait complete). Passes stop earlier once no read is added.
const PROTEIN_SEED_PASSES_SMALL_MITO: usize = 3;

/// Recruitment passes from (gated) protein seeds for `lineage`: land plants the usual gated passes
/// (None, `pipeline::GATED_RECRUIT_PASSES`, stopping once the bait stops growing). Seeds are genes
/// +- a read, and a land-plant mitochondrion of 200-500 kb is mostly intergenic: one pass left it
/// partial on 9 of 10 DToL angiosperms (2107407, 2026-11-10: Juncus bufonius 0.27, Euphorbia
/// lathyris 0.13 of the Oatk molecule) where 60 gated passes reach 0.999 and 0.886; the moss
/// Polytrichum commune, whose one-pass precision once argued for a single pass, assembles the same
/// (0.9996) after 60.
fn protein_seed_passes(lineage: seeddb::Lineage) -> Option<usize> {
    match lineage {
        seeddb::Lineage::Metazoa | seeddb::Lineage::Fungi => Some(PROTEIN_SEED_PASSES_SMALL_MITO),
        _ => None,
    }
}

/// Whether the mitochondrial graph goes through the gene-free component filter
/// (`RunConfig::prune_gene_free`): protein seeds of an animal or fungal lineage, whose small
/// mitochondrion the lineage panel's genes mark, whatever the number of recruitment passes. The
/// shallow case recruits in one pass without the depth gate and takes in the most nuclear reads:
/// Acipenser ruthenus (PMAT2 benchmark, 2.82 Gb, the mitochondrion at 7x), 480 reads of which 14
/// mitochondrial, assembled into the 16,785 bp circle beside 24 gene-free nuclear pieces of 143 kb,
/// all kept while the filter followed the pass count (more than one).
fn prune_gene_free(lineage: seeddb::Lineage, protein_seeds_used: bool) -> bool {
    protein_seeds_used && matches!(lineage, seeddb::Lineage::Metazoa | seeddb::Lineage::Fungi)
}

fn seed_organelle(name: &str) -> &str {
    match name {
        "mt" | "mito" => "mitochondrion",
        "pt" | "cp" | "chloroplast" => "plastid",
        other => other,
    }
}

fn run(args: RunArgs) -> Result<()> {
    let out = args.out.clone();
    run_log::record(&out, || run_inner(args))
}

fn run_inner(mut args: RunArgs) -> Result<()> {
    replay::set_ram_cache_gb(args.ram_cache_gb);
    let run_started = std::time::Instant::now();
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n as usize)
            .build_global()?;
    }
    // Set up before the read-length probe so every consumer sees the same original records.
    // The cache lives beside, not inside, a caller-supplied recruitment replay directory.
    let modbam_cache = if args.methylation && !args.no_recruit_cache
        && args.ovseed.is_none()
        && (args.reads.iter().any(|p| methylation::is_bam_path(p))
            || args.methylation_bam.iter().any(|p| methylation::is_bam_path(p)))
    {
        let mut inputs = args.reads.clone();
        inputs.extend(args.methylation_bam.iter().cloned());
        let parent = args.recruit_cache.as_deref().and_then(Path::parent)
            .filter(|path| !path.as_os_str().is_empty()).unwrap_or(&args.out);
        Some(methylation::prepare_modbam_cache(&inputs, &args.out, parent).with_context(|| {
            format!("cannot create lossless modBAM replay in {}", parent.display())
        })?)
    } else {
        None
    };
    if args.read_type == pipeline::ReadType::Hifi {
        route_short_reads(&mut args)?;
    }
    if args.recruit_max_depth.is_nan() || args.recruit_max_depth < 0.0 {
        bail!("--recruit-max-depth must be 0 (no cap) or positive");
    }
    if args.recruit_iterations == Some(0) {
        bail!("--recruit-iterations must be at least 1");
    }
    if args.ovseed.is_some() {
        if args.ovseed_protein.ovseed_paired
            && (args.read_type != pipeline::ReadType::Sr || args.reads.len() != 2)
        {
            bail!("--ovseed-paired needs run short with exactly two mate files");
        }
        if args.read_set != pipeline::ReadSet::WholeGenome
            || args.recruit != pipeline::RecruitBy::Seeds
        {
            bail!("--ovseed requires --read-set whole-genome and --recruit seeds");
        }
        if args.read_admission_manifest.is_some() || args.read_source_exclusions.is_some() {
            bail!("--ovseed cannot be combined with --read-admission-manifest or --read-source-exclusions");
        }
        if args.reads.iter().any(|path| methylation::is_bam_path(path)) {
            bail!("--ovseed requires FASTQ or FASTA reads");
        }
    }
    if args.extend_gate_fold.is_some_and(|f| f.is_nan() || f <= 0.0) {
        bail!("--extend-gate-fold must be positive");
    }
    if args.nuclear_depth == Some(0) {
        bail!("--nuclear-depth must be positive");
    }
    let gate_options = args.extend_gate_fold.is_some()
        || args.nuclear_depth.is_some()
        || args.genome_size.is_some()
        || args.no_extend_gate;
    if gate_options && args.read_type != pipeline::ReadType::Hifi {
        bail!(
            "--extend-gate-fold, --nuclear-depth, --genome-size and --no-extend-gate set the HiFi depth gate: run hifi only (short reads are gated by their k-mer depths)"
        );
    }
    if gate_options
        && (args.read_set == pipeline::ReadSet::Target
            || args.recruit == pipeline::RecruitBy::Discover)
    {
        bail!(
            "--extend-gate-fold, --nuclear-depth, --genome-size and --no-extend-gate set seed recruitment's depth gate: not with --read-set target or --recruit discover"
        );
    }
    let single = match args.organelle {
        pipeline::OrganelleChoice::Mitochondrion => Some("mitochondrion"),
        pipeline::OrganelleChoice::Plastid => Some("plastid"),
        pipeline::OrganelleChoice::Both => None,
    };
    let mut seeds: std::collections::BTreeMap<String, Vec<PathBuf>> = Default::default();
    for spec in &args.seeds {
        let (name, path) = match (spec.split_once('='), single) {
            (Some((name, path)), _) => (name, path),
            (None, Some(organelle)) => (organelle, spec.as_str()),
            (None, None) => {
                bail!("--seeds must be ORGANELLE=PATH with --organelle both, got {spec:?}")
            }
        };
        // the short names of `-g` work here too (mt=PATH, pt=PATH)
        seeds.entry(seed_organelle(name).to_string()).or_default().push(path.into());
    }
    if args.read_admission_manifest.is_some()
        && (args.read_set != pipeline::ReadSet::WholeGenome
            || args.recruit == pipeline::RecruitBy::Discover)
    {
        bail!("--read-admission-manifest requires whole-genome seed recruitment");
    }
    if args.read_source_exclusions.is_some()
        && (args.read_set != pipeline::ReadSet::WholeGenome || args.recruit != pipeline::RecruitBy::Seeds)
    {
        bail!("--read-source-exclusions requires whole-genome recruitment with --recruit seeds");
    }
    if !args.seed_source_audits.is_empty()
        && (args.read_set != pipeline::ReadSet::WholeGenome
            || args.recruit == pipeline::RecruitBy::Discover)
    {
        bail!("--seed-source-audit requires whole-genome seed recruitment");
    }
    let mut checked = std::collections::BTreeMap::new();
    for spec in &args.seed_source_audits {
        let (name, path) = spec.split_once('=')
            .with_context(|| format!("--seed-source-audit expects ORGANELLE=PATH, got {spec:?}"))?;
        let name = seed_organelle(name);
        if !protein_seed::ORGANELLES.contains(&name) {
            bail!("--seed-source-audit: invalid organelle {name:?}");
        }
        if checked.contains_key(name) {
            bail!("--seed-source-audit: more than one audit for {name}");
        }
        let [view] = seeds.get(name).map(Vec::as_slice).unwrap_or_default() else {
            bail!("--seed-source-audit requires exactly one --seeds FASTA for {name}");
        };
        let verified = seed_source::verify(Path::new(path), view, name)?;
        checked.insert(name.to_string(), verified);
    }
    let mut seed_source_audits = std::collections::BTreeMap::new();
    // Whole-genome reads are recruited with seeds unless discovery does it: an organelle
    // without --seeds takes the built-in library (its other organelle too, unless --single-seed).
    // protein seeds: asked for, or the default for HiFi whole-genome reads recruited with seeds,
    // in every lineage: the seed libraries are far from most animals and fungi, and of 26 DToL
    // land plants the protein seeds did better than the library in 8 (Acer campestre
    // mitochondrion 0.02 to 0.9985 of Oatk's, Buxus 0.86 to 0.998), the same in 15, worse in 3
    if args.ovseed.is_some() && args.protein_seeds {
        bail!("--ovseed already selects the protein prescan; omit --protein-seeds");
    }
    let protein_seeds = args.ovseed.is_none()
        && (args.protein_seeds
            || (!args.no_protein_seeds
                && args.read_type == pipeline::ReadType::Hifi
                && args.read_set == pipeline::ReadSet::WholeGenome
                && args.recruit != pipeline::RecruitBy::Discover));
    if args.protein_seeds
        && (args.read_type != pipeline::ReadType::Hifi
            || args.read_set != pipeline::ReadSet::WholeGenome
            || args.recruit == pipeline::RecruitBy::Discover)
    {
        bail!(
            "--protein-seeds seeds the recruitment of HiFi whole-genome reads: run hifi, not with --read-set target or --recruit discover"
        );
    }
    if args.protein_gene_set_audit && !protein_seeds {
        bail!("--protein-gene-set-audit requires a protein seed scan");
    }
    // the organelles seeded (the asked one and, unless --single-seed, its competitor)
    // and only those the lineage has (no plastid in metazoa or fungi)
    let wanted: Vec<&'static str> = match single {
        Some(o) if args.single_seed => vec![o],
        _ => protein_seed::ORGANELLES
            .iter()
            .copied()
            .filter(|o| Some(*o) == single || args.lineage.fasta(o).is_some())
            .collect(),
    };
    let scan_proteins = protein_seeds && wanted.iter().any(|o| !seeds.contains_key(*o));
    if args.protein_gene_set_audit && !scan_proteins {
        bail!("--protein-gene-set-audit requires an organelle without explicitly supplied seeds");
    }
    if args.protein_sample_order == protein_seed::SampleOrder::StableRecord && !scan_proteins {
        bail!("--protein-sample-order stable-record requires a HiFi protein seed scan");
    }
    for (name, view) in checked {
        let (path, provenance) = view.materialize(&args.out)?;
        seeds.insert(name.clone(), vec![path]);
        seed_source_audits.insert(name, provenance);
    }
    let mut builtin_seeds = std::collections::BTreeSet::new();
    // Recruitment passes when every seeded organelle has protein seeds (`protein_seed_passes`): land
    // plants the usual gated passes, animals and fungi up to three, shallow seeds one. Set (Some) only
    // where the passes are capped; `protein_seeds_used` says whether protein seeds took over.
    let mut protein_passes = None;
    let mut protein_seeds_used = false;
    let mut shallow = false;
    let mut bounded_plant_mitochondrion = false;
    // per organelle: the seeds of its protein-seed cluster with the most genes, whose node depth
    // is the organelle's in assembly (`assemble graph --depth-reference`)
    let mut depth_reference: std::collections::BTreeMap<String, PathBuf> = Default::default();
    let mut shared_depth_gate: Option<std::sync::Arc<crate::seedfree::DepthGate>> = None;
    let mut shared_replay: Option<std::sync::Arc<std::sync::Mutex<Option<crate::replay::Replay>>>> = None;
    let mut automatic_replay_failed = false;
    if args.read_set == pipeline::ReadSet::WholeGenome
        && args.recruit != pipeline::RecruitBy::Discover
    {
        if scan_proteins {
            let mut p = protein_seed_params(
                3000,
                2000,
                (args.nuclear_depth, args.genome_size, args.extend_gate_fold),
                5,
                0.3,
                panel::Panel::lineage_min_hits(args.lineage.name()),
            )?;
            p.sample_order = args.protein_sample_order;
            let panel = load_panel(
                args.protein_seed_panel.as_deref(),
                args.lineage,
                None,
                p.panel.k,
                &[],
            )?;
            let searched: Vec<_> = wanted.iter().copied()
                .filter(|name| !seed_source_audits.contains_key(*name))
                .collect();
            let can_share_cache = args.read_type == pipeline::ReadType::Hifi
                && (args.recruit_cache.is_some() || !args.no_recruit_cache)
                && args.protein_sample_order != protein_seed::SampleOrder::StableRecord
                && args.read_admission_manifest.is_none()
                && args.read_source_exclusions.is_none()
                && args.max_read_methylation.is_none()
                && !args.reads.iter().any(|r| methylation::is_bam_path(r));
            let (prebuilt_cache, prebuilt_sketch, cache_stage) = if can_share_cache {
                std::fs::create_dir_all(&args.out)?;
                let cache_dir = match &args.recruit_cache {
                    Some(dir) => Some(dir.clone()),
                    None => pipeline::default_recruit_cache(
                        &args.reads,
                        args.read_type,
                        &args.out,
                        &args.out.join("recruit"),
                        pipeline::AutomaticReplay::Shared,
                    )?,
                };
                if let Some(dir) = cache_dir {
                    // placeholder qualities (`--no-restore-qualities` below) want none cached
                    let quals = !(args.placeholder_qualities && !args.keep_recruit_qualities);
                    let disk_quals = if quals && args.recruit_cache.is_none() {
                        pipeline::disk_quality_budget(&args.reads, &args.out)?
                    } else {
                        None
                    };
                    let automatic = args.recruit_cache.is_none();
                    match replay::Replay::build_with_gate_sketch_for(&dir, &args.reads, quals, disk_quals, automatic) {
                        Ok((r, s, st)) => (Some(r), Some(s), Some(st)),
                        Err(error) if error.is::<replay::AutomaticCacheUnavailable>() => {
                            automatic_replay_failed = true;
                            eprintln!("[ovasm] automatic replay unavailable ({error:#}); reading the original inputs");
                            (None, None, None)
                        }
                        Err(error) => return Err(error),
                    }
                } else {
                    (None, None, None)
                }
            } else {
                (None, None, None)
            };
            let seed_mode = if args.protein_gene_set_audit {
                protein_seed::SeedMode::GeneSetAudit
            } else {
                protein_seed::SeedMode::Legacy
            };
            let seed_dir = args.out.join("protein-seeds");
            let (mut report, mut built_gate) = protein_seed::run_with_gate_and_replay(
                &args.reads,
                &panel,
                &p,
                &searched,
                &seed_dir,
                seed_mode,
                prebuilt_cache.as_ref(),
                prebuilt_sketch,
                cache_stage,
                None,
            )?;
            eprintln!("{}", report.summary());
            let unseeded: Vec<&str> =
                wanted.iter().copied().filter(|o| !seeds.contains_key(*o)).collect();
            let mut plant_band = None;
            if report.allows_ungated_recruitment() && !args.no_extend_gate
                && args.lineage == seeddb::Lineage::Landplants && unseeded.contains(&"mitochondrion")
            {
                if let Some(source) = report.seeds.get("mitochondrion") {
                    let path = seed_dir.join("protein_seeds.mitochondrion.depth-cohort.fasta");
                    if let Some(band) = protein_seed::bounded_plant_mitochondrial_seeds(source, &path, &built_gate)? {
                        plant_band = Some((band, path));
                        if p.depth_fold.is_none() && band.low > f64::from(built_gate.nuclear_peak_depth) {
                            // Reclassify at the measured floor to find mitochondrial regions
                            // that the original, local protein seed crops did not reach.
                            let mut adjusted = p.clone();
                            adjusted.depth_fold = Some(band.low / f64::from(built_gate.nuclear_peak_depth));
                            let retry = protein_seed::run_with_gate_and_replay(
                                &args.reads, &panel, &adjusted, &searched, &seed_dir.join("adjusted-depth"),
                                seed_mode, prebuilt_cache.as_ref(), None, None, Some(built_gate.clone()),
                            );
                            match retry {
                                Ok((refined, gate))
                                    if refined.clusters.iter().any(|c| c.seeded.contains(&"mitochondrion"))
                                        && report.seeds.keys().all(|o| refined.seeds.contains_key(o)) =>
                                {
                                    eprintln!("[ovasm] run: recovered a mitochondrial protein seed cluster at a {:.1}x depth floor", band.low);
                                    eprintln!("{}", refined.summary());
                                    report = refined;
                                    built_gate = gate;
                                    plant_band = None;
                                }
                                Ok(_) => eprintln!("[ovasm] run: retaining the bounded mitochondrial seeds after depth reclassification"),
                                Err(e) => eprintln!("[ovasm] warning: mitochondrial depth reclassification failed: {e:#}"),
                            }
                        }
                    }
                }
            }
            if let Some(built_replay) = prebuilt_cache {
                shared_replay = Some(std::sync::Arc::new(std::sync::Mutex::new(Some(built_replay))));
            }
            for &o in &searched {
                // the complete organelle holds its whole gene set; a repeat or an insert array
                // that a cluster of its own stands for, a part of it
                let best = report
                    .clusters
                    .iter()
                    .enumerate()
                    .filter(|(_, c)| c.seeded.contains(&o))
                    .map(|(i, c)| {
                        let genes = if o == "mitochondrion" { c.mitochondrion.genes } else { c.plastid.genes };
                        (genes, c.depth, i + 1)
                    })
                    .max_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
                if let (Some((genes, depth, c)), Some(seeds)) = (best, report.seeds.get(o)) {
                    let tag = format!(" cluster={c} ");
                    let text = std::fs::read_to_string(seeds)?;
                    let mine: String = text
                        .split('>')
                        .skip(1)
                        .filter(|r| r.lines().next().is_some_and(|h| h.contains(&tag)))
                        .map(|r| format!(">{r}"))
                        .collect();
                    if !mine.is_empty() {
                        let path = seeds.with_file_name(format!("protein_seeds.{o}.depth.fasta"));
                        std::fs::write(&path, mine)?;
                        eprintln!(
                            "[ovasm] run: {o}: node depth from the seeds of cluster {c} ({genes} genes, {depth:.0}x)"
                        );
                        depth_reference.insert(o.to_string(), path);
                    }
                }
            }
            if report.allows_ungated_recruitment() {
                // the organelle is about as deep as the nucleus in these reads: a depth gate on
                // recruitment would refuse its reads as it refused them in the seed search
                eprintln!(
                    "[ovasm] run: protein seeds from the whole-read scan below the global depth gate"
                );
                shallow = true;
            }
            for &o in &unseeded {
                if let Some(path) = report.seeds.get(o) {
                    seeds.insert(o.to_string(), vec![path.clone()]);
                }
            }
            if let Some((band, path)) = plant_band {
                built_gate.report.plant_mitochondrial_band = Some(band);
                seeds.insert("mitochondrion".into(), vec![path.clone()]);
                depth_reference.insert("mitochondrion".into(), path);
                bounded_plant_mitochondrion = true;
            }
            if args.read_type == pipeline::ReadType::Hifi {
                shared_depth_gate = Some(std::sync::Arc::new(built_gate));
            }
            if unseeded.iter().all(|o| report.seeds.contains_key(o)) {
                // without the depth gate (an organelle no deeper than the nucleus) every further pass
                // extends into the nucleus: PMAT2 benchmark, Orcinus orca, 237 reads after one pass,
                // 7,237 (660 kb) after three, killed at 30.6 GB. Whole-read seeds that pass the gate
                // (Acanthosoma haemorrhoidale) are not shallow and get the gate and the usual passes.
                protein_seeds_used = true;
                protein_passes = if shallow && !bounded_plant_mitochondrion {
                    Some(PROTEIN_SEED_PASSES)
                } else {
                    protein_seed_passes(args.lineage)
                };
            } else {
                eprintln!(
                    "[ovasm] run: no protein seeds for {}: the --lineage seed library seeds it, with the usual recruitment passes",
                    unseeded
                        .iter()
                        .filter(|o| !report.seeds.contains_key(*o))
                        .copied()
                        .collect::<Vec<_>>()
                        .join(" and ")
                );
            }
        }
        let dir = args.out.join("seeds");
        if let Some(pack) = &args.ovseed {
            seed_detect_cli::fill_ovseed_bootstraps(pack, &mut seeds, &dir, single, args.single_seed, args.lineage)?;
        }
        builtin_seeds =
            seeddb::fill_missing(&mut seeds, &dir, single, args.single_seed, args.lineage)?;
        if !builtin_seeds.is_empty() {
            eprintln!(
                "[ovasm] run: no --seeds for {}: using the built-in {} seed library {} ({})",
                builtin_seeds
                    .iter()
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(" and "),
                args.lineage.name(),
                args.lineage.version(),
                dir.display()
            );
        }
    }
    let out = args.out.clone();
    let json_out = args.json;
    let keep_intermediates = args.keep_intermediates;
    let phase = if args.resolve_pooled_haplotypes && args.read_type == pipeline::ReadType::Hifi {
        assemble::PooledPhaseInput::HiFi(&[])
    } else {
        assemble::PooledPhaseInput::Off
    };
    let report = pipeline::run_with_pooled(&pipeline::RunConfig {
        recover_small_mitochondrion: scan_proteins
            && matches!(args.lineage, seeddb::Lineage::Metazoa | seeddb::Lineage::Fungi)
            && args.protein_seed_panel.is_none()
            && args.recruit_iterations.is_none()
            && args.read_admission_manifest.is_none()
            && args.read_source_exclusions.is_none(),
        reads: args.reads,
        high_error: false,
        organelle: args.organelle,
        out: args.out.clone(),
        read_type: args.read_type,
        read_set: args.read_set,
        seeds,
        ovseed: args.ovseed,
        ovseed_protein: args.ovseed_protein,
        builtin_seeds,
        seed_source_audits,
        read_admission_manifest: args.read_admission_manifest,
        read_source_exclusions: args.read_source_exclusions,
        seed_lineage: args.lineage,
        recruit: args.recruit,
        recruit_depth: args.recruit_depth,
        recruit_cache: args.recruit_cache,
        auto_recruit_cache: !args.no_recruit_cache && !automatic_replay_failed,
        // HiFi recruitment in `run` is gated (`find recruit --extend-gate --bootstrap`) unless
        // --no-extend-gate: the 0.2.1 ungated mode ran into the nucleus on species far from the
        // seed library (see docs/release-0.3.0.md).
        gated_recruit: !args.no_extend_gate && (!shallow || bounded_plant_mitochondrion),
        recruit_gate_fold: args.extend_gate_fold,
        recruit_nuclear_depth: args.nuclear_depth,
        recruit_genome_size: args.genome_size,
        assemble_k: None,
        recruit_max_depth: (args.recruit_max_depth > 0.0).then_some(args.recruit_max_depth),
        recruit_max_bases: (args.recruit_max_bases > 0).then_some(args.recruit_max_bases),
        recruit_iterations: args.recruit_iterations.or(protein_passes),
        read_context: args.read_context,
        single_seed: args.single_seed,
        mode: args.mode,
        replicates: args.replicates,
        max_replicates: args.max_replicates,
        replicate_depth: args.replicate_depth,
        salt: args.salt,
        sample: args.sample,
        component_panel: args.component_panel,
        prune_gene_free: prune_gene_free(args.lineage, protein_seeds_used),
        other_organelle_filter: false,
        shallow_seeds: shallow,
        depth_reference,
        methylation: args.methylation,
        methylation_bam: args.methylation_bam,
        max_read_methylation: args.max_read_methylation,
        recover_mito_paths: args.recover_mito_paths,
        shared_depth_gate,
        shared_replay: shared_replay.clone(),
        placeholder_recruit_qualities: args.placeholder_qualities && !args.keep_recruit_qualities,
    }, phase);
    if report.is_ok() {
        if let Some(cell) = &shared_replay {
            if let Ok(mut guard) = cell.lock() {
                if let Some(unused) = guard.take() {
                    let _ = unused.remove();
                }
            }
        }
    }
    if let Some(cache) = &modbam_cache {
        cache.write_receipt()?;
    }
    let result = result::write(&out, &report, run_started.elapsed().as_secs_f64())?;
    if json_out {
        println!("{}", serde_json::to_string_pretty(&result)?);
    }
    let report = report?;
    let status = result["status"].as_str().unwrap_or("failed");
    // never fails the run: its results are written (warnings go to stderr and summary.json)
    let freed = pipeline::finish_intermediates(&out, status, keep_intermediates);
    if freed > 0 {
        eprintln!(
            "[ovasm] run: removed {:.2} GB of recruitment intermediates, listed in summary.json (--keep-intermediates keeps them)",
            freed as f64 / 1e9
        );
    }
    eprintln!(
        "[ovasm] run: {} -> {}; peak RSS {}",
        result["status"].as_str().unwrap_or(""),
        out.join("result.json").display(),
        report["peak_rss_mb"]
            .as_f64()
            .map_or("n/a".into(), |m| format!("{m:.0} MB"))
    );
    Ok(())
}

#[derive(clap::Args)]
struct CorrectArgs {
    /// Organelle reads (e.g. from `ovasm find recruit`), FASTQ/FASTA, optionally .gz.
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// k of each correction round, in order (repeat the flag); small k first for noisy reads.
    #[arg(long = "k", default_values_t = vec![17, 25])]
    k: Vec<usize>,
    /// Solid-count threshold (default: the valley after the error peak, per round).
    #[arg(long)]
    min_count: Option<u32>,
    /// Allowed relative length difference between a bridging path and the read gap.
    #[arg(long, default_value_t = 0.2)]
    length_tolerance: f64,
    /// Longest read gap (bp) searched for a bridge.
    #[arg(long, default_value_t = 1000)]
    max_gap: usize,
    /// Graph steps searched per gap.
    #[arg(long, default_value_t = 20_000)]
    max_steps: usize,
    /// Keep read ends outside the first and last solid anchor (trimmed by default).
    #[arg(long)]
    keep_ends: bool,
    /// Solid k-mers must reach this fraction of their best sibling's count (0 disables);
    /// removes systematic minority errors such as homopolymer length calls.
    #[arg(long, default_value_t = 0.0)]
    relative: f64,
    /// Auto solid threshold is at least this fraction of the solid k-mers' peak count.
    #[arg(long, default_value_t = 0.3)]
    peak_fraction: f64,
    /// Judge each read against a solid threshold from its own k-mer depth (self-correction of
    /// high-error reads such as PacBio CLR, whose low-depth stretches miss the global threshold).
    #[arg(long)]
    local_depth: bool,
    /// Internal: the reads are high-error long reads (`ovasm run ont` on PacBio CLR); turns on
    /// the high-error parts of correction (`CorrectParams::high_error`).
    #[arg(long, hide = true)]
    high_error: bool,
    /// Accurate short reads (Illumina) whose k-mers define the solid set (hybrid correction);
    /// repeat for several files, e.g. both mates.
    #[arg(long = "short-reads")]
    short_reads: Vec<PathBuf>,
    /// With --short-reads: self-correction rounds (the reads' own k-mers) after the hybrid ones,
    /// for stretches the short reads do not cover (repeat the flag) [default: 15 21 25].
    #[arg(long = "self-k")]
    self_k: Vec<usize>,
    /// With --short-reads: hybrid rounds only.
    #[arg(long)]
    no_self_rounds: bool,
    /// ONT error-correction chemistry: `auto` selects hifiasm-style phased overlap correction on
    /// R10 FASTQ reads and keeps the `k = 17, 25` solid-kmer dBG scheme for R9, CLR, FASTA, and
    /// `--short-reads`.
    #[arg(
        long,
        value_enum,
        default_value_t = r10_correct::OntChemistry::Auto,
        conflicts_with = "r10"
    )]
    chemistry: r10_correct::OntChemistry,
    /// Shorthand for `--chemistry r10` (ONT R10.4 / Simplex phased overlap error correction).
    #[arg(long)]
    r10: bool,
    #[arg(long)]
    threads: Option<usize>,
    /// Output FASTA of corrected reads.
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    out_json: PathBuf,
}

fn correct(args: CorrectArgs) -> Result<()> {
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    let explicit_legacy_tuning =
        args.min_count.is_some() || args.relative > 0.0 || args.k != vec![17, 25];
    let chemistry = if args.r10 {
        r10_correct::OntChemistry::R10
    } else if args.chemistry == r10_correct::OntChemistry::Auto && explicit_legacy_tuning {
        r10_correct::OntChemistry::Legacy
    } else {
        args.chemistry
    };
    let r = correct::run_with_chemistry(
        args.reads,
        args.short_reads,
        &args.k,
        &if args.no_self_rounds {
            Vec::new()
        } else if args.self_k.is_empty() {
            vec![15, 21, 25]
        } else {
            args.self_k.clone()
        },
        correct::CorrectParams {
            k: args.k[0],
            min_count: args.min_count,
            length_tolerance: args.length_tolerance,
            max_gap: args.max_gap,
            max_steps: args.max_steps,
            keep_ends: args.keep_ends,
            relative: args.relative,
            peak_fraction: args.peak_fraction,
            local_depth: args.local_depth,
            high_error: args.high_error,
        },
        chemistry,
        &args.out,
        &args.out_json,
    )?;
    eprintln!(
        "[ovasm] corrected reads ({}) -> {}; {}",
        r.chemistry, r.output, run_log::elapsed(r.elapsed_seconds)
    );
    Ok(())
}

#[derive(clap::Args)]
struct AssembleArgs {
    /// Select locally coherent haplotype branches using independent original reads.
    #[arg(long, conflicts_with = "cleaning_audit_only")]
    resolve_pooled_haplotypes: bool,
    /// R10 original reads for phasing a base graph assembled from corrected reads.
    #[arg(long = "pooled-r10-reads", requires = "resolve_pooled_haplotypes", hide = true)]
    pooled_r10_reads: Vec<PathBuf>,
    /// Record cleaning proposals without deleting unitigs (diagnostic, default off).
    #[arg(long)]
    cleaning_audit_only: bool,
    /// Experimental: skip the short-bubble removal rule at this fraction of graph depth.
    /// Other cleaning rules may still remove a branch. Can retain errors or nuclear homologues;
    /// requires explicit --k and --s 0.
    #[arg(long, conflicts_with = "cleaning_audit_only")]
    experimental_deep_bubble_fraction: Option<f64>,
    /// Organelle reads (e.g. from `ovasm find recruit`), FASTQ/FASTA, optionally .gz.
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// Node k-mer length (odd). Longer k gives cleaner graphs at organelle depth; 1001 and 701
    /// both reach 16/16 Nipponbare junctions (tolerant scoring), 501 only 10-14. Default: the
    /// largest of 1001, 701, ... 101 whose node depth reaches 22 (see `assemble::run_auto_k`);
    /// in dense mode the median read length minus 23 (see `assemble::dense_k`).
    #[arg(long)]
    k: Option<usize>,
    /// Syncmer s-mer length; 0 makes every k-mer a node (dense mode, for short reads).
    #[arg(long, default_value_t = 31)]
    s: usize,
    /// Node depth automatic k must reach (default 22; see `assemble::run_auto_k`).
    #[arg(long)]
    auto_k_depth: Option<f64>,
    /// Minimum reads for a node or an edge (default: a tenth of the typical node depth, >= 3).
    #[arg(long)]
    min_count: Option<u32>,
    /// Automatic minimum reads as this fraction of the typical node depth (default 0.1, at
    /// least 3; in (0, 1]). Ignored when --min-count is given. A lower fraction keeps
    /// low-frequency connections but also more error nodes at high depth; on one HiFi sample
    /// 0.03-0.05 recovered minor repeat-mediated junctions, and on 17 other HiFi samples
    /// 4 of 17 gained low-depth fragments or extra sequence, so it is opt-in.
    #[arg(long)]
    min_count_fraction: Option<f64>,
    /// Nuclear depth over the organelle's own depth in the whole library (`ovasm run` passes
    /// recruitment's): a dead-end branch off a junction no deeper than 1.5 times that share of
    /// the node depth is a NUMT's nuclear flank and is removed. Not given: no such removal.
    #[arg(long)]
    nuclear_share: Option<f64>,
    /// FASTA of sequence known to be the organelle's (`ovasm run --protein-seeds` passes the seeds
    /// of the protein-seed cluster with the most genes): the node depth is the median count of
    /// the graph's nodes at its k-mers, so a deeper repeat among the reads does not set it.
    #[arg(long)]
    depth_reference: Option<PathBuf>,
    /// Complete original-read nuclear context; shared local matches do not establish source.
    #[arg(long)]
    read_context: Option<PathBuf>,
    /// Diagnostic replay of `ovasm run`: the finished plastid molecules (FASTA) whose 21-mers
    /// mark MTPT tips that cleaning keeps when original reads thread them from a mitochondrial flank.
    #[arg(long, hide = true)]
    mtpt_plastid: Vec<PathBuf>,
    /// Protect non-plastid terminal paths with original HiFi read witnesses.
    #[arg(long, hide = true, requires = "mtpt_plastid")]
    recover_mito_tips: bool,
    /// Legacy name of `--rust-hpc` kept for existing callers; not a chromosome-count setting.
    #[arg(long, hide = true, conflicts_with = "auto_k_depth")]
    multichrom_graph: bool,
    /// Experimental homopolymer-run coordinates for the same assembly engine: reads are
    /// run-compressed as they are read in, run lengths restored from original reads, then the
    /// shared junction stage runs. --k counts runs (default 1001); --min-count and
    /// --min-count-fraction act as in base coordinates. Read correction and general repeat
    /// unzipping are not implemented.
    #[arg(long, conflicts_with_all = ["multichrom_graph", "auto_k_depth"])]
    rust_hpc: bool,
    /// Internal: the reads are high-error long reads (`ovasm run ont` on PacBio CLR); see
    /// `AssembleParams::high_error`.
    #[arg(long, hide = true)]
    high_error: bool,
    #[arg(long)]
    threads: Option<usize>,
    /// Output assembly graph (GFA, exact nM overlaps).
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    out_json: PathBuf,
}

fn assemble(args: AssembleArgs) -> Result<()> {
    if args.mtpt_plastid.is_empty() {
        return assemble_with_mtpt(args, None);
    }
    let mut molecules = Vec::new();
    for path in &args.mtpt_plastid {
        recruit::for_each_rec(path, |r| {
            molecules.push((String::from_utf8_lossy(&r.id).into_owned(), r.seq));
        })?;
    }
    let words = graph_end_addback::plastid_words(&molecules);
    let reads = args.reads.clone();
    let mut support = graph_end_addback::MtptReadSupport::new(&words, &reads);
    support.original_mito_tips = args.recover_mito_tips;
    assemble_with_mtpt(args, Some(&support))
}

fn assemble_with_mtpt(args: AssembleArgs, mtpt: Option<&graph_end_addback::MtptReadSupport<'_>>) -> Result<()> {
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    let coordinates = if args.rust_hpc || args.multichrom_graph {
        assemble::Coordinates::HomopolymerRuns
    } else {
        assemble::Coordinates::Bases
    };
    let automatic_k = args.k.is_none() && args.s != 0;
    let raw_hifi = (args.resolve_pooled_haplotypes && args.pooled_r10_reads.is_empty())
        .then(|| args.reads.clone());
    let phase = if let Some(reads) = &raw_hifi {
        assemble::PooledPhaseInput::HiFi(reads)
    } else if args.resolve_pooled_haplotypes {
        assemble::PooledPhaseInput::R10(&args.pooled_r10_reads)
    } else {
        assemble::PooledPhaseInput::Off
    };
    let report = assemble::run_engine_with_pooled(
        args.reads,
        assemble::EngineParams {
            cleaning_audit_only: args.cleaning_audit_only,
            experimental_deep_bubble_fraction: args.experimental_deep_bubble_fraction,
            mtpt,
            coordinates,
            k: args.k,
            s: args.s,
            min_count: args.min_count,
            min_count_fraction: args.min_count_fraction,
            nuclear_share: args.nuclear_share, depth_reference: args.depth_reference.map(|p| &*Box::leak(p.into_boxed_path())),
            auto_k_depth: args.auto_k_depth.unwrap_or(assemble::AUTO_K_NODE_DEPTH),
            context: args.read_context.as_deref(),
            high_error: args.high_error,
        },
        &args.out,
        &args.out_json,
        phase,
    )?;
    let r = match report {
        assemble::EngineReport::HomopolymerRuns(r) => {
            eprintln!(
                "[ovasm] homopolymer-run coordinates: {} unitigs, {} bp, {} links; {} (experimental)",
                r.unitigs, r.total_length, r.links, run_log::elapsed(r.elapsed_seconds)
            );
            return Ok(());
        }
        assemble::EngineReport::Bases(r) => r,
    };
    if automatic_k {
        let tried: Vec<String> = r
            .k_tried
            .iter()
            .map(|(k, d)| format!("k {k}: node depth {d:.0}"))
            .collect();
        eprintln!("[ovasm] automatic k {} ({})", r.k, tried.join(", "));
    }
    eprintln!(
        "[ovasm] {} reads; {} sampled k-mers, {} distinct; depth ~{:.0}, min count {}; {} nodes, {} edges -> {} unitigs ({} bp, N50 {}), {} links; {}",
        r.reads, r.sampled_kmers, r.distinct_nodes, r.node_depth, r.min_count, r.nodes_kept,
        r.edges_kept, r.unitigs, r.total_length, r.n50, r.links, run_log::elapsed(r.elapsed_seconds)
    );
    Ok(())
}

#[derive(clap::Args)]
struct PrimaryArgs {
    /// Optional graph-bound U1 report; constrain only fully sampled repeat ends.
    #[arg(long)]
    phases: Option<PathBuf>,
    #[arg(long)]
    gfa: PathBuf,
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    out_json: PathBuf,
    /// Maximum segment copies inferred from relative depth.
    #[arg(long, default_value_t = 10)]
    max_copy: usize,
    /// Search expansions per connected component. Exceeding it fails without a primary FASTA.
    #[arg(long, default_value_t = 1_000_000)]
    max_steps: usize,
    /// Prefer a circular path when it covers this fraction of the longest linear path.
    #[arg(long, default_value_t = 0.9)]
    circular_fraction: f64,
}

fn primary(args: PrimaryArgs) -> Result<()> {
    let report = primary::run_phased(
        &args.gfa,
        &args.out,
        &args.out_json,
        args.max_copy,
        args.max_steps,
        args.circular_fraction,
        args.phases.as_deref(),
    )?;
    eprintln!(
        "[ovasm] primary: {} assembly records, {} bp; {} unplaced segments",
        report.records.len(),
        report.total_length,
        report.unplaced_segments
    );
    Ok(())
}

#[derive(clap::Args)]
struct UnifyArgs {
    /// Assembly graph from any backend (links must be 0M, nM or *).
    #[arg(long)]
    gfa: PathBuf,
    /// `ovasm check evidence` report for this graph: read support becomes `ev:i` on links.
    #[arg(long)]
    evidence: Option<PathBuf>,
    /// `ovasm solve linearize` report: the best path (and near-tied alternatives) become P lines.
    #[arg(long)]
    linearization: Option<PathBuf>,
    /// Sample name used for segment names and the PanSN sample field.
    #[arg(long)]
    sample: String,
    #[arg(long, default_value = "unknown")]
    backend: String,
    #[arg(long, default_value = "mitochondrion", value_parser = ["mitochondrion", "plastid"])]
    organelle: String,
    /// PanSN molecule field (default: mt for mitochondrion, pt for plastid).
    #[arg(long)]
    molecule: Option<String>,
    /// Alternatives written as extra haplotypes when the linearization is not decisive.
    #[arg(long, default_value_t = 3)]
    max_alternatives: usize,
    /// Output OV-GFA.
    #[arg(long)]
    out: PathBuf,
    /// Output JSON report.
    #[arg(long)]
    out_json: PathBuf,
}

#[derive(clap::Args)]
struct PanelArgs {
    /// A set of reads (FASTQ/FASTA, optionally .gz); repeat the flag for several sets, each is
    /// called on its own.
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// Output JSON report.
    #[arg(long)]
    out_json: PathBuf,
    /// Protein panel FASTA (headers `class|gene|species`, class mito or plastid); default: the
    /// panel built into the binary.
    #[arg(long)]
    panel: Option<PathBuf>,
    /// The built-in panel of this seed lineage instead of the land-plant one, with its genetic
    /// code and, for metazoa and fungi, the alignment E-value a gene stretch needs (with --panel:
    /// that panel, read with the lineage's code and E-value).
    #[arg(long, value_enum)]
    lineage: Option<seeddb::Lineage>,
    /// Amino-acid k-mer length.
    #[arg(long, default_value_t = 6)]
    k: usize,
    /// Shortest stop-free stretch (residues) that is looked up.
    #[arg(long, default_value_t = 80)]
    min_orf: usize,
    /// Shared k-mers a stretch needs with its best gene.
    #[arg(long, default_value_t = 5)]
    min_hits: u32,
    /// Stretches a gene needs to count as present.
    #[arg(long, default_value_t = 2)]
    min_gene_segments: u64,
    /// Distinct genes a class needs for a call.
    #[arg(long, default_value_t = 5)]
    min_genes: usize,
    /// Gene stretches per read a class needs for a call.
    #[arg(long, default_value_t = 0.3)]
    min_density: f64,
    /// Leave panel proteins of species starting with this name out (repeatable; for testing
    /// against a genus the panel holds).
    #[arg(long = "exclude-species")]
    exclude: Vec<String>,
    #[arg(long)]
    threads: Option<usize>,
}

#[derive(clap::Args)]
struct ComponentsArgs {
    /// Complete original-read competing-context evidence (ovasm.read-origins.v1 JSON).
    #[arg(long)]
    read_origins: Option<PathBuf>,
    /// Target candidates after abstaining on components with competing origins.
    #[arg(long)]
    out_assigned_gfa: Option<PathBuf>,
    /// Preserved components whose target source cannot be assigned.
    #[arg(long)]
    out_unassigned_gfa: Option<PathBuf>,
    /// The assembly graph (GFA with sequences; depth from dp, DP, KC or RC tags).
    #[arg(long)]
    gfa: PathBuf,
    /// The organelle the graph was assembled for: mitochondrion or plastid.
    #[arg(long)]
    organelle: String,
    /// Output GFA: the kept components, lines unchanged.
    #[arg(long)]
    out: PathBuf,
    /// Output JSON report: every component with its length, depth, genes and the reason it
    /// was kept or removed.
    #[arg(long)]
    out_json: PathBuf,
    /// A component without genes is kept when its depth is within this factor of the
    /// reference component's (the one with the most target genes), either way.
    #[arg(long, default_value_t = 2.0)]
    depth_factor: f64,
    /// A component with target genes is kept unless the reference is more than this many
    /// times deeper.
    #[arg(long, default_value_t = 2.5)]
    gene_depth_factor: f64,
    /// Genes of the other organelle (and at least twice the target genes) that make a
    /// component the other organelle's.
    #[arg(long, default_value_t = 5)]
    min_other_genes: usize,
    /// Exclude an independent component with other-organelle genes and no target gene.
    /// Components lacking both classes of genes still use the depth window.
    #[arg(long)]
    reject_other_only: bool,
    /// When the reference component is closed, exclude components whose genes are all on it (what
    /// `run` does for animal and fungal protein seeds).
    #[arg(long)]
    reject_beside_closed_reference: bool,
    /// The safety net `run` applies where no other filter does: a component without target
    /// genes stays ("gene_free") unless it is a copy of the other organelle, holds nuclear-type
    /// rRNA or is too deep. Target genes protect a component unless its rDNA, depth and
    /// redundant genes identify a nuclear fragment.
    #[arg(long)]
    gene_free_safety_net: bool,
    /// Protein panel FASTA (headers `class|gene|species`); default: the built-in panel.
    #[arg(long)]
    panel: Option<PathBuf>,
    /// The built-in panel of this seed lineage (with its genetic code) instead of the land-plant
    /// one; ignored with --panel.
    #[arg(long, value_enum)]
    lineage: Option<seeddb::Lineage>,
    /// Amino-acid k-mer length.
    #[arg(long, default_value_t = 6)]
    k: usize,
    /// Shortest stop-free stretch (residues) that is looked up.
    #[arg(long, default_value_t = 80)]
    min_orf: usize,
    /// Shared k-mers a stretch needs with its best gene.
    #[arg(long, default_value_t = 5)]
    min_hits: u32,
    /// Leave panel proteins of species starting with this name out (repeatable).
    #[arg(long = "exclude-species")]
    exclude: Vec<String>,
}

fn components(args: ComponentsArgs) -> Result<()> {
    let panel = match &args.panel {
        Some(f) => panel::Panel::parse(
            &std::fs::read_to_string(f).with_context(|| format!("cannot read {}", f.display()))?,
            args.k,
            &args.exclude,
        )?,
        None => match args.lineage {
            Some(l) => panel::Panel::for_lineage(l.name(), args.k, &args.exclude)?,
            None => panel::Panel::embedded(args.k, &args.exclude)?,
        },
    };
    let report = components::run(
        &args.gfa,
        &args.organelle,
        &panel,
        &components::ComponentParams {
            read_origins: args.read_origins,
            out_assigned_gfa: args.out_assigned_gfa,
            out_unassigned_gfa: args.out_unassigned_gfa,
            depth_factor: args.depth_factor,
            gene_depth_factor: args.gene_depth_factor,
            min_other_genes: args.min_other_genes,
            reject_other_only: args.reject_other_only,
            reject_beside_closed_reference: args.reject_beside_closed_reference,
            gene_free_safety_net: args.gene_free_safety_net,
            judge_depth: true,
            reject_other_without_reference: false,
            k: args.k,
            min_orf: args.min_orf,
            min_hits: args.min_hits,
        },
        &args.out,
        &args.out_json,
    )?;
    eprint!("{}", components::summary(&report));
    Ok(())
}

fn panel(args: PanelArgs) -> Result<()> {
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    let lineage_panel = match args.lineage {
        Some(l) => Some(load_panel(args.panel.as_deref(), l, None, args.k, &args.exclude)?),
        None => None,
    };
    let report = panel::run(
        &args.reads,
        args.panel.as_deref(),
        lineage_panel,
        &panel::PanelParams {
            k: args.k,
            min_orf: args.min_orf,
            min_hits: args.min_hits,
            min_gene_segments: args.min_gene_segments,
            min_genes: args.min_genes,
            min_density: args.min_density,
        },
        &args.exclude,
        &args.out_json,
    )?;
    eprint!("{}", panel::summary(&report));
    Ok(())
}

#[derive(clap::Args)]
struct PanArgs {
    /// Sample OV-GFA or `SAMPLE=PATH` (repeatable; `--graphs` alias).
    #[arg(long, visible_alias = "graphs")]
    gfa: Vec<String>,
    /// Batch `.tsv` or `.txt` list: `sample<TAB>path` (or `sample path`), or one path per line;
    /// `path` may be an `organelle.gfa` file or an `ovasm run` directory (with `-G`).
    #[arg(short = 's', long = "samples", visible_alias = "gfa-list")]
    samples: Vec<PathBuf>,
    /// Organelle when entries are `ovasm run` directories: `mt`, `pt`, or `all`
    /// (`all`/`both` writes `<out>/pan.mitochondrion.gfa` and `<out>/pan.plastid.gfa`).
    #[arg(short = 'G', long, value_enum)]
    organelle: Option<pipeline::OrganelleChoice>,
    /// Shared k-mer length that joins samples' bases (odd, at most 63).
    #[arg(long, default_value_t = 63)]
    k: usize,
    /// Output pangenome GFA (or output directory when `-G all`).
    #[arg(short = 'o', long)]
    out: PathBuf,
    /// Output JSON report (default: `<out>.json`).
    #[arg(long)]
    out_json: Option<PathBuf>,
}

fn pan(args: PanArgs) -> Result<()> {
    let mut inputs: Vec<pan::PanInput> = Vec::new();
    for raw in &args.gfa {
        if !Path::new(raw).exists() {
            if let Some((sample, path)) = raw.split_once('=') {
                if !sample.trim().is_empty() && !path.trim().is_empty() {
                    inputs.push(pan::PanInput {
                        sample: Some(sample.trim().to_string()),
                        path: PathBuf::from(path.trim()),
                    });
                    continue;
                }
            }
        }
        inputs.push(pan::PanInput {
            sample: None,
            path: PathBuf::from(raw),
        });
    }
    for list in &args.samples {
        inputs.extend(pan::parse_sample_list(list)?);
    }
    if inputs.is_empty() {
        bail!("give sample graphs with --samples (-s), --gfa-list, or --gfa");
    }

    let print_summary = |label: Option<&str>, report: &pan::PanReport| {
        let prefix = label.map(|o| format!("{o}: ")).unwrap_or_default();
        eprintln!(
            "[ovasm] {prefix}{} samples, {} bp -> {} pieces, {} bp ({} links); in every sample: {} pieces, {} bp; \
             verified {} segments, {} links, {} paths; {:.1}s",
            report.samples.len(),
            report.sample_bases,
            report.pieces,
            report.pan_bases,
            report.links,
            report.core_pieces,
            report.core_bases,
            report.verified_segments,
            report.verified_links,
            report.verified_paths,
            report.elapsed_seconds
        );
    };

    let params = pan::PanParams { k: args.k };
    match args.organelle {
        Some(pipeline::OrganelleChoice::Both) => {
            if args.out_json.is_some() {
                bail!("--out-json cannot be combined with -G all (writes <out>/pan.<organelle>.json)");
            }
            std::fs::create_dir_all(&args.out)?;
            for org in ["mitochondrion", "plastid"] {
                let out_gfa = args.out.join(format!("pan.{org}.gfa"));
                let out_json = args.out.join(format!("pan.{org}.json"));
                let report = pan::run_named(&inputs, Some(org), &params, &out_gfa, &out_json)?;
                print_summary(Some(org), &report);
            }
        }
        choice => {
            let org = match choice {
                Some(pipeline::OrganelleChoice::Mitochondrion) => Some("mitochondrion"),
                Some(pipeline::OrganelleChoice::Plastid) => Some("plastid"),
                Some(pipeline::OrganelleChoice::Both) => unreachable!(),
                None => None,
            };
            let out_json = args
                .out_json
                .clone()
                .unwrap_or_else(|| args.out.with_extension("json"));
            let report = pan::run_named(&inputs, org, &params, &args.out, &out_json)?;
            print_summary(org, &report);
        }
    }
    Ok(())
}

fn unify(args: UnifyArgs) -> Result<()> {
    let molecule = args.molecule.clone().unwrap_or_else(|| {
        if args.organelle == "plastid" {
            "pt"
        } else {
            "mt"
        }
        .to_string()
    });
    let report = unify::run(
        &args.gfa,
        args.evidence.as_deref(),
        args.linearization.as_deref(),
        &unify::UnifyParams {
            sample: &args.sample,
            backend: &args.backend,
            organelle: &args.organelle,
            molecule: &molecule,
            max_alternatives: args.max_alternatives,
        },
        &args.out,
        &args.out_json,
    )?;
    eprintln!(
        "[ovasm] {} segments -> {} pieces ({} cut, {} bp of overlap removed); {} links; paths: {}",
        report.segments_in,
        report.pieces_out,
        report.segments_cut,
        report.overlap_bp_removed,
        report.links_out,
        if report.paths.is_empty() {
            "none".into()
        } else {
            report.paths.join(", ")
        }
    );
    Ok(())
}

#[derive(clap::Args)]
struct LinearizeArgs {
    /// Optional graph-bound U1 phase table; same conservative constraints as primary.
    #[arg(long)]
    phases: Option<PathBuf>,
    /// The assembly graph given to `ovasm check evidence`.
    #[arg(long)]
    gfa: PathBuf,
    /// JSON report written by `ovasm check evidence` for that graph.
    #[arg(long)]
    evidence: PathBuf,
    /// Output FASTA with the best linearization.
    #[arg(long)]
    out_fasta: PathBuf,
    /// Output JSON report (best path, ranked alternatives, unplaced repeats).
    #[arg(long)]
    out_json: PathBuf,
    /// Output FASTA for partial paths: what the reads join in components no cover solves, and
    /// required anchors without bridges. Not molecules (records are tagged complete=false).
    /// Default: beside --out-fasta, with `.partial` before the extension. Written only when
    /// there are partial paths; a file from an earlier run is removed otherwise.
    #[arg(long)]
    out_partial_fasta: Option<PathBuf>,
    /// Export the selected and reported alternative covers of each component to a separate
    /// FASTA, respecting --max-alternatives. Excludes partial paths and read-join fallbacks.
    /// Records identify their component, cover, and molecule. An empty result writes an empty file.
    #[arg(long)]
    out_candidate_fasta: Option<PathBuf>,
    /// Ignore phased paths and links supported by fewer reads.
    #[arg(long, default_value_t = 2)]
    min_reads: u64,
    /// Hard search budget per cover size; omitted enables one bounded adaptive retry on small graphs.
    #[arg(long)]
    max_steps: Option<u64>,
    #[arg(long, default_value_t = 10)]
    max_alternatives: usize,
    /// Anchors shallower than this fraction of the median depth are optional (low-frequency
    /// configurations the representative path may skip); without depth tags, half this fraction
    /// of the median bridge support.
    #[arg(long, default_value_t = 0.5)]
    optional_below: f64,
    /// Cover-size limit per component. 0 (automatic) uses the existing four-cover search
    /// envelope raised to the necessary bound from graph path ends. A positive value is
    /// an explicit limit; omitted cover sizes remain reported and preclude decisive output.
    #[arg(long, default_value_t = 0)]
    max_molecules: usize,
    /// Plant mitochondrion output rule: report a component's master circle (one circle through
    /// every anchor, each junction read-spanned) and write the sub-circles of its best
    /// multi-circle cover that pass the isoform rule to `<out-fasta stem>.isoforms.fasta`.
    #[arg(long)]
    master_circle: bool,
    /// Internal policy for a graph-end add-back retry.
    #[arg(long, hide = true)]
    rescued_repeat_copies: bool,
    /// Resolve reciprocal plastid IR flow from HiFi graph evidence.
    #[arg(long, hide = true)]
    plastid_ir_flow: bool,
}

fn linearize(args: LinearizeArgs) -> Result<()> {
    let report = linearize::run_phased(
        &args.gfa,
        &args.evidence,
        linearize::LinearizeParams {
            min_reads: args.min_reads,
            max_steps: args.max_steps.unwrap_or(5_000_000),
            adaptive_steps: args.max_steps.is_none(),
            max_alternatives: args.max_alternatives,
            optional_below: args.optional_below,
            max_molecules: args.max_molecules,
            master_circle: args.master_circle,
        },
        &args.out_fasta,
        args.out_partial_fasta.as_deref(),
        &args.out_json,
        args.phases.as_deref(),
        args.out_candidate_fasta.as_deref(),
        args.rescued_repeat_copies,
        args.plastid_ir_flow,
    )?;
    eprintln!(
        "[ovasm] {} anchors, {} bridges, {} components, {} candidates; {} molecules{}",
        report.anchors.len(),
        report.bridges,
        report.components.len(),
        report.candidates,
        report.molecules,
        if report.search_truncated {
            " (search truncated)"
        } else {
            ""
        }
    );
    for c in &report.components {
        match &c.best {
            Some(cover) => {
                for m in &cover.molecules {
                    eprintln!(
                        "[ovasm]   {} bp ({}): {}",
                        m.length,
                        if m.circular { "circular" } else { "linear" },
                        m.path
                    )
                }
            }
            None if c.skipped => eprintln!(
                "[ovasm]   skipped shallow component: {}",
                c.anchors.join(" ")
            ),
            None => eprintln!(
                "[ovasm]   {} anchors: no cover of {}..={} molecules{}; path ends {}",
                c.anchors.len(),
                c.min_molecules,
                c.searched_max_molecules,
                if c.search_truncated {
                    " (search truncated)"
                } else {
                    ""
                },
                c.path_ends.join(" ")
            ),
        }
    }
    if !report.unbridged_anchors.is_empty() {
        eprintln!(
            "[ovasm] warning: anchors without bridges, not placed: {}",
            report.unbridged_anchors.join(" ")
        );
    }
    if let Some(fasta) = &report.partial_fasta {
        eprintln!(
            "[ovasm] {} partial paths ({} bp; not molecules, nothing is solved by them) -> {}",
            report.partial_paths.len(),
            report.partial_paths.iter().map(|m| m.length).sum::<usize>(),
            fasta
        );
        for m in &report.partial_paths {
            eprintln!(
                "[ovasm]   partial {} bp ({}): {}",
                m.length,
                if m.circular { "circular" } else { "linear" },
                m.path
            );
        }
    }
    if !report.repeats_not_placed.is_empty() {
        eprintln!(
            "[ovasm] warning: repeats not placed: {}",
            report.repeats_not_placed.join(", ")
        );
    }
    Ok(())
}

#[derive(clap::Args)]
struct EvidenceArgs {
    /// Experimentally calibrate repeat labels with distinct, read-supported long-read flanks.
    #[arg(long, conflicts_with = "short_read_adjacency")]
    flank_repeat_depth: bool,
    /// Count exact overlap-edge words separately from long-span repeat phasing.
    #[arg(long)]
    short_read_adjacency: bool,
    /// Assembly graph with segment sequences and 0M links.
    #[arg(long)]
    gfa: PathBuf,
    /// Long reads (FASTQ/FASTA, optionally .gz); repeat for several files.
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// Output JSON report.
    #[arg(long)]
    out: PathBuf,
    #[arg(long, default_value_t = 21)]
    k: usize,
    /// Junction sequence taken from each side of a link (bp).
    #[arg(long, default_value_t = 2000)]
    flank: usize,
    /// A supporting read must extend at least this far into both segments (bp).
    #[arg(long, default_value_t = 500)]
    min_anchor: usize,
    /// Chain k-mer hits whose diagonals differ by at most this (bp); raise for noisy reads.
    #[arg(long, default_value_t = 30)]
    diag_tol: i64,
    #[arg(long, default_value_t = 10)]
    min_side_hits: usize,
    /// Allowed deviation of joint spacing from the middle segment's length (fraction).
    #[arg(long, default_value_t = 0.05)]
    spacing_tol: f64,
    /// Bootstrap replicates for minority-share intervals (0 disables).
    #[arg(long, default_value_t = 1000)]
    bootstrap: usize,
    #[arg(long, default_value_t = 0)]
    seed: u64,
    /// Longest topology-only repeat inference without depth; depth-backed repeats have no cap.
    #[arg(long, default_value_t = 20_000)]
    max_repeat_len: usize,
    #[arg(long)]
    threads: Option<usize>,
}

#[derive(clap::Args)]
struct UnzipArgs {
    /// Audit-only cleaning JSON from this run; attach original-read adjacency and phase counts.
    #[arg(long)]
    cleaning_audit_json: Option<PathBuf>,
    /// Optional unchanged graph plus supported entry-repeat-exit P records.
    #[arg(long)]
    out_gfa: Option<PathBuf>,
    /// Optional graph with fully resolved one-to-one repeats split into context copies.
    #[arg(long)]
    materialize_gfa: Option<PathBuf>,
    /// Assembly graph with segment sequences (GFA).
    #[arg(long)]
    gfa: PathBuf,
    /// Original long reads (FASTQ/FASTA, optionally .gz); repeat for several files.
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// Output JSON report.
    #[arg(long)]
    out_json: PathBuf,
    /// A phase counts as supported with at least this many distinct reads. Give the value the
    /// assembly resolved (its report's min_count); 3 is the engine's floor.
    #[arg(long, default_value_t = 3)]
    min_count: u32,
    /// Alignment settings of `evidence`, at its HiFi preset.
    #[arg(long, default_value_t = 21)]
    k: usize,
    #[arg(long, default_value_t = 2000)]
    flank: usize,
    #[arg(long, default_value_t = 500)]
    min_anchor: usize,
    #[arg(long, default_value_t = 30)]
    diag_tol: i64,
    #[arg(long, default_value_t = 10)]
    min_side_hits: usize,
    #[arg(long, default_value_t = 0.05)]
    spacing_tol: f64,
    #[arg(long)]
    threads: Option<usize>,
}

fn unzip(args: UnzipArgs) -> Result<()> {
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    if !(1..=kmer::MAX_K).contains(&args.k) {
        bail!("--k must be between 1 and {}", kmer::MAX_K);
    }
    let report = unzip::run_audited(
        &args.gfa,
        args.reads,
        evidence::EvidenceParams {
            short_read_adjacency: false,
            k: args.k,
            flank: args.flank,
            min_anchor: args.min_anchor,
            diag_tol: args.diag_tol,
            min_side_hits: args.min_side_hits,
            spacing_tol: args.spacing_tol,
            bootstrap: 0,
            seed: 0,
            max_repeat_len: 20_000,
        },
        args.min_count,
        &args.out_json,
        args.cleaning_audit_json.as_deref(),
    )?;
    if args.out_gfa.is_some() || args.materialize_gfa.is_some() {
        let exported = phase::export(
            &args.gfa,
            &args.out_json,
            args.out_gfa.as_deref(),
            args.materialize_gfa.as_deref(),
        )?;
        let mut json = serde_json::to_value(&report)?;
        json["export"] = serde_json::to_value(exported)?;
        std::fs::write(&args.out_json, serde_json::to_string_pretty(&json)?)?;
    }
    let count = |class: &str| {
        report
            .repeat_nodes
            .iter()
            .filter(|n| n.classification == class)
            .count()
    };
    eprintln!(
        "[ovasm] unzip: {} repeat nodes (resolved {}, partial {}, mixed {}, conflicted {}, unresolved {}); {} of {} reads complete a traversal; {:.1}s",
        report.repeat_nodes.len(),
        count("resolved"),
        count("partial"),
        count("mixed"),
        count("conflicted"),
        count("unresolved"),
        report.reads_with_complete_traversal,
        report.unique_records,
        report.elapsed_seconds
    );
    Ok(())
}

fn evidence(args: EvidenceArgs) -> Result<()> {
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    if !(1..=kmer::MAX_K).contains(&args.k) {
        bail!("--k must be between 1 and {}", kmer::MAX_K);
    }
    let report = evidence::run_with_flank_calibration(
        &args.gfa,
        args.reads,
        evidence::EvidenceParams {
            short_read_adjacency: args.short_read_adjacency,
            k: args.k,
            flank: args.flank,
            min_anchor: args.min_anchor,
            diag_tol: args.diag_tol,
            min_side_hits: args.min_side_hits,
            spacing_tol: args.spacing_tol,
            bootstrap: args.bootstrap,
            seed: args.seed,
            max_repeat_len: args.max_repeat_len,
        },
        &args.out,
        args.flank_repeat_depth,
    )?;
    eprintln!(
        "[ovasm] links supported {}/{}; branches {}; repeat pairings {}; phased paths {}; {} of {} reads informative; {:.1}s",
        report.links_supported, report.links.len(), report.branches.len(), report.repeats.len(),
        report.phased_paths.len(),
        report.reads_with_support, report.reads_scanned, report.elapsed_seconds
    );
    Ok(())
}

#[derive(clap::Args)]
struct DiscoverArgs {
    /// Read files (FASTQ/FASTA, optionally .gz).
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    #[arg(long)]
    out: PathBuf,
    #[arg(long, default_value_t = 21)]
    k: usize,
    /// Keep 1/scale of k-mers in the depth sketch. Long reads: 64; short reads need ~2-4.
    #[arg(long, default_value_t = 64)]
    scale: u64,
    /// Gigabases read to build the depth sketch; 0 (default) reads the whole input, which a
    /// prefix only stands for when the reads come in random order.
    #[arg(long, default_value_t = 0.0)]
    sketch_gb: f64,
    /// Organelle threshold as a multiple of the nuclear depth peak.
    #[arg(long, default_value_t = 3.0)]
    depth_fold: f64,
    #[arg(long, default_value_t = 20)]
    min_sampled: usize,
    #[arg(long, default_value_t = 0.9)]
    min_high_frac: f64,
    /// Maximum (Q3-Q1)/median of sampled depths along a read (uniformity; IR/SC or repeat
    /// boundaries legitimately give 1x/2x mixtures, so keep this loose).
    #[arg(long, default_value_t = 1.5)]
    max_spread: f64,
    /// Minimum distinct/total sampled k-mers in a read (rejects tandem arrays such as rDNA).
    #[arg(long, default_value_t = 0.8)]
    min_distinct: f64,
    #[arg(long, default_value_t = 20)]
    min_cluster_reads: usize,
    #[arg(long)]
    target_depth: Option<f64>,
    #[arg(long, default_value_t = 0)]
    salt: u64,
    #[arg(long)]
    threads: Option<usize>,
    /// Write per-read features to profiles.tsv.
    #[arg(long)]
    dump_profiles: bool,
}

#[derive(clap::Args)]
struct ExactPlacementArgs {
    /// File with one uppercase ACGT literal per line, in pattern index order.
    #[arg(long)]
    patterns: PathBuf,
    /// Placement cap scope. Each literal emits at most two hits within this scope.
    #[arg(long, value_parser = ["panel", "records"])]
    scope: String,
}

fn find_exact_placements(args: ExactPlacementArgs) -> Result<()> {
    use std::io::{self, BufReader, BufWriter};

    let words = std::fs::File::open(&args.patterns)
        .with_context(|| format!("opening {}", args.patterns.display()))?;
    exact_placements::run(
        BufReader::new(words),
        io::stdin().lock(),
        BufWriter::new(io::stdout().lock()),
        args.scope.parse()?,
    )
    .context("scanning exact placements")
}

#[derive(clap::Args)]
struct ProteinSeedArgs {
    /// Export depth-cluster crops nominated by paired family evidence for source qualification.
    #[arg(long, conflicts_with = "gene_set_audit")]
    paired_gene_candidates: bool,
    /// Report density-independent gene sets with paired fallback orientation evidence.
    #[arg(long)]
    gene_set_audit: bool,
    /// Scan all input reads for source-pending protein candidates independently of depth.
    #[arg(long, conflicts_with_all = ["paired_gene_candidates", "gene_set_audit"])]
    whole_read_candidates: bool,
    /// Maximum FASTX record crops exported for each organelle in the diagnostic.
    #[arg(long, requires = "whole_read_candidates")]
    whole_read_candidate_cap: Option<usize>,
    /// Rank diagnostic exports by input order or by stable FASTX record content.
    #[arg(long, value_enum, requires = "whole_read_candidates")]
    whole_read_export_order: Option<protein_seed::SampleOrder>,
    /// Whole-genome long reads (HiFi; FASTQ/FASTA, optionally .gz); repeat for several files.
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// Output directory for protein_seeds FASTAs and report. Candidate diagnostics use a new
    /// directory containing their own candidate FASTAs and report.
    #[arg(long)]
    out: PathBuf,
    /// Which built-in protein panel and genetic code: landplants (mitochondrion and plastid
    /// proteins, standard code), metazoa (mitochondrial proteins, invertebrate mitochondrial code
    /// 5) or fungi (mitochondrial proteins, mold mitochondrial code 4).
    #[arg(long, value_enum, default_value_t = seeddb::Lineage::Landplants)]
    lineage: seeddb::Lineage,
    /// Protein panel FASTA (headers `class|gene|species`) instead of the lineage's built-in one.
    #[arg(long)]
    panel: Option<PathBuf>,
    /// NCBI translation table for the reads (1, 2, 4 or 5) instead of the lineage's.
    #[arg(long)]
    genetic_code: Option<u8>,
    /// Leave panel proteins of species starting with this name out (repeatable).
    #[arg(long = "exclude-species")]
    exclude: Vec<String>,
    /// Rank depth-cluster records by input order or by stable FASTX record content.
    #[arg(long, value_enum, default_value_t = protein_seed::SampleOrder::Legacy)]
    sample_order: protein_seed::SampleOrder,
    /// Reads scanned per depth cluster at most.
    #[arg(long, default_value_t = 3000)]
    sample: usize,
    /// Bases kept on each side of a seed read's gene stretches.
    #[arg(long, default_value_t = 2000)]
    flank: usize,
    /// The depth gate's nuclear peak instead of the judged one (`find recruit --nuclear-depth`).
    #[arg(long, conflicts_with = "genome_size")]
    nuclear_depth: Option<u32>,
    /// The nuclear genome's collapsed size for the depth gate (`find recruit --genome-size`).
    #[arg(long, value_parser = parse_genome_size)]
    genome_size: Option<u64>,
    /// The depth gate's organelle threshold, in multiples of the nuclear peak (default 3).
    #[arg(long)]
    gate_fold: Option<f64>,
    /// Distinct genes a class needs for a cluster call (`find classify --min-genes`).
    #[arg(long, default_value_t = 5)]
    min_genes: usize,
    /// Gene stretches per scanned read a class needs for a call (`find classify --min-density`).
    #[arg(long, default_value_t = 0.3)]
    min_density: f64,
    /// Shared amino-acid k-mers a stretch needs with its best gene, instead of the lineage's
    /// (5; fungi 6: the lowest at which random DNA gets no gene).
    #[arg(long)]
    min_hits: Option<u32>,
    #[arg(long)]
    threads: Option<usize>,
}

fn protein_seed_params(
    sample: usize,
    flank: usize,
    gate: (Option<u32>, Option<u64>, Option<f64>),
    min_genes: usize,
    min_density: f64,
    min_hits: u32,
) -> Result<protein_seed::ProteinSeedParams> {
    let (nuclear_depth, genome_size, depth_fold) = gate;
    if sample == 0 {
        bail!("--sample must be at least 1");
    }
    if depth_fold.is_some_and(|f| f.is_nan() || f <= 0.0) || nuclear_depth == Some(0) {
        bail!("the depth gate's fold and nuclear depth must be positive");
    }
    Ok(protein_seed::ProteinSeedParams {
        sample,
        flank,
        nuclear_depth,
        genome_size,
        depth_fold,
        panel: panel::PanelParams {
            min_genes,
            min_density,
            min_hits,
            ..panel::PanelParams::default()
        },
        ..protein_seed::ProteinSeedParams::default()
    })
}

/// The protein panel of `lineage` (or `file`), reads translated with the lineage's genetic code
/// unless `code` is given.
fn load_panel(
    file: Option<&std::path::Path>,
    lineage: seeddb::Lineage,
    code: Option<u8>,
    k: usize,
    exclude: &[String],
) -> Result<panel::Panel> {
    let panel = match file {
        Some(f) => {
            let text =
                std::fs::read_to_string(f).with_context(|| format!("cannot read {}", f.display()))?;
            let default = match lineage {
                seeddb::Lineage::Metazoa => 5,
                seeddb::Lineage::Fungi | seeddb::Lineage::Alveolata => 4,
                _ => 1,
            };
            panel::Panel::parse(&text, k, exclude)?
                .with_code(default)?
                .with_max_evalue(panel::Panel::lineage_max_evalue(lineage.name()))
        }
        None => panel::Panel::for_lineage(lineage.name(), k, exclude)?,
    };
    match code {
        Some(t) => panel.with_code(t),
        None => Ok(panel),
    }
}

fn protein_seeds(args: ProteinSeedArgs) -> Result<()> {
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    let mut p = protein_seed_params(
        args.sample,
        args.flank,
        (args.nuclear_depth, args.genome_size, args.gate_fold),
        args.min_genes,
        args.min_density,
        args.min_hits
            .unwrap_or_else(|| panel::Panel::lineage_min_hits(args.lineage.name())),
    )?;
    p.sample_order = args.sample_order;
    let panel = load_panel(
        args.panel.as_deref(),
        args.lineage,
        args.genetic_code,
        p.panel.k,
        &args.exclude,
    )?;
    let want: Vec<&'static str> = protein_seed::ORGANELLES
        .iter()
        .copied()
        .filter(|o| args.lineage.fasta(o).is_some())
        .collect();
    if args.whole_read_candidates {
        let cap = args.whole_read_candidate_cap.unwrap_or(protein_seed::WHOLE_READ_MAX_SEEDS);
        let report = protein_seed::run_whole_read_candidates(
            &args.reads, &panel, &p, &want, &args.out, cap,
            args.whole_read_export_order.unwrap_or_default(),
        )?;
        eprintln!("{}", report.summary());
        return Ok(());
    }
    let mode = if args.paired_gene_candidates {
        protein_seed::SeedMode::PairedCandidates
    } else if args.gene_set_audit {
        protein_seed::SeedMode::GeneSetAudit
    } else {
        protein_seed::SeedMode::Legacy
    };
    let report = protein_seed::run(&args.reads, &panel, &p, &want, &args.out, mode)?;
    eprintln!("{}", report.summary());
    Ok(())
}

fn discover(args: DiscoverArgs) -> Result<()> {
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    if !(1..=kmer::MAX_K).contains(&args.k) {
        bail!("--k must be between 1 and {}", kmer::MAX_K);
    }
    let report = seedfree::run(
        args.reads,
        seedfree::DiscoverParams {
            k: args.k,
            scale: args.scale,
            sketch_bases: (args.sketch_gb * 1e9) as u64,
            depth_fold: args.depth_fold,
            min_sampled: args.min_sampled,
            min_high_frac: args.min_high_frac,
            max_spread: args.max_spread,
            min_distinct: args.min_distinct,
            min_cluster_reads: args.min_cluster_reads,
            target_depth: args.target_depth,
            salt: args.salt,
            dump_profiles: args.dump_profiles,
        },
        args.out,
    )?;
    for c in &report.clusters {
        eprintln!(
            "[ovasm] {}: ~{:.0}x ({} reads, {:.1} Mb); kept {} -> {}",
            c.name,
            c.estimated_depth,
            c.reads,
            c.bases as f64 / 1e6,
            c.kept_reads,
            c.output
        );
    }
    eprintln!(
        "[ovasm] organelle-like reads: {} of {}; elapsed {:.1}s; peak RSS {}",
        report.organelle_like_reads,
        report.reads_scanned,
        report.elapsed_seconds,
        report
            .peak_rss_mb
            .map_or("n/a".into(), |m| format!("{m:.0} MB"))
    );
    Ok(())
}

#[derive(clap::Args)]
struct RecruitArgs {
    /// Admit exact original records with independently supplied source evidence after baiting.
    #[arg(long)]
    read_admission_manifest: Option<PathBuf>,
    /// SHA-bound original records prohibited from contributing to a named target during seed recruitment.
    #[arg(long)]
    read_source_exclusions: Option<PathBuf>,
    /// Read files (FASTQ/FASTA, optionally .gz); repeat for several libraries.
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// Extend a target only from reads whose new k-mers are at its depth in a count of the
    /// whole library (4 GiB, after the first pass): keeps short-read extension out of the
    /// nucleus. `run` uses it for short reads.
    #[arg(long)]
    kmer_gate: bool,
    /// Downsample by the first word of each read name, so a pair's mates stay together.
    #[arg(long)]
    mates_together: bool,
    /// Seed as NAME=PATH (e.g. mito=ref_mt.fa); repeat for more targets or more seed files.
    #[arg(long = "seed")]
    seeds: Vec<String>,
    /// Seed from reads as NAME=PATH: the k-mers solid in them (seen in --extend-min-count reads
    /// and within a tenth of the depth peak), e.g. corrected long reads of the same sample to
    /// recruit its short reads. Combines with --seed; one of the two is required.
    #[arg(long = "seed-reads")]
    seed_reads: Vec<String>,
    /// Output directory (per-target FASTQ, numt_candidates.fastq, recruit.json).
    #[arg(long)]
    out: PathBuf,
    /// Record bounded diagnostic evidence for reads held out of bait extension.
    #[arg(long)]
    frontier_audit: bool,
    /// Report coverage of immutable file seeds separately from corrected-read bait.
    #[arg(long, hide = true)]
    report_seed_coverage: bool,
    /// Read platform preset: sets k, block_gap, min_hit_frac and numt_min_block defaults.
    #[arg(long, value_enum, default_value_t = Preset::Hifi)]
    preset: Preset,
    /// k-mer size (<= 31); smaller tolerates more divergence/errors. Overrides the preset.
    #[arg(long)]
    k: Option<usize>,
    #[arg(long, default_value_t = 0.8)]
    min_cover: f64,
    /// Overrides the preset.
    #[arg(long)]
    min_hit_frac: Option<f64>,
    /// Minimum organelle-like block (bp) for a partially matching read to be a NUMT candidate.
    #[arg(long)]
    numt_min_block: Option<usize>,
    /// Largest gap (bp) between bait hits still bridged into one block. Overrides the preset.
    #[arg(long)]
    block_gap: Option<usize>,
    /// A read the bait covers but with fewer of its own k-mers distinct than this share is a
    /// tandem array and is not recruited. Default: 0.5 for hifi (see recruit::HIFI_MIN_DISTINCT),
    /// 0 (off) for sr and ont.
    #[arg(long)]
    min_distinct: Option<f64>,
    /// Most scanning passes; passes after the first add k-mers from recruited reads (iterative
    /// baiting). Iteration stops as soon as no target grows by --saturation, so a close seed
    /// costs one extra pass while a distant one keeps extending until complete. Default: 20 for
    /// hifi and sr; 1 for ont, whose reads (ONT, CLR) are too noisy to extend the bait: their
    /// error k-mers are short random words that also occur in the nuclear genome, and extension
    /// runs away into nuclear reads. Correct noisy reads first, then extend from them.
    #[arg(long)]
    iterations: Option<usize>,
    /// A k-mer must occur in at least this many recruited reads to join the bait set.
    #[arg(long, default_value_t = 3)]
    extend_min_count: u32,
    /// Minimum fraction of the seed-read depth peak required for a k-mer to join `--seed-reads`.
    #[arg(long)]
    extend_peak_fraction: Option<f64>,
    /// Internal: the reads are high-error long reads (`ovasm run ont` on PacBio CLR); solid
    /// k-mers of the bait are counted as `bait::SolidCounting::HighError` (`BaitSet::high_error`).
    #[arg(long, hide = true)]
    high_error: bool,
    /// Internal automatic HiFi pipeline policy; never override an explicit support floor.
    #[arg(long, hide = true, conflicts_with = "extend_min_count")]
    auto_shallow_edge_support: bool,
    /// New reads of a target are subsampled to this depth before bait extension.
    #[arg(long, default_value_t = 200.0)]
    extend_depth: f64,
    /// Stop extending a target whose recruited reads grew by less than this fraction (with
    /// --extend-gate, unless they grew by at least half as much as in the pass before: a large
    /// genome grows by about as many reads every pass, a smaller share each time).
    #[arg(long, default_value_t = 0.05)]
    saturation: f64,
    /// Downsample each target to about this depth (recruited bases / seed length).
    #[arg(long)]
    target_depth: Option<f64>,
    /// Downsample each target to about this read depth: the median depth of its reads in the
    /// depth sketch, so it needs no genome size (a multi-species seed library has none, and
    /// --target-depth divides by its summed length). Hifi preset only; builds the sketch.
    #[arg(long)]
    max_read_depth: Option<f64>,
    /// Downsample each target to at most about this many bases.
    #[arg(long)]
    max_bases: Option<u64>,
    /// New scratch directory: classify original inputs once, replay sequences, then restore original qualities in one final input pass.
    #[arg(long)]
    recruit_cache: Option<PathBuf>,
    /// Do not restore original input qualities in a final input pass; emit placeholder FASTQ
    /// qualities ('I', Phred Q40) from the cache. The qualities are placeholder values (Q40): do
    /// not use the output for any downstream quality-aware analysis. Off by default.
    #[arg(long, hide_short_help = true)]
    no_restore_qualities: bool,
    /// Salt for deterministic downsampling; change it to draw an independent replicate.
    #[arg(long, default_value_t = 0)]
    salt: u64,
    /// Worker threads (default: all cores).
    #[arg(long)]
    threads: Option<usize>,
    /// Bootstrap a target whose seed is too distant to recruit its reads: once every other
    /// target's bait has stopped growing, partially matching reads that are deep along their whole length
    /// (the `find discover` test) seed it. Seed every organelle of the sample (e.g. mitochondrion and
    /// plastid) so that each target's reads are claimed by their own. Long reads (hifi) only.
    /// Experimental: when another target's seed recruits nothing, that target counts as
    /// complete and the bootstrap can run away into nuclear repeats (v2 holdout, Jasione).
    #[arg(long)]
    bootstrap: bool,
    /// Extend each target's bait only from reads that are organelle-deep along their whole
    /// length (the `find discover` test) and not shallower than a quarter of the target's own reads,
    /// so a stray seed sequence cannot lead extension into the nucleus (nor a plastid into the
    /// mitochondrion); a plastid or mitochondrion whose reads come to stand for more sequence
    /// than any such genome (1 and 20 Mb) stops extending. Use with `--saturation 0` to extend
    /// until no bait grows. Long reads (hifi) only.
    #[arg(long)]
    extend_gate: bool,
    /// The depth gate's organelle threshold, in multiples of the nuclear peak depth (default 3).
    /// Extension already lowers it for a target shallower than that (see `--extend-gate`).
    #[arg(long)]
    gate_fold: Option<f64>,
    /// The depth gate's nuclear peak (sketch depth, about the single-copy read depth), given
    /// instead of judged from the reads' median depths. Those stand two copies deep in a
    /// repeat-rich or polyploid genome (Lespedeza davurica: 56x for 27x).
    #[arg(long, conflicts_with = "genome_size")]
    nuclear_depth: Option<u32>,
    /// The nuclear genome's size, for the depth gate's nuclear peak (the input's bases over it):
    /// the length of a collapsed assembly, all subgenomes of an allopolyploid (1C) but one set of
    /// an autopolyploid; bases, or with k, m or g (1.26g).
    #[arg(long, value_parser = parse_genome_size)]
    genome_size: Option<u64>,
    /// Maximum per-read CG 5mC fraction allowed when reading BAM inputs (e.g. 0.40).
    #[arg(long)]
    max_read_methylation: Option<f64>,
}

/// Bases, plain or with a k, m or g suffix (1.26g).
fn parse_bases(s: &str) -> std::result::Result<u64, String> {
    let t = s.trim().to_ascii_lowercase();
    let (num, scale) = match t.strip_suffix(['k', 'm', 'g']) {
        Some(n) => (n, match t.chars().last() { Some('k') => 1e3, Some('m') => 1e6, _ => 1e9 }),
        None => (t.as_str(), 1.0),
    };
    match num.parse::<f64>() {
        Ok(v) if v.is_finite() && v * scale >= 1.0 => Ok((v * scale).round() as u64),
        _ => Err(format!("{s}: not a size in bases (e.g. 1260000000 or 1.26g)")),
    }
}

/// A nuclear genome's size (`parse_bases`) within land plants' range, so that a forgotten
/// suffix (1260 for 1260m) or a stray exponent does not set the gate's nuclear depth to
/// thousands or to 1.
fn parse_genome_size(s: &str) -> std::result::Result<u64, String> {
    let b = parse_bases(s)?;
    if (MIN_GENOME_SIZE..=MAX_GENOME_SIZE).contains(&b) {
        Ok(b)
    } else {
        Err(format!(
            "{s}: {b} bases is no nuclear genome (land plants have about 60 Mb to 150 Gb); give the size with k, m or g (1.26g)"
        ))
    }
}

/// Bounds of `parse_genome_size`: below the smallest land-plant nuclear genomes (~60 Mb) and
/// above the largest (Paris japonica, ~150 Gb).
const MIN_GENOME_SIZE: u64 = 10_000_000;
const MAX_GENOME_SIZE: u64 = 300_000_000_000;

#[derive(clap::Args)]
struct LabelArgs {
    /// Read clusters (e.g. `ovasm find discover`'s clusterN.fastq), each assembled on its own;
    /// repeat for every cluster.
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// Organelle protein database: FASTA with headers organelle|gene|source.
    #[arg(long)]
    genes: PathBuf,
    /// Output directory (per-cluster graphs, seed_<organelle>.fasta, labels.json).
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    threads: Option<usize>,
}

fn label(args: LabelArgs) -> Result<()> {
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    let r = label::run(
        &args.reads,
        &args.genes,
        label::LabelParams::default(),
        &args.out,
    )?;
    for (o, name) in label::ORGANELLES.iter().enumerate() {
        eprintln!(
            "[ovasm] {name}: {} bp of seed from {} clusters",
            r.seed_bp[o],
            r.clusters.iter().filter(|c| c.seed_bp[o] > 0).count()
        );
    }
    Ok(())
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum Preset {
    /// PacBio HiFi (>Q20): exact 21-mers, short gap bridging.
    Hifi,
    /// Raw Oxford Nanopore / CLR: shorter k-mers, wide gap bridging, low hit-fraction floor.
    Ont,
    /// Illumina short reads: bridge SNV-sized gaps; NUMT flagging needs long reads.
    Sr,
}

impl Preset {
    /// (k, block_gap, min_hit_frac, numt_min_block)
    fn defaults(self) -> (usize, usize, f64, usize) {
        match self {
            Preset::Hifi => (21, 50, 0.2, 1000),
            Preset::Ont => (15, 200, 0.05, 2000),
            Preset::Sr => (21, 40, 0.2, usize::MAX),
        }
    }
}

/// Parse and run `ovasm find recruit` with an optional precomputed HiFi depth gate,
/// returning the gate built during recruitment (if any) for downstream stages.
pub(crate) fn run_recruit_with_gate(
    argv: &[std::ffi::OsString],
    precomputed_gate: Option<crate::seedfree::DepthGate>,
    retain_assembly_pools: bool,
    prebuilt_replay: Option<crate::replay::Replay>,
    initial_baits: &[ovseed_recruit::InitialBait],
    bait_growth_guard: bool,
) -> Result<recruit::RecruitmentEvidence> {
    let name = argv[1..3]
        .iter()
        .map(|a| a.to_string_lossy())
        .collect::<Vec<_>>()
        .join(" ");
    let cli = Cli::try_parse_from(argv)
        .map_err(|e| anyhow::anyhow!("internal: bad arguments for `ovasm {name}`: {e}"))?;
    match cli.command {
        Command::Find(FindCommand::Recruit(args)) => {
            recruit_with_gate(args, precomputed_gate, retain_assembly_pools, prebuilt_replay, initial_baits, bait_growth_guard)
                .with_context(|| format!("`ovasm {name}` failed"))
        }
        other => dispatch(other)
            .with_context(|| format!("`ovasm {name}` failed"))
            .map(|()| recruit::RecruitmentEvidence::default()),
    }
}

fn recruit(args: RecruitArgs) -> Result<()> {
    recruit_with_gate(args, None, false, None, &[], false).map(|_| ())
}

fn recruit_with_gate(
    args: RecruitArgs,
    precomputed_gate: Option<crate::seedfree::DepthGate>,
    retain_assembly_pools: bool,
    prebuilt_replay: Option<crate::replay::Replay>,
    initial_baits: &[ovseed_recruit::InitialBait],
    bait_growth_guard: bool,
) -> Result<recruit::RecruitmentEvidence> {
    if let Some(m) = args.max_read_methylation {
        anyhow::ensure!((0.0..=1.0).contains(&m), "--max-read-methylation must be in [0, 1]");
    }
    let bam_inputs = args.reads.iter().any(|p| methylation::is_bam_path(p));
    let _bam_meth_guard = bam_inputs
        .then(|| methylation::activate_bam_ingest_filter(args.max_read_methylation, 5));
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    let (pk, pgap, phit, pnumt) = args.preset.defaults();
    let k = args.k.unwrap_or(pk);
    if !(1..=kmer::MAX_K).contains(&k) {
        bail!("--k must be between 1 and {}", kmer::MAX_K);
    }
    if args.bootstrap && !matches!(args.preset, Preset::Hifi) {
        bail!("--bootstrap needs the hifi preset: its depth gate judges whole long reads");
    }
    if args.extend_gate && !matches!(args.preset, Preset::Hifi) {
        bail!("--extend-gate needs the hifi preset: its depth gate judges whole long reads");
    }
    if args.gate_fold.is_some_and(|f| f.is_nan() || f <= 0.0) {
        bail!("--gate-fold must be positive");
    }
    if args.gate_fold.is_some()
        && !(args.extend_gate || args.bootstrap || args.max_read_depth.is_some())
    {
        bail!(
            "--gate-fold sets the depth gate's organelle threshold: give --extend-gate, --bootstrap or --max-read-depth"
        );
    }
    if args.nuclear_depth == Some(0) {
        bail!("--nuclear-depth must be positive");
    }
    if (args.nuclear_depth.is_some() || args.genome_size.is_some())
        && !(args.extend_gate || args.bootstrap || args.max_read_depth.is_some())
    {
        bail!(
            "--nuclear-depth and --genome-size set the depth gate's nuclear peak: give \
             --extend-gate, --bootstrap or --max-read-depth"
        );
    }
    if args.max_read_depth.is_some() && !matches!(args.preset, Preset::Hifi) && !args.kmer_gate {
        bail!(
            "--max-read-depth needs the hifi preset (its depth sketch judges whole long reads) or \
             --kmer-gate (the target's k-mer depth)"
        );
    }
    if args.max_read_depth.is_some_and(|d| d.is_nan() || d <= 0.0) || args.max_bases == Some(0)
    {
        bail!("--max-read-depth and --max-bases must be positive");
    }
    let mut bait = bait::BaitSet::new(k);
    bait.high_error = args.high_error;
    if args.seeds.is_empty() && args.seed_reads.is_empty() {
        bail!("give --seed NAME=PATH or --seed-reads NAME=PATH");
    }
    for spec in &args.seeds {
        let (name, path) = spec
            .split_once('=')
            .with_context(|| format!("--seed must be NAME=PATH, got {spec:?}"))?;
        let t = bait.target(name)?;
        bait.add_seed_file(t, &PathBuf::from(path))?;
    }
    let report_anchors = args.report_seed_coverage.then(|| bait.snapshot());
    for spec in &args.seed_reads {
        let (name, path) = spec
            .split_once('=')
            .with_context(|| format!("--seed-reads must be NAME=PATH, got {spec:?}"))?;
        let t = bait.target(name)?;
        let peak_fraction = args.extend_peak_fraction.unwrap_or(bait::SEED_PEAK_FRACTION);
        let n = bait.add_seed_reads_with_peak_fraction(
            t,
            &PathBuf::from(path),
            args.extend_min_count,
            peak_fraction,
        )?;
        eprintln!("[ovasm] seed {name}: {n} solid k-mers from reads {path}");
    }
    let mut initial_seed_reads = Vec::new();
    for initial in initial_baits {
        let name = &initial.target;
        let path = &initial.path;
        let target = bait
            .targets
            .iter()
            .position(|target| &target.name == name)
            .with_context(|| format!(".ovseed needs an existing seed target {name:?}"))?;
        let seed_length = bait.targets[target].seed_length;
        let from_reads = bait.targets[target].from_reads;
        let target_words = bait.target_kmers(target).len();
        let union_words = bait.len();
        let (min_record_support, solid_kmers) =
            initial.add_solid_kmers(&mut bait, target, args.extend_min_count)?;
        // These windows augment an existing bait. Keep its normal extension and depth policy.
        bait.targets[target].seed_length = seed_length;
        bait.targets[target].from_reads = from_reads;
        initial_seed_reads.push(recruit::InitialSeedReads {
            target: name.clone(),
            path: path.display().to_string(),
            min_record_support,
            shallow_evidence: initial.shallow_evidence.clone(),
            solid_kmers,
            added_target_kmers: bait.target_kmers(target).len() - target_words,
            added_union_kmers: bait.len() - union_words,
        });
    }
    eprintln!(
        "[ovasm] bait: {} k-mers, k={}, targets={:?}",
        bait.len(),
        bait.k,
        bait.targets.iter().map(|t| &t.name).collect::<Vec<_>>()
    );
    let (report, evidence) = recruit::run_with_options_and_gate(
        bait,
        recruit::RecruitConfig {
            bait_growth_guard,
            replay_dir: args.recruit_cache,
            inputs: args.reads,
            params: recruit::ClassifyParams {
                min_distinct: args.min_distinct.unwrap_or(match args.preset {
                    Preset::Hifi => recruit::HIFI_MIN_DISTINCT,
                    Preset::Ont | Preset::Sr => 0.0,
                }),
                min_cover: args.min_cover,
                min_hit_frac: args.min_hit_frac.unwrap_or(phit),
                numt_min_block: args.numt_min_block.unwrap_or(pnumt),
                block_gap: args.block_gap.unwrap_or(pgap),
            },
            iterations: args.iterations.unwrap_or(match args.preset {
                Preset::Ont => 1,
                Preset::Hifi | Preset::Sr => 20,
            }),
            extend_min_count: args.extend_min_count,
            auto_shallow_edge_support: args.auto_shallow_edge_support,
            extend_depth: args.extend_depth,
            saturation: args.saturation,
            target_depth: args.target_depth,
            salt: args.salt,
            out_dir: args.out,
            bootstrap: args.bootstrap,
            extend_gate: args.extend_gate,
            max_read_depth: args.max_read_depth,
            max_bases: args.max_bases,
            mates_together: args.mates_together,
            kmer_gate: args.kmer_gate,
            gate_fold: args.gate_fold,
            nuclear_depth: args.nuclear_depth,
            genome_size: args.genome_size,
            growth_bound: None,
            precomputed_gate,
            prebuilt_replay,
            restore_qualities: !args.no_restore_qualities,
        },
        args.frontier_audit,
        args.read_admission_manifest.as_deref(),
        args.read_source_exclusions.as_deref(),
        retain_assembly_pools,
        report_anchors.as_ref(),
        initial_seed_reads,
    )?;
    for o in &report.outputs {
        let depth = match (o.read_depth, o.implied_size) {
            (Some(d), Some(s)) => format!(" (read depth {d:.0}x, standing for {:.0} kb)", s as f64 / 1e3),
            _ => String::new(),
        };
        eprintln!(
            "[ovasm] {}: recruited {} reads ({:.1} Mb, ~{:.0}x){depth}; {}; kept {} reads (fraction {:.3}) -> {}",
            o.name, o.recruited_reads, o.recruited_bases as f64 / 1e6, o.estimated_depth,
            o.stop_reason, o.kept_reads, o.sampling_fraction, o.output
        );
    }
    eprintln!(
        "[ovasm] NUMT candidates: {}; elapsed {:.1}s; peak RSS {}",
        report.numt_candidates,
        report.elapsed_seconds,
        report
            .peak_rss_mb
            .map_or("n/a".into(), |m| format!("{m:.0} MB"))
    );
    if bam_inputs {
        let (filt_r, filt_b) = methylation::bam_ingest_filtered_counts();
        if filt_r > 0 {
            eprintln!("[ovasm] recruit: filtered {filt_r} hypermethylated BAM reads ({filt_b} bp)");
        }
    }
    Ok(evidence)
}

/// Run one subcommand; `pipeline` runs its stages through this too.
fn dispatch(command: Command) -> Result<()> {
    match command {
        Command::Run(RunCommand::Auto(args)) => auto_route::run(args),
        Command::Run(RunCommand::Short(mut args)) => {
            args.read_type = pipeline::ReadType::Sr;
            run(args)
        }
        Command::Run(RunCommand::Hifi(mut args)) => {
            args.read_type = pipeline::ReadType::Hifi;
            run(args)
        }
        Command::Run(RunCommand::Ont(args)) => longread::run_ont(args),
        Command::Run(RunCommand::Hybrid(args)) => longread::run_hybrid(args),
        Command::Find(FindCommand::Recruit(args)) => recruit(args),
        Command::Find(FindCommand::Discover(args)) => discover(args),
        Command::Find(FindCommand::Classify(args)) => panel(args),
        Command::Find(FindCommand::ProteinSeeds(args)) => protein_seeds(args),
        Command::Seedlib(SeedlibCommand::Detect(args)) => seed_detect_cli::run(args),
        Command::Seedlib(SeedlibCommand::Prepare(args)) => seed_detect_cli::first_round::inspect_protein(args),
        Command::Find(FindCommand::ExactPlacements(args)) => find_exact_placements(args),
        Command::Find(FindCommand::Label(args)) => label(args),
        Command::Assemble(AssembleCommand::Correct(args)) => correct(args),
        Command::Assemble(AssembleCommand::Polish(args)) => polish(args),
        Command::Assemble(AssembleCommand::TilePolish(args)) => tile_polish_cmd(args),
        Command::Assemble(AssembleCommand::Graph(args)) => assemble(args),
        Command::Assemble(AssembleCommand::Filter(args)) => components(args),
        Command::Assemble(AssembleCommand::Unify(args)) => unify(args),
        Command::Check(CheckCommand::Evidence(args)) => evidence(args),
        Command::Check(CheckCommand::Repeats(args)) => repeat_check::check(args),
        Command::Check(CheckCommand::Unzip(args)) => unzip(args),
        Command::Check(CheckCommand::Assess(args)) => assess(args),
        Command::Check(CheckCommand::Methylation(args)) => {
            methylation::run_methylation(&args)?;
            Ok(())
        }
        Command::Solve(SolveCommand::Linearize(args)) => linearize(args),
        Command::Solve(SolveCommand::SpanFill(args)) => span_fill_cmd(args),
        Command::Solve(SolveCommand::PlastidLayout(args)) => {
            if args.fasta != args.out {
                std::fs::copy(&args.fasta, &args.out)?;
            }
            let panel = panel::Panel::embedded(6, &[])?;
            let report = plastid_layout::rewrite_fasta(&args.out, &panel)?;
            println!("{}", serde_json::to_string_pretty(&report)?);
            Ok(())
        }
        Command::Solve(SolveCommand::Primary(args)) => primary(args),
        Command::Solve(SolveCommand::Chromosomes(args)) => chromosomes(args),
        Command::Solve(SolveCommand::PanConfiguration(args)) => pan_configuration(args),
        Command::Pan(PanCommand::Import(args)) => {
            pan_external::run(&pan_external::Config { input: args.input, extra_paths: args.extra_paths, out: args.out, sample: args.sample })?;
            Ok(())
        }
        Command::Pan(PanCommand::Build(args)) => build_external_pan(args),
        Command::Pan(PanCommand::Merge(args)) => pan(args),
        Command::Pan(PanCommand::Reconstruct(args)) => reconstruct(args),
        Command::Pan(PanCommand::Identify(args)) => identify(args),
        Command::Pan(PanCommand::Cohort(args)) => {
            let organelles: Vec<String> = match args.organelle.as_str() {
                "both" => pan_cohort::ORGANELLES.iter().map(|s| s.to_string()).collect(),
                o if pan_cohort::ORGANELLES.contains(&o) => vec![o.to_string()],
                o => bail!("--organelle must be mitochondrion, plastid or both, got {o:?}"),
            };
            let mut references = rustc_hash::FxHashMap::default();
            for spec in &args.references {
                let (o, path) = spec.split_once('=').ok_or_else(|| anyhow::anyhow!("--reference expects ORGANELLE=GFA, got {spec:?}"))?;
                references.insert(o.to_string(), PathBuf::from(path));
            }
            let samples = pan_cohort::read_samples(&args.samples)?;
            let read_lengths = match &args.sample_info {
                Some(p) => pan_cohort::read_sample_info(p)?,
                None => rustc_hash::FxHashMap::default(),
            };
            let report = pan_cohort::run(pan_cohort::CohortArgs { samples, out: args.out.clone(), organelles, references, read_lengths, min_read_length: args.min_read_length })?;
            eprintln!("[ovasm] pan cohort: {} -> {}", serde_json::to_string(&report["organelles"])?, args.out.display());
            Ok(())
        }
        Command::Pan(PanCommand::Sharing(args)) => {
            if !(1..=kmer::MAX_K).contains(&args.k) {
                bail!("--k must be between 1 and {}", kmer::MAX_K);
            }
            retained::cross_organelle(&args.assembly, &args.out, args.k)?;
            Ok(())
        }
    }
}

fn main() -> Result<()> {
    dispatch(Cli::parse().command)
}

#[cfg(test)]
mod tests {
    #[test]
    fn protein_seed_passes_usual_for_plants_capped_for_small_mitochondria() {
        assert_eq!(super::protein_seed_passes(crate::seeddb::Lineage::Landplants), None);
        assert_eq!(super::protein_seed_passes(crate::seeddb::Lineage::Metazoa), Some(3));
        assert_eq!(super::protein_seed_passes(crate::seeddb::Lineage::Fungi), Some(3));
    }

    #[test]
    fn gene_free_pieces_are_pruned_for_animal_and_fungal_protein_seeds_however_many_passes() {
        use crate::seeddb::Lineage;
        // shallow whole-read seeds recruit in one pass and still need the filter (Acipenser ruthenus)
        assert!(super::prune_gene_free(Lineage::Metazoa, true));
        assert!(super::prune_gene_free(Lineage::Fungi, true));
        assert!(!super::prune_gene_free(Lineage::Landplants, true));
        // library seeds: no filter
        assert!(!super::prune_gene_free(Lineage::Metazoa, false));
    }

    use super::{parse_bases, parse_genome_size};
    #[test]
    fn explicit_support_floor_conflicts_with_automatic_shallow_policy() {
        use clap::Parser;
        let base = ["ovasm", "find", "recruit", "--reads", "reads.fa", "--out", "out"];
        for floor in ["3", "10"] {
            let mut argv = base.to_vec();
            argv.extend(["--extend-min-count", floor]);
            let parsed = super::Cli::try_parse_from(&argv).unwrap();
            if let super::Command::Find(super::FindCommand::Recruit(args)) = parsed.command {
                assert!(!args.auto_shallow_edge_support);
                assert_eq!(args.extend_min_count, floor.parse::<u32>().unwrap());
            } else { panic!("wrong command"); }
            argv.push("--auto-shallow-edge-support");
            assert!(super::Cli::try_parse_from(argv).is_err());
        }
        let mut automatic = base.to_vec();
        automatic.push("--auto-shallow-edge-support");
        let parsed = super::Cli::try_parse_from(automatic).unwrap();
        if let super::Command::Find(super::FindCommand::Recruit(args)) = parsed.command {
            assert!(args.auto_shallow_edge_support);
            assert_eq!(args.extend_min_count, 3);
        } else { panic!("wrong command"); }
    }


    #[test]
    fn recruited_fastq_keeps_input_qualities_unless_placeholders_are_asked_for() {
        use clap::{CommandFactory, Parser};
        let parse = |extra: &[&str]| {
            let mut argv = vec!["ovasm", "run", "hifi", "-i", "reads.fq.gz", "-o", "out"];
            argv.extend_from_slice(extra);
            super::Cli::try_parse_from(argv)
        };
        let hifi = |extra: &[&str]| match parse(extra).unwrap().command {
            super::Command::Run(super::RunCommand::Hifi(args)) => args,
            _ => panic!("wrong command"),
        };
        // default (v5 behaviour): real qualities are restored
        assert!(!hifi(&[]).placeholder_qualities);
        // intermediates go at the end of a run unless asked for
        assert!(!hifi(&[]).keep_intermediates);
        assert!(hifi(&["--keep-intermediates"]).keep_intermediates);
        // the old opt-in flag still parses and changes nothing
        let a = hifi(&["--keep-recruit-qualities"]);
        assert!(a.keep_recruit_qualities && !a.placeholder_qualities);
        // placeholder 'I' qualities only on request, never together with --keep-recruit-qualities
        assert!(hifi(&["--placeholder-qualities"]).placeholder_qualities);
        assert!(parse(&["--placeholder-qualities", "--keep-recruit-qualities"]).is_err());
        // find recruit restores qualities unless --no-restore-qualities
        let recruit = |extra: &[&str]| {
            let mut argv = vec!["ovasm", "find", "recruit", "--reads", "reads.fa", "--out", "out"];
            argv.extend_from_slice(extra);
            match super::Cli::try_parse_from(argv).unwrap().command {
                super::Command::Find(super::FindCommand::Recruit(args)) => args.no_restore_qualities,
                _ => panic!("wrong command"),
            }
        };
        assert!(!recruit(&[]));
        assert!(recruit(&["--no-restore-qualities"]));
        // --help says the placeholder qualities are not for quality-aware analysis
        let mut cli = super::Cli::command();
        let hifi_cmd = cli.find_subcommand_mut("run").unwrap().find_subcommand_mut("hifi").unwrap();
        let help = hifi_cmd.render_long_help().to_string();
        assert!(help.contains("--placeholder-qualities"), "{help}");
        assert!(help.contains("placeholder values (Q40)"), "{help}");
    }

    #[test]
    fn genome_sizes_parse_with_or_without_a_suffix() {
        assert_eq!(parse_bases("1260000000"), Ok(1_260_000_000));
        assert_eq!(parse_bases("1.26g"), Ok(1_260_000_000));
        assert_eq!(parse_bases("1.26G"), Ok(1_260_000_000));
        assert_eq!(parse_bases("450m"), Ok(450_000_000));
        assert_eq!(parse_bases("150k"), Ok(150_000));
        assert!(parse_bases("0").is_err());
        assert!(parse_bases("-3g").is_err());
        assert!(parse_bases("big").is_err());
    }

    #[test]
    fn run_hifi_on_short_reads_assembles_them_as_short_reads() {
        use clap::Parser;
        let dir = std::env::temp_dir().join(format!("ovasm-route-short-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (short, long) = (dir.join("short.fa"), dir.join("long.fa"));
        // Lepiota venenata SRR30015126: 150 bp reads filed as PacBio
        std::fs::write(&short, (0..5).map(|i| format!(">r{i}\n{}\n", "ACGT".repeat(37) + "AC")).collect::<String>()).unwrap();
        std::fs::write(&long, (0..5).map(|i| format!(">r{i}\n{}\n", "ACGT".repeat(3000))).collect::<String>()).unwrap();
        let parse = |reads: &std::path::Path, extra: &[&str]| {
            let mut argv = vec!["ovasm", "run", "hifi", "-i", reads.to_str().unwrap(), "-o", "out", "-x", "fungi"];
            argv.extend_from_slice(extra);
            match super::Cli::try_parse_from(argv).unwrap().command {
                super::Command::Run(super::RunCommand::Hifi(args)) => args,
                _ => panic!("wrong command"),
            }
        };
        let mut a = parse(&short, &["--protein-seeds"]);
        super::route_short_reads(&mut a).unwrap();
        assert_eq!(a.read_type, crate::pipeline::ReadType::Sr);
        assert!(!a.protein_seeds, "protein seeds are a HiFi stage");
        let mut a = parse(&long, &["--protein-seeds"]);
        super::route_short_reads(&mut a).unwrap();
        assert_eq!(a.read_type, crate::pipeline::ReadType::Hifi);
        assert!(a.protein_seeds);
        // HiFi depth-gate options on short reads: an error, not a silent switch
        let mut a = parse(&short, &["--nuclear-depth", "20"]);
        let e = super::route_short_reads(&mut a).unwrap_err().to_string();
        assert!(e.contains("ovasm run short"), "{e}");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn genome_sizes_outside_land_plants_are_refused() {
        assert_eq!(parse_genome_size("1.26g"), Ok(1_260_000_000));
        assert!(parse_genome_size("1260").is_err(), "a forgotten suffix");
        assert!(parse_genome_size("150k").is_err());
        assert!(parse_genome_size("1e30g").is_err());
    }
}
