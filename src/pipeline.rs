//! `ovasm run`: reads in, organelle graph and representative molecules out.
//!
//! The same flow as the desktop runner (`src/organelleverse/desktop/ovasm_runner.py`), in the
//! binary: recruit the organelle's reads (seeds, seed-free discovery, or both), stop when fewer
//! than `MIN_RECRUITED_BASES` were found, assemble at the automatic k, score the graph against
//! the reads, unring it, go down the k ladder until the molecules explain half of the graph, and export the
//! unified graph. Reads that came from depth clusters (`--recruit discover|both`) bring what
//! shares the organelle's cluster, so each assembly graph first loses the components that are
//! not the target organelle (`ovasm assemble filter`; the graph the later stages and the ladder's
//! half-of-the-graph rule see is the kept one). The stages are the other subcommands, run in this process with the arguments
//! the runner gives them (so their defaults are the subcommands' own), and each leaves its
//! usual report.
//!
//! `--mode standard` adds downsampled replicates of the recruited reads (see `replicate`): the
//! representative graph stays the full-depth one, and every junction of it gets the share of
//! replicates that reproduce it.

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsString;
use std::fmt::Write as _;
use std::fs;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{anyhow, bail, Context, Result};
use clap::Parser;
use rustc_hash::{FxHashMap, FxHashSet};
use serde_json::{json, Map, Value};

use crate::assemble::K_LADDER;
use crate::components::{self, ComponentParams, ComponentsReport};
use crate::evidence::{flip, parse_gfa, Oriented};
use crate::metrics::{StageGuard, StageRecord};
use crate::panel::Panel;
use crate::recruit::peak_rss_mb;
use crate::replicate::{self, Reproduced};

mod supported_repeat_context;
mod graph_placement;

/// Fewest recruited bases that can hold an organelle genome at all (the smallest are tens of
/// kb). Luzula sylvatica's mitochondrion (v3 holdout) recruited 4 reads, 4 kb, from distant
/// seeds and failed in unringing with "every segment is a repeat"; ordinary runs recruit
/// millions of bases.
pub const MIN_RECRUITED_BASES: u64 = 100_000;

/// `MIN_RECRUITED_BASES` for a seed lineage: animal and fungal mitochondria are 14-160 kb (most
/// animals 15-20 kb), so 30 kb is two animal mitogenomes. In the PMAT2 benchmark's lowest-depth
/// test (Canis lupus, 10 Mb of HiFi reads) recruitment found 11 mitochondrial reads, 75 kb: four
/// times the 16.7 kb genome, which the 100 kb floor refused to assemble.
pub fn min_recruited_bases(lineage: crate::seeddb::Lineage) -> u64 {
    match lineage {
        crate::seeddb::Lineage::Landplants => MIN_RECRUITED_BASES,
        _ => 30_000,
    }
}

/// What the result is and is not, written into every summary.
const SCOPE: &str =
    "native assembly and read evidence; no independent assembler certification or polishing";

/// Replicates are drawn at this share of the full depth unless `--replicate-depth` says
/// otherwise: two replicates then share half of their reads, and a larger share would make
/// them the same assembly over again.
pub const REPLICATE_MAX_FRACTION: f64 = 0.5;
/// Deepest automatic replicate (more reads only cost time).
pub const REPLICATE_DEPTH_CAP: f64 = 100.0;
/// Shallowest automatic replicate: the depth from which automatic k gave one circle in every
/// thinned Zou accession (12/12 at 30x, see `assemble::run_auto_k`). So standard mode needs a
/// full depth of 60x.
pub const REPLICATE_MIN_DEPTH: f64 = 30.0;

#[derive(Clone, Copy, PartialEq, Eq, Debug, clap::ValueEnum)]
pub enum OrganelleChoice {
    #[value(alias = "mt", alias = "mito")]
    Mitochondrion,
    #[value(alias = "pt", alias = "cp", alias = "chloroplast")]
    Plastid,
    /// Both organelles from one recruitment pass, each in its own directory under --out.
    #[value(alias = "all")]
    Both,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, clap::ValueEnum)]
pub enum ReadType {
    /// PacBio HiFi: sparse (closed-syncmer) graph at the automatic k.
    Hifi,
    /// Illumina short reads: dense graph (every k-mer a node), k from the read length.
    Sr,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, clap::ValueEnum)]
pub enum ReadSet {
    /// Whole-genome sequencing reads: the organelle's reads are recruited first.
    WholeGenome,
    /// Reads of the target organelle already (e.g. from `ovasm find recruit`): assembled as given.
    Target,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, clap::ValueEnum)]
pub enum RecruitBy {
    /// Seed sequences (--seeds), every seeded organelle competing for its own reads.
    Seeds,
    /// No seeds: depth clusters (`find discover`) called by their organelle proteins (`find classify`).
    Discover,
    /// Seed-recruited reads plus the depth clusters called as the target organelle.
    Both,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, clap::ValueEnum)]
pub enum Mode {
    /// Recruit, assemble once (with the k-ladder retry), evidence graph.
    Fast,
    /// Fast, then downsampled replicates: each junction's reproduction rate.
    Standard,
}

#[derive(Clone)]
pub struct RunConfig {
    /// The default HiFi protein workflow can try distant animal/fungal markers
    /// if ordinary recruitment does not collect enough mitochondrial reads.
    pub recover_small_mitochondrion: bool,
    pub reads: Vec<PathBuf>,
    /// High-error long reads (PacBio CLR): set only by `ovasm run ont` when it detects them;
    /// passes `--high-error` to `find recruit` and `assemble graph` (`AssembleParams::high_error`,
    /// `BaitSet::high_error`). Off for every other read type.
    pub high_error: bool,
    pub organelle: OrganelleChoice,
    pub out: PathBuf,
    pub read_type: ReadType,
    pub read_set: ReadSet,
    /// Seed FASTA files per organelle (`mitochondrion`, `plastid`).
    pub seeds: BTreeMap<String, Vec<PathBuf>>,
    /// Optional marker pack supplying additional sample words to the initial seed bait.
    pub ovseed: Option<PathBuf>,
    pub(crate) ovseed_protein: crate::seed_detect_cli::first_round::ProteinOptions,
    /// The organelles whose `seeds` are the built-in library (`summary.json` says `builtin`).
    pub builtin_seeds: BTreeSet<String>,
    /// Provenance of each explicitly audited retained seed FASTA.
    pub(crate) seed_source_audits: BTreeMap<String, crate::seed_source::Provenance>,
    /// Explicitly verified original records for the seed recruitment arm.
    pub read_admission_manifest: Option<PathBuf>,
    /// Source exclusions for the seed recruitment arm.
    pub read_source_exclusions: Option<PathBuf>,
    /// The built-in library `builtin_seeds` came from (`summary.json` records it).
    pub seed_lineage: crate::seeddb::Lineage,
    pub recruit: RecruitBy,
    /// `ovasm find recruit --target-depth` (None: keep every recruited read).
    pub recruit_depth: Option<f64>,
    pub recruit_cache: Option<PathBuf>,
    /// HiFi seed recruitment without a `recruit_cache` caches the reads beside its outputs when
    /// that disk has room (`default_recruit_cache`).
    pub auto_recruit_cache: bool,
    /// HiFi seed recruitment with `find recruit --extend-gate --bootstrap`.
    pub gated_recruit: bool,
    /// `find recruit --gate-fold` of gated HiFi seed recruitment (None: the gate's 3).
    pub recruit_gate_fold: Option<f64>,
    /// `find recruit --nuclear-depth` and `--genome-size` of gated HiFi seed recruitment.
    pub recruit_nuclear_depth: Option<u32>,
    pub recruit_genome_size: Option<u64>,
    /// k the graph's k ladder starts at (`K_LADDER`); None: the recruitment's `start_k`, else
    /// the assembler's automatic k.
    pub assemble_k: Option<usize>,
    /// HiFi seed recruitment: `find recruit --max-read-depth` and `--max-bases`.
    pub recruit_max_depth: Option<f64>,
    pub recruit_max_bases: Option<u64>,
    /// Seed recruitment: `find recruit --iterations` (None: `GATED_RECRUIT_PASSES` for gated HiFi
    /// recruitment, else `find recruit`'s default).
    pub recruit_iterations: Option<usize>,
    pub read_context: Option<PathBuf>,
    /// Recruit one organelle without seeding the other.
    pub single_seed: bool,
    pub mode: Mode,
    /// Replicates drawn before the stopping rule is asked.
    pub replicates: usize,
    pub max_replicates: usize,
    pub replicate_depth: Option<f64>,
    /// Salt of the recruitment downsampling; replicate i (from 1) uses `salt + i`.
    pub salt: u64,
    /// Sample name of the unified graph (segment names and PanSN paths).
    pub sample: String,
    /// Protein panel FASTA of the component filter (None: the built-in panel).
    pub component_panel: Option<PathBuf>,
    /// Seeded mitochondrial graphs go through the component filter with the `seed_lineage`
    /// panel, gene-free components removed beside a closed reference
    /// (`ComponentParams::reject_beside_closed_reference`): set by `run` for animal and fungal
    /// protein seeds, however many recruitment passes (`prune_gene_free` of `run`).
    pub prune_gene_free: bool,
    /// Remove the graph components whose panel genes are the other organelle's (at least
    /// `min_other_genes` and twice the target's), depth not judged (`pan reconstruct`): a
    /// mitochondrion's recruited reads include the plastid's wherever the reference holds
    /// plastid-derived stretches, and where the mitochondrion is shallow the plastid's component
    /// is what assembles (rice SAMEA115396709 subsampled to 15x of mitochondrion: 96 kb of plastid
    /// came out as its mitochondrion).
    pub other_organelle_filter: bool,
    /// The protein seeds came from the whole-read scan and were recruited without the depth gate
    /// (`ProteinSeedReport::shallow`): the `prune_gene_free` filter then does not judge depth
    /// (`ComponentParams::judge_depth`).
    pub shallow_seeds: bool,
    /// Per organelle, sequence known to be its own (`assemble graph --depth-reference`).
    pub depth_reference: BTreeMap<String, PathBuf>,
    /// Profile organelle base modifications (`CG`/`CHG`/`CHH` 5mC and `6mA`) and NUMT/NUPT separation from modBAM inputs.
    pub methylation: bool,
    /// Optional BAM files for `--methylation` when `--reads` are FASTQ/FASTA.
    pub methylation_bam: Vec<PathBuf>,
    /// Optional recruitment-time max per-read CG 5mC fraction for BAM inputs (`--max-read-methylation`).
    pub max_read_methylation: Option<f64>,
    /// Use additional original-read evidence to recover mitochondrial paths.
    pub recover_mito_paths: bool,
    /// Optional shared HiFi depth gate built by `protein_seed` or `recruit` to avoid re-reading inputs.
    pub shared_depth_gate: Option<std::sync::Arc<crate::seedfree::DepthGate>>,
    /// Optional shared sequence replay cache pre-built before `protein_seed`.
    pub shared_replay: Option<std::sync::Arc<std::sync::Mutex<Option<crate::replay::Replay>>>>,
    /// Let `recruit` write placeholder qualities ('I', Q40) instead of restoring the input
    /// Phred qualities in its final output pass (`run --placeholder-qualities`; off by default).
    pub placeholder_recruit_qualities: bool,
}

fn log(message: &str) {
    eprintln!("[ovasm] run: {message}");
}

/// Arguments of a subcommand, as the command line would give them.
pub(crate) struct Argv(Vec<OsString>);

impl Argv {
    /// `command` is the module and its command, e.g. "find recruit".
    pub(crate) fn new(command: &str) -> Self {
        Argv(std::iter::once("ovasm").chain(command.split_whitespace()).map(OsString::from).collect())
    }

    pub(crate) fn arg(mut self, a: impl Into<OsString>) -> Self {
        self.0.push(a.into());
        self
    }

    pub(crate) fn opt(self, flag: &str, value: impl Into<OsString>) -> Self {
        self.arg(flag).arg(value)
    }

    /// `args` when `on`.
    pub(crate) fn args_if(mut self, on: bool, args: &[&str]) -> Self {
        if on {
            for a in args {
                self = self.arg(*a);
            }
        }
        self
    }

    pub(crate) fn each(mut self, flag: &str, values: &[PathBuf]) -> Self {
        for v in values {
            self = self.opt(flag, v);
        }
        self
    }

    /// Run the subcommand in this process. Its thread pool is the one `ovasm run` set up.
    pub(crate) fn run(self) -> Result<()> {
        let stage = self.0[2].to_string_lossy();
        let name = format!("{} {stage}", self.0[1].to_string_lossy());
        let argv = self.0.iter().map(|a| a.to_string_lossy().into_owned()).collect::<Vec<_>>();
        crate::run_log::detail(format_args!("[ovasm:{stage}] start | CMD: {}", crate::run_log::command(&argv)));
        let started = Instant::now();
        let cli = crate::Cli::try_parse_from(&self.0)
            .map_err(|e| anyhow!("internal: bad arguments for `ovasm {name}`: {e}"))?;
        let result = crate::dispatch(cli.command).with_context(|| format!("`ovasm {name}` failed"));
        crate::run_log::detail(format_args!(
            "[ovasm:{stage}] {} | wall: {}",
            if result.is_ok() { "done" } else { "failed" },
            crate::run_log::elapsed(started.elapsed().as_secs_f64())
        ));
        result
    }
}

pub(crate) fn read_json(path: &Path) -> Result<Value> {
    serde_json::from_str(
        &fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?,
    )
    .with_context(|| format!("{} is not JSON", path.display()))
}

pub(crate) fn write_json(path: &Path, value: &Value) -> Result<()> {
    fs::write(path, serde_json::to_string_pretty(value)? + "\n")
        .with_context(|| format!("cannot write {}", path.display()))
}

pub(crate) fn path_str(p: &Path) -> String {
    p.display().to_string()
}

fn file_name(p: &Path) -> String {
    p.file_name()
        .map_or_else(|| path_str(p), |n| n.to_string_lossy().into_owned())
}

// ---------------------------------------------------------------------------------------------
// k ladder
// ---------------------------------------------------------------------------------------------

/// The molecules of an attempt must explain at least this share of the assembly graph for the
/// attempt to count as a result. Carex laevigata's mitochondrion (2.77 Mb, 97.7% of it in the
/// graph): k = 1001 to 351 gave no molecule, k = 251 two molecules of 11,560 and 349 bp that
/// share nothing with the published genome. "A molecule" is not enough.
pub const MIN_EXPLAINED: f64 = 0.5;

/// What one assembly attempt gave.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Outcome {
    pub k: usize,
    pub molecules: usize,
    /// Sum of the molecules' lengths.
    pub molecule_bases: u64,
    /// Sum of the circular molecules' lengths.
    pub circular_bases: u64,
    /// Molecules of at least `MIN_PIECE` bases: what a genome is in (`sr_ladder`).
    pub pieces: usize,
    /// Total length of the assembly graph's unitigs (`assembly.json`); with the component
    /// filter, of the components it kept (the molecules are the target organelle's, and the
    /// nuclear repeats beside it are not what they should explain).
    pub total_length: u64,
    /// Bases owned by the blunt graph. Used for pan mitochondrial short-read
    /// attempts so the same overlapping sequence does not inflate the denominator.
    pub blunt_bases: Option<u64>,
    /// Unitigs of the graph and their ends without a link (`assemble::open_ends`; of the
    /// components kept by the filter).
    pub unitigs: usize,
    pub open_ends: usize,
}

impl Outcome {
    fn graph_bases(&self) -> u64 {
        self.blunt_bases.unwrap_or(self.total_length)
    }

    /// Molecule bases over graph bases (0 without a molecule or a graph); above 1 when
    /// molecules repeat what the graph holds once.
    pub fn explained(&self) -> f64 {
        let bases = self.graph_bases();
        if self.molecules == 0 || bases == 0 {
            0.0
        } else {
            self.molecule_bases as f64 / bases as f64
        }
    }

    /// Fraction of delivered molecule bases in closed circular molecules.
    pub fn circular_bp_frac(&self) -> f64 {
        if self.molecule_bases == 0 {
            0.0
        } else {
            self.circular_bases as f64 / self.molecule_bases as f64
        }
    }

    /// At least one molecule, and the molecules explain at least `MIN_EXPLAINED` of the graph.
    pub fn accepted(&self) -> bool {
        self.molecules >= 1 && self.explained() >= MIN_EXPLAINED
    }
}

/// One assembly attempt, and the files of the best attempt so far while others are tried.
pub trait Attempts {
    /// Assemble at `k` (None: the automatic choice), score and unring.
    fn attempt(&mut self, k: Option<usize>) -> Result<Outcome>;
    /// Set the files of the attempt just made aside as the best so far (replacing any earlier
    /// set-aside files). Called before the next attempt overwrites them.
    fn stash(&mut self) -> Result<()>;
    /// Make the set-aside files the result again.
    fn restore(&mut self) -> Result<()>;
    /// The set-aside files are no longer needed.
    fn drop_stash(&mut self) -> Result<()>;
}

#[derive(Debug, PartialEq)]
pub struct Ladder {
    /// Every attempt, in order.
    pub tried: Vec<Outcome>,
    /// Index in `tried` of the attempt whose files are left as the result.
    pub chosen: usize,
    /// The chosen attempt is accepted (see `Outcome::accepted`). When false the output is not
    /// to be trusted: no k explained half of its graph with molecules.
    pub accepted: bool,
}

impl Ladder {
    pub fn result(&self) -> &Outcome {
        &self.tried[self.chosen]
    }
}

/// The k-ladder retry.
///
/// A large k can leave a gap the rescue cannot fill (Zou AT101/AT105 plastids: k=1001 gave 2
/// unitigs and no molecule, k=701 down to 251 all gave the exact plastome), and the automatic k
/// only looks at depth. So when an attempt is not accepted (no molecule, or molecules that
/// explain under `MIN_EXPLAINED` of the graph), the next smaller k of `K_LADDER` is tried, and
/// the first k that is accepted is the result. When none is, the attempt whose molecules explain
/// the largest share of its graph is the result (the earliest of equals), and `accepted` is
/// false. `retry` is false for dense (short-read) assembly, whose k comes from the read length.
/// `start` is the first attempt's k (`start_k`); None leaves it to the assembler.
///
/// An accepted graph from `start` that is small and open (at most
/// `assemble::OPEN_END_MAX_UNITIGS` unitigs, an end without a link) is assembled once more at
/// the automatic k, which goes down the ladder for small open graphs and picks the k with the
/// fewest open ends; that attempt is the result when it is accepted and has fewer open ends.
/// `start_k` exists for large plant graphs whose automatic k falls too low (Medicago polymorpha);
/// on the small animal and fungal mitochondria of the PMAT2 benchmark it fixed k 1001 and left
/// broken circles where the automatic k closes them (Rhizosphaera kalkhoffii 0.76 of the reference
/// at k 1001 against one circle of 44,388 bp at k 201; Bibio marci and Limnoperna fortunei one
/// open unitig each).
pub fn k_ladder(a: &mut impl Attempts, retry: bool, start: Option<usize>) -> Result<Ladder> {
    let mut tried: Vec<Outcome> = Vec::new();
    let (mut best, mut stashed) = (0usize, false);
    let mut k = start;
    loop {
        let o = a.attempt(k)?;
        let i = tried.len();
        if i == 0 || o.explained() > tried[best].explained() {
            best = i;
        }
        tried.push(o);
        match K_LADDER.iter().copied().find(|&x| x < o.k) {
            Some(next) if !o.accepted() && retry => {
                if best == i {
                    a.stash()?;
                    stashed = true;
                }
                k = Some(next);
            }
            _ => break,
        }
    }
    let last = tried.len() - 1;
    let accepted = tried[last].accepted();
    let mut chosen = if accepted { last } else { best };
    if stashed {
        if chosen == last {
            a.drop_stash()?;
        } else {
            a.restore()?;
        }
    }
    let c = &tried[chosen];
    if retry && accepted && c.open_ends > 0 {
        if start.is_some() && c.unitigs <= crate::assemble::OPEN_END_MAX_UNITIGS {
            log(&format!(
                "k={} left a small graph with {} open end(s): trying the automatic k",
                c.k, c.open_ends
            ));
            a.stash()?;
            let o = a.attempt(None)?;
            let cur = &tried[chosen];
            let better = o.accepted()
                && (o.open_ends < cur.open_ends || o.circular_bases > cur.circular_bases)
                && o.molecule_bases.saturating_mul(100) >= cur.molecule_bases.saturating_mul(95);
            tried.push(o);
            if better {
                a.drop_stash()?;
                chosen = tried.len() - 1;
            } else {
                a.restore()?;
            }
        } else if c.unitigs > crate::assemble::OPEN_END_MAX_UNITIGS
            && c.unitigs <= 64
            && c.circular_bp_frac() < 0.5
        {
            let orig_bases = c.molecule_bases;
            let step_ks: Vec<usize> = K_LADDER
                .iter()
                .copied()
                .filter(|&xk| xk < c.k && xk >= 351)
                .collect();
            for next_k in step_ks {
                let cur = &tried[chosen];
                if cur.open_ends == 0 && cur.circular_bp_frac() >= 0.5 {
                    break;
                }
                log(&format!(
                    "k={} left {} unitigs with {} open end(s) and {:.1}% circular bp: trying k={}",
                    cur.k,
                    cur.unitigs,
                    cur.open_ends,
                    cur.circular_bp_frac() * 100.0,
                    next_k
                ));
                a.stash()?;
                let o = a.attempt(Some(next_k))?;
                let cur = &tried[chosen];
                let better = o.accepted()
                    && o.circular_bases > cur.circular_bases
                    && o.molecule_bases.saturating_mul(100) >= orig_bases.saturating_mul(95);
                tried.push(o);
                if better {
                    a.drop_stash()?;
                    chosen = tried.len() - 1;
                } else {
                    a.restore()?;
                }
            }
        }
    }
    Ok(Ladder {
        tried,
        chosen,
        accepted,
    })
}

/// Smaller k values a short-read assembly tries below the one its read length gives.
pub const SR_K_LADDER: [usize; 3] = [99, 77, 55];

/// Shortest molecule that counts as a piece of the genome (`Outcome::pieces`).
pub const MIN_PIECE: u64 = 1000;

/// The k ladder of dense (short-read) assembly, after GetOrganelle's several k: the read-length
/// k (127 for 150 bp reads) is longest past repeats but needs 127 bp of a read to agree, and
/// sequence that reads cover thinly or across a hairpin breaks there. ZM4's plastid (no inverted
/// repeat, 125 kb) came out in four pieces at k 127 and at most 1,000x of reads, and as one
/// molecule of 125.1 kb at 99, 77 and 55; its mitochondrion was one 305.6 kb piece at 127, 99 and
/// 77. Every k of `SR_K_LADDER` below the first is tried until one gives a single molecule in a
/// graph without open ends; the result is the accepted attempt with the fewest pieces, then the
/// fewest open ends, then the most molecule bases (a smaller k collapses repeats it no longer
/// spans), then the larger k.
pub fn sr_ladder(a: &mut impl Attempts) -> Result<Ladder> {
    sr_ladder_with_evidence_floor(a, None, false)
}

/// The optional floor is a conservative retry guard from target-read-covered
/// reference sequence, not an expected genome size or evidence of molecule origin.
/// `closed`: the genome is one circle (a plastid): a single molecule ends the ladder only in a graph
/// without open ends, and among attempts of as many pieces the one with fewer open ends comes first.
fn sr_ladder_with_evidence_floor(a: &mut impl Attempts, floor: Option<u64>, closed: bool) -> Result<Ladder> {
    // `floor`: the reference bases complete target reads cover. An attempt qualifies when its
    // graph holds at least half of them (a retry guard, not a genome size); among qualifying
    // attempts more of them held comes before fewer pieces (rice SAMEA115396715's mitochondrion
    // in a pan reconstruction: k 127 held 213 kb in 39 pieces, k 99 438 kb in 42; with half the
    // bases as the only bar k 127 was kept and 27% of the held-out mitochondrion came out).
    let floor = floor.unwrap_or(0);
    let qualifies = |o: &Outcome| o.accepted() && o.graph_bases() >= floor / 2;
    // Fewer pieces is the better genome only among attempts whose molecules hold as much of it:
    // an attempt that explains none of its graph has no piece at all. Rice SAMEA115396709's
    // mitochondrion in a pan reconstruction: k 77 gave 9 molecules of 54,837 bp, k 55 one of
    // 1,717 bp (no piece), neither accepted, and k 55 was kept for its fewer pieces, though both
    // graphs held 99% of the mitochondrion.
    let held = |o: &Outcome| if o.accepted() { floor } else { o.molecule_bases.min(floor) };
    // Different k values spell different lengths at repeats and open ends. In a pan
    // mitochondrial assembly, give a graph at least 95% of the read-covered reference
    // span full credit when its accepted molecules reach the full span in total length.
    // A slightly longer graph should not outrank an assembly that delivers fewer pieces.
    let covered = |o: &Outcome| {
        let graph_bases = o.graph_bases();
        if !closed && o.accepted() && graph_bases >= floor - floor / 20 && o.molecule_bases >= floor {
            floor
        } else {
            graph_bases.min(floor)
        }
    };
    let better = |o: &Outcome, b: &Outcome| {
        (qualifies(o), o.accepted(), covered(o), held(o), std::cmp::Reverse(o.pieces), std::cmp::Reverse(if closed { o.open_ends } else { 0 }), o.molecule_bases, o.k)
            > (qualifies(b), b.accepted(), covered(b), held(b), std::cmp::Reverse(b.pieces), std::cmp::Reverse(if closed { b.open_ends } else { 0 }), b.molecule_bases, b.k)
    };
    let mut tried: Vec<Outcome> = Vec::new();
    let mut best = 0usize;
    let mut k = None;
    loop {
        let o = a.attempt(k)?;
        let i = tried.len();
        // one molecule ends the ladder only where its graph has no open end: rice
        // SAMEA115396710's plastid at k 127 (reads kept to 250x, k-mer depth 30-40) was one
        // linear 113,758 bp molecule, its graph without the junction from the LSC into the
        // inverted repeat, so the repeat ran on into the LSC and was laid down once
        let single = qualifies(&o) && o.molecules == 1 && (!closed || o.open_ends == 0);
        if i == 0 || better(&o, &tried[best]) {
            best = i;
            a.stash()?;
        }
        tried.push(o);
        match SR_K_LADDER.iter().copied().find(|&x| x < o.k) {
            Some(next) if !single => k = Some(next),
            _ => break,
        }
    }
    a.restore()?;
    let accepted = qualifies(&tried[best]);
    Ok(Ladder {
        tried,
        chosen: best,
        accepted,
    })
}

/// Files of one attempt, all in the organelle's output directory. They are stashed, restored and
/// swapped as one set, the absence of a file included, so `molecules.isoforms.fasta` always belongs
/// to the same graph as `molecules.fasta` (`master::finish` appends it).
const ATTEMPT_FILES: [&str; 11] = [
    "assembly.gfa",
    "assembly.backbone.gfa",
    "assembly.json",
    "assembly.filtered.gfa",
    "components.json",
    "evidence.json",
    "linearization.json",
    "molecules.fasta",
    "molecules.isoforms.fasta",
    "molecules.configurations.fasta",
    "molecules.partial.fasta",
];
const BEST_ATTEMPT_DIR: &str = ".best_attempt";
/// Where the assembly with the open ends' reads is made (`tip_rescue`); left with its reads
/// and `rescue.json` when it is kept.
const OPEN_END_RESCUE_DIR: &str = "open_end_rescue";

/// The component filter for graphs of discovered reads: the organelle it keeps and the
/// protein panel that tells the components' genes.
struct ComponentFilter {
    organelle: String,
    panel: Panel,
    params: ComponentParams,
    short_guard: Option<crate::seed_detect_cli::first_round::ShortGuard>,
    pan_plastid: Option<components::PanPlastid>,
}

impl ComponentFilter {
    fn new(organelle: &str, panel: Option<&Path>) -> Result<Self> {
        let k = ComponentParams::default().k;
        let panel = match panel {
            Some(f) => Panel::parse(
                &fs::read_to_string(f).with_context(|| format!("cannot read {}", f.display()))?,
                k,
                &[],
            )?,
            None => Panel::embedded(k, &[])?,
        };
        Ok(Self {
            organelle: organelle.to_string(),
            panel,
            params: ComponentParams::default(),
            short_guard: None,
            pan_plastid: None,
        })
    }

    /// The filter of `RunConfig::other_organelle_filter`: the land-plant panel; removes
    /// components whose genes belong to the other organelle (`judge_depth = false`), and for
    /// plastids also drops disconnected components that carry no new plastid genes beside an
    /// already-closed plastid reference component.
    fn other_organelle(organelle: &str) -> Result<Self> {
        let k = ComponentParams::default().k;
        Ok(Self {
            organelle: organelle.to_string(),
            panel: Panel::embedded(k, &[])?,
            params: ComponentParams {
                judge_depth: false,
                reject_beside_closed_reference: organelle == "plastid",
                reject_other_without_reference: true,
                ..ComponentParams::default()
            },
            short_guard: None,
            pan_plastid: None,
        })
    }

    /// The filter of a seeded small mitochondrion (`RunConfig::prune_gene_free`): the lineage's
    /// built-in panel and its gene threshold; depth judged unless `judge_depth` is false.
    fn gene_free(organelle: &str, lineage: &str, judge_depth: bool) -> Result<Self> {
        let k = ComponentParams::default().k;
        Ok(Self {
            organelle: organelle.to_string(),
            panel: Panel::for_lineage(lineage, k, &[])?,
            params: ComponentParams {
                reject_beside_closed_reference: true,
                judge_depth,
                min_hits: Panel::lineage_min_hits(lineage),
                ..ComponentParams::default()
            },
            short_guard: None,
            pan_plastid: None,
        })
    }

    /// The filter of every other run (`ComponentParams::gene_free_safety_net`): components
    /// with target genes are protected except when there is converging evidence for nuclear rDNA.
    fn safety_net(organelle: &str, lineage: &str, judge_depth: bool) -> Result<Self> {
        let k = ComponentParams::default().k;
        Ok(Self {
            organelle: organelle.to_string(),
            panel: Panel::for_lineage(lineage, k, &[])?,
            params: ComponentParams {
                gene_free_safety_net: true,
                judge_depth,
                min_hits: Panel::lineage_min_hits(lineage),
                ..ComponentParams::default()
            },
            short_guard: None,
            pan_plastid: None,
        })
    }

    /// `graph` without the components that are not the target organelle, written to `kept`;
    /// the full report to `json`.
    fn keep_target(
        &self, graph: &Path, kept: &Path, json: &Path, other: Option<&crate::graph_end_addback::Words>,
        paired_reads: Option<&[PathBuf]>,
    ) -> Result<ComponentsReport> {
        let report = components::run_with_short_guard(
            graph,
            &self.organelle,
            &self.panel,
            &self.params,
            kept,
            json,
            other,
            self.short_guard.as_ref(),
            self.pan_plastid.as_ref(),
            paired_reads,
        )?;
        if report.removed_components > 0 {
            log(&format!(
                "removed {} of {} graph components ({} bp) that are not the {}; see {}",
                report.removed_components,
                report.components.len(),
                report.removed_length,
                self.organelle,
                file_name(json)
            ));
        }
        Ok(report)
    }

    fn guard_artifacts(&self) -> &'static [&'static str] {
        if self.short_guard.is_some() {
            &[components::EXCLUDED_GFA, components::EXCLUDED_BINS]
        } else if self.pan_plastid.is_some() {
            &[components::EXCLUDED_GFA]
        } else {
            &[]
        }
    }

    fn clear_guard_artifacts(&self, dir: &Path) -> Result<()> {
        for &name in self.guard_artifacts() {
            let path = dir.join(name);
            if !path.exists() { continue; }
            if name == components::EXCLUDED_BINS {
                for entry in fs::read_dir(&path)? {
                    let entry = entry?;
                    anyhow::ensure!(entry.path().extension().is_some_and(|ext| ext == "gfa"),
                        "unexpected non-GFA file in {}", path.display());
                    fs::remove_file(entry.path())?;
                }
                fs::remove_dir(&path)?;
            } else {
                fs::remove_file(&path)?;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug, serde::Serialize)]
struct AttemptProfile {
    k: usize,
    elapsed_seconds: f64,
    assemble_seconds: f64,
    filter_seconds: f64,
    evidence_seconds: f64,
    linearize_seconds: f64,
    stage_peak_rss_mb: Option<f64>,
}

struct GraphAttempts<'a> {
    reads: &'a [PathBuf],
    read_context: Option<&'a Path>,
    dir: &'a Path,
    read_type: ReadType,
    /// Reads found by depth: each graph goes through the component filter first.
    filter: Option<&'a ComponentFilter>,
    /// `assemble graph --nuclear-share` (`nuclear_share`).
    nuclear_share: Option<f64>,
    /// `assemble graph --depth-reference` (`RunConfig::depth_reference`).
    depth_reference: Option<&'a Path>,
    experimental_deep_bubble_fraction: Option<f64>,
    pooled_phase: crate::assemble::PooledPhaseInput<'a>,
    /// `solve linearize --master-circle` (`master_circle_rule`).
    master_circle: bool,
    rescued_repeat_copies: bool,
    /// `assemble graph --high-error` (`RunConfig::high_error`).
    high_error: bool,
    /// The finished plastid's 21-mers (`FinishedPlastid::words`): the component filter's
    /// plastid-copy rule needs most of a component to be plastid (`components::run_with_other`).
    finished_plastid_words: Option<&'a crate::graph_end_addback::Words>,
    tip_recovery_plastid: Option<&'a Path>,
    profiles: &'a std::cell::RefCell<Vec<AttemptProfile>>,
    /// A graph of more unitigs than this is not evaluated: the attempt returns its counts with no
    /// molecule (the caller judges them). None: every graph is evaluated.
    unitig_cap: Option<usize>,
}

/// The plant mitochondrion output rule (`master` module, `linearize::promote_master_circle`):
/// land-plant HiFi mitochondria only; animals, fungi, plastids and other read types as before.
fn master_circle_rule(cfg: &RunConfig, organelle: &str) -> bool {
    cfg.read_type == ReadType::Hifi
        && organelle == "mitochondrion"
        && cfg.seed_lineage == crate::seeddb::Lineage::Landplants
}

/// The median length of the first reads of `reads` (up to 100,000 of the first file).
/// Median length of every read in `reads`, streamed into a histogram of lengths: the same
/// whatever order the files come in and whatever order the reads stand in within a file (it was
/// the first 100,000 reads of the first file, then the first 50,000 of each, so a run's subcircle
/// and fragment bounds followed the order of `--reads` or of the records). The upper median, as
/// before; a file that cannot be read adds nothing; `None` when no file gives a read.
fn median_read_length(reads: &[PathBuf]) -> Option<usize> {
    let mut hist: BTreeMap<usize, u64> = BTreeMap::new();
    for p in reads {
        let _ = crate::recruit::for_each_rec(p, |r| *hist.entry(r.seq.len()).or_default() += 1);
    }
    median_of_histogram(&hist)
}

/// The upper median (the value at index n / 2 of the sorted lengths) of a length histogram.
fn median_of_histogram(hist: &BTreeMap<usize, u64>) -> Option<usize> {
    let n: u64 = hist.values().sum();
    if n == 0 {
        return None;
    }
    let mut seen = 0u64;
    for (&len, &c) in hist {
        seen += c;
        if seen > n / 2 {
            return Some(len);
        }
    }
    None
}

/// Set each molecule entry of the linearization (components' best molecules and the top-level
/// `best`) to the length and `circular=` topology of its record in molecules.fasta, found by the
/// entry's `name` (linearize writes it; molecules.fasta is ordered by length, the components are
/// not), or failing that by `path=`; an entry no record matches is left as it is, and so is one
/// whose name or path more than one record carries, or whose record has no sequence (a header
/// alone is not a molecule of 0 bp). True when anything changed.
fn sync_molecules_with_fasta(linearization: &mut Value, fasta: &Path) -> Result<bool> {
    if !fasta.exists() {
        return Ok(false);
    }
    // name -> (path, circular, length)
    let mut recs: Vec<(String, Option<String>, bool, usize)> = Vec::new();
    for line in fs::read_to_string(fasta)?.lines() {
        if let Some(h) = line.strip_prefix('>') {
            let mut f = h.split_whitespace();
            let name = f.next().unwrap_or("").to_string();
            let toks: Vec<&str> = h.split_whitespace().collect();
            let path = toks.iter().find_map(|t| t.strip_prefix("path=")).map(|p| p.replace(',', " "));
            recs.push((name, path, toks.iter().any(|t| *t == "circular=true"), 0));
        } else if let Some(r) = recs.last_mut() {
            r.3 += line.trim().len();
        }
    }
    let find = |m: &Value| -> Option<(bool, usize)> {
        let hits: Vec<_> = match m["name"].as_str() {
            Some(n) => recs.iter().filter(|r| r.0 == n).collect(),
            None => {
                let p = m["path"].as_str()?;
                recs.iter().filter(|r| r.1.as_deref() == Some(p)).collect()
            }
        };
        (hits.len() == 1 && hits[0].3 > 0).then(|| (hits[0].2, hits[0].3))
    };
    let mut changed = false;
    let mut set = |m: &mut Value| {
        if let Some((circ, len)) = find(m) {
            if m["length"].as_u64() != Some(len as u64) || m["circular"].as_bool() != Some(circ) {
                m["length"] = json!(len);
                m["circular"] = json!(circ);
                changed = true;
            }
        }
    };
    if let Some(comps) = linearization["components"].as_array_mut() {
        for c in comps {
            if let Some(mols) = c["best"]["molecules"].as_array_mut() {
                mols.iter_mut().for_each(&mut set);
            }
        }
    }
    if linearization["best"].is_object() {
        set(&mut linearization["best"]);
    }
    Ok(changed)
}

fn molecules_of(linearization: &Value) -> Vec<&Value> {
    linearization["components"]
        .as_array()
        .into_iter()
        .flatten()
        .flat_map(|c| c["best"]["molecules"].as_array().into_iter().flatten())
        .collect()
}

/// `ovasm check evidence` as the runner calls it for this read type.
pub(crate) fn evidence_argv(gfa: &Path, reads: &[PathBuf], out: &Path, read_type: ReadType) -> Argv {
    // k, diagonal tolerance, hits per side, anchor: `_EVIDENCE_PRESETS` of `_ovasm.py`; short
    // reads of 100-150 bp can hold few hits per side and anchor 40 bp
    let (side_hits, anchor) = match read_type {
        ReadType::Hifi => ("10", "500"),
        ReadType::Sr => ("5", "40"),
    };
    let argv = Argv::new("check evidence")
        .opt("--gfa", gfa)
        .opt("--out", out)
        .opt("--k", "21")
        .opt("--diag-tol", "30")
        .opt("--min-side-hits", side_hits)
        .opt("--min-anchor", anchor)
        .opt("--bootstrap", "1000")
        .each("--reads", reads);
    if read_type == ReadType::Sr {
        argv.arg("--short-read-adjacency")
    } else {
        argv
    }
}

impl Attempts for GraphAttempts<'_> {
    fn attempt(&mut self, k: Option<usize>) -> Result<Outcome> {
        let attempt_guard = StageGuard::start("k_attempt");
        let d = self.dir;
        let (graph, fasta) = (d.join("assembly.gfa"), d.join("molecules.fasta"));
        let (filtered, components_json) =
            (d.join("assembly.filtered.gfa"), d.join("components.json"));
        // `linearize` writes the FASTA only when it has a molecule: one left by an earlier run
        // into this directory must not pass for this run's (nor a filter report of one)
        clear_stale_results(d, |_| false)?;
        if let Some(filter) = self.filter { filter.clear_guard_artifacts(d)?; }
        log(&match k {
            Some(k) => format!("assembling the read graph at k={k}"),
            None => "assembling the read graph".into(),
        });
        let t_asm = Instant::now();
        let mut asm = Argv::new("assemble graph")
            .opt("--out", &graph)
            .opt("--out-json", d.join("assembly.json"))
            .each("--reads", self.reads);
        if let Some(context) = self.read_context {
            asm = asm.opt("--read-context", context);
        }
        if let Some(share) = self.nuclear_share {
            asm = asm.opt("--nuclear-share", format!("{share}"));
        }
        if let Some(path) = self.depth_reference {
            asm = asm.opt("--depth-reference", path);
        }
        if let Some(fraction) = self.experimental_deep_bubble_fraction {
            asm = asm.opt("--experimental-deep-bubble-fraction", fraction.to_string());
        }
        if self.pooled_phase.enabled() {
            asm = asm.arg("--resolve-pooled-haplotypes");
            if let crate::assemble::PooledPhaseInput::R10(originals) = self.pooled_phase {
                asm = asm.each("--pooled-r10-reads", originals);
            }
        }
        if let Some(k) = k {
            asm = asm.opt("--k", k.to_string());
        }
        if self.read_type == ReadType::Sr {
            asm = asm.opt("--s", "0");
        }
        if self.high_error {
            asm = asm.arg("--high-error");
        }
        // The MTPT cleaning guard (`assemble graph --mtpt-plastid`) stays a diagnostic: in runs it
        // kept 12 tip/bubble proposals on Alnus glutinosa, the graph broke from 9 to 16 segments
        // and one circle was lost against freeze-1124-v3. Graph-end add-back recovers MTPTs instead.
        if let Some(plastid) = self.tip_recovery_plastid {
            asm = asm.opt("--mtpt-plastid", plastid).arg("--recover-mito-tips");
        }
        asm.run()?;
        let assemble_seconds = t_asm.elapsed().as_secs_f64();
        let assembly = read_json(&d.join("assembly.json"))?;
        // reads found by depth: the stages go on with the target's components only
        let t_flt = Instant::now();
        let (graph, total_length, unitigs) = match self.filter {
            Some(f) => {
                let stage = StageGuard::start("filter");
                let paired = (self.read_type == ReadType::Sr
                    && (f.short_guard.is_some() || f.pan_plastid.is_some())).then_some(self.reads);
                let kept = f.keep_target(&graph, &filtered, &components_json, self.finished_plastid_words, paired)?;
                stage.finish_with(json!({
                    "graph": file_name(&filtered),
                    "kept_bp": kept.kept_length,
                    "kept_segments": kept.kept_segments,
                    "report": file_name(&components_json),
                }));
                (filtered, kept.kept_length as u64, kept.kept_segments)
            }
            None => {
                crate::run_log::detail(format_args!("[ovasm:filter] skipped | no component filter for this attempt"));
                (
                    graph,
                    assembly["total_length"].as_u64().unwrap_or(0),
                    assembly["unitigs"].as_u64().unwrap_or(0) as usize,
                )
            }
        };
        let filter_seconds = t_flt.elapsed().as_secs_f64();
        let open_ends = crate::assemble::open_ends(&graph);
        if over_unitig_cap(unitigs, self.unitig_cap) {
            // Potentilla anserina at nuclear 1x: 45 reads at k=1001 gave 2,759 unitigs, and
            // evaluating them (1,420 molecules, search truncated) took 15.5 GB of 0.6 GB's run.
            let k = assembly["k"].as_u64().context("assembly.json has no k")? as usize;
            let rec = attempt_guard.finish();
            self.profiles.borrow_mut().push(AttemptProfile {
                k,
                elapsed_seconds: rec.elapsed_seconds,
                assemble_seconds,
                filter_seconds,
                evidence_seconds: 0.0,
                linearize_seconds: 0.0,
                stage_peak_rss_mb: rec.stage_peak_rss_mb,
            });
            log(&format!("k={k} gave {unitigs} unitigs, over the {} the caller evaluates", self.unitig_cap.unwrap_or(0)));
            return Ok(Outcome {
                k,
                molecules: 0,
                molecule_bases: 0,
                circular_bases: 0,
                pieces: 0,
                total_length,
                blunt_bases: None,
                unitigs,
                open_ends,
            });
        }
        if total_length == 0 {
            // nothing over the node threshold at this k: no molecule, and the ladder goes on
            // (`solve linearize` refuses an empty graph)
            let k = assembly["k"].as_u64().context("assembly.json has no k")? as usize;
            crate::run_log::detail(format_args!("[ovasm:linearize] skipped | k: {k} | assembly graph is empty"));
            let rec = attempt_guard.finish_with(json!({"k": k, "graph_bp": 0, "accepted": false}));
            self.profiles.borrow_mut().push(AttemptProfile {
                k,
                elapsed_seconds: rec.elapsed_seconds,
                assemble_seconds,
                filter_seconds,
                evidence_seconds: 0.0,
                linearize_seconds: 0.0,
                stage_peak_rss_mb: rec.stage_peak_rss_mb,
            });
            log(&format!("k={k} gave an empty graph"));
            return Ok(Outcome {
                k,
                molecules: 0,
                molecule_bases: 0,
                circular_bases: 0,
                pieces: 0,
                total_length: 0,
                blunt_bases: None,
                unitigs: 0,
                open_ends: 0,
            });
        }
        let blunt_bases = if self.read_type == ReadType::Sr
            && self.filter.is_some_and(|f| f.pan_plastid.is_some())
        {
            let parsed = crate::evidence::parse_gfa(&graph)?;
            let blunt = crate::unify::blunt_with(&parsed, |_, _| Ok(()))?;
            Some((0..blunt.pieces.len()).map(|p| blunt.piece_len(p) as u64).sum())
        } else {
            None
        };
        log("evaluating read support and repeat pairings");
        let t_ev = Instant::now();
        evidence_argv(&graph, self.reads, &d.join("evidence.json"), self.read_type).run()?;
        let evidence_seconds = t_ev.elapsed().as_secs_f64();
        log("generating representative sequences and retaining configuration uncertainty");
        let t_lin = Instant::now();
        let mut linearize = Argv::new("solve linearize")
            .opt("--gfa", &graph)
            .opt("--evidence", d.join("evidence.json"))
            .opt("--out-fasta", &fasta)
            .opt("--out-json", d.join("linearization.json"))
            .opt("--min-reads", "2");
        if self.master_circle {
            linearize = linearize.arg("--master-circle");
        }
        if self.rescued_repeat_copies {
            linearize = linearize.arg("--rescued-repeat-copies");
        }
        if self.read_type == ReadType::Hifi && self.filter.is_some_and(|f| f.organelle == "plastid") {
            linearize = linearize.arg("--plastid-ir-flow");
        }
        linearize.run()?;
        let linearize_seconds = t_lin.elapsed().as_secs_f64();
        let linearization = read_json(&d.join("linearization.json"))?;
        let molecules = molecules_of(&linearization);
        let k_val = assembly["k"].as_u64().context("assembly.json has no k")? as usize;
        let o = Outcome {
            k: k_val,
            molecules: molecules.len(),
            molecule_bases: molecules.iter().filter_map(|m| m["length"].as_u64()).sum(),
            circular_bases: molecules
                .iter()
                .filter(|m| m["circular"].as_bool() == Some(true))
                .filter_map(|m| m["length"].as_u64())
                .sum(),
            pieces: molecules
                .iter()
                .filter(|m| m["length"].as_u64().unwrap_or(0) >= MIN_PIECE)
                .count(),
            total_length,
            blunt_bases,
            unitigs,
            open_ends,
        };
        let rec = attempt_guard.finish_with(json!({
            "k": k_val,
            "unitigs": unitigs,
            "graph_bp": total_length,
            "molecule_bp": o.molecule_bases,
            "circular_bp": o.circular_bases,
            "open_ends": open_ends,
            "explained_fraction": o.explained(),
            "accepted": o.accepted(),
        }));
        self.profiles.borrow_mut().push(AttemptProfile {
            k: k_val,
            elapsed_seconds: rec.elapsed_seconds,
            assemble_seconds,
            filter_seconds,
            evidence_seconds,
            linearize_seconds,
            stage_peak_rss_mb: rec.stage_peak_rss_mb,
        });
        if !o.accepted() {
            log(&format!(
                "k={} gave {} molecule(s) of {} bp in a graph of {} bp: under {:.0}% explained",
                o.k,
                o.molecules,
                o.molecule_bases,
                o.total_length,
                MIN_EXPLAINED * 100.0
            ));
        }
        Ok(o)
    }

    fn stash(&mut self) -> Result<()> {
        let stash = self.dir.join(BEST_ATTEMPT_DIR);
        if stash.exists() {
            fs::remove_dir_all(&stash)?;
        }
        fs::create_dir_all(&stash)?;
        for f in ATTEMPT_FILES {
            let from = self.dir.join(f);
            if from.exists() {
                fs::rename(&from, stash.join(f))?;
            }
        }
        if let Some(filter) = self.filter {
            for f in filter.guard_artifacts() {
                let from = self.dir.join(f);
                if from.exists() { fs::rename(from, stash.join(f))?; }
            }
        }
        Ok(())
    }

    fn restore(&mut self) -> Result<()> {
        log("keeping the files of the best attempt");
        let stash = self.dir.join(BEST_ATTEMPT_DIR);
        if let Some(filter) = self.filter {
            filter.clear_guard_artifacts(self.dir)?;
            for f in filter.guard_artifacts() {
                let from = stash.join(f);
                if from.exists() { fs::rename(from, self.dir.join(f))?; }
            }
        }
        for f in ATTEMPT_FILES {
            let to = self.dir.join(f);
            if to.exists() {
                fs::remove_file(&to)?;
            }
            if stash.join(f).exists() {
                fs::rename(stash.join(f), &to)?;
            }
        }
        fs::remove_dir_all(&stash)?;
        Ok(())
    }

    fn drop_stash(&mut self) -> Result<()> {
        fs::remove_dir_all(self.dir.join(BEST_ATTEMPT_DIR))?;
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// recruitment
// ---------------------------------------------------------------------------------------------

/// Reads of one organelle, ready to assemble.
struct Recruited {
    reads: Vec<PathBuf>,
    /// None for target reads (nothing was recruited).
    kept: Option<(u64, u64)>,
    /// `seed_database` of the summary: where the reads came from.
    seed_info: Value,
    /// The reads include depth clusters (`--recruit discover|both`): their graph is run
    /// through the component filter.
    discovered: bool,
    /// How seed recruitment ended for this organelle (its `recruit.json` output, the depth
    /// gate and the warnings that concern it); null without seed recruitment.
    recruitment: Value,
}

/// Room the recruitment cache may take, at most, per byte of input: measured `sequence.bin`
/// reaches 0.97x of gzipped HiFi FASTQ (`Carex distans`) and 1.26x of gzipped short-read FASTQ
/// (`Arabidopsis ERR1399732`), so HiFi uses v5's 1.0x (0.5x plain) and short reads use 1.4x
/// (1.0x plain).
struct CountingReader<R> {
    inner: R,
    bytes: std::sync::Arc<std::sync::atomic::AtomicU64>,
}

impl<R: std::io::Read> std::io::Read for CountingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.bytes.fetch_add(n as u64, std::sync::atomic::Ordering::Relaxed);
        Ok(n)
    }
}

/// Sample the leading records of a large `.gz` FASTA/FASTQ to project `sequence.bin` size
/// from the actual encoded-record-to-compressed-byte ratio, with a 25% safety margin when
/// extrapolating. Very compressible input can expand to a cache larger than the gzip file.
fn sample_gz_cache_estimate(path: &Path, file_size: u64) -> Option<u64> {
    const SAMPLE_COMPRESSED_BYTES: u64 = 512 * 1024;
    const MIN_SAMPLE_RECORDS: u64 = 16;
    const MIN_COMPRESSED_FOR_PROJECTION: u64 = 64 * 1024;
    let file = fs::File::open(path).ok()?;
    let bytes = std::sync::Arc::new(std::sync::atomic::AtomicU64::new(0));
    let reader = std::io::BufReader::with_capacity(
        4096,
        CountingReader {
            inner: file,
            bytes: bytes.clone(),
        },
    );
    let gz = flate2::bufread::MultiGzDecoder::new(reader);
    let mut parser = needletail::parse_fastx_reader(gz).ok()?;
    let mut encoded_bytes = 0u64;
    let mut records = 0u64;
    let mut eof = true;
    while let Some(rec_res) = parser.next() {
        let rec = rec_res.ok()?;
        let seq = rec.seq();
        let packed = seq.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'));
        let body_len = if packed { seq.len().div_ceil(4) } else { seq.len() };
        encoded_bytes = encoded_bytes.saturating_add(17 + rec.id().len() as u64 + body_len as u64);
        records += 1;
        if bytes.load(std::sync::atomic::Ordering::Relaxed) >= SAMPLE_COMPRESSED_BYTES && records >= MIN_SAMPLE_RECORDS {
            eof = false;
            break;
        }
    }
    let compressed_read = bytes.load(std::sync::atomic::Ordering::Relaxed);
    if records == 0 || compressed_read == 0 {
        return None;
    }
    if eof {
        let overhead = 8 * (records / 256 + 4);
        return Some(encoded_bytes.saturating_add(overhead));
    }
    if compressed_read < MIN_COMPRESSED_FOR_PROJECTION {
        return None;
    }
    let projected = ((encoded_bytes as f64) * (file_size as f64 / compressed_read as f64) * 1.25).ceil() as u64;
    Some(projected)
}

fn cache_estimate(reads: &[PathBuf], read_type: ReadType) -> Result<u64> {
    let mut bytes = 0u64;
    for r in reads {
        let size = fs::metadata(r)
            .with_context(|| format!("cannot read {}", r.display()))?
            .len();
        let gz = r.extension().is_some_and(|e| {
            ["gz", "bgz", "bgzf"].iter().any(|suffix| e.eq_ignore_ascii_case(suffix))
        });
        let fallback = match (read_type, gz) {
            (ReadType::Hifi, true) => size,
            (ReadType::Hifi, false) => size / 2,
            (ReadType::Sr, true) => size.saturating_mul(14) / 10,
            (ReadType::Sr, false) => size,
        };
        let est = if gz {
            sample_gz_cache_estimate(r, size).unwrap_or(fallback)
        } else {
            fallback
        };
        bytes = bytes.saturating_add(est);
    }
    Ok(bytes)
}

/// Bytes free to an ordinary user on the filesystem that holds `path`, where it can be asked.
#[cfg(all(target_os = "linux", target_pointer_width = "64"))]
pub(crate) fn free_bytes(path: &Path) -> Option<u64> {
    use std::os::unix::ffi::OsStrExt;
    extern "C" {
        fn statvfs(path: *const std::ffi::c_char, buf: *mut u64) -> std::ffi::c_int;
    }
    let path = std::ffi::CString::new(path.as_os_str().as_bytes()).ok()?;
    // struct statvfs of 64-bit Linux (glibc and musl alike): 112 bytes of 8-byte fields that
    // begin f_bsize, f_frsize, f_blocks, f_bfree, f_bavail.
    let mut buf = [0u64; 16];
    // SAFETY: `path` is NUL-terminated and `buf` is larger than the struct statvfs written to it.
    if unsafe { statvfs(path.as_ptr(), buf.as_mut_ptr()) } != 0 {
        return None;
    }
    Some(buf[4].saturating_mul(buf[1]))
}

/// Windows: bytes free to the caller on the volume that holds `path` (it must exist).
#[cfg(windows)]
pub(crate) fn free_bytes(path: &Path) -> Option<u64> {
    use std::os::windows::ffi::OsStrExt;
    #[link(name = "kernel32")]
    extern "system" {
        fn GetDiskFreeSpaceExW(
            directory: *const u16,
            free_to_caller: *mut u64,
            total: *mut u64,
            total_free: *mut u64,
        ) -> i32;
    }
    let wide: Vec<u16> = path.as_os_str().encode_wide().chain(std::iter::once(0)).collect();
    let mut free = 0u64;
    // SAFETY: `wide` is NUL-terminated; the two totals may be null.
    let ok = unsafe {
        GetDiskFreeSpaceExW(wide.as_ptr(), &mut free, std::ptr::null_mut(), std::ptr::null_mut())
    };
    (ok != 0).then_some(free)
}

#[cfg(not(any(all(target_os = "linux", target_pointer_width = "64"), windows)))]
pub(crate) fn free_bytes(_: &Path) -> Option<u64> {
    None
}

/// Space reserved for the rest of the run on a filesystem holding an automatic read cache.
pub(crate) const CACHE_DISK_RESERVE: u64 = 20_000_000_000;

fn cache_fits(need: u64, free: Option<u64>) -> bool {
    AutomaticReplay::Shared.fits(need, free)
}

pub(crate) enum AutomaticReplay {
    Shared,
    OnDemand,
}

impl AutomaticReplay {
    fn reserve(&self, need: u64) -> u64 {
        match self {
            // Shared replay checks the reserve as it writes and retries from the inputs.
            Self::Shared => CACHE_DISK_RESERVE,
            // On-demand replay is written by recruitment without a disk-space retry.
            Self::OnDemand => need.max(CACHE_DISK_RESERVE),
        }
    }

    fn fits(&self, need: u64, free: Option<u64>) -> bool {
        free.and_then(|bytes| bytes.checked_sub(self.reserve(need)))
            .is_some_and(|available| need <= available)
    }
}

/// Qualities may use a sidecar when there is room for the sequence replay, the quality
/// sidecar budget, and the assembly reserve. Projects with tighter disks use the usual
/// original-input quality pass.
fn disk_quality_budget_for_free(reads: &[PathBuf], free: Option<u64>) -> Result<Option<u64>> {
    let mut input_bytes = 0u64;
    for path in reads {
        if !path.extension().is_some_and(|e| {
            ["gz", "bgz", "bgzf"].iter().any(|suffix| e.eq_ignore_ascii_case(suffix))
        }) {
            return Ok(None);
        }
        input_bytes = input_bytes.saturating_add(fs::metadata(path)?.len());
    }
    if input_bytes == 0 {
        return Ok(None);
    }
    let budget = if input_bytes < 1_000_000_000 {
        input_bytes.saturating_add(input_bytes / 4).max(16 << 20)
    } else {
        input_bytes
    };
    let requested = cache_estimate(reads, ReadType::Hifi)?.saturating_add(budget);
    Ok(cache_fits(requested, free).then_some(budget))
}

pub(crate) fn disk_quality_budget(reads: &[PathBuf], out: &Path) -> Result<Option<u64>> {
    disk_quality_budget_for_free(reads, free_bytes(out))
}

/// Store the lossless recruitment replay beside the run when it fits with space for assembly.
pub(crate) fn default_recruit_cache(
    reads: &[PathBuf],
    read_type: ReadType,
    out: &Path,
    recruit_dir: &Path,
    policy: AutomaticReplay,
) -> Result<Option<PathBuf>> {
    let need = cache_estimate(reads, read_type)?;
    let free = free_bytes(out);
    let gb = |b: u64| b as f64 / 1e9;
    if !policy.fits(need, free) {
        log(&format!(
            "not caching the reads for recruitment ({} free, estimated {:.1} GB needed plus {:.1} GB reserved); \
             every pass reads the input files",
            free.map_or("unknown space".to_string(), |f| format!("{:.1} GB", gb(f))),
            gb(need),
            gb(policy.reserve(need)),
        ));
        return Ok(None);
    }
    let dir = recruit_dir.join("input-cache");
    if dir.exists() {
        // only ever ours: a run that failed in this output directory left it
        log(&format!("removing the recruitment cache of an earlier run: {}", dir.display()));
        fs::remove_dir_all(&dir)?;
    }
    fs::create_dir_all(recruit_dir)?;
    log(&format!(
        "caching the reads for recruitment in {} (estimated {:.1} GB; removed after the run)",
        dir.display(),
        gb(need)
    ));
    Ok(Some(dir))
}

/// Kept read depth from which an organelle's assembly starts at the largest k of `K_LADDER`. The
/// node depth there is about a third of the read depth (`assemble::run_auto_k`), but automatic k
/// reads it over every node, and the nodes of other sequence among the reads can pull it under
/// its target: Medicago polymorpha's recruited mitochondrion, about 250x of kept reads, gave a node
/// depth of 16 at k = 1001 for the many shallow nodes of tandem repeats beside it, so k fell to
/// 251 and the graph into 1,974 unitigs; at 1001 the mitochondrion is one circle of 287,741 bp.
pub const START_K_READ_DEPTH: f64 = 3.0 * crate::assemble::AUTO_K_NODE_DEPTH;

/// The k an organelle's assembly starts at: the largest of `K_LADDER` when recruitment kept its
/// reads at `START_K_READ_DEPTH` or deeper (their median sketch depth times the share kept),
/// else None, the assembler's own.
fn start_k(recruitment: &Value) -> Option<usize> {
    let depth = recruitment["read_depth"].as_f64()?
        * recruitment["sampling_fraction"].as_f64().unwrap_or(1.0);
    (depth >= START_K_READ_DEPTH).then_some(K_LADDER[0])
}

/// Nuclear depth over the organelle's core depth in the whole library, from the recruitment
/// summary (its depth gate and core depth), for `assemble graph --nuclear-share`; none when recruitment
/// did not estimate separate depths. A nuclear exclusion threshold that reaches the
/// mitochondrial core would treat ordinary low-copy mitochondrial branches as NUMTs.
fn nuclear_share(recruitment: &Value) -> Option<f64> {
    let nuclear = recruitment["depth_gate"]["nuclear_peak_depth"].as_f64()?;
    let core = recruitment["core_depth"].as_f64()?;
    (nuclear > 0.0 && core > crate::assemble::NUMT_BRANCH_FOLD * nuclear).then(|| nuclear / core)
}

/// What `summary.json` says about the organelle's seed recruitment: its `recruit.json`
/// output without the file path, the depth gate, the core depth and its warnings.
fn recruitment_summary(report: &Value, index: usize, organelle: &str, gated: bool) -> Value {
    let mut out = report["outputs"][index]
        .as_object()
        .cloned()
        .unwrap_or_default();
    out.remove("output");
    for name in ["read_admission", "read_source_exclusions"] {
        if let Some(audit) = report.get(name) {
            let mut audit = audit.clone();
            if let Some(records) = audit["records"].as_array_mut() {
                records.retain(|record| record["target"] == organelle);
            }
            out.insert(name.into(), audit);
        }
    }
    out.insert("extend_gate".into(), report["extend_gate"].clone());
    out.insert("bootstrap".into(), report["bootstrap"].clone());
    out.insert("gated_by_default".into(), gated.into());
    out.insert("iterations_run".into(), report["iterations_run"].clone());
    out.insert("core_depth".into(), report["core_depth"][index].clone());
    out.insert("extension_deep_depth".into(), report["extension_deep_depth"][index].clone());
    // the partial reads recruitment set aside, for the open-end rescue (`tip_rescue`)
    out.insert("numt_pool".into(), report["numt_output"].clone());
    let gate = &report["depth_gate"];
    out.insert(
        "depth_gate".into(),
        if gate.is_null() {
            Value::Null
        } else {
            json!({
                "nuclear_peak_depth": gate["nuclear_peak_depth"],
                "organelle_min_depth": gate["organelle_min_depth"],
                "depth_fold": gate["depth_fold"],
                "nuclear_source": gate["nuclear_source"],
                "judged_peak_depth": gate["judged_peak_depth"],
                "nuclear_peak_shape_supported": gate["nuclear_peak_shape_supported"],
                "nuclear_depth_warning": gate["nuclear_depth_warning"],
                "peak_window_bases": gate["peak_window_bases"],
                "kmer_peak_depth": gate["kmer_peak_depth"],
                "source": gate["source"],
            })
        },
    );
    // warnings about this organelle, or about none in particular (the depth gate)
    let other = format!("{}:", other_organelle(organelle));
    let warnings: Vec<Value> = report["warnings"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|w| w.as_str().is_some_and(|w| !w.starts_with(&other)))
        .cloned()
        .collect();
    out.insert("warnings".into(), warnings.into());
    Value::Object(out)
}

/// Recruited bases under `min_recruited_bases` still assembled, as a partial result
/// (`below_minimum`): two animal mitogenomes' worth, enough for contigs. ld1 depth ladder, nuclear
/// tier 1x (2026-11-26): the Potentilla anserina mitochondrion (295 kb) recruited 11 reads, 78 kb,
/// and the run stopped with nothing; under the 100 kb land-plant floor the reads are too few for
/// the genome but not for its pieces, and contigs say where recruitment stopped.
const PARTIAL_MIN_RECRUITED_BASES: u64 = 30_000;

/// `require_enough`, failing soft: under `min` but at `PARTIAL_MIN_RECRUITED_BASES` or more the
/// reads are assembled and the result can only be partial (`result::organelle`); the note says
/// so in `summary.json` (`seed_database.below_minimum`). Under both floors, the error as before.
fn below_minimum(organelle: &str, reads: u64, bases: u64, source: &str, min: u64) -> Result<Option<Value>> {
    below_minimum_with_floor(organelle, reads, bases, source, min, PARTIAL_MIN_RECRUITED_BASES)
}

fn below_minimum_with_floor(
    organelle: &str, reads: u64, bases: u64, source: &str, min: u64, floor: u64,
) -> Result<Option<Value>> {
    match require_enough(organelle, reads, bases, source, min) {
        Ok(()) => Ok(None),
        // the refusal is for runs under both floors; this one is assembled, and says so
        Err(_) if bases >= floor.min(min) => {
            log(&format!(
                "{organelle}: {reads} reads ({bases} bp) recruited, under the {min} bp a genome \
                 needs: assembling them anyway, as a partial result"
            ));
            Ok(Some(json!({"recruited_bases": bases, "recruited_reads": reads, "min_bases": min,
                "note": format!("assembled from {reads} reads ({bases} bp) for the {organelle} from \
                    {source}, fewer than the {min} bp a whole genome needs: the result is partial \
                    (its contigs show where recruitment stopped); closer seeds (--seeds), seed-free \
                    discovery (--recruit discover) or deeper reads may recruit the rest")})))
        }
        Err(e) => Err(e),
    }
}

/// Stop before assembly when recruitment left too little to assemble anything.
fn require_enough(organelle: &str, reads: u64, bases: u64, source: &str, min: u64) -> Result<()> {
    if bases >= min {
        return Ok(());
    }
    bail!(
        "ovasm recruited {reads} reads ({bases} bp) for the {organelle} from {source}: too \
         little to assemble anything (fewer than {min} bp). The seeds are \
         probably too distant from this species; supply a closer reference seed (--seeds), use \
         seed-free discovery (--recruit discover), or give the target reads themselves \
         (--read-set target)."
    )
}

/// Concatenate FASTQ/FASTA files into `dest` as FASTQ, each read once (by its name: the
/// header up to the first blank); returns reads and bases written. Read by read: only the
/// names are held.
fn pool_fastq(sources: &[PathBuf], dest: &Path) -> Result<(u64, u64)> {
    if let Some(parent) = dest.parent() {
        fs::create_dir_all(parent)?;
    }
    let mut seen: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut w = BufWriter::with_capacity(
        1 << 20,
        fs::File::create(dest).with_context(|| format!("cannot write {}", dest.display()))?,
    );
    let (mut reads, mut bases) = (0u64, 0u64);
    for source in sources {
        let size = fs::metadata(source)
            .with_context(|| format!("cannot read {}", source.display()))?
            .len();
        if size == 0 {
            continue; // nothing recruited: an empty file, which the parser rejects
        }
        let mut parser = needletail::parse_fastx_file(source)
            .with_context(|| format!("cannot read {}", source.display()))?;
        while let Some(record) = parser.next() {
            let record =
                record.with_context(|| format!("malformed record in {}", source.display()))?;
            let id = record.id();
            let name = id
                .split(|b| b.is_ascii_whitespace())
                .next()
                .unwrap_or(id)
                .to_vec();
            if !seen.insert(name) {
                continue;
            }
            let seq = record.seq();
            replicate::write_fastq_record(&mut w, id, &seq, record.qual())?;
            reads += 1;
            bases += seq.len() as u64;
        }
    }
    w.flush()?;
    Ok((reads, bases))
}

/// Depth clusters of the reads, each called by its conserved organelle proteins.
fn called_clusters(cfg: &RunConfig) -> Result<Vec<Value>> {
    log("finding organelle reads by depth, without seeds");
    let dir = cfg.out.join("discover");
    Argv::new("find discover")
        .opt("--out", &dir)
        .opt("--salt", cfg.salt.to_string())
        .each("--reads", &cfg.reads)
        .run()?;
    let discovery = read_json(&dir.join("discover.json"))?;
    let clusters = discovery["clusters"]
        .as_array()
        .cloned()
        .unwrap_or_default();
    if clusters.is_empty() {
        return Ok(Vec::new());
    }
    let outputs: Vec<PathBuf> = clusters
        .iter()
        .map(|c| c["output"].as_str().map(PathBuf::from))
        .collect::<Option<_>>()
        .context("discover.json: a cluster has no output")?;
    log("telling the depth clusters apart by their conserved organelle proteins");
    Argv::new("find classify")
        .opt("--out-json", dir.join("identify.json"))
        .each("--reads", &outputs)
        .run()?;
    let identification = read_json(&dir.join("identify.json"))?;
    let sets = identification["sets"]
        .as_array()
        .context("identify.json has no sets")?;
    if sets.len() != clusters.len() {
        bail!("panel called {} of {} clusters", sets.len(), clusters.len());
    }
    Ok(clusters
        .iter()
        .zip(sets)
        .map(|(c, s)| {
            json!({
                "name": c["name"],
                "reads": c["kept_reads"],
                "bases": s["bases"],
                "estimated_depth": c["estimated_depth"],
                "call": s["call"],
                "output": c["output"],
            })
        })
        .collect())
}

/// The clusters without their file paths, for the summary.
fn cluster_summary(called: &[Value]) -> Value {
    Value::Array(
        called
            .iter()
            .map(|c| {
                let mut m = c.as_object().cloned().unwrap_or_default();
                m.remove("output");
                Value::Object(m)
            })
            .collect(),
    )
}

fn chosen_outputs(called: &[Value], organelle: &str) -> Vec<PathBuf> {
    called
        .iter()
        .filter(|c| c["call"] == organelle)
        .filter_map(|c| c["output"].as_str().map(PathBuf::from))
        .collect()
}

fn other_organelle(organelle: &str) -> &'static str {
    if organelle == "mitochondrion" {
        "plastid"
    } else {
        "mitochondrion"
    }
}

/// Most passes of the gated HiFi recruitment. A read joins a target only when its bait covers
/// 80% of the read, so a pass extends the bait by at most a fifth of a read length past its edges
/// (about a tenth, with extension's k-mer floor), and a large mitochondrion grows linearly: Carex
/// echinata's (1.33 Mb, whole-library PMAT2 and HiMT) stood at 830 kb after 20 passes, 27 kb a
/// pass, still growing. A target stops as soon as it stops growing.
pub const GATED_RECRUIT_PASSES: usize = 60;

/// Recruit the reads of every requested organelle from whole-genome reads: one `find recruit` pass
/// for all seeded organelles and one `find discover` + `find classify` for all, whichever are asked for.
/// Per organelle, the reads or why there are none.
/// Preserve prior routing without a finalized plastid competitor or with an explicit read manifest.
fn post_plastid_addback(cfg: &RunConfig) -> bool {
    cfg.read_type == ReadType::Hifi
        && matches!(cfg.organelle, OrganelleChoice::Both)
        && matches!(cfg.read_set, ReadSet::WholeGenome)
        && cfg.recruit != RecruitBy::Discover
        && cfg.seeds.contains_key("plastid")
        && cfg.seeds.contains_key("mitochondrion")
        && cfg.read_admission_manifest.is_none()
        && cfg.read_source_exclusions.is_none()
        && !cfg.ovseed_protein.ovseed_compete_kingdoms
}

struct UndownsampledPools(Vec<PathBuf>);

impl Drop for UndownsampledPools {
    fn drop(&mut self) {
        for path in &self.0 {
            if let Err(e) = fs::remove_file(path) {
                if e.kind() != std::io::ErrorKind::NotFound {
                    log(&format!("could not clean {}: {e}", path.display()));
                }
            }
        }
    }
}

struct FinishedPlastid<'a> {
    words: crate::graph_end_addback::Words,
    molecule_words: crate::graph_end_addback::Words,
    molecules_path: PathBuf,
    bait: crate::graph_end_addback::Words,
    calibration: crate::graph_end_addback::Words,
    plastid_pool: PathBuf,
    pools: &'a [PathBuf],
}

fn plastid_graph_words(path: &Path) -> Result<crate::graph_end_addback::Words> {
    let g = parse_gfa(path)?;
    let depths = parse_gfa_dp_tags(&fs::read_to_string(path)?);
    let mut measured: Vec<_> = g.names.iter().zip(&g.seqs).filter_map(|(name, seq)| {
        depths.get(name).copied().filter(|&d| d > 0.0).map(|d| (d, seq.len()))
    }).collect();
    measured.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let half = measured.iter().map(|(_, len)| len).sum::<usize>() / 2;
    let mut bases = 0;
    let typical = measured.into_iter().find_map(|(d, len)| {
        bases += len;
        (bases > half).then_some(d)
    });
    // Unknown depths are not evidence of a shallow off-target branch.
    let unitigs = g.names.into_iter().zip(g.seqs).filter(|(name, _)| {
        typical.zip(depths.get(name)).map_or(true, |(d, node)| *node >= 0.5 * d)
    }).collect::<Vec<_>>();
    Ok(crate::graph_end_addback::plastid_words(&unitigs))
}

fn resolve_max_read_methylation(cfg: &RunConfig, log_auto: bool) -> Option<f64> {
    cfg.max_read_methylation.or_else(|| {
        if !cfg.methylation {
            return None;
        }
        crate::methylation::auto_ingest_max_cg_methylation(&cfg.reads, cfg.seed_lineage).map(
            |(cutoff, regime)| {
                if log_auto {
                    log(&format!(
                        "methylation pre-recruitment filter: regime={regime}, auto max-read-methylation={cutoff:.2}"
                    ));
                }
                cutoff
            },
        )
    })
}

const SMALL_MITO_PARTIAL_BASES: u64 = 12_000;
const SMALL_MITO_RESCUE_MAX_BASES: u64 = 8_000_000;

fn recover_small_mitochondrion(
    cfg: &RunConfig,
    recruit_dir: &Path,
    gate: Option<&crate::seedfree::DepthGate>,
    max_methylation: Option<f64>,
) -> Result<Option<(PathBuf, Value)>> {
    let dir = recruit_dir.join("mitochondrial-rescue");
    fs::create_dir_all(&dir)?;
    let pack = dir.join(crate::seed_detect_cli::auto_lineage::V5_NAME);
    fs::write(&pack, crate::seed_detect_cli::auto_lineage::V5)?;
    let baits = crate::ovseed_recruit::prepare(
        &pack, &cfg.reads, &["mitochondrion"], &dir.join("markers"), crate::Preset::Hifi,
        cfg.seed_lineage, Default::default(),
    )?;
    fs::remove_file(pack)?;
    let target = "mitochondrion";
    let Some(seeds) = cfg.seeds.get(target) else { return Ok(None) };
    let cap = cfg.recruit_max_bases.unwrap_or(u64::MAX).min(SMALL_MITO_RESCUE_MAX_BASES);
    let mut argv = Argv::new("find recruit")
        .opt("--preset", "hifi")
        .opt("--salt", cfg.salt.to_string())
        .opt("--min-cover", "0.45")
        .opt("--extend-min-count", "2")
        .opt("--iterations", "3")
        .opt("--max-bases", cap.to_string())
        .each("--reads", &cfg.reads);
    if let Some(methylation) = max_methylation {
        argv = argv.opt("--max-read-methylation", methylation.to_string());
    }
    for p in seeds {
        let mut spec = OsString::from("mitochondrion=");
        spec.push(p);
        argv = argv.opt("--seed", spec);
    }
    let run = Argv(argv.0.clone()).opt("--out", &dir);
    crate::run_recruit_with_gate(&run.0, gate.cloned(), false, None, &baits, true)?;
    let report = read_json(&dir.join("recruit.json"))?;
    if report["outputs"][0]["recruited_bases"].as_u64().unwrap_or(u64::MAX) <= SMALL_MITO_RESCUE_MAX_BASES {
        return Ok(Some((dir, report)));
    }
    log("mitochondrion: rejecting excessive rescue recruitment and retrying with local marker sequence");
    let Some(bait) = baits.first() else { return Ok(None) };
    let local_dir = dir.join("local-loci");
    if max_methylation.is_none() {
        if let Some(report) = crate::ovseed_recruit::bridge_walk_local_mitochondrion(
            &bait.path,
            &dir.join("markers/bait-sources.jsonl"),
            &cfg.reads,
            &local_dir,
            cap,
        )? {
            let kept = report["outputs"][0]["kept_bases"].as_u64().unwrap_or(0);
            if kept >= SMALL_MITO_PARTIAL_BASES {
                log(&format!(
                    "mitochondrion: local overlap walk recovered {} segments ({} bp)",
                    report["outputs"][0]["kept_reads"].as_u64().unwrap_or(0),
                    kept,
                ));
                return Ok(Some((local_dir, report)));
            }
        }
    }
    let clipped = dir.join("markers/local-loci.fasta");
    if !crate::ovseed_recruit::write_locus_bait(&bait.path, &dir.join("markers/bait-sources.jsonl"), &clipped)? {
        return Ok(None);
    }
    let fallback_dir = dir.join("local-loci-fallback");
    let mut spec = OsString::from("mitochondrion=");
    spec.push(&clipped);
    let run = argv.opt("--out", &fallback_dir).opt("--seed", spec);
    crate::run_recruit_with_gate(&run.0, gate.cloned(), false, None, &[], true)?;
    let report = read_json(&fallback_dir.join("recruit.json"))?;
    Ok((report["outputs"][0]["recruited_bases"].as_u64().unwrap_or(u64::MAX) <= SMALL_MITO_RESCUE_MAX_BASES)
        .then_some((fallback_dir, report)))
}

fn recruit_all(
    cfg: &RunConfig,
    organelles: &[&'static str],
    files: &mut BTreeMap<String, String>,
    shared_gate: &mut Option<std::sync::Arc<crate::seedfree::DepthGate>>,
    plastid_bait: &mut crate::graph_end_addback::Words,
) -> Result<BTreeMap<&'static str, Result<Recruited>>> {
    let mut recruit_dir = cfg.out.join("recruit");
    let by_seeds = cfg.recruit != RecruitBy::Discover;
    let by_depth = cfg.recruit != RecruitBy::Seeds;
    let mut report = None;
    let mut sparse_mitochondrial_rescue = false;
    if by_seeds {
        let names: Vec<&String> = cfg.seeds.keys().collect();
        log(&format!(
            "recruiting {} reads with seeds for {:?}",
            organelles.join(" and "),
            names
        ));
        let mut argv = Argv::new("find recruit")
            .opt("--out", &recruit_dir)
            .args_if(cfg.high_error, &["--high-error"])
            .opt(
                "--preset",
                match cfg.read_type {
                    ReadType::Hifi => "hifi",
                    ReadType::Sr => "sr",
                },
            )
            .opt("--salt", cfg.salt.to_string())
            .each("--reads", &cfg.reads);
        if let Some(path) = &cfg.read_admission_manifest {
            argv = argv.opt("--read-admission-manifest", path);
        }
        if let Some(path) = &cfg.read_source_exclusions {
            argv = argv.opt("--read-source-exclusions", path);
        }
        for (name, paths) in &cfg.seeds {
            for p in paths {
                let mut spec = OsString::from(format!("{name}="));
                spec.push(p);
                argv = argv.opt("--seed", spec);
            }
        }
        let initial_baits = if let Some(pack) = &cfg.ovseed {
            let directory = cfg.out.join("ovseed-first-round");
            let targets: Vec<_> = organelles
                .iter()
                .copied()
                .filter(|target| cfg.seeds.contains_key(*target))
                .collect();
            let preset = match cfg.read_type {
                ReadType::Hifi => crate::Preset::Hifi,
                ReadType::Sr => crate::Preset::Sr,
            };
            log("preparing .ovseed whole-read bait for the first recruitment pass");
            let baits = crate::ovseed_recruit::prepare(
                pack,
                &cfg.reads,
                &targets,
                &directory,
                preset,
                cfg.seed_lineage,
                cfg.ovseed_protein,
            )?;
            files.insert(
                "ovseed_first_round".into(),
                path_str(&directory.join("report.json")),
            );
            if cfg.ovseed_protein.ovseed_compete_kingdoms {
                let exclusions = directory.join(crate::seed_detect_cli::first_round::GUARD_EXCLUSIONS);
                if exclusions.is_file() {
                    argv = argv.opt("--read-source-exclusions", &exclusions);
                    files.insert("ovseed_guard_exclusions".into(), path_str(&exclusions));
                }
                files.insert("ovseed_guard_report".into(), path_str(&directory.join("guard-report.json")));
            }
            baits
        } else {
            Vec::new()
        };
        let prebuilt_replay = cfg
            .shared_replay
            .as_ref()
            .and_then(|m| m.lock().ok().and_then(|mut g| g.take()));
        let cache = if prebuilt_replay.is_some() {
            None
        } else {
            match &cfg.recruit_cache {
                Some(dir) => Some(dir.clone()),
                None if cfg.auto_recruit_cache => {
                    default_recruit_cache(
                        &cfg.reads,
                        cfg.read_type,
                        &cfg.out,
                        &recruit_dir,
                        AutomaticReplay::OnDemand,
                    )?
                }
                None => None,
            }
        };
        if let Some(dir) = &cache {
            argv = argv.opt("--recruit-cache", dir);
        }
        // A multi-species marker database's summed length is not a sample genome size, so the
        // depth is only capped by it when the caller says the seed is one (--recruit-depth).
        if let Some(d) = cfg.recruit_depth {
            argv = argv.opt("--target-depth", d.to_string());
        }
        let effective_max_meth = resolve_max_read_methylation(cfg, true);
        if let Some(m) = effective_max_meth {
            argv = argv.opt("--max-read-methylation", m.to_string());
        }
        // HiFi reads carry whole-read depth profiles: the gate keeps extension in the
        // organelle, and the read depth caps what goes on to assembly without a genome size
        // (Carex echinata, ungated: 686,022 "plastid" reads, 8.5 Gb, nine tenths nuclear, and
        // 309 GB of memory in assembly until earlyoom ended it).
        if cfg.read_type == ReadType::Hifi {
            if cfg.gated_recruit {
                argv = argv.arg("--extend-gate").arg("--bootstrap").arg("--auto-shallow-edge-support");
                if let Some(f) = cfg.recruit_gate_fold {
                    argv = argv.opt("--gate-fold", f.to_string());
                }
                if let Some(d) = cfg.recruit_nuclear_depth {
                    argv = argv.opt("--nuclear-depth", d.to_string());
                }
                if let Some(g) = cfg.recruit_genome_size {
                    argv = argv.opt("--genome-size", g.to_string());
                }
            }
            if cfg.placeholder_recruit_qualities
                && cfg.read_admission_manifest.is_none()
                && cfg.read_source_exclusions.is_none()
                && !cfg.ovseed_protein.ovseed_compete_kingdoms
                && effective_max_meth.is_none()
                && !cfg.reads.iter().any(|p| crate::methylation::is_bam_path(p))
            {
                argv = argv.arg("--no-restore-qualities");
            }
            if let Some(d) = cfg.recruit_max_depth {
                argv = argv.opt("--max-read-depth", d.to_string());
            }
            if let Some(b) = cfg.recruit_max_bases {
                argv = argv.opt("--max-bases", b.to_string());
            }
        }
        // Short reads: the k-mer gate keeps extension out of the nucleus (WL354's mitochondrion
        // went from 0.72 M to 54 M reads ungated), the base cap bounds assembly, and mates stay
        // together for the read-pair closure.
        if cfg.read_type == ReadType::Sr {
            argv = argv.arg("--kmer-gate").arg("--mates-together");
            if let Some(d) = cfg.recruit_max_depth {
                argv = argv.opt("--max-read-depth", d.to_string());
            }
            if let Some(b) = cfg.recruit_max_bases {
                argv = argv.opt("--max-bases", b.to_string());
            }
        }
        let gated = cfg.read_type == ReadType::Hifi && cfg.gated_recruit;
        if let Some(n) = cfg
            .recruit_iterations
            .or(gated.then_some(GATED_RECRUIT_PASSES))
        {
            argv = argv.opt("--iterations", n.to_string());
        }
        let evidence = crate::run_recruit_with_gate(
            &argv.0, shared_gate.as_deref().cloned(), post_plastid_addback(cfg), prebuilt_replay, &initial_baits,
            shared_gate.as_deref().is_some_and(|g| g.report.plant_mitochondrial_band.is_some()),
        )?;
        if shared_gate.is_none() {
            *shared_gate = evidence.gate.map(std::sync::Arc::new);
        }
        *plastid_bait = evidence.plastid_bait;
        files.insert(
            "recruitment".into(),
            path_str(&recruit_dir.join("recruit.json")),
        );
        let mut recruitment = read_json(&recruit_dir.join("recruit.json"))?;
        if cfg.recover_small_mitochondrion
            && !by_depth
            && organelles == ["mitochondrion"]
            && recruitment["outputs"].as_array().is_some_and(|out| out.len() == 1)
            && recruitment["outputs"][0]["kept_bases"].as_u64().unwrap_or(0)
                < min_recruited_bases(cfg.seed_lineage)
        {
            log("mitochondrion: ordinary recruitment fell short, trying distant markers and a bounded shorter-overlap recruitment");
            if let Some((dir, rescue)) = recover_small_mitochondrion(
                cfg, &recruit_dir, shared_gate.as_deref(), effective_max_meth,
            )? {
                let original = &recruitment["outputs"][0];
                let candidate = &rescue["outputs"][0];
                if candidate["kept_bases"].as_u64() > original["kept_bases"].as_u64() {
                    files.insert("initial_recruitment".into(), path_str(&recruit_dir.join("recruit.json")));
                    files.insert("recruitment".into(), path_str(&dir.join("recruit.json")));
                    recruit_dir = dir;
                    recruitment = rescue;
                    sparse_mitochondrial_rescue = true;
                }
            }
        }
        for w in recruitment["warnings"].as_array().into_iter().flatten() {
            log(&format!("recruitment warning: {}", w.as_str().unwrap_or_default()));
        }
        report = Some(recruitment);
    }
    let called = if by_depth {
        let called = called_clusters(cfg)?;
        files.insert(
            "discovery".into(),
            path_str(&cfg.out.join("discover/discover.json")),
        );
        if !called.is_empty() {
            files.insert(
                "identification".into(),
                path_str(&cfg.out.join("discover/identify.json")),
            );
        }
        Some(called)
    } else {
        None
    };

    let mut out = BTreeMap::new();
    for &organelle in organelles {
        let one = || -> Result<Recruited> {
            let mut seed_info = Map::new();
            let mut source = String::from("discovery");
            let mut seeded: Option<(PathBuf, u64, u64)> = None;
            let mut recruitment = Value::Null;
            if let Some(report) = &report {
                let seed_files = |o: &str| -> Vec<String> {
                    cfg.seeds
                        .get(o)
                        .map(|v| v.iter().map(|p| file_name(p)).collect())
                        .unwrap_or_default()
                };
                let own = seed_files(organelle);
                source = own.join(", ");
                let seed_source = |o: &str| {
                    if cfg.seed_source_audits.contains_key(o) {
                        "audited_source_view"
                    } else if cfg.builtin_seeds.contains(o) {
                        "builtin"
                    } else {
                        "custom"
                    }
                };
                seed_info.insert("source".into(), seed_source(organelle).into());
                if let Some(audit) = cfg.seed_source_audits.get(organelle) {
                    seed_info.insert("seed_source_audit".into(), json!(audit));
                }
                if cfg.builtin_seeds.contains(organelle) {
                    seed_info.insert("version".into(), cfg.seed_lineage.version().into());
                    seed_info.insert("lineage".into(), cfg.seed_lineage.name().into());
                }
                seed_info.insert("file".into(), own.first().cloned().into());
                seed_info.insert("files".into(), own.into());
                // The other organelle is seeded too, so that its reads are claimed by their own
                // target. Seeded alone, mitochondrial seeds (whole genomes holding
                // plastid-derived MTPT stretches) extended into the plastid genome, whose reads
                // are 10-30x deeper: the Ajuga and Alisma "mitochondria" of the frozen holdout
                // were their plastid genomes.
                let other = other_organelle(organelle);
                seed_info.insert(
                    "competing_seed".into(),
                    if cfg.seeds.contains_key(other) {
                        let mut competitor = json!({
                            "organelle": other,
                            "source": seed_source(other),
                            "files": seed_files(other),
                        });
                        if let Some(audit) = cfg.seed_source_audits.get(other) {
                            competitor["seed_source_audit"] = json!(audit);
                        }
                        competitor
                    } else {
                        Value::Null
                    },
                );
                let index = report["targets"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .position(|t| t["name"] == organelle)
                    .with_context(|| format!("recruit.json has no target {organelle}"))?;
                let o = &report["outputs"][index];
                seeded = Some((
                    recruit_dir.join(format!("{organelle}.fastq")),
                    o["kept_reads"].as_u64().unwrap_or(0),
                    o["kept_bases"].as_u64().unwrap_or(0),
                ));
                recruitment = recruitment_summary(
                    report,
                    index,
                    organelle,
                    cfg.gated_recruit && cfg.read_type == ReadType::Hifi,
                );
            } else {
                seed_info.insert("source".into(), "discover".into());
            }
            let (reads, n_reads, n_bases) = match (&seeded, &called) {
                (Some(s), None) => s.clone(),
                // no seeds at all: organelle reads stand out by depth, and conserved proteins
                // say which depth cluster is which organelle (works far from any reference)
                (None, Some(called)) => {
                    seed_info.insert("clusters".into(), cluster_summary(called));
                    let chosen = chosen_outputs(called, organelle);
                    if chosen.is_empty() {
                        let calls: Vec<String> = called
                            .iter()
                            .map(|c| format!("{}: {}", c["name"], c["call"]))
                            .collect();
                        bail!(
                            "ovasm found no depth cluster whose reads encode the conserved \
                             {organelle} proteins (clusters: [{}]); the organelle may be too \
                             shallow to stand out from the nuclear genome, or its reads may \
                             share a depth cluster with the other organelle's; try seeds or \
                             give the target reads",
                            calls.join(", ")
                        );
                    }
                    let pooled = recruit_dir.join(format!("{organelle}.fastq"));
                    let (n, b) = pool_fastq(&chosen, &pooled)?;
                    log(&format!(
                        "{} cluster(s) hold the {organelle}: {n} reads",
                        chosen.len()
                    ));
                    (pooled, n, b)
                }
                // Seeds give a clean core where a relative is in the database; discovery
                // reaches what seeds cannot (v3 holdout, Luzula plastid: seeds took 6,225 reads
                // and missed a 57 kb stretch the library holds at 400x; its cluster has them
                // all). A cluster called "mixed" holds both organelles' reads and is left to
                // the seeds.
                (Some((seed_reads, seed_n, _)), Some(called)) => {
                    let chosen = chosen_outputs(called, organelle);
                    let union = recruit_dir.join(format!("{organelle}.union.fastq"));
                    let mut sources = vec![seed_reads.clone()];
                    sources.extend(chosen.iter().cloned());
                    let (n, b) = pool_fastq(&sources, &union)?;
                    log(&format!(
                        "seeds {seed_n} reads + {} discovered cluster(s) -> {n} reads for the \
                         {organelle}",
                        chosen.len()
                    ));
                    seed_info.insert(
                        "discovery".into(),
                        json!({
                            "clusters": cluster_summary(called),
                            "seed_reads": seed_n,
                            "union_reads": n,
                        }),
                    );
                    (union, n, b)
                }
                (None, None) => unreachable!("recruitment uses seeds, discovery or both"),
            };
            let min = min_recruited_bases(cfg.seed_lineage);
            let note = if sparse_mitochondrial_rescue && n_reads >= 2 {
                below_minimum_with_floor(organelle, n_reads, n_bases, &source, min, SMALL_MITO_PARTIAL_BASES)?
            } else {
                below_minimum(organelle, n_reads, n_bases, &source, min)?
            };
            if let Some(note) = note {
                seed_info.insert("below_minimum".into(), note);
            }
            Ok(Recruited {
                reads: vec![reads],
                kept: Some((n_reads, n_bases)),
                seed_info: Value::Object(seed_info),
                discovered: called.is_some(),
                recruitment,
            })
        };
        out.insert(organelle, one());
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------------
// replicates
// ---------------------------------------------------------------------------------------------

/// The depth replicates are drawn at, or why there can be none.
///
/// `depth` is the full depth (read bases over the graph's length). Without a request,
/// replicates take half of it, at most `REPLICATE_DEPTH_CAP`, and need `REPLICATE_MIN_DEPTH`;
/// a requested depth is taken as given. Either way a replicate may hold at most
/// `REPLICATE_MAX_FRACTION` of the reads.
pub fn replicate_depth(depth: f64, requested: Option<f64>) -> Result<f64, String> {
    if !(depth.is_finite() && depth > 0.0) {
        return Err("the full-depth graph is empty, so there is no depth to draw from".into());
    }
    let half = depth * REPLICATE_MAX_FRACTION;
    match requested {
        Some(d) if d > half => Err(format!(
            "replicates at {d:.0}x would each hold more than half of the reads ({depth:.0}x in \
             all), too alike to count as independent"
        )),
        Some(d) => Ok(d),
        None if half < REPLICATE_MIN_DEPTH => Err(format!(
            "depth {depth:.0}x is too low: replicates take half of the reads and need \
             {REPLICATE_MIN_DEPTH:.0}x each (a full depth of {:.0}x)",
            REPLICATE_MIN_DEPTH / REPLICATE_MAX_FRACTION
        )),
        None => Ok(half.min(REPLICATE_DEPTH_CAP)),
    }
}

struct ReplicateGraph {
    info: Value,
    set: BTreeSet<u64>,
    kmers: FxHashSet<u64>,
    /// signature -> (from, to, reads) of the replicate's branching links
    junctions: BTreeMap<u64, (String, String, u64, Vec<u8>)>,
}

fn fell_back(reason: String) -> Value {
    log(&format!("standard mode fell back to fast: {reason}"));
    json!({"status": "fell_back_to_fast", "reason": reason})
}

fn link_reads(evidence: &Value, index: usize) -> u64 {
    evidence["links"][index]["reads"].as_u64().unwrap_or(0)
}

/// Downsampled replicates of `reads` against the representative graph in `dir`; the
/// `replicates` entry of the summary.
fn run_replicates(
    cfg: &RunConfig,
    reads: &[PathBuf],
    dir: &Path,
    assembly: &Value,
    start_k: Option<usize>,
    // the graph the representative molecules and `evidence.json` belong to (the kept
    // components of `assembly.gfa` with the component filter), and the filter itself
    reference_graph: &Path,
    filter: Option<&ComponentFilter>,
) -> Result<Value> {
    if cfg.read_type != ReadType::Hifi {
        return Ok(fell_back(
            "replicates are set up for HiFi reads only (the depth rule is not calibrated for \
             short reads)"
                .into(),
        ));
    }
    if !assembly["corrected_reads"].is_null() {
        return Ok(fell_back(
            "depth is so low that the reads were self-corrected for the full-depth assembly; \
             nothing is left to thin"
                .into(),
        ));
    }
    let bases = assembly["bases"].as_f64().unwrap_or(0.0);
    let length = assembly["total_length"].as_f64().unwrap_or(0.0);
    let depth = if length > 0.0 { bases / length } else { 0.0 };
    let target = match replicate_depth(depth, cfg.replicate_depth) {
        Ok(d) => d,
        Err(reason) => return Ok(fell_back(reason)),
    };
    let fraction = target / depth;
    let rdir = dir.join("replicates");
    if rdir.exists() {
        fs::remove_dir_all(&rdir)?;
    }
    let reference = parse_gfa(reference_graph)?;
    let ref_links = replicate::links(&reference);
    let ref_set = replicate::junction_set(&ref_links);
    let ref_kmers = replicate::spelled_kmers(&reference, &ref_links);
    let ref_evidence = read_json(&dir.join("evidence.json"))?;

    let max = cfg.max_replicates.clamp(1, replicate::MAX_REPLICATES);
    let mut done: Vec<ReplicateGraph> = Vec::new();
    // One k for every replicate. Normally the first replicate's automatic k; but when the
    // representative graph needed a smaller k than the automatic one (the k ladder), the
    // replicates start from that k, or half the reads could pick the k that left the gap again.
    let mut k: Option<usize> = start_k;
    let stop = loop {
        let sets: Vec<BTreeSet<u64>> = done.iter().map(|r| r.set.clone()).collect();
        if let Some(reason) = replicate::stop_reason(&sets, cfg.replicates, max) {
            break reason;
        }
        let i = done.len() + 1;
        let salt = cfg.salt.wrapping_add(i as u64);
        let t0 = Instant::now();
        let d = rdir.join(format!("r{i}"));
        fs::create_dir_all(&d)?;
        let sub = d.join("reads.fastq");
        let (n_reads, n_bases) = replicate::downsample(reads, fraction, salt, &sub)?;
        log(&format!(
            "replicate {i}: {n_reads} reads (~{target:.0}x, salt {salt})"
        ));
        let assembled = d.join("assembly.gfa");
        let sub_reads = std::slice::from_ref(&sub);
        let mut asm = Argv::new("assemble graph")
            .opt("--out", &assembled)
            .opt("--out-json", d.join("assembly.json"))
            .each("--reads", sub_reads);
        if let Some(context) = &cfg.read_context {
            asm = asm.opt("--read-context", context);
        }
        // the same k in every replicate, so that their junction sets differ by what the reads
        // say and not by which repeats k spans
        if let Some(k) = k {
            asm = asm.opt("--k", k.to_string());
        }
        if cfg.high_error {
            asm = asm.arg("--high-error");
        }
        asm.run()?;
        let rep_assembly = read_json(&d.join("assembly.json"))?;
        if !rep_assembly["corrected_reads"].is_null() {
            fs::remove_file(&sub)?;
            return Ok(fell_back(format!(
                "replicates at {target:.0}x are too shallow for any k of the ladder without \
                 self-correcting the reads"
            )));
        }
        let rep_k = rep_assembly["k"]
            .as_u64()
            .context("assembly.json has no k")? as usize;
        k = Some(rep_k);
        // the same graph as the representative one: reads found by depth lose the components
        // that are not the target before their junctions are compared
        let graph = match filter {
            Some(f) => {
                let kept = d.join("assembly.filtered.gfa");
                let paired = (cfg.read_type == ReadType::Sr && f.short_guard.is_some()).then_some(sub_reads);
                f.keep_target(&assembled, &kept, &d.join("components.json"), None, paired)?;
                kept
            }
            None => assembled,
        };
        evidence_argv(&graph, sub_reads, &d.join("evidence.json"), cfg.read_type).run()?;
        // the subsample is the reads whose name hashes under the fraction with this salt: it
        // can be drawn again, so it is not kept
        fs::remove_file(&sub)?;
        let g = parse_gfa(&graph)?;
        let links = replicate::links(&g);
        let evidence = read_json(&d.join("evidence.json"))?;
        let set = replicate::junction_set(&links);
        let mut junctions = BTreeMap::new();
        for j in links.iter().filter(|j| j.branching) {
            junctions.entry(j.signature).or_insert((
                g.label(j.from),
                g.label(j.to),
                link_reads(&evidence, j.index),
                j.span.clone(),
            ));
        }
        let previous = done.last().map(|p: &ReplicateGraph| {
            json!({
                "gained": set.difference(&p.set).count(),
                "lost": p.set.difference(&set).count(),
            })
        });
        done.push(ReplicateGraph {
            info: json!({
                "replicate": i,
                "salt": salt,
                "reads": n_reads,
                "bases": n_bases,
                "k": rep_k,
                "unitigs": rep_assembly["unitigs"],
                "total_length": rep_assembly["total_length"],
                "links": links.len(),
                "junctions": set.len(),
                "links_supported": evidence["links_supported"],
                "junctions_of_representative": ref_set.intersection(&set).count(),
                "change_from_previous": previous,
                "graph": path_str(&graph),
                "evidence": path_str(&d.join("evidence.json")),
                "elapsed_seconds": t0.elapsed().as_secs_f64(),
            }),
            kmers: replicate::spelled_kmers(&g, &links),
            set,
            junctions,
        });
    };
    log(&format!("{} replicates: {stop}", done.len()));

    // every link of the representative graph against every replicate
    let n = done.len();
    let mut rows = Vec::new();
    let mut support: FxHashMap<(Oriented, Oriented), f64> = FxHashMap::default();
    let mut tsv = String::from(
        "from\tto\toverlap\tjunction\tsignature\treads\treplicates\tas_junction\treproduced\tsupport\n",
    );
    for j in &ref_links {
        let status: Vec<Reproduced> = done
            .iter()
            .map(|r| replicate::reproduced(j.signature, &j.span, &r.set, &r.kmers))
            .collect();
        let letters: String = status.iter().map(|s| s.letter()).collect();
        let as_junction = status
            .iter()
            .filter(|&&s| s == Reproduced::Junction)
            .count();
        let present = status.iter().filter(|s| s.present()).count();
        let share = present as f64 / n as f64;
        support.insert(canonical(j.from, j.to), share);
        let (from, to) = (reference.label(j.from), reference.label(j.to));
        let reads = link_reads(&ref_evidence, j.index);
        let sig = replicate::signature_hex(j.signature);
        writeln!(
            tsv,
            "{from}\t{to}\t{}\t{}\t{sig}\t{reads}\t{letters}\t{as_junction}\t{present}\t{share:.3}",
            j.overlap, j.branching
        )?;
        rows.push(json!({
            "from": from,
            "to": to,
            "overlap": j.overlap,
            "junction": j.branching,
            "signature": sig,
            "reads": reads,
            "replicates": letters,
            "as_junction": as_junction,
            "reproduced": present,
            "support": share,
        }));
    }
    fs::write(rdir.join("junctions.tsv"), tsv)?;

    // junctions only replicates hold
    let mut only: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
    for (i, r) in done.iter().enumerate() {
        for sig in r.set.difference(&ref_set) {
            only.entry(*sig).or_default().push(i + 1);
        }
    }
    let replicate_only: Vec<Value> = only
        .iter()
        .map(|(sig, seen)| {
            let (from, to, reads, span) = &done[seen[0] - 1].junctions[sig];
            json!({
                "signature": replicate::signature_hex(*sig),
                "replicates": seen,
                "share": seen.len() as f64 / n as f64,
                "example": {"replicate": seen[0], "from": from, "to": to, "reads": reads},
                // spelled by the representative graph without a branch there (a repeat its k
                // spans, a boundary a few bases away), or not in it at all
                "in_representative": match replicate::spelled(span, &ref_kmers) {
                    Some(true) => "contiguous",
                    Some(false) => "absent",
                    None => "not judged",
                },
            })
        })
        .collect();

    let junction_rows: Vec<&Value> = rows.iter().filter(|r| r["junction"] == true).collect();
    let fully = junction_rows
        .iter()
        .filter(|r| r["reproduced"] == json!(n))
        .count();
    let (tagged, untagged) = tag_unified_links(dir, &cfg.sample, &reference.names, &support, n)?;
    Ok(json!({
        "status": "done",
        "estimated_depth": depth,
        "replicate_depth": target,
        "sampling_fraction": fraction,
        "k": k,
        "salt": cfg.salt,
        "requested": cfg.replicates,
        "max": max,
        "run": n,
        "converged": stop.contains("unchanged"),
        "stop_reason": stop,
        "signature": {
            "flank": replicate::FLANK,
            "kmer": replicate::KMER,
            "hash": "FNV-1a 64 + splitmix64 finaliser over the lexicographically smaller of \
                     the junction span and its reverse complement",
        },
        "junctions_of_representative": junction_rows.len(),
        "junctions_reproduced_by_all": fully,
        "per_replicate": done.iter().map(|r| r.info.clone()).collect::<Vec<_>>(),
        "links": rows,
        "replicate_only_junctions": replicate_only,
        "table": path_str(&rdir.join("junctions.tsv")),
        "unified_links_tagged": tagged,
        "unified_links_untagged": untagged,
    }))
}

fn canonical(a: Oriented, b: Oriented) -> (Oriented, Oriented) {
    let rc = (flip(b), flip(a));
    if (a, b) <= rc {
        (a, b)
    } else {
        rc
    }
}

/// Add replicate support to the links of `organelle.gfa`: `rs:f` (share of replicates that
/// reproduce the link) and `rn:i` (replicates run). A unified link is tagged when both its
/// segments are whole assembly segments (`<sample>.<segment>`) joined by a link of the
/// assembly graph; links inside a segment that unification cut stay untagged. Returns the
/// numbers of links tagged and left.
fn tag_unified_links(
    dir: &Path,
    sample: &str,
    names: &[String],
    support: &FxHashMap<(Oriented, Oriented), f64>,
    replicates: usize,
) -> Result<(usize, usize)> {
    let path = dir.join("organelle.gfa");
    let text = fs::read_to_string(&path)?;
    let index: FxHashMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    let prefix = format!("{sample}.");
    let end = |name: &str, sign: &str| -> Option<Oriented> {
        Some((*index.get(name.strip_prefix(&prefix)?)?, sign == "+"))
    };
    let (mut tagged, mut untagged) = (0, 0);
    let mut out = String::with_capacity(text.len() + 1024);
    for line in text.lines() {
        out.push_str(line);
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "L" && f.len() >= 5 {
            let share = match (end(f[1], f[2]), end(f[3], f[4])) {
                (Some(a), Some(b)) => support.get(&canonical(a, b)),
                _ => None,
            };
            match share {
                Some(s) => {
                    write!(out, "\trs:f:{s:.3}\trn:i:{replicates}")?;
                    tagged += 1;
                }
                None => untagged += 1,
            }
        }
        out.push('\n');
    }
    fs::write(&path, out)?;
    Ok((tagged, untagged))
}

// ---------------------------------------------------------------------------------------------
// one organelle, and the run
// ---------------------------------------------------------------------------------------------

/// The headline numbers of `assessment.json` for `summary.json`.
fn assessment_summary(a: &Value) -> Value {
    let count = |v: &Value| v.as_array().map_or(0, Vec::len);
    json!({
        "single_copy_depth": a["depth"]["single_copy_depth"],
        "copy_number_agreement": a["copy_number"]["agreement"],
        "copy_number_disagreements": count(&a["copy_number"]["disagreements"]),
        "shallow_bases": a["shallow"]["bases"],
        "unwalked_bases": a["coverage_of_graph"]["unwalked_bases"],
        "junctions_used": a["junctions"]["used"],
        "junctions_without_reads": a["junctions"]["without_reads"],
        "junction_min_reads": a["junctions"]["min_reads"],
        "complexity": a["complexity"]["class"],
        "double_forks": a["complexity"]["double_forks"],
        "recombining_repeats": count(&a["complexity"]["recombining_repeats"]),
        "gene_calls": a["genes"]
            .as_array()
            .map(|g| g.iter().map(|m| m["call"].clone()).collect::<Vec<_>>()),
        "plastid_structure": a["plastid_structure"]["status"],
    })
}

/// Assemble one organelle's reads into `dir` and write its `summary.json`.

const AUTONOMOUS_CIRCLE_RESCUE_DIR: &str = "autonomous-circles";
const LOCAL_OPEN_CLOSE_DIR: &str = "open-circle-close";

/// Walk up to `max_rounds` (default 2) from open ends of `gfa_text` (`TIP_WINDOW = 5000` 31-mers)
/// across `pool_fq`, excluding k-mers present at organellar depth in `other_reads` and pruning
/// frontier k-mers exceeding `3.0 * d_mt`, writing newly chased reads to `out_fq`.
/// Result of bounded two-round open-end read chasing.
struct ChaseResult {
    reads: usize,
    bases: u64,
    aborted_repeat: bool,
}

/// Two-round bounded read chasing from the open ends of an extracted component GFA against
/// `pool_fq`, excluding high-frequency k-mers from `other_reads` and stopping once frontier depth
/// indicates a repeat explosion or caps (`MAX_CHASE_READS`, `max_bases`) are reached.
fn chase_open_ends_two_rounds(
    gfa_text: &str,
    pool_fq: &Path,
    other_reads: &[PathBuf],
    d_mt: f64,
    d_nuc: f64,
    max_rounds: usize,
    out_fq: &Path,
) -> Result<ChaseResult> {
    const MAX_CHASE_READS: usize = 300;
    let mut segs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut used_end: FxHashSet<(String, bool)> = FxHashSet::default();
    for line in gfa_text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f.first() {
            Some(&"S") if f.len() > 2 && f[2] != "*" => {
                segs.push((f[1].to_string(), f[2].as_bytes().to_vec()));
            }
            Some(&"L") if f.len() > 4 => {
                used_end.insert((f[1].to_string(), f[2] == "+"));
                used_end.insert((f[3].to_string(), f[4] != "+"));
            }
            _ => {}
        }
    }
    let mut graph_kmers: FxHashSet<u64> = FxHashSet::default();
    let mut frontier: FxHashSet<u64> = FxHashSet::default();
    let mut n_open = 0usize;
    for (name, seq) in &segs {
        for (_, km) in crate::kmer::CanonicalKmers::new(seq, 31) {
            graph_kmers.insert(km);
        }
        let w = 5_000usize.min(seq.len());
        if !used_end.contains(&(name.clone(), false)) {
            n_open += 1;
            for (_, km) in crate::kmer::CanonicalKmers::new(&seq[..w], 31) {
                frontier.insert(km);
            }
        }
        if !used_end.contains(&(name.clone(), true)) {
            n_open += 1;
            for (_, km) in crate::kmer::CanonicalKmers::new(&seq[seq.len() - w..], 31) {
                frontier.insert(km);
            }
        }
    }
    if n_open == 0 || frontier.is_empty() || !pool_fq.exists() || fs::metadata(pool_fq)?.len() == 0 {
        fs::File::create(out_fq)?;
        return Ok(ChaseResult {
            reads: 0,
            bases: 0,
            aborted_repeat: false,
        });
    }

    let mut other_counts: rustc_hash::FxHashMap<u64, u32> = rustc_hash::FxHashMap::default();
    for p in other_reads {
        if !p.exists() || fs::metadata(p)?.len() == 0 {
            continue;
        }
        if let Ok(mut rd) = needletail::parse_fastx_file(p) {
            while let Some(Ok(rec)) = rd.next() {
                for (_, km) in crate::kmer::CanonicalKmers::new(&rec.seq(), 31) {
                    *other_counts.entry(km).or_insert(0) += 1;
                }
            }
        }
    }
    let other_kmers: FxHashSet<u64> = other_counts
        .into_iter()
        .filter(|&(_, c)| c >= 5)
        .map(|(k, _)| k)
        .collect();
    frontier.retain(|km| !other_kmers.contains(km));
    if frontier.is_empty() {
        fs::File::create(out_fq)?;
        return Ok(ChaseResult {
            reads: 0,
            bases: 0,
            aborted_repeat: false,
        });
    }

    let min_shared = 400usize;
    let min_support = 3u32.max((1.3 * d_nuc).ceil() as u32);
    let max_round_count = ((3.0 * d_mt).ceil() as u32).max(min_support + 4);
    let max_bases = ((30_000.0 * d_mt.min(150.0)).round() as u64).clamp(1_000_000, 4_000_000);

    let mut taken_ids: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut taken_records: Vec<(Vec<u8>, Vec<u8>, Option<Vec<u8>>)> = Vec::new();
    let mut total_bases = 0u64;
    let mut aborted_repeat = false;

    for _round in 0..max_rounds {
        if frontier.is_empty() || aborted_repeat {
            break;
        }
        let mut round_new_counts: rustc_hash::FxHashMap<u64, u32> = rustc_hash::FxHashMap::default();
        let mut added_this_round = 0usize;
        let mut parser = needletail::parse_fastx_file(pool_fq)?;
        while let Some(rec) = parser.next() {
            if taken_records.len() >= MAX_CHASE_READS || total_bases >= max_bases {
                aborted_repeat = true;
                break;
            }
            let rec = rec?;
            let id = rec.id().to_vec();
            if taken_ids.contains(&id) {
                continue;
            }
            let seq = rec.seq();
            if seq.len() < 1_000 {
                continue;
            }
            let shared = crate::kmer::CanonicalKmers::new(&seq, 31)
                .filter(|(_, km)| frontier.contains(km))
                .count();
            if shared < min_shared {
                continue;
            }
            let seq_vec = seq.into_owned();
            let qual_vec = rec.qual().map(|q| q.to_vec());
            let mut seen_in_read: FxHashSet<u64> = FxHashSet::default();
            for (_, km) in crate::kmer::CanonicalKmers::new(&seq_vec, 31) {
                if !graph_kmers.contains(&km) && !frontier.contains(&km) && !other_kmers.contains(&km) {
                    if seen_in_read.insert(km) {
                        *round_new_counts.entry(km).or_insert(0) += 1;
                    }
                }
            }
            total_bases += seq_vec.len() as u64;
            taken_ids.insert(id.clone());
            taken_records.push((id, seq_vec, qual_vec));
            added_this_round += 1;
            if taken_records.len() >= MAX_CHASE_READS || total_bases >= max_bases {
                aborted_repeat = true;
                break;
            }
        }
        if added_this_round == 0 || aborted_repeat {
            break;
        }
        let next_frontier: FxHashSet<u64> = round_new_counts
            .into_iter()
            .filter(|&(_, c)| c >= min_support && c <= max_round_count)
            .map(|(k, _)| k)
            .collect();
        frontier.extend(next_frontier);
    }

    let mut w = BufWriter::with_capacity(1 << 20, fs::File::create(out_fq)?);
    for (id, seq, qual) in &taken_records {
        replicate::write_fastq_record(&mut w, id, seq, qual.as_deref())?;
    }
    w.flush()?;
    Ok(ChaseResult {
        reads: taken_records.len(),
        bases: total_bases,
        aborted_repeat,
    })
}

fn parse_fasta_records(path: &Path) -> Result<Vec<(String, Vec<u8>)>> {
    if !path.exists() {
        return Ok(Vec::new());
    }
    let text = fs::read_to_string(path)?;
    let mut mols: Vec<(String, Vec<u8>)> = Vec::new();
    let mut cur_h = None;
    let mut cur_s = Vec::new();
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            if let Some(h0) = cur_h.take() {
                mols.push((h0, std::mem::take(&mut cur_s)));
            }
            cur_h = Some(h.to_string());
        } else {
            cur_s.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if let Some(h0) = cur_h {
        mols.push((h0, cur_s));
    }
    Ok(mols)
}

fn gfa_components_and_ends(g: &crate::evidence::Graph) -> (Vec<[bool; 2]>, Vec<Vec<usize>>) {
    let n_segs = g.seqs.len();
    let mut has_out = vec![[false; 2]; n_segs];
    let mut adj = vec![Vec::new(); n_segs];
    for &(from, to) in &g.links {
        has_out[from.0][usize::from(from.1)] = true;
        has_out[to.0][usize::from(!to.1)] = true;
        adj[from.0].push(to.0);
        adj[to.0].push(from.0);
    }
    let mut comps = Vec::new();
    let mut vis = vec![false; n_segs];
    for s in 0..n_segs {
        if vis[s] {
            continue;
        }
        let mut comp = Vec::new();
        let mut stack = vec![s];
        vis[s] = true;
        while let Some(u) = stack.pop() {
            comp.push(u);
            for &v in &adj[u] {
                if !vis[v] {
                    vis[v] = true;
                    stack.push(v);
                }
            }
        }
        comps.push(comp);
    }
    (has_out, comps)
}

/// Parse `dp:f:<depth>` tags from GFA `S` lines keyed by segment name.
fn parse_gfa_dp_tags(gfa_text: &str) -> rustc_hash::FxHashMap<String, f64> {
    let mut out = rustc_hash::FxHashMap::default();
    for line in gfa_text.lines() {
        if !line.starts_with("S\t") {
            continue;
        }
        let mut fields = line.split('\t');
        let _ = fields.next();
        let Some(name) = fields.next() else {
            continue;
        };
        let _ = fields.next();
        for tag in fields {
            if let Some(val) = tag.strip_prefix("dp:f:") {
                if let Ok(d) = val.parse::<f64>() {
                    if d.is_finite() {
                        out.insert(name.to_string(), d);
                    }
                }
            }
        }
    }
    out
}

/// Length-weighted average GFA `dp:f:` depth across segments in `comp` that carry a depth tag.
fn component_gfa_depth(
    comp: &[usize],
    names: &[String],
    seqs: &[Vec<u8>],
    dp_map: &rustc_hash::FxHashMap<String, f64>,
) -> Option<f64> {
    let mut weighted = 0.0f64;
    let mut bp = 0usize;
    for &u in comp {
        if let Some(&d) = dp_map.get(&names[u]) {
            let w = seqs[u].len().max(1);
            weighted += d * w as f64;
            bp += w;
        }
    }
    (bp > 0).then(|| weighted / bp as f64)
}

fn closed_component_kmers31(gfa_path: &Path) -> Result<FxHashSet<u64>> {
    if !gfa_path.exists() {
        return Ok(FxHashSet::default());
    }
    let g = parse_gfa(gfa_path)?;
    let (has_out, comps) = gfa_components_and_ends(&g);
    let mut closed_kmers = FxHashSet::default();
    for comp in comps {
        if comp.iter().all(|&u| has_out[u][0] && has_out[u][1]) {
            for u in comp {
                for (_, km) in crate::kmer::CanonicalKmers::new(&g.seqs[u], 31) {
                    closed_kmers.insert(km);
                }
            }
        }
    }
    Ok(closed_kmers)
}

#[derive(serde::Deserialize)]
struct RescueLinkEvidence {
    from: String,
    to: String,
    reads: u64,
}

#[derive(serde::Deserialize)]
struct RescueGraphEvidence {
    links: Vec<RescueLinkEvidence>,
}

struct ReadBackedCycle {
    path: String,
    seq: Vec<u8>,
    min_link_reads: u64,
}

/// Recover simple cycles in the subgraph left by the mitochondrial depth band and original-read
/// link evidence. A competing path left after filtering makes the cycle unresolved.
fn read_backed_mito_cycles(
    graph: &crate::evidence::Graph,
    depths: &FxHashMap<String, f64>,
    link_evidence: RescueGraphEvidence,
    min_depth: f64,
    min_link_reads: u64,
) -> Vec<ReadBackedCycle> {
    use crate::evidence::{flip, revcomp, Oriented};

    let index = |(segment, forward): Oriented| 2 * segment + usize::from(forward);
    let label = |(segment, forward): Oriented| {
        format!("{}{}", graph.names[segment], if forward { '+' } else { '-' })
    };
    let supported: FxHashMap<(String, String), u64> = link_evidence.links.into_iter()
        .map(|edge| ((edge.from, edge.to), edge.reads)).collect();
    let depth_ok: Vec<_> = graph.names.iter()
        .map(|name| depths.get(name).is_some_and(|&d| d >= min_depth)).collect();
    let mut arcs = vec![Vec::new(); 2 * graph.names.len()];
    let mut incoming = vec![0usize; arcs.len()];
    for (&(from, to), &overlap) in graph.links.iter().zip(&graph.overlaps) {
        if !depth_ok[from.0] || !depth_ok[to.0]
            || overlap >= graph.seqs[from.0].len() || overlap >= graph.seqs[to.0].len()
        {
            continue;
        }
        let reads = supported.get(&(label(from), label(to)))
            .or_else(|| supported.get(&(label(flip(to)), label(flip(from)))))
            .copied().unwrap_or(0);
        if reads < min_link_reads {
            continue;
        }
        arcs[index(from)].push((to, overlap, reads));
        incoming[index(to)] += 1;
        if (from, to) != (flip(to), flip(from)) {
            arcs[index(flip(to))].push((flip(from), overlap, reads));
            incoming[index(flip(from))] += 1;
        }
    }
    let mut visited = vec![false; arcs.len()];
    let mut out = Vec::new();
    for segment in 0..graph.names.len() {
        let start = (segment, true);
        let mut current = start;
        let mut walk = Vec::new();
        let mut segments = FxHashSet::default();
        let mut length = 0usize;
        while !visited[index(current)] && incoming[index(current)] == 1 && arcs[index(current)].len() == 1 {
            let (next, overlap, reads) = arcs[index(current)][0];
            visited[index(current)] = true;
            visited[index(flip(current))] = true;
            if !segments.insert(current.0) {
                break;
            }
            length += graph.seqs[next.0].len() - overlap;
            walk.push((next, overlap, reads));
            current = next;
            if current == start || length > 500_000 {
                break;
            }
        }
        if current != start || walk.len() < 2 || !(5_000..=500_000).contains(&length) {
            continue;
        }
        let mut seq = Vec::with_capacity(length);
        for &((u, forward), overlap, _) in &walk {
            let bases = &graph.seqs[u];
            if forward {
                seq.extend_from_slice(&bases[overlap..]);
            } else {
                seq.extend_from_slice(&revcomp(bases)[overlap..]);
            }
        }
        let path = walk.iter().map(|&(node, _, _)| label(node)).collect::<Vec<_>>().join(",");
        let min_link_reads = walk.iter().map(|&(_, _, reads)| reads).min().unwrap_or(0);
        out.push(ReadBackedCycle { path, seq, min_link_reads });
    }
    out
}

struct OpenComponent {
    comp_id: usize,
    bp: u64,
    unitigs: usize,
    gfa_text: String,
    kmers: FxHashSet<u64>,
    seqs: Vec<Vec<u8>>,
    gfa_dp: Option<f64>,
}

fn extract_open_components_gfa(
    gfa_path: &Path,
    min_bp: u64,
    max_bp: u64,
) -> Result<Vec<OpenComponent>> {
    if !gfa_path.exists() {
        return Ok(Vec::new());
    }
    let gfa_raw = fs::read_to_string(gfa_path)?;
    let dp_map = parse_gfa_dp_tags(&gfa_raw);
    let g = parse_gfa(gfa_path)?;
    let (has_out, comps) = gfa_components_and_ends(&g);
    let mut out = Vec::new();
    for comp in comps {
        let closed = comp.iter().all(|&u| has_out[u][0] && has_out[u][1]);
        if closed {
            continue;
        }
        let bp: u64 = comp.iter().map(|&u| g.seqs[u].len() as u64).sum();
        if !(min_bp..=max_bp).contains(&bp) {
            continue;
        }
        let s = comp[0];
        let in_comp: FxHashSet<usize> = comp.iter().copied().collect();
        let mut sub_gfa = String::from("H\tVN:Z:1.0\n");
        let mut kmers = FxHashSet::default();
        let mut seqs = Vec::with_capacity(comp.len());
        for &u in &comp {
            sub_gfa.push_str(&format!(
                "S\t{}\t{}\n",
                g.names[u],
                String::from_utf8_lossy(&g.seqs[u])
            ));
            for (_, km) in crate::kmer::CanonicalKmers::new(&g.seqs[u], 31) {
                kmers.insert(km);
            }
            seqs.push(g.seqs[u].clone());
        }
        for &(from, to) in &g.links {
            if in_comp.contains(&from.0) && in_comp.contains(&to.0) {
                sub_gfa.push_str(&format!(
                    "L\t{}\t{}\t{}\t{}\t0M\n",
                    g.names[from.0],
                    if from.1 { '+' } else { '-' },
                    g.names[to.0],
                    if to.1 { '+' } else { '-' },
                ));
            }
        }
        let gfa_dp = component_gfa_depth(&comp, &g.names, &g.seqs, &dp_map);
        out.push(OpenComponent {
            comp_id: s,
            bp,
            unitigs: comp.len(),
            gfa_text: sub_gfa,
            kmers,
            seqs,
            gfa_dp,
        });
    }
    Ok(out)
}

struct MtVetContext<'a> {
    gate: &'a crate::seedfree::DepthGate,
    other_bait: Option<&'a crate::bait::BaitSet>,
    d_mt: f64,
    d_nuc: f64,
    mt_gc: Option<f64>,
}

fn gc_fraction(seqs: &[&[u8]]) -> Option<f64> {
    let mut gc = 0usize;
    let mut total = 0usize;
    for &seq in seqs {
        for &b in seq {
            match b {
                b'G' | b'C' | b'g' | b'c' => {
                    gc += 1;
                    total += 1;
                }
                b'A' | b'T' | b'a' | b't' => {
                    total += 1;
                }
                _ => {}
            }
        }
    }
    (total > 0).then(|| gc as f64 / total as f64)
}

fn reference_mt_gc(mol_path: &Path) -> Result<Option<f64>> {
    if !mol_path.exists() || fs::metadata(mol_path)?.len() == 0 {
        return Ok(None);
    }
    let mols = parse_fasta_records(mol_path)?;
    let panel = Panel::embedded(6, &[])?;
    let panel_p = crate::panel::PanelParams {
        min_gene_segments: 1,
        ..crate::panel::PanelParams::default()
    };
    let mut coding: Vec<&[u8]> = Vec::new();
    let mut coding_bp = 0usize;
    let mut fallback: Vec<&[u8]> = Vec::new();
    for (_, seq) in &mols {
        let (mt_rep, pt_rep) = crate::panel::sequence_genes([seq.as_slice()], &panel, &panel_p);
        if mt_rep.genes > 0 && pt_rep.genes < mt_rep.genes {
            coding_bp += seq.len();
            coding.push(seq.as_slice());
        } else if seq.len() >= 10_000 && !is_other_organelle(mt_rep.genes, pt_rep.genes) {
            fallback.push(seq.as_slice());
        }
    }
    if coding_bp >= 10_000 {
        Ok(gc_fraction(&coding))
    } else {
        Ok(gc_fraction(&fallback))
    }
}

fn effective_mt_nuclear_depths(recruited: &Recruited) -> Option<(f64, f64)> {
    let d_mt = recruited.recruitment["read_depth"].as_f64().filter(|&d| d > 0.0)?;
    let d_nuc_raw = recruited.recruitment["depth_gate"]["nuclear_peak_depth"]
        .as_f64()
        .filter(|&d| d > 0.0)?;
    let d_kmer = recruited.recruitment["depth_gate"]["kmer_peak_depth"]
        .as_f64()
        .unwrap_or(0.0);
    let d_nuc = if d_kmer >= 10.0 && (1.7..=2.5).contains(&(d_nuc_raw / d_kmer)) {
        d_kmer
    } else {
        d_nuc_raw
    };
    Some((d_mt, d_nuc))
}

fn build_other_organelle_bait(
    cfg: &RunConfig,
    other_reads: &[PathBuf],
) -> Result<Option<crate::bait::BaitSet>> {
    let mut bait = crate::bait::BaitSet::new(21);
    let idx = bait.target("other")?;
    if let Some(pt_seeds) = cfg.seeds.get("plastid") {
        for p in pt_seeds {
            if p.exists() && fs::metadata(p)?.len() > 0 {
                bait.add_seed_file(idx, p)?;
            }
        }
    }
    for p in other_reads {
        if p.exists() && fs::metadata(p)?.len() > 0 {
            bait.add_seed_file(idx, p)?;
        }
    }
    if bait.len() == 0 {
        return Ok(None);
    }
    bait.prepare_lookup();
    Ok(Some(bait))
}

fn bait_hit_fraction(bait: &crate::bait::BaitSet, seq: &[u8]) -> f64 {
    let mut tot = 0usize;
    let mut hit = 0usize;
    bait.scan_masks(seq, |_, mask| {
        tot += 1;
        if mask != 0 {
            hit += 1;
        }
    });
    if tot == 0 {
        0.0
    } else {
        hit as f64 / tot as f64
    }
}

/// Gate determining whether autonomous closed-circle rescue needs to scan the whole input library.
fn should_run_autonomous_circle_rescue(
    open_ends: usize,
    primary_components: usize,
    primary_mt_genes: usize,
    stop_reason: &str,
) -> bool {
    open_ends > 0
        || primary_components >= 5
        || primary_mt_genes < 30
        || stop_reason == "iteration_limit"
}

/// Depth threshold evaluated for standalone component profiling (protects shallow sublimons >= 2.5x*d_nuc).
fn standalone_component_min_depth(d_mt: f64, d_nuc: f64) -> f64 {
    (0.40 * d_mt).max(2.0 * d_nuc).min(2.5 * d_nuc)
}

/// Depth threshold evaluated for candidate circles and `verified.fastq` reads using effective `d_nuc`.
fn mt_circle_min_depth(d_mt: f64, d_nuc: f64) -> f64 {
    (0.45 * d_mt).max(2.5 * d_nuc)
}

/// Vet a candidate rescued/closed mitochondrial circle before admitting it into `verified_bait`
/// or `molecules.fasta`. Returns `Some(reason)` when the sequence fails biological/depth gates.
fn vet_candidate_mt_circle(
    seq: &[u8],
    prof: Option<crate::seedfree::DetailedDepth>,
    other_kmer_frac: f64,
    d_mt: f64,
    d_nuc: f64,
    mt_genes: usize,
    pt_genes: usize,
    mt_gc: Option<f64>,
    max_circle_len: usize,
) -> Option<&'static str> {
    if !(5_000..=max_circle_len).contains(&seq.len()) {
        return Some("length_out_of_range");
    }
    if crate::protein_seed::has_nuclear_rdna_signature(seq) {
        return Some("nuclear_rdna");
    }
    if pt_genes > 0 && pt_genes >= mt_genes {
        return Some("plastid_genes");
    }
    if other_kmer_frac >= 0.25 {
        return Some("plastid_kmer_overlap");
    }
    if mt_genes == 0 {
        if let (Some(ref_gc), Some(seq_gc)) = (mt_gc, gc_fraction(&[seq])) {
            if (seq_gc - ref_gc).abs() > 0.05 {
                return Some("gc_out_of_mt_band");
            }
        }
    }
    let Some(p) = prof else {
        return Some("missing_depth_profile");
    };
    if !p.organelle_like {
        return Some("not_organelle_like");
    }
    if p.supported == 0 || p.q10 < 2.0 {
        return Some("nuclear_flank_fragment");
    }
    let min_d = mt_circle_min_depth(d_mt, d_nuc);
    let max_d = 2.50 * d_mt;
    if p.median < min_d {
        return Some("depth_below_mt_band");
    }
    if p.median > max_d {
        return Some("depth_above_mt_band");
    }
    // deeper than twice the mitochondrion and without one of its genes: a high-copy repeat or
    // plasmid-like element of another source (Larix sibirica v3: 4 circles at 328-1694x, 88 kb)
    if mt_genes == 0 && p.median > 2.0 * d_mt {
        return Some("depth_above_2x_mt_without_genes");
    }
    None
}

/// Classify a standalone connected component (or merged standalone molecule) in a mitochondrial
/// assembly as non-mitochondrial contamination using all 9 generalizable biological/depth rules.
fn classify_standalone_mt_component(
    comp_bp: usize,
    prof: Option<crate::seedfree::DetailedDepth>,
    gfa_dp: Option<f64>,
    other_kmer_frac: f64,
    d_mt: f64,
    d_nuc: f64,
    mt_genes: usize,
    pt_genes: usize,
    has_nuclear_rdna: bool,
    seq_gc: Option<f64>,
    mt_gc: Option<f64>,
) -> Option<&'static str> {
    if other_kmer_frac >= 0.80 && (comp_bp <= 50_000 || mt_genes == 0) {
        return Some("plastid_fragment");
    }
    if is_other_organelle(mt_genes, pt_genes) {
        return Some("other_organelle_genes");
    }
    if mt_genes == 0 && has_nuclear_rdna {
        return Some("nuclear_rdna");
    }
    if mt_genes == 0
        && d_mt >= 3.0 * d_nuc
        && prof.is_some_and(|p| p.supported == 0 || p.median < (0.35 * d_mt).min(2.5 * d_nuc))
    {
        return Some("nuclear_depth_fragment");
    }
    if mt_genes == 0 && prof.is_some_and(|p| p.median > 3.5 * d_mt) {
        return Some("high_copy_repeat");
    }
    if mt_genes == 0 && prof.is_some_and(|p| p.distinct_frac < 0.75) {
        return Some("low_kmer_diversity");
    }
    if mt_genes == 0 && prof.is_some_and(|p| p.spread > 2.5 && p.q3 > 4.0 * d_mt) {
        return Some("extreme_depth_spread");
    }
    if mt_genes == 0 {
        if let (Some(ref_gc), Some(gc)) = (mt_gc, seq_gc) {
            if (gc - ref_gc).abs() > 0.05 {
                return Some("gc_out_of_mt_band");
            }
        }
    }
    if mt_genes == 0 && d_mt >= 3.0 * d_nuc {
        let flank_prof = prof.is_some_and(|p| {
            p.q10 < 2.0
                || p.q10 < d_nuc
                || p.high_frac < 0.70
                || gfa_dp.is_some_and(|dp| dp < 4.5 && !p.organelle_like)
        });
        let flank_gfa = prof.is_none() && gfa_dp.is_some_and(|dp| dp < 4.5 && dp < 0.25 * d_mt);
        if flank_prof || flank_gfa {
            return Some("nuclear_flank_fragment");
        }
    }
    None
}

/// Strip removed segments and any GFA records referencing them while keeping all tags on surviving
/// segments and links intact.
fn filter_gfa_segments(text: &str, removed: &FxHashSet<String>) -> String {
    if removed.is_empty() {
        return text.to_string();
    }
    let mut out = String::with_capacity(text.len());
    for line in text.split_inclusive('\n') {
        let f: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
        let gone = |name: &str| removed.contains(name);
        let drop = match f.first().copied() {
            Some("S") => f.get(1).is_some_and(|n| gone(n)),
            Some("L" | "C" | "J") => {
                f.get(1).is_some_and(|n| gone(n)) || f.get(3).is_some_and(|n| gone(n))
            }
            Some("P") => f.get(2).is_some_and(|steps| {
                steps
                    .split([',', ';'])
                    .any(|s| gone(s.trim_end_matches(['+', '-'])))
            }),
            _ => false,
        };
        if !drop {
            out.push_str(line);
        }
    }
    out
}

/// Pre-vet an open component before expensive read chasing or local k stepdown.
fn pre_vet_open_component(
    comp: &OpenComponent,
    panel: &Panel,
    panel_p: &crate::panel::PanelParams,
    vet: &MtVetContext<'_>,
) -> Option<&'static str> {
    if comp.unitigs > 25 {
        return Some("too_many_unitigs");
    }
    let seg_slices: Vec<&[u8]> = comp.seqs.iter().map(Vec::as_slice).collect();
    let (mt_rep, pt_rep) = crate::panel::sequence_genes(seg_slices.iter().copied(), panel, panel_p);
    let other_frac = vet.other_bait.map_or(0.0, |b| {
        let (mut tot, mut hit) = (0usize, 0usize);
        for s in &comp.seqs {
            b.scan_masks(s, |_, m| {
                tot += 1;
                if m != 0 {
                    hit += 1;
                }
            });
        }
        if tot == 0 { 0.0 } else { hit as f64 / tot as f64 }
    });
    let has_rdna = comp
        .seqs
        .iter()
        .any(|s| crate::protein_seed::has_nuclear_rdna_signature(s));
    let prof = component_profile_detailed(
        vet.gate,
        &seg_slices,
        standalone_component_min_depth(vet.d_mt, vet.d_nuc),
    );
    let seg_gc = if mt_rep.genes == 0 {
        gc_fraction(&seg_slices)
    } else {
        None
    };
    if let Some(reason) = classify_standalone_mt_component(
        comp.bp as usize,
        prof,
        comp.gfa_dp,
        other_frac,
        vet.d_mt,
        vet.d_nuc,
        mt_rep.genes,
        pt_rep.genes,
        has_rdna,
        seg_gc,
        vet.mt_gc,
    ) {
        return Some(reason);
    }
    if mt_rep.genes == 0 {
        let min_d = (0.40 * vet.d_mt).max(2.0 * vet.d_nuc);
        let max_d = 2.50 * vet.d_mt;
        if let Some(p) = prof {
            if p.median < min_d {
                return Some("depth_below_mt_band");
            }
            if p.median > max_d {
                return Some("depth_above_mt_band");
            }
        }
    }
    None
}

/// Whether a graph of `unitigs` is over the cap, which is none when `cap` is None; a graph of
/// exactly `cap` is evaluated.
fn over_unitig_cap(unitigs: usize, cap: Option<usize>) -> bool {
    cap.is_some_and(|cap| unitigs > cap)
}

/// Most unitigs a local closure's graph may have (`try_local_k_stepdown_close`): a graph of more
/// is given up at once, without the evaluation that would find the same.
const LOCAL_CLOSE_MAX_UNITIGS: usize = 150;

fn try_local_k_stepdown_close(
    comp_reads: &[PathBuf],
    work_dir: &Path,
    panel: &Panel,
    panel_p: &crate::panel::PanelParams,
    vet: Option<&MtVetContext<'_>>,
    max_circle_len: usize,
    max_graph_bases: u64,
    high_error: bool,
) -> Result<Vec<(usize, String, Vec<u8>)>> {
    fs::create_dir_all(work_dir)?;
    for &k_try in &[1001usize, 701, 501, 351, 201] {
        let k_dir = work_dir.join(format!("k{k_try}"));
        fs::create_dir_all(&k_dir)?;
        let ga_profiles = std::cell::RefCell::new(Vec::new());
        let mut ga = GraphAttempts {
            high_error,
            reads: comp_reads,
            read_context: None,
            dir: &k_dir,
            read_type: ReadType::Hifi,
            filter: None,
            nuclear_share: None,
            depth_reference: None,
            experimental_deep_bubble_fraction: None,
            pooled_phase: Default::default(),
            master_circle: false,
            rescued_repeat_copies: false,
            finished_plastid_words: None,
            tip_recovery_plastid: None,
            profiles: &ga_profiles,
            unitig_cap: Some(LOCAL_CLOSE_MAX_UNITIGS),
        };
        let Ok(o) = ga.attempt(Some(k_try)) else {
            continue;
        };
        if o.unitigs > LOCAL_CLOSE_MAX_UNITIGS || o.total_length > max_graph_bases {
            log(&format!(
                "tri-seed local close aborted at k={k_try}: {} unitigs, {} bp (cap {LOCAL_CLOSE_MAX_UNITIGS} / {max_graph_bases})",
                o.unitigs, o.total_length
            ));
            break;
        }
        if o.molecules == 0 {
            continue;
        }
        let gfa_p = k_dir.join("assembly.gfa");
        let mol_p = k_dir.join("molecules.fasta");
        let closed_km = closed_component_kmers31(&gfa_p)?;
        if closed_km.is_empty() {
            continue;
        }
        let mols = parse_fasta_records(&mol_p)?;
        let mut closed_valid = Vec::new();
        for (hdr, seq) in mols {
            if !hdr.contains("circular=true") || !(5_000..=max_circle_len).contains(&seq.len()) {
                continue;
            }
            if crate::protein_seed::has_nuclear_rdna_signature(&seq) {
                continue;
            }
            let mut tot31 = 0usize;
            let mut closed31 = 0usize;
            let mut dist31 = FxHashSet::default();
            for (_, km) in crate::kmer::CanonicalKmers::new(&seq, 31) {
                tot31 += 1;
                dist31.insert(km);
                if closed_km.contains(&km) {
                    closed31 += 1;
                }
            }
            if tot31 == 0
                || (closed31 as f64 / tot31 as f64) < 0.95
                || (dist31.len() as f64 / tot31 as f64) < 0.85
            {
                continue;
            }
            let (mt_rep, pt_rep) = crate::panel::sequence_genes([seq.as_slice()], panel, panel_p);
            if pt_rep.genes > 0 && pt_rep.genes >= mt_rep.genes {
                continue;
            }
            if let Some(v) = vet {
                let other_frac = v
                    .other_bait
                    .map_or(0.0, |b| bait_hit_fraction(b, &seq));
                let prof = v
                    .gate
                    .profile_detailed_at(&seq, mt_circle_min_depth(v.d_mt, v.d_nuc));
                if let Some(reason) = vet_candidate_mt_circle(
                    &seq,
                    prof,
                    other_frac,
                    v.d_mt,
                    v.d_nuc,
                    mt_rep.genes,
                    pt_rep.genes,
                    v.mt_gc,
                    max_circle_len,
                ) {
                    log(&format!(
                        "tri-seed local close rejected candidate circle ({} bp, depth={}, other={other_frac:.3}): {reason}",
                        seq.len(),
                        prof.map_or_else(|| "?".into(), |p| format!("{:.1}x", p.median)),
                    ));
                    continue;
                }
            }
            closed_valid.push((k_try, hdr, seq));
        }
        if !closed_valid.is_empty() {
            return Ok(closed_valid);
        }
    }
    Ok(Vec::new())
}

fn rescue_autonomous_closed_circles(
    cfg: &RunConfig,
    recruited: &Recruited,
    other_reads: &[PathBuf],
    vet: &MtVetContext<'_>,
    primary_molecules: &Path,
    sub_dir: &Path,
    retained_replay_dir: Option<&Path>,
) -> Result<Option<(PathBuf, usize, u64)>> {
    use rayon::prelude::*;
    let (d_mt, d_nuc) = (vet.d_mt, vet.d_nuc);
    if d_mt < 3.0 * d_nuc {
        return Ok(None);
    }
    fs::create_dir_all(sub_dir)?;

    let mut known_bait = crate::bait::BaitSet::new(21);
    let k_idx = known_bait.target("known")?;
    if primary_molecules.exists() && fs::metadata(primary_molecules)?.len() > 0 {
        known_bait.add_seed_file(k_idx, primary_molecules)?;
    }
    if let Some(pt_seeds) = cfg.seeds.get("plastid") {
        for p in pt_seeds {
            if p.exists() && fs::metadata(p)?.len() > 0 {
                known_bait.add_seed_file(k_idx, p)?;
            }
        }
    }
    for p in other_reads {
        if p.exists() && fs::metadata(p)?.len() > 0 {
            known_bait.add_seed_file(k_idx, p)?;
        }
    }
    known_bait.prepare_lookup();

    let (lo_d, hi_d) = (0.50 * d_mt, 2.00 * d_mt);
    let eval_min_d = mt_circle_min_depth(d_mt, d_nuc);
    let pool_lo = (0.48 * d_mt).max(1.35 * d_nuc);
    let keep_frac = (300.0 / d_mt).min(1.0);
    let cand_fq = sub_dir.join("candidates.fastq");
    let open_pool_fq = sub_dir.join("open_pool.fastq");
    let mut w = BufWriter::with_capacity(1 << 20, fs::File::create(&cand_fq)?);
    let mut pw = BufWriter::with_capacity(1 << 20, fs::File::create(&open_pool_fq)?);
    let (mut cand_reads, mut cand_bases) = (0u64, 0u64);
    let classify_read = |seq: &[u8]| -> Option<u8> {
        if seq.len() < 1_000 {
            return None;
        }
        let prof = vet.gate.profile_detailed_at(seq, eval_min_d)?;
        let maybe_cand = prof.organelle_like && (lo_d..=hi_d).contains(&prof.median);
        let maybe_pool = (pool_lo..=3.0 * d_mt).contains(&prof.median)
            && (prof.organelle_like || prof.median >= 0.55 * d_mt);
        if !maybe_cand && !maybe_pool {
            return None;
        }
        if crate::protein_seed::has_nuclear_rdna_signature(seq) {
            return None;
        }
        let mut tot = 0usize;
        let mut hit = 0usize;
        let mut dist = FxHashSet::default();
        known_bait.scan_masks(seq, |_, mask| {
            tot += 1;
            if mask != 0 {
                hit += 1;
            }
        });
        if tot == 0 {
            return None;
        }
        let known_frac = hit as f64 / tot as f64;
        if known_frac >= 0.70 {
            return None;
        }
        for (_, km) in crate::kmer::CanonicalKmers::new(seq, 21) {
            dist.insert(km);
        }
        let comp_frac = dist.len() as f64 / tot as f64;
        if comp_frac < 0.80 {
            return None;
        }
        if known_frac < 0.15 && comp_frac >= 0.82 && maybe_cand {
            Some(1u8)
        } else if maybe_pool {
            Some(2u8)
        } else {
            None
        }
    };
    let mut emit_classified = |cls: u8, id: &[u8], seq: &[u8], qual: Option<&[u8]>| -> Result<()> {
        if keep_frac < 1.0 {
            let mut h = std::collections::hash_map::DefaultHasher::new();
            std::hash::Hash::hash(id, &mut h);
            let u = (std::hash::Hasher::finish(&h) as f64) / (u64::MAX as f64);
            if u >= keep_frac {
                return Ok(());
            }
        }
        if cls == 1 {
            replicate::write_fastq_record(&mut w, id, seq, qual)?;
            cand_reads += 1;
            cand_bases += seq.len() as u64;
        } else {
            replicate::write_fastq_record(&mut pw, id, seq, qual)?;
        }
        Ok(())
    };
    // a retained cache was written whole (`Replay::set_defer_remove`): one that cannot be read
    // is an error, not a reason to read the inputs instead (their reads carry their qualities)
    let retained = retained_replay_dir
        .map(|dir| {
            crate::replay::Replay::open_ready(dir.to_path_buf())
                .with_context(|| format!("cannot read the retained recruitment cache {}", dir.display()))
        })
        .transpose()?;
    if let Some(replay) = retained {
        let (rx, reader) = replay.batches_lazy();
        for batch in rx {
            let classified: Vec<Option<(u8, Vec<u8>)>> = batch
                .par_iter()
                .map(|e| {
                    if e.len < 1_000 {
                        return None;
                    }
                    let slot = std::cell::OnceCell::new();
                    let seq = e.seq_or(&slot);
                    let cls = classify_read(seq)?;
                    Some((cls, seq.to_vec()))
                })
                .collect();
            for (e, hit) in batch.iter().zip(classified) {
                if let Some((cls, seq)) = hit {
                    emit_classified(cls, &e.rec.id, &seq, None)?;
                }
            }
        }
        reader.join().expect("replay cache reader panicked")?;
    } else {
        let bam_inputs = cfg.reads.iter().any(|p| crate::methylation::is_bam_path(p));
        let auto_meth = bam_inputs.then(|| resolve_max_read_methylation(cfg, false)).flatten();
        let _bam_meth_guard = bam_inputs
            .then(|| crate::methylation::activate_bam_ingest_filter(auto_meth, 5));
        let (rx, reader) = crate::recruit::read_batches(&cfg.reads);
        for batch in rx {
            let classified: Vec<(u8, &crate::recruit::Rec)> = batch
                .par_iter()
                .filter_map(|r| classify_read(&r.seq).map(|cls| (cls, r)))
                .collect();
            for (cls, r) in classified {
                emit_classified(cls, &r.id, &r.seq, r.qual.as_deref())?;
            }
        }
        reader.join().expect("reader thread panicked")?;
        if auto_meth.is_some() {
            let (f_reads, f_bases) = crate::methylation::bam_ingest_filtered_counts();
            if f_reads > 0 {
                log(&format!(
                    "tri-seed autonomous rescue: filtered {f_reads} hypermethylated BAM reads ({f_bases} bp)"
                ));
            }
        }
    }
    w.flush()?;
    pw.flush()?;

    let eff_depth = d_mt.min(300.0);
    if cand_reads < 10 || (cand_bases as f64) < 5_000.0 * eff_depth {
        let _ = fs::remove_file(&open_pool_fq);
        return Ok(None);
    }

    let asm_dir = sub_dir.join("asm");
    fs::create_dir_all(&asm_dir)?;
    let cand_slice = std::slice::from_ref(&cand_fq);
    let sub_profiles = std::cell::RefCell::new(Vec::new());
    let mut sub_attempts = GraphAttempts {
        high_error: cfg.high_error,
        reads: cand_slice,
        read_context: None,
        dir: &asm_dir,
        read_type: ReadType::Hifi,
        filter: None,
        nuclear_share: None,
        depth_reference: None,
        experimental_deep_bubble_fraction: None,
        pooled_phase: Default::default(),
        master_circle: false,
        rescued_repeat_copies: false,
        finished_plastid_words: None,
        tip_recovery_plastid: None,
        profiles: &sub_profiles,
        unitig_cap: None,
    };
    let sub_ladder = k_ladder(&mut sub_attempts, true, None)?;
    let mol_path = asm_dir.join("molecules.fasta");
    let gfa_path = asm_dir.join("assembly.gfa");
    if sub_ladder.result().molecules == 0 || !mol_path.exists() || !gfa_path.exists() {
        let _ = fs::remove_file(&open_pool_fq);
        return Ok(None);
    }

    let mut closed_kmers = closed_component_kmers31(&gfa_path)?;
    let panel = Panel::embedded(6, &[])?;
    let panel_p = crate::panel::PanelParams::default();
    let mut mols = parse_fasta_records(&mol_path)?;
    let mut extra_verified_pools: Vec<PathBuf> = vec![cand_fq.clone()];
    if cfg.recover_mito_paths {
        let graph = parse_gfa(&gfa_path)?;
        let depths = parse_gfa_dp_tags(&fs::read_to_string(&gfa_path)?);
        let evidence = serde_json::from_reader(fs::File::open(asm_dir.join("evidence.json"))?)?;
        let min_depth = (0.50 * d_mt).max(2.0 * d_nuc);
        let min_reads = (0.08 * d_mt).ceil().max(3.0) as u64;
        let cycles = read_backed_mito_cycles(&graph, &depths, evidence, min_depth, min_reads);
        let mut audit = BufWriter::new(fs::File::create(sub_dir.join("read-backed-circles.tsv"))?);
        writeln!(audit, "path\tbp\tminimum_link_reads")?;
        for cycle in cycles {
            let words = crate::kmer::CanonicalKmers::new(&cycle.seq, 31);
            let mut match_existing = 0;
            let mut n_words = 0;
            for (_, km) in words {
                match_existing += usize::from(closed_kmers.contains(&km));
                n_words += 1;
            }
            if n_words == 0 || 20 * match_existing >= 19 * n_words {
                continue;
            }
            writeln!(audit, "{}\t{}\t{}", cycle.path, cycle.seq.len(), cycle.min_link_reads)?;
            for (_, km) in crate::kmer::CanonicalKmers::new(&cycle.seq, 31) {
                closed_kmers.insert(km);
            }
            mols.push((format!("read_backed_circle circular=true path={}", cycle.path), cycle.seq));
        }
        audit.flush()?;
    }

    let open_comps: Vec<OpenComponent> = extract_open_components_gfa(&gfa_path, 10_000, 600_000)?
        .into_iter()
        .filter(|comp| match pre_vet_open_component(comp, &panel, &panel_p, vet) {
            Some(reason) => {
                log(&format!(
                    "tri-seed autonomous open pre-vet skipped comp {} ({} bp, {} unitigs): {reason}",
                    comp.comp_id, comp.bp, comp.unitigs
                ));
                false
            }
            None => true,
        })
        .collect();
    if open_comps.len() <= 8 {
        for (idx, comp) in open_comps.into_iter().enumerate() {
            let comp_dir = sub_dir.join(format!("open_comp_{idx}_{}", comp.comp_id));
            fs::create_dir_all(&comp_dir)?;
            let base_fq = comp_dir.join("base.fastq");
            let mut bw = BufWriter::with_capacity(1 << 18, fs::File::create(&base_fq)?);
            let mut base_n = 0usize;
            let mut p_cand = needletail::parse_fastx_file(&cand_fq)?;
            while let Some(rec) = p_cand.next() {
                let rec = rec?;
                let seq = rec.seq();
                let shared = crate::kmer::CanonicalKmers::new(&seq, 31)
                    .filter(|(_, km)| comp.kmers.contains(km))
                    .count();
                if shared >= 200 {
                    replicate::write_fastq_record(&mut bw, rec.id(), &seq, rec.qual())?;
                    base_n += 1;
                }
            }
            bw.flush()?;
            if base_n < 3 {
                continue;
            }
            let chased_fq = comp_dir.join("chased.fastq");
            let chase = chase_open_ends_two_rounds(
                &comp.gfa_text,
                &open_pool_fq,
                other_reads,
                d_mt,
                d_nuc,
                2,
                &chased_fq,
            )?;
            if chase.aborted_repeat {
                log(&format!(
                    "tri-seed autonomous open chase aborted on repeat expansion ({} reads, {} bp) for {} bp component",
                    chase.reads, chase.bases, comp.bp
                ));
                continue;
            }
            // a circle needs reads that cross its open ends: closed from the component's own reads
            // alone, its join is the assembler's guess (the "chased 0 reads" circles of the v3 audit)
            if chase.reads == 0 {
                log(&format!(
                    "tri-seed open-circle closure skipped: no read chased across the open ends of the {} bp component",
                    comp.bp
                ));
                continue;
            }
            let mut inputs = vec![base_fq];
            inputs.push(chased_fq.clone());
            let closed_here = try_local_k_stepdown_close(
                &inputs,
                &comp_dir,
                &panel,
                &panel_p,
                Some(vet),
                500_000,
                1_500_000,
                cfg.high_error,
            )?;
            if !closed_here.is_empty() {
                for &(k_used, ref hdr, ref seq) in &closed_here {
                    log(&format!(
                        "tri-seed open-circle closure: closed {} bp open component into {} bp circle at local k={k_used} (chased {} reads, {} bp)",
                        comp.bp, seq.len(), chase.reads, chase.bases
                    ));
                    for (_, km) in crate::kmer::CanonicalKmers::new(seq, 31) {
                        closed_kmers.insert(km);
                    }
                    mols.push((hdr.clone(), seq.clone()));
                }
                if chase.reads > 0 {
                    extra_verified_pools.push(chased_fq);
                }
            }
        }
    }

    if closed_kmers.is_empty() {
        let _ = fs::remove_file(&open_pool_fq);
        return Ok(None);
    }

    let mut verified_bait = crate::bait::BaitSet::new(21);
    let v_idx = verified_bait.target("verified")?;
    let mut accepted_circles = 0usize;
    let mut accepted_bp = 0u64;
    for (hdr, seq) in &mols {
        if !hdr.contains("circular=true") || !(5_000..=500_000).contains(&seq.len()) {
            continue;
        }
        if crate::protein_seed::has_nuclear_rdna_signature(seq) {
            continue;
        }
        let mut tot31 = 0usize;
        let mut closed31 = 0usize;
        let mut dist31 = FxHashSet::default();
        for (_, km) in crate::kmer::CanonicalKmers::new(seq, 31) {
            tot31 += 1;
            dist31.insert(km);
            if closed_kmers.contains(&km) {
                closed31 += 1;
            }
        }
        if tot31 == 0
            || (closed31 as f64 / tot31 as f64) < 0.95
            || (dist31.len() as f64 / tot31 as f64) < 0.85
        {
            continue;
        }
        let (mt_rep, pt_rep) = crate::panel::sequence_genes([seq.as_slice()], &panel, &panel_p);
        let other_frac = vet
            .other_bait
            .map_or(0.0, |b| bait_hit_fraction(b, seq));
        let prof = vet.gate.profile_detailed_at(seq, eval_min_d);
        if let Some(reason) = vet_candidate_mt_circle(
            seq,
            prof,
            other_frac,
            d_mt,
            d_nuc,
            mt_rep.genes,
            pt_rep.genes,
            vet.mt_gc,
            500_000,
        ) {
            log(&format!(
                "tri-seed autonomous rescue rejected candidate circle ({} bp, depth={}, other={other_frac:.3}): {reason}",
                seq.len(),
                prof.map_or_else(|| "?".into(), |p| format!("{:.1}x", p.median)),
            ));
            continue;
        }
        verified_bait.add_sequence(v_idx, seq);
        accepted_circles += 1;
        accepted_bp += seq.len() as u64;
    }
    if accepted_circles == 0 {
        let _ = fs::remove_file(&open_pool_fq);
        return Ok(None);
    }
    verified_bait.prepare_lookup();

    let verified_fq = sub_dir.join("verified.fastq");
    let mut vw = BufWriter::with_capacity(1 << 20, fs::File::create(&verified_fq)?);
    let mut seen_vid: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut kept_v = 0u64;
    let min_v_depth = (0.40 * d_mt).max(2.0 * d_nuc);
    let max_v_depth = 2.50 * d_mt;
    for pool_p in &extra_verified_pools {
        if !pool_p.exists() || fs::metadata(pool_p)?.len() == 0 {
            continue;
        }
        let mut parser = needletail::parse_fastx_file(pool_p)?;
        while let Some(rec) = parser.next() {
            let rec = rec?;
            let id = rec.id().to_vec();
            if !seen_vid.insert(id) {
                continue;
            }
            let seq = rec.seq();
            let mut tot = 0usize;
            let mut hit = 0usize;
            verified_bait.scan_masks(&seq, |_, m| {
                tot += 1;
                if m != 0 {
                    hit += 1;
                }
            });
            if tot == 0 || (hit as f64 / tot as f64) < 0.75 {
                continue;
            }
            let Some(p) = vet.gate.profile_detailed_at(&seq, eval_min_d) else {
                continue;
            };
            if p.sampled < 20
                || p.supported == 0
                || p.distinct_frac < 0.80
                || p.spread > 1.5
                || !(min_v_depth..=max_v_depth).contains(&p.median)
            {
                continue;
            }
            if vet
                .other_bait
                .is_some_and(|b| bait_hit_fraction(b, &seq) >= 0.50)
            {
                continue;
            }
            replicate::write_fastq_record(&mut vw, rec.id(), &seq, rec.qual())?;
            kept_v += 1;
        }
    }
    vw.flush()?;
    let _ = fs::remove_file(&open_pool_fq);
    let _ = recruited;
    if kept_v == 0 {
        return Ok(None);
    }
    Ok(Some((verified_fq, accepted_circles, accepted_bp)))
}

fn component_profile_detailed(
    gate: &crate::seedfree::DepthGate,
    seqs: &[&[u8]],
    min_depth: f64,
) -> Option<crate::seedfree::DetailedDepth> {
    if let [single] = seqs {
        return gate.profile_detailed_at(single, min_depth);
    }
    let sep = [b'N'; 31];
    let total: usize = seqs.iter().map(|s| s.len()).sum::<usize>() + seqs.len() * sep.len();
    let mut joined = Vec::with_capacity(total);
    for (i, s) in seqs.iter().enumerate() {
        if i > 0 {
            joined.extend_from_slice(&sep);
        }
        joined.extend_from_slice(s);
    }
    gate.profile_detailed_at(&joined, min_depth)
}

#[derive(Default)]
struct BridgeSpan {
    first: usize,
    last: usize,
    hits: usize,
}

impl BridgeSpan {
    fn add(&mut self, pos: usize) {
        if self.hits == 0 {
            self.first = pos;
        } else if pos < self.last + 21 {
            return;
        }
        self.last = pos;
        self.hits += 1;
    }

    fn anchored(&self) -> bool {
        self.hits >= 8 && self.last - self.first >= 500
    }
}

#[derive(Default)]
struct PlastidFragmentEvidence {
    informative: FxHashSet<Vec<u8>>,
    mt_bridges: FxHashSet<Vec<u8>>,
}

/// A near-complete match to the delivered plastid nominates a whole, disconnected graph
/// component. Distinct plastid and mitochondrial anchor blocks on the same original read
/// protect it even when the assembler did not place the graph edge.
fn detached_plastid_evidence(
    graph: &crate::evidence::Graph,
    comps: &[Vec<usize>],
    plastid: &FinishedPlastid<'_>,
    depths: &FxHashMap<String, f64>,
    mitochondrial_floor: f64,
    reads_used: &[PathBuf],
) -> Result<FxHashMap<usize, PlastidFragmentEvidence>> {
    use crate::kmer::CanonicalKmers;
    use rayon::prelude::*;

    let pure = |seq: &[u8]| {
        let mut total = 0;
        let mut matched = 0;
        for (_, word) in CanonicalKmers::new(seq, 21) {
            total += 1;
            matched += usize::from(plastid.molecule_words.contains(&word));
        }
        total > 0 && matched * 100 >= total * 98
    };
    let mut candidates: FxHashMap<_, _> = comps.iter().enumerate().filter_map(|(i, comp)| {
        (comp.iter().map(|&u| graph.seqs[u].len()).sum::<usize>() >= 1_000
            && comp.iter().all(|&u| pure(&graph.seqs[u]) &&
                !crate::graph_end_addback::diagnostic_markers(&graph.seqs[u], &plastid.molecule_words)))
            .then(|| (i, PlastidFragmentEvidence::default()))
    }).collect();
    if candidates.is_empty() {
        return Ok(candidates);
    }
    let mut marker_owner = FxHashMap::<u64, Option<usize>>::default();
    for (i, comp) in comps.iter().enumerate() {
        let pt = candidates.contains_key(&i);
        if !pt && !component_gfa_depth(comp, &graph.names, &graph.seqs, depths)
            .is_some_and(|depth| depth >= mitochondrial_floor)
        {
            continue;
        }
        for &u in comp {
            for (_, word) in CanonicalKmers::new(&graph.seqs[u], 21).step_by(31) {
                if plastid.molecule_words.contains(&word) != pt {
                    continue;
                }
                marker_owner.entry(word).and_modify(|owner| *owner = None).or_insert(Some(i));
            }
        }
    }
    if !marker_owner.values().any(|owner| owner.is_some_and(|i| !candidates.contains_key(&i))) {
        // No independent mitochondrial anchor could have been tested.
        return Ok(FxHashMap::default());
    }
    let paths = reads_used.iter().chain(plastid.pools)
        .filter(|p| fs::metadata(p).is_ok_and(|m| m.len() > 0))
        .cloned().collect::<BTreeSet<_>>().into_iter().collect::<Vec<_>>();
    let (batches, reader) = crate::recruit::read_batches(&paths);
    for batch in batches {
        let hits: Vec<_> = batch.par_iter().map(|r| {
            let mut matches = FxHashMap::<usize, BridgeSpan>::default();
            for (pos, word) in CanonicalKmers::new(&r.seq, 21) {
                if let Some(&Some(owner)) = marker_owner.get(&word) {
                    matches.entry(owner).or_default().add(pos);
                }
            }
            matches.iter().filter_map(|(&i, pt)| {
                if !candidates.contains_key(&i) || !pt.anchored() { return None; }
                let informative = pt.first >= 500 || r.seq.len() >= pt.last + 521;
                let mt_bridge = matches.iter().any(|(&j, mt)| {
                    !candidates.contains_key(&j) && mt.anchored()
                        && (pt.last + 21 <= mt.first || mt.last + 21 <= pt.first)
                });
                (informative || mt_bridge).then_some((i, mt_bridge))
            }).collect::<Vec<_>>()
        }).collect();
        for (r, hits) in batch.iter().zip(hits) {
            for (i, mt_bridge) in hits {
                let id = crate::recruit::sample_name(&r.id, true);
                let candidate = candidates.get_mut(&i).expect("indexed plastid fragment");
                candidate.informative.insert(id.to_vec());
                if mt_bridge { candidate.mt_bridges.insert(id.to_vec()); }
            }
        }
    }
    reader.join().expect("plastid fragment reader panicked")?;
    Ok(candidates)
}

fn prune_contaminant_mt_components(
    cfg: &RunConfig,
    reads_used: &[PathBuf],
    dir: &Path,
    has_filter: bool,
    vet: &MtVetContext<'_>,
    ladder: &mut Ladder,
    finished_plastid: Option<&FinishedPlastid<'_>>,
) -> Result<bool> {
    let graph_path = if has_filter && dir.join("assembly.filtered.gfa").exists() {
        dir.join("assembly.filtered.gfa")
    } else {
        dir.join("assembly.gfa")
    };
    if !graph_path.exists() {
        return Ok(false);
    }
    let text = fs::read_to_string(&graph_path)?;
    let dp_map = parse_gfa_dp_tags(&text);
    let g = parse_gfa(&graph_path)?;
    let (_, comps) = gfa_components_and_ends(&g);
    if comps.len() <= 1 {
        return Ok(false);
    }
    let panel = Panel::embedded(6, &[])?;
    let panel_p = crate::panel::PanelParams {
        min_gene_segments: 1,
        ..crate::panel::PanelParams::default()
    };
    let eval_min_d = standalone_component_min_depth(vet.d_mt, vet.d_nuc);
    let detached = if let Some(plastid) = finished_plastid.filter(|_| cfg.recover_mito_paths) {
        detached_plastid_evidence(&g, &comps, plastid, &dp_map,
            (0.4 * vet.d_mt).max(2.5 * vet.d_nuc), reads_used)?
    } else {
        FxHashMap::default()
    };
    let mut detached_audit = Vec::new();

    let mut removed_names: FxHashSet<String> = FxHashSet::default();
    let mut kept_comps = 0usize;
    let mut pending_logs: Vec<String> = Vec::new();
    for (i, comp) in comps.iter().enumerate() {
        let comp_bp: usize = comp.iter().map(|&u| g.seqs[u].len()).sum();
        let seg_slices: Vec<&[u8]> = comp.iter().map(|&u| g.seqs[u].as_slice()).collect();
        let (mt_rep, pt_rep) = crate::panel::sequence_genes(seg_slices.iter().copied(), &panel, &panel_p);
        let other_frac = match vet.other_bait {
            Some(b) => {
                let mut tot = 0usize;
                let mut hit = 0usize;
                for &u in comp {
                    b.scan_masks(&g.seqs[u], |_, m| {
                        tot += 1;
                        if m != 0 {
                            hit += 1;
                        }
                    });
                }
                if tot == 0 {
                    0.0
                } else {
                    hit as f64 / tot as f64
                }
            }
            None => 0.0,
        };
        let has_rdna = comp
            .iter()
            .any(|&u| crate::protein_seed::has_nuclear_rdna_signature(&g.seqs[u]));
        let gfa_dp = component_gfa_depth(comp, &g.names, &g.seqs, &dp_map);
        let prof = if mt_rep.genes == 0 {
            component_profile_detailed(vet.gate, &seg_slices, eval_min_d)
        } else {
            None
        };
        let seg_gc = if mt_rep.genes == 0 {
            gc_fraction(&seg_slices)
        } else {
            None
        };
        let legacy = classify_standalone_mt_component(
            comp_bp,
            prof,
            gfa_dp,
            other_frac,
            vet.d_mt,
            vet.d_nuc,
            mt_rep.genes,
            pt_rep.genes,
            has_rdna,
            seg_gc,
            vet.mt_gc,
        );
        let reason = if let Some(evidence) = detached.get(&i) {
            let reason = if !evidence.mt_bridges.is_empty() {
                None
            } else if mt_rep.genes == 0 && evidence.informative.len() >= 3 {
                Some("detached_finished_plastid")
            } else {
                legacy
            };
            detached_audit.push(json!({
                "segments": comp.iter().map(|&u| &g.names[u]).collect::<Vec<_>>(),
                "bp": comp_bp,
                "informative_original_reads": evidence.informative.len(),
                "original_reads_bridging_to_mitochondrial_graph": evidence.mt_bridges.len(),
                "decision": reason.unwrap_or("retained"),
            }));
            reason
        } else {
            legacy
        };
        if let Some(reason) = reason {
            pending_logs.push(format!(
                "tri-seed component prune: removed {} segment(s) ({comp_bp} bp, depth={}, gfa_dp={}, other={other_frac:.3}): {reason}",
                comp.len(),
                prof.map_or_else(|| "?".into(), |p| format!("{:.1}x", p.median)),
                gfa_dp.map_or_else(|| "?".into(), |d| format!("{d:.1}x")),
            ));
            for &u in comp {
                removed_names.insert(g.names[u].clone());
            }
        } else {
            kept_comps += 1;
        }
    }
    if !detached_audit.is_empty() {
        write_json(&dir.join("detached-plastid.json"), &json!({
            "reads": "untrimmed recruited originals before the assembly depth cap, plus assembly pools",
            "components": detached_audit,
        }))?;
    }
    if removed_names.is_empty() || kept_comps == 0 {
        return Ok(false);
    }
    for msg in pending_logs {
        log(&msg);
    }
    let filtered = filter_gfa_segments(&text, &removed_names);
    fs::write(&graph_path, filtered)?;

    let mol_fasta = dir.join("molecules.fasta");
    let config_fasta = dir.join("molecules.configurations.fasta");
    for stale in [&mol_fasta, &config_fasta] {
        if stale.exists() {
            fs::remove_file(stale)?;
        }
    }
    evidence_argv(&graph_path, reads_used, &dir.join("evidence.json"), cfg.read_type).run()?;
    let mut linearize = Argv::new("solve linearize")
        .opt("--gfa", &graph_path)
        .opt("--evidence", dir.join("evidence.json"))
        .opt("--out-fasta", &mol_fasta)
        .opt("--out-json", dir.join("linearization.json"))
        .opt("--min-reads", "2");
    if master_circle_rule(cfg, "mitochondrion") {
        linearize = linearize.arg("--master-circle");
    }
    linearize.run()?;

    let linearization = read_json(&dir.join("linearization.json"))?;
    let molecules = molecules_of(&linearization);
    let g_pruned = parse_gfa(&graph_path)?;
    let chosen = ladder.chosen;
    let cur = &mut ladder.tried[chosen];
    cur.molecules = molecules.len();
    cur.molecule_bases = molecules.iter().filter_map(|m| m["length"].as_u64()).sum();
    cur.pieces = molecules
        .iter()
        .filter(|m| m["length"].as_u64().unwrap_or(0) >= MIN_PIECE)
        .count();
    cur.total_length = g_pruned.seqs.iter().map(|s| s.len() as u64).sum();
    cur.unitigs = g_pruned.seqs.len();
    cur.open_ends = crate::assemble::open_ends(&graph_path);
    ladder.accepted = cur.accepted();
    Ok(true)
}

/// Synchronize `linearization.json` when local k-stepdown replaces a linear molecule and drops
/// extra merged fragments in `molecules.fasta`. Each update/drop names its record (and its flat
/// position in the FASTA): an entry carrying a record name (`name_molecule_entries`) is matched
/// by it, since the FASTA is by length and the components are not (review C37: dropping A short,
/// record 3, must not drop B, the third entry in component order); an entry without a name
/// (older reports) by its flat position.
/// Note: `circular` in `linearization.json` stays aligned with `assembly.gfa` links so `assemble unify`
/// does not look for missing primary-graph edges.
fn sync_linearization_with_closed_molecules(
    linear: &mut Value,
    updates: &[(usize, String, usize, usize)],
    drops: &[(usize, String)],
) {
    let is = |m: &Value, flat: usize, idx: usize, name: &str| match m["name"].as_str() {
        Some(n) => n == name,
        None => flat == idx,
    };
    // returns the paths of the molecules it dropped
    let sync = |mols: &mut Vec<Value>, flat: &mut usize| -> Vec<String> {
        let mut kept = Vec::with_capacity(mols.len());
        let mut dropped = Vec::new();
        for mut m in mols.drain(..) {
            let cur = *flat;
            *flat += 1;
            if drops.iter().any(|(i, n)| is(&m, cur, *i, n)) {
                dropped.extend(m["path"].as_str().map(String::from));
                continue;
            }
            if let Some((_, _, new_len, k_used)) = updates.iter().find(|(i, n, _, _)| is(&m, cur, *i, n)) {
                m["length"] = json!(new_len);
                m["local_closed_circular"] = json!(true);
                m["local_k"] = json!(k_used);
            }
            kept.push(m);
        }
        *mols = kept;
        dropped
    };
    // a configuration (witness, ambiguity, alternative) through a dropped molecule's path names a
    // molecule the FASTA no longer holds: it goes too (review C41: `assemble unify` wrote the
    // witness [a+, d+, c+] as haplotype 2 through c+ after c+, merged into a+, had left)
    let through = |config: &Value, gone: &[String]| {
        config["molecules"].as_array().into_iter().flatten()
            .any(|m| m["path"].as_str().is_some_and(|p| gone.iter().any(|g| g == p)))
    };
    let mut flat_idx = 0usize;
    let mut total_kept = 0usize;
    if let Some(comps) = linear.get_mut("components").and_then(|v| v.as_array_mut()) {
        for c in comps.iter_mut() {
            let mut comp_count = None;
            if let Some(mols) = c
                .get_mut("best")
                .and_then(|b| b.get_mut("molecules"))
                .and_then(|m| m.as_array_mut())
            {
                let gone = sync(mols, &mut flat_idx);
                comp_count = Some(mols.len());
                total_kept += mols.len();
                if !gone.is_empty() {
                    for key in ["witness_configurations", "ambiguity_configurations", "alternatives"] {
                        if let Some(configs) = c.get_mut(key).and_then(|v| v.as_array_mut()) {
                            configs.retain(|x| !through(x, &gone));
                        }
                    }
                }
            }
            if let Some(n) = comp_count {
                c["molecules"] = json!(n);
            }
        }
    }
    if let Some(best_mols) = linear
        .get_mut("best")
        .and_then(|b| b.get_mut("molecules"))
        .and_then(|m| m.as_array_mut())
    {
        let gone = sync(best_mols, &mut 0);
        if !gone.is_empty() {
            if let Some(configs) = linear.get_mut("alternatives").and_then(|v| v.as_array_mut()) {
                configs.retain(|x| !through(x, &gone));
            }
        }
    }
    if linear.get("molecules").and_then(|v| v.as_u64()).is_some() && flat_idx > 0 {
        linear["molecules"] = json!(total_kept);
    }
}

/// Deletes every `.fastq` / `.fq` file under its folders when dropped, so read files a later
/// step may still read (`reads_used`) go only once their last reader is done, on any return.
struct RemoveFastqOnDrop(Vec<PathBuf>);

impl Drop for RemoveFastqOnDrop {
    fn drop(&mut self) {
        for root in &self.0 {
            remove_fastq_files(root);
        }
    }
}

/// The rescues' read files (graph-end add-back's too), deleted when the returned guard drops.
fn cleanup_rescue_reads(dir: &Path) -> RemoveFastqOnDrop {
    RemoveFastqOnDrop(
        [AUTONOMOUS_CIRCLE_RESCUE_DIR, LOCAL_OPEN_CLOSE_DIR, GRAPH_END_ADDBACK_DIR, CROSS_MOLECULE_ADDBACK_DIR]
            .map(|sub| dir.join(sub)).to_vec(),
    )
}

/// Delete every `.fastq` / `.fq` file under `root` (missing folders are fine).
fn remove_fastq_files(root: &Path) {
    let Ok(entries) = fs::read_dir(root) else { return };
    for e in entries.flatten() {
        let p = e.path();
        if p.is_dir() {
            remove_fastq_files(&p);
        } else if p.extension().is_some_and(|x| x == "fastq" || x == "fq") {
            let _ = fs::remove_file(&p);
        }
    }
}

fn close_remaining_open_mt_components(
    cfg: &RunConfig,
    recruited: &Recruited,
    other_reads: &[PathBuf],
    reads_used: &[PathBuf],
    dir: &Path,
    has_filter: bool,
    vet: Option<&MtVetContext<'_>>,
    mtpt: Option<&crate::graph_end_addback::MtptReadSupport<'_>>,
) -> Result<Option<PathBuf>> {
    let (d_mt, d_nuc) = if let Some(v) = vet {
        (v.d_mt, v.d_nuc)
    } else if let Some((dm, dn)) = effective_mt_nuclear_depths(recruited) {
        (dm, dn)
    } else {
        (
            recruited.recruitment["read_depth"].as_f64().unwrap_or(20.0).max(5.0),
            recruited.recruitment["depth_gate"]["nuclear_peak_depth"].as_f64().unwrap_or(5.0).max(1.0),
        )
    };
    let gfa_path = if has_filter && dir.join("assembly.filtered.gfa").exists() {
        dir.join("assembly.filtered.gfa")
    } else {
        dir.join("assembly.gfa")
    };
    let panel = Panel::embedded(6, &[])?;
    let panel_p = crate::panel::PanelParams::default();
    let open_comps: Vec<OpenComponent> = extract_open_components_gfa(&gfa_path, 5_000, 5_000_000)?
        .into_iter()
        .filter(|comp| match vet {
            Some(v) => match pre_vet_open_component(comp, &panel, &panel_p, v) {
                Some(reason) => {
                    log(&format!(
                        "tri-seed local close pre-vet skipped comp {} ({} bp, {} unitigs): {reason}",
                        comp.comp_id, comp.bp, comp.unitigs
                    ));
                    false
                }
                None => true,
            },
            None => comp.unitigs <= 25,
        })
        .collect();
    if open_comps.is_empty() || open_comps.len() > 8 {
        return Ok(None);
    }
    let work = dir.join(LOCAL_OPEN_CLOSE_DIR);
    fs::create_dir_all(&work)?;

    // an empty pool (no read partly covered) is no FASTQ to parse
    let pool_fq = match recruited.recruitment["numt_pool"].as_str().map(PathBuf::from).filter(|p| fs::metadata(p).is_ok_and(|m| m.len() > 0)) {
        Some(p) => p,
        None => return Ok(None),
    };
    let mut any_local_closed = 0usize;
    let mol_path = dir.join("molecules.fasta");
    let mut all_mols = parse_fasta_records(&mol_path)?;
    // Track original flat indices alongside all_mols so linearization.json updates stay exact across drops
    let mut indexed_mols: Vec<(usize, String, Vec<u8>)> = all_mols
        .drain(..)
        .enumerate()
        .map(|(i, (h, s))| (i, h, s))
        .collect();
    // (flat position, record name, ...): linearization.json is synced by name (review C37)
    let mut lin_updates: Vec<(usize, String, usize, usize)> = Vec::new();
    let mut lin_drops: Vec<(usize, String)> = Vec::new();

    for (idx, comp) in open_comps.iter().enumerate() {
        let cdir = work.join(format!("comp_{idx}_{}", comp.comp_id));
        fs::create_dir_all(&cdir)?;
        let base_fq = cdir.join("base.fastq");
        let mut bw = BufWriter::with_capacity(1 << 18, fs::File::create(&base_fq)?);
        let mut seen_id: FxHashSet<Vec<u8>> = FxHashSet::default();
        let mut base_n = 0usize;
        for rf in reads_used {
            if !rf.exists() || fs::metadata(rf)?.len() == 0 {
                continue;
            }
            let mut rd = needletail::parse_fastx_file(rf)?;
            while let Some(rec) = rd.next() {
                let rec = rec?;
                let id = rec.id().to_vec();
                if !seen_id.insert(id) {
                    continue;
                }
                let seq = rec.seq();
                let shared = crate::kmer::CanonicalKmers::new(&seq, 31)
                    .filter(|(_, km)| comp.kmers.contains(km))
                    .count();
                if shared >= 200 {
                    replicate::write_fastq_record(&mut bw, rec.id(), &seq, rec.qual())?;
                    base_n += 1;
                }
            }
        }
        bw.flush()?;
        if base_n < 3 {
            continue;
        }
        let c_chased = cdir.join("chased.fastq");
        let chase = chase_open_ends_two_rounds(
            &comp.gfa_text,
            &pool_fq,
            other_reads,
            d_mt,
            d_nuc,
            2,
            &c_chased,
        )?;
        if chase.aborted_repeat {
            log(&format!(
                "local open-circle closure skipped repeat explosion ({} reads, {} bp) on {} bp component",
                chase.reads, chase.bases, comp.bp
            ));
            continue;
        }
        if chase.reads == 0 {
            log(&format!(
                "local open-circle closure skipped: no read chased across the open ends of the {} bp component",
                comp.bp
            ));
            continue;
        }
        let mut inputs = vec![base_fq];
        inputs.push(c_chased);
        let max_graph_bases = 1_500_000u64.max(comp.bp.saturating_mul(2));
        let closed_here = try_local_k_stepdown_close(
            &inputs,
            &cdir,
            &panel,
            &panel_p,
            vet,
            5_000_000,
            max_graph_bases,
            cfg.high_error,
        )?;
        if closed_here.len() == 1 {
            let (k_used, _hdr, seq) = &closed_here[0];
            let closed_set: FxHashSet<u64> = crate::kmer::CanonicalKmers::new(seq, 31).map(|(_, km)| km).collect();
            let cov_comp = comp.kmers.iter().filter(|km| closed_set.contains(km)).count() as f64
                / (comp.kmers.len().max(1) as f64);
            if cov_comp >= 0.95 {
                let belongs = |sequence: &[u8]| {
                    let mut total = 0;
                    let mut hit = 0;
                    for (_, km) in crate::kmer::CanonicalKmers::new(sequence, 31) {
                        total += 1;
                        hit += usize::from(comp.kmers.contains(&km));
                    }
                    total > 0 && (hit as f64 / total as f64) >= 0.80
                };
                if let Some(support) = mtpt {
                    let originals = indexed_mols.iter().filter(|(_, h, seq)| !h.contains("circular=true") && belongs(seq))
                        .map(|(_, _, seq)| seq.as_slice());
                    if crate::graph_end_addback::loses_supported_tails(support, originals, seq)? {
                        log("local open-circle closure declined: it would drop a read-supported MTPT tail");
                        continue;
                    }
                }
                let mut replaced = 0usize;
                let mut drop_pos: Vec<usize> = Vec::new();
                for (pos, (orig_idx, mh, ms)) in indexed_mols.iter_mut().enumerate() {
                    if mh.contains("circular=true") {
                        continue;
                    }
                    if belongs(ms) {
                        let record = mh.split_whitespace().next().unwrap_or_default().to_string();
                        if replaced == 0 {
                            let name_tok = mh.split_whitespace().next().unwrap_or("linear.closed").to_string();
                            *mh = format!("{name_tok} circular=true length={} local_k={k_used}", seq.len());
                            *ms = seq.clone();
                            lin_updates.push((*orig_idx, record, seq.len(), *k_used));
                            replaced += 1;
                        } else {
                            lin_drops.push((*orig_idx, record));
                            drop_pos.push(pos);
                        }
                    }
                }
                for pos in drop_pos.into_iter().rev() {
                    indexed_mols.remove(pos);
                }
                if replaced > 0 {
                    log(&format!(
                        "local open-circle closure: closed {} bp open mitochondrial component -> {} bp circular=true at local k={k_used} (chased {} reads, {} bp)",
                        comp.bp, seq.len(), chase.reads, chase.bases
                    ));
                    any_local_closed += 1;
                }
            }
        }
    }

    if any_local_closed > 0 {
        let mut mw = BufWriter::new(fs::File::create(&mol_path)?);
        for (_, mh, ms) in &indexed_mols {
            writeln!(mw, ">{mh}")?;
            for chunk in ms.chunks(80) {
                mw.write_all(chunk)?;
                mw.write_all(b"\n")?;
            }
        }
        mw.flush()?;
        let lin_path = dir.join("linearization.json");
        if lin_path.exists() {
            let mut linear = read_json(&lin_path)?;
            sync_linearization_with_closed_molecules(&mut linear, &lin_updates, &lin_drops);
            write_json(&lin_path, &linear)?;
        }
    }

    let _ = cfg;
    Ok(None)
}

/// Fewest reads of a homopolymer run for the shallow uncorrected HiFi polish to judge it (the
/// noisy-read default, `hp_polish::MIN_OBSERVATIONS`, is 10: more than such a run's reads).
const SHALLOW_POLISH_MIN_OBS: u32 = 3;

/// Node depth under which a graph of self-corrected HiFi reads is polished like an uncorrected
/// shallow one: correction at a few reads keeps its solid k-mers from those reads, and a
/// homopolymer run's length is then whatever the few reads that set it held. Limnoperna fortunei
/// (PMAT2 panel, the run's first 0.13 Gbp): 9 mitochondrial reads, correction kept all 6 it
/// assembled at node depth 5 (k 101), and two runs came out short (T x6 for 7, G x12 for 13);
/// the recruited reads' majority gives the 18,516 bp of PMAT2 and HiMT, base for base.
const SHALLOW_CORRECTED_MAX_DEPTH: f64 = 10.0;

/// The depth gate's organelle threshold for `shallow_gate_retry`, in multiples of the nuclear
/// peak: half the default 3, still above the nucleus.
const SHALLOW_GATE_FOLD: f64 = 1.5;
/// Remove the large recomputable intermediates this run recorded, and return them (paths as the
/// run recorded them) with the bytes they took. Only the run's own recruitment folders are
/// looked at: `<out>/recruit/` and its `round<N>/` folders, and the same under this process's
/// staging folders (`<out>/.ovasm_run_<pid>[-n]/`, `RUN_DIR_PREFIX`; another process's are left
/// alone). In each, the files its `recruit.json` names as `numt_output` and as the read pools of
/// `source_candidates` (`mt_pt_shared_fastq`, `target_files[].fastq`), its targets' pass files
/// (`.pass.<target>.fastq`) and its `input-cache/`, each only where it lies in that folder. Other
/// runs under the same `--out` (another sample's folder, an old run's tree) are not walked. Links
/// are removed, never followed.
///
/// Kept: each organelle's recruited reads (`recruit/<organelle>.fastq`, a round's too: the reads
/// its assembly was built from, which `run` reports and `reconstruct --target-reads`,
/// `pan sharing` and graph re-assembly read again), and every other file.
///
/// A 9.2 Gb Galium aparine run kept 117 MB of these besides 183 MB of recruited reads, Carpobrotus
/// edulis (12.7 Gb of HiFi) 42 GB besides 2.1 GB, and the data disks filled with them.
///
/// What cannot be read or removed (a `recruit.json` that does not parse, a permission) is the
/// third value, one message each, and the rest is still removed: the run's results are written
/// by then, and the cleanup never fails it.
pub(crate) fn remove_intermediates(out: &Path) -> (Vec<PathBuf>, u64, Vec<String>) {
    remove_intermediates_of(out, std::process::id())
}

fn remove_intermediates_of(out: &Path, pid: u32) -> (Vec<PathBuf>, u64, Vec<String>) {
    fn size(path: &Path) -> u64 {
        match fs::symlink_metadata(path) {
            Ok(m) if m.is_dir() => fs::read_dir(path)
                .map(|entries| entries.flatten().map(|e| size(&e.path())).sum())
                .unwrap_or(0),
            Ok(m) => m.len(),
            Err(_) => 0,
        }
    }
    /// `path` names a file of `dir` itself, or of its `sub` folder.
    fn inside(dir: &Path, path: &Path, sub: Option<&str>) -> bool {
        let (Some(parent), Ok(dir)) = (path.parent(), dir.canonicalize()) else {
            return false;
        };
        let Ok(parent) = parent.canonicalize() else {
            return false;
        };
        match sub {
            None => parent == dir,
            Some(s) => parent == dir.join(s),
        }
    }
    fn recruit_dir(dir: &Path, removed: &mut Vec<PathBuf>, freed: &mut u64, errors: &mut Vec<String>) {
        let mut files: Vec<PathBuf> = Vec::new();
        if let Ok(text) = fs::read_to_string(dir.join("recruit.json")) {
            let report: Value = match serde_json::from_str(&text) {
                Ok(v) => v,
                Err(e) => {
                    errors.push(format!("cannot read {}: {e}", dir.join("recruit.json").display()));
                    Value::Null
                }
            };
            let named = |v: &Value| v.as_str().map(PathBuf::from);
            if let Some(p) = named(&report["numt_output"]).filter(|p| inside(dir, p, None)) {
                files.push(p);
            }
            let sc = &report["source_candidates"];
            if let Some(p) = named(&sc["mt_pt_shared_fastq"]).filter(|p| inside(dir, p, Some("source_candidates"))) {
                files.push(p);
            }
            for t in sc["target_files"].as_array().into_iter().flatten() {
                if let Some(p) = named(&t["fastq"]).filter(|p| inside(dir, p, Some("source_candidates"))) {
                    files.push(p);
                }
            }
            for t in report["targets"].as_array().into_iter().flatten() {
                if let Some(p) = t["name"].as_str().map(|name| crate::recruit::pass_path_of(dir, name)).filter(|p| inside(dir, p, None)) {
                    files.push(p);
                }
            }
        }
        files.sort();
        files.dedup();
        for p in files {
            if let Ok(m) = fs::symlink_metadata(&p) {
                if !m.is_dir() {
                    match fs::remove_file(&p) {
                        Ok(()) => {
                            *freed += m.len();
                            removed.push(p);
                        }
                        Err(e) => errors.push(format!("cannot remove {}: {e}", p.display())),
                    }
                }
            }
        }
        let cache = dir.join("input-cache");
        if fs::symlink_metadata(&cache).is_ok_and(|m| m.is_dir()) {
            let bytes = size(&cache);
            match fs::remove_dir_all(&cache) {
                Ok(()) => {
                    *freed += bytes;
                    removed.push(cache);
                }
                Err(e) => errors.push(format!("cannot remove {}: {e}", cache.display())),
            }
        }
    }
    fn run_tree(top: &Path, removed: &mut Vec<PathBuf>, freed: &mut u64, errors: &mut Vec<String>) {
        let recruit = top.join("recruit");
        if !fs::symlink_metadata(&recruit).is_ok_and(|m| m.is_dir()) {
            return;
        }
        recruit_dir(&recruit, removed, freed, errors);
        let entries = match fs::read_dir(&recruit) {
            Ok(entries) => entries,
            Err(e) => {
                errors.push(format!("cannot list {}: {e}", recruit.display()));
                return;
            }
        };
        let mut rounds: Vec<PathBuf> = entries
            .flatten()
            .filter(|e| {
                let name = e.file_name();
                let name = name.to_string_lossy();
                name.strip_prefix("round").is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
                    && e.file_type().is_ok_and(|t| t.is_dir())
            })
            .map(|e| e.path())
            .collect();
        rounds.sort();
        for r in rounds {
            recruit_dir(&r, removed, freed, errors);
        }
    }
    let (mut removed, mut freed, mut errors) = (Vec::new(), 0u64, Vec::new());
    if !out.is_dir() {
        return (removed, freed, errors);
    }
    run_tree(out, &mut removed, &mut freed, &mut errors);
    let own = format!("{RUN_DIR_PREFIX}{pid}");
    let entries = match fs::read_dir(out) {
        Ok(entries) => entries,
        Err(e) => {
            errors.push(format!("cannot list {}: {e}", out.display()));
            return (removed, freed, errors);
        }
    };
    let mut staged: Vec<PathBuf> = entries
        .flatten()
        .filter(|e| {
            let name = e.file_name();
            let name = name.to_string_lossy();
            (name == own.as_str()
                || name.strip_prefix(own.as_str()).and_then(|r| r.strip_prefix('-')).is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit())))
                && e.file_type().is_ok_and(|t| t.is_dir())
        })
        .map(|e| e.path())
        .collect();
    staged.sort();
    for dir in staged {
        // an attempt's folder: its own recruitment, and an organelle's folder in it
        run_tree(&dir, &mut removed, &mut freed, &mut errors);
        match fs::read_dir(&dir) {
            Ok(entries) => {
                for e in entries.flatten() {
                    if e.file_type().is_ok_and(|t| t.is_dir()) {
                        run_tree(&e.path(), &mut removed, &mut freed, &mut errors);
                    }
                }
            }
            Err(e) => errors.push(format!("cannot list {}: {e}", dir.display())),
        }
    }
    (removed, freed, errors)
}

/// After a run: when its `result.json` status is `complete` or `partial` and intermediates are not
/// kept, remove them (`remove_intermediates`) and list them in `summary.json` as
/// `intermediates_removed` (the report still names the paths they had). A `failed` or
/// `no_molecule` run keeps everything for debugging. Returns the bytes removed.
///
/// The run's results are written by then: what goes wrong here (a report that does not parse, a
/// file that cannot be removed or rewritten) is a warning on stderr and, where summary.json can
/// take it, an `errors` list beside the removed paths; the run still ends as it did.
pub(crate) fn finish_intermediates(out: &Path, status: &str, keep: bool) -> u64 {
    if keep || !matches!(status, "complete" | "partial") {
        return 0;
    }
    let (removed, freed, mut errors) = remove_intermediates(out);
    if removed.is_empty() && errors.is_empty() {
        return 0;
    }
    let summary = out.join("summary.json");
    if let Ok(text) = fs::read_to_string(&summary) {
        match serde_json::from_str::<Value>(&text) {
            Ok(mut report) => {
                if let Some(map) = report.as_object_mut() {
                    let mut entry = json!({
                        "paths": removed.iter().map(|p| path_str(p)).collect::<Vec<_>>(),
                        "bytes": freed,
                        "kept_with": "--keep-intermediates",
                    });
                    if !errors.is_empty() {
                        entry["errors"] = json!(errors);
                    }
                    map.insert("intermediates_removed".into(), entry);
                    if let Err(e) = write_json(&summary, &report) {
                        errors.push(format!("{e:#}"));
                    }
                }
            }
            Err(e) => errors.push(format!("cannot read {}: {e}", summary.display())),
        }
    }
    for e in &errors {
        eprintln!("[ovasm] warning: removing the recruitment intermediates: {e}");
    }
    freed
}

/// Where a staged run (`staged_run`) makes its attempts: `<out>/.ovasm_run_<pid>[-n]/`, a folder
/// the run creates itself (never one that was there before it) and removes when it is done.
const RUN_DIR_PREFIX: &str = ".ovasm_run_";
/// Results of an organelle folder that one left there by an earlier run (or an earlier k) must
/// not pass for this run's: `GraphAttempts::attempt` deletes them before it assembles (the
/// partial FASTA and the backbone graph too, which `linearize` and `assemble` would otherwise
/// leave when they write none), and `publish_attempt` deletes those the attempt kept has none of,
/// through the same `clear_stale_results`.
const STALE_RESULTS: [&str; 6] = [
    "molecules.fasta",
    "molecules.configurations.fasta",
    "molecules.partial.fasta",
    "assembly.filtered.gfa",
    "assembly.backbone.gfa",
    "components.json",
];
/// Delete the `STALE_RESULTS` of `dir` that `keep` does not name, where `Path::exists` finds them
/// (a dangling link is left, in place and when published alike).
fn clear_stale_results(dir: &Path, keep: impl Fn(&str) -> bool) -> Result<()> {
    for n in STALE_RESULTS {
        let p = dir.join(n);
        if !keep(n) && p.exists() {
            fs::remove_file(&p)?;
        }
    }
    Ok(())
}
/// Folders whose entries a run replaces whole when it writes them (`replicates/<letter>`): an
/// earlier entry of the same name in `--out` goes when the attempt kept has its own; any other
/// entry there (a file someone put in, an earlier run's other replicate) stays.
const REPLACED_DIRS: [&str; 1] = ["replicates"];

/// Make the run's own folder under `out` (`RUN_DIR_PREFIX`). `create_dir` fails on an existing
/// one (a crashed run of the same process number), which is then left alone and the next name tried.
fn make_run_dir(out: &Path) -> Result<PathBuf> {
    let pid = std::process::id();
    let mut n = 0u32;
    loop {
        let name = if n == 0 { format!("{RUN_DIR_PREFIX}{pid}") } else { format!("{RUN_DIR_PREFIX}{pid}-{n}") };
        let d = out.join(name);
        match fs::create_dir(&d) {
            Ok(()) => return Ok(d),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => n += 1,
            Err(e) => return Err(e).with_context(|| format!("creating {}", d.display())),
        }
    }
}

/// Every file (or symlink) and every folder under `dir`, by relative path.
fn entries_under(dir: &Path) -> Result<(Vec<PathBuf>, Vec<PathBuf>)> {
    fn walk(root: &Path, rel: &Path, files: &mut Vec<PathBuf>, dirs: &mut Vec<PathBuf>) -> Result<()> {
        for e in fs::read_dir(root.join(rel))? {
            let e = e?;
            let r = rel.join(e.file_name());
            if e.file_type()?.is_dir() {
                dirs.push(r.clone());
                walk(root, &r, files, dirs)?;
            } else {
                files.push(r);
            }
        }
        Ok(())
    }
    let (mut files, mut dirs) = (Vec::new(), Vec::new());
    walk(dir, Path::new(""), &mut files, &mut dirs)?;
    Ok((files, dirs))
}

/// The attempt folder and `--out` as reports name them: as given (no trailing `/`), and resolved
/// when that differs; the longer first.
fn path_names(from: &Path, to: &Path) -> Vec<(String, String)> {
    let name = |p: &Path| p.to_string_lossy().trim_end_matches('/').to_string();
    let mut v = vec![(name(from), name(to))];
    if let (Ok(a), Ok(b)) = (fs::canonicalize(from), fs::canonicalize(to)) {
        let resolved = (name(&a), name(&b));
        if resolved != v[0] {
            v.insert(0, resolved);
        }
    }
    v
}

fn repoint_value(v: &mut Value, names: &[(String, String)]) {
    match v {
        Value::String(s) => {
            for (a, b) in names {
                if s.contains(a.as_str()) {
                    *s = s.replace(a.as_str(), b);
                }
            }
        }
        Value::Array(a) => a.iter_mut().for_each(|x| repoint_value(x, names)),
        Value::Object(m) => m.values_mut().for_each(|x| repoint_value(x, names)),
        _ => {}
    }
}

/// Point the reports of an attempt made in `from` at `to`, where it will be published: in every
/// `*.json` file under `from` and in the returned report, the paths of `from` become those of
/// `to`; nothing else in them changes, so they read as a run made in `to` would have written them.
fn repoint_reports(from: &Path, to: &Path, report: &mut Value) -> Result<()> {
    let names = path_names(from, to);
    let esc = |s: &str| {
        let q = serde_json::to_string(s).expect("a string serializes");
        q[1..q.len() - 1].to_string()
    };
    let escaped: Vec<(String, String)> = names.iter().map(|(a, b)| (esc(a), esc(b))).collect();
    for f in entries_under(from)?.0 {
        let p = from.join(&f);
        if !p.extension().is_some_and(|x| x == "json") || fs::symlink_metadata(&p)?.file_type().is_symlink() {
            continue;
        }
        let text = fs::read_to_string(&p).with_context(|| format!("reading {}", p.display()))?;
        let mut new = text.clone();
        for (a, b) in &escaped {
            new = new.replace(a.as_str(), b);
        }
        if new != text {
            fs::write(&p, new)?;
        }
    }
    repoint_value(report, &names);
    Ok(())
}

/// Move the files of the attempt made in `from` into `out` at the same relative paths, leaving
/// `out` as a run made in place would: a file of the same path is replaced, an earlier
/// `STALE_RESULTS` file the attempt has none of is deleted (`clear_stale_results`, as the
/// attempt deletes it in place), an earlier entry of a `REPLACED_DIRS` folder is replaced whole
/// when the attempt has an entry of that name. Nothing else in `out` (a file another process put
/// there, an earlier result of another name, the other attempt) is moved or deleted. The folders
/// are made before anything is deleted, so a path that cannot take them (a file where a folder
/// goes) stops the publishing with `out` as it was. `from`, left with empty folders only, is
/// removed.
fn publish_attempt(from: &Path, out: &Path) -> Result<()> {
    let (files, dirs) = entries_under(from)?;
    for d in &dirs {
        fs::create_dir_all(out.join(d)).with_context(|| format!("publishing {}: making {}", from.display(), out.join(d).display()))?;
    }
    clear_stale_results(out, |n| fs::symlink_metadata(from.join(n)).is_ok())?;
    for d in REPLACED_DIRS {
        let Ok(entries) = fs::read_dir(from.join(d)) else {
            continue;
        };
        for e in entries.flatten() {
            let earlier = out.join(d).join(e.file_name());
            let ours_is_dir = e.file_type().is_ok_and(|t| t.is_dir());
            match fs::symlink_metadata(&earlier) {
                Ok(m) if m.is_dir() && ours_is_dir => {
                    // the folder was made (or found) above: empty it of what an earlier run left;
                    // the run's own subfolders are made again below
                    for x in fs::read_dir(&earlier)?.flatten() {
                        let p = x.path();
                        if fs::symlink_metadata(&p).is_ok_and(|m| m.is_dir()) {
                            fs::remove_dir_all(&p)?;
                        } else {
                            fs::remove_file(&p)?;
                        }
                    }
                }
                Ok(m) if m.is_dir() => fs::remove_dir_all(&earlier)?,
                Ok(_) if !ours_is_dir => fs::remove_file(&earlier)?,
                _ => {}
            }
        }
    }
    for d in &dirs {
        fs::create_dir_all(out.join(d))?;
    }
    for f in &files {
        let dst = out.join(f);
        fs::rename(from.join(f), &dst).with_context(|| format!("moving {} to {}", from.join(f).display(), dst.display()))?;
    }
    fs::remove_dir_all(from)?;
    Ok(())
}

/// A run made in its own attempt folders and published into `out` only when it is done
/// (`shallow_gate_retry`). The first attempt is made in `<run dir>/default_gate`; when `second`
/// asks for another (given the first's report and `<run dir>/lower_gate`), `keep_second` tells
/// which stays. The kept attempt's reports are pointed at `out` (`repoint_reports`) and its files
/// moved there (`publish_attempt`); the other attempt's folder and the run folder, both made by
/// this run, are deleted. Until then `out` is not written: when the first attempt fails, `out` is
/// as it was before the run and the failed attempt's files stay in its folder for a look. Both
/// folders exist before their attempt starts (the disk under them is asked for room for the read
/// cache). The report kept, and what came of the second attempt.
fn staged_run(
    out: &Path,
    first: impl FnOnce(&Path) -> Result<Value>,
    second: impl FnOnce(&Value, &Path) -> Option<Result<Value>>,
    keep_second: impl Fn(&Value, &Value) -> bool,
) -> Result<(Value, Retry)> {
    let run_dir = make_run_dir(out)?;
    let (d1, d2) = (run_dir.join("default_gate"), run_dir.join("lower_gate"));
    fs::create_dir(&d1)?;
    fs::create_dir(&d2)?;
    let a = match first(&d1) {
        Ok(v) => v,
        Err(e) => {
            log(&format!(
                "{} is as it was before this run; the failed attempt's files are kept in {}",
                out.display(),
                d1.display()
            ));
            return Err(e);
        }
    };
    let (mut report, winner, loser, retry) = match second(&a, &d2) {
        Some(Ok(b)) if keep_second(&a, &b) => (b, &d2, &d1, Retry::KeptSecond),
        Some(Ok(_)) => (a, &d1, &d2, Retry::KeptFirst),
        Some(Err(e)) => (a, &d1, &d2, Retry::Failed { disk_full: disk_full(&e), error: format!("{e:#}") }),
        None => (a, &d1, &d2, Retry::NotRun),
    };
    repoint_reports(winner, out, &mut report)?;
    publish_attempt(winner, out)?;
    // the result is published: a folder of this run's that cannot be removed is named, not an error
    if let Err(e) = fs::remove_dir_all(loser) {
        log(&format!("{} not removed: {e}", loser.display()));
    }
    if fs::remove_dir(&run_dir).is_err() {
        log(&format!("{} kept: it holds files this run did not write", run_dir.display()));
    }
    Ok((report, retry))
}

/// What came of the second attempt of a `staged_run`.
#[derive(Debug, Clone, PartialEq)]
enum Retry {
    /// Not asked for (the first attempt left no linear molecule).
    NotRun,
    KeptFirst,
    KeptSecond,
    /// The second attempt failed and the first stays; `disk_full` when it ran out of disk (the
    /// two attempts' recruited reads stand on the disk together until one is chosen), which says
    /// nothing of what the lower gate would have done.
    Failed { disk_full: bool, error: String },
}

/// Whether an error is a full disk (ENOSPC), in the error itself or in the message of a step.
fn disk_full(e: &anyhow::Error) -> bool {
    e.chain().any(|c| c.downcast_ref::<std::io::Error>().is_some_and(|io| io.raw_os_error() == Some(28)))
        || format!("{e:#}").contains("No space left on device")
}

/// Whether the lower-gate attempt `second` replaces `first` (`shallow_gate_retry`): not when it
/// failed (`status` failed_*), not when its molecules add up to fewer bases than the first's (a
/// small circle closed at the lower gate does not replace a longer linear molecule), and then
/// only when it leaves fewer linear molecules.
fn prefer_retry(first: &Value, second: &Value) -> bool {
    let failed = |v: &Value| v["status"].as_str().is_some_and(|s| s.starts_with("failed"));
    let bases = |v: &Value| -> u64 { v["lengths"].as_array().into_iter().flatten().filter_map(Value::as_u64).sum() };
    let (Some(open), Some(left)) = (linear_molecules(first), linear_molecules(second)) else {
        return false;
    };
    !failed(second) && bases(second) >= bases(first) && left < open
}

fn linear_molecules(report: &Value) -> Option<usize> {
    let c = report["circular"].as_array()?;
    if c.is_empty() {
        return None;
    }
    Some(c.iter().filter(|v| v.as_bool() == Some(false)).count())
}

/// Whether a run of one organelle goes through `shallow_gate_retry`: HiFi reads, gated
/// whole-genome recruitment by seeds at the default fold (no `--extend-gate-fold`).
fn shallow_retry_applies(cfg: &RunConfig) -> bool {
    cfg.read_type == ReadType::Hifi
        && cfg.gated_recruit
        && cfg.recruit_gate_fold.is_none()
        && cfg.read_set == ReadSet::WholeGenome
        && cfg.recruit != RecruitBy::Discover
}

/// The most linear molecules a first attempt may leave for `shallow_gate_retry` to try the lower
/// gate. The retry is for one organelle whose reads stand below the gate over a stretch, which
/// leaves one or two molecules open (Ceratobasidium cereale 1, Alnus glutinosa 2: kept in
/// freeze-1124-v8); a first attempt with many open molecules is a large, fragmented genome, and the
/// lower gate kept none of them (Inga laurina 3, Carex depauperata 3, Athalia rosae 7, Musa 37)
/// while it repeats the whole recruitment: Larix sibirica (`run hifi --organelle mitochondrion`,
/// 8 threads, freeze-1124-v8) left 31 linear molecules after 60 passes and ~10 h, and the second
/// recruitment ran into the 12 h limit, so nothing was published.
const SHALLOW_RETRY_MAX_LINEAR: usize = 4;

/// What `shallow_gate_retry` does after the first attempt, by its linear molecules.
#[derive(Debug, PartialEq)]
enum RetryPlan {
    /// No molecule open: nothing to retry.
    NotNeeded,
    /// More than `SHALLOW_RETRY_MAX_LINEAR` open: no retry, recorded in summary.json.
    TooManyLinear,
    Retry,
}

fn shallow_retry_plan(linear: usize) -> RetryPlan {
    match linear {
        0 => RetryPlan::NotNeeded,
        n if n > SHALLOW_RETRY_MAX_LINEAR => RetryPlan::TooManyLinear,
        _ => RetryPlan::Retry,
    }
}

/// One organelle, HiFi reads, gated recruitment at the default fold (`shallow_retry_applies`):
/// when the assembly leaves a molecule linear, recruit and assemble once more with the gate at
/// `SHALLOW_GATE_FOLD` times the nuclear peak, and keep that only if it leaves fewer linear
/// molecules (`prefer_retry`). The gate is a single depth for the whole organelle, but an
/// organelle's depth along its length is not one depth: Ceratobasidium cereale (PMAT2 panel, v3
/// draw, fungus; NCBI MT887630.1, 153,061 bp): the reads stand 30-40x over most of it and
/// 15-19x over 77-99 kb, the nucleus 8x, the gate 24x; recruitment stopped at both edges of the
/// shallow stretch and the molecule came out linear, 134,194 bp. At 12x the shallow stretch's
/// reads joined and it closed, 156,349 bp circular. Nothing changes when the first assembly
/// closes (no retry runs), when a fold was given (`--extend-gate-fold`), or for both organelles
/// at once (the plastid's reads stand in the nucleus' depth range only as its insertions there,
/// and a run of both keeps the default gate). Each attempt, recruitment included, is made in a
/// folder of its own and only the one kept is published into `--out` (`staged_run`): the two
/// never share a path, nothing is moved aside or told apart afterwards, and what else is in
/// `--out` is never moved or deleted.
fn shallow_gate_retry(
    cfg: &RunConfig,
    organelle: &'static str,
    sr_min_graph_bases: Option<u64>,
    experimental_deep_bubble_fraction: Option<f64>,
    pooled_phase: crate::assemble::PooledPhaseInput<'_>,
) -> Result<Value> {
    let attempt = |dir: &Path, fold: Option<f64>| -> Result<Value> {
        let mut c = cfg.clone();
        c.out = dir.to_path_buf();
        c.recruit_gate_fold = fold;
        if fold.is_some() {
            // a --recruit-cache must be a new folder for each recruitment
            c.recruit_cache = cfg.recruit_cache.as_deref().map(lower_gate_cache);
        }
        let mut files = BTreeMap::new();
        let mut gate = c.shared_depth_gate.clone();
        // one organelle: no finished plastid, the plastid bait unused (as in `run`'s one-organelle path)
        let mut plastid_bait = crate::graph_end_addback::Words::default();
        let mut recruited = recruit_all(&c, &[organelle], &mut files, &mut gate, &mut plastid_bait)?;
        let r = recruited.remove(organelle).expect("one entry per organelle")?;
        assemble_organelle(&c, organelle, &r, &c.out, files, sr_min_graph_bases, experimental_deep_bubble_fraction, pooled_phase, &[], gate.as_deref(), None, None, None)
    };
    let mut open = 0;
    let mut skipped = false;
    let (mut report, retry) = staged_run(
        &cfg.out,
        |dir| attempt(dir, None),
        |first, dir| {
            open = linear_molecules(first).unwrap_or(0);
            match shallow_retry_plan(open) {
                RetryPlan::NotNeeded => return None,
                RetryPlan::TooManyLinear => {
                    skipped = true;
                    log(&format!(
                        "{organelle}: {open} linear molecule(s) at the default gate, more than \
                         {SHALLOW_RETRY_MAX_LINEAR}: no lower-gate retry (it is for one shallow stretch)"
                    ));
                    return None;
                }
                RetryPlan::Retry => {}
            }
            log(&format!(
                "{organelle}: {open} linear molecule(s) at the default gate: recruiting again at {SHALLOW_GATE_FOLD}x the nuclear peak"
            ));
            let second = attempt(dir, Some(SHALLOW_GATE_FOLD));
            if let Err(e) = &second {
                if disk_full(e) {
                    log(&format!(
                        "{organelle}: the lower-gate attempt ran out of disk ({e:#}); the first attempt stays \
                         for want of room, not because the lower gate did no better"
                    ));
                } else {
                    log(&format!("{organelle}: at the lower gate failed: {e:#}; the first attempt stays"));
                }
            }
            Some(second)
        },
        |first, second| {
            let keep = prefer_retry(first, second);
            log(&format!(
                "{organelle}: at the lower gate {} linear molecule(s) of {}; {}",
                linear_molecules(second).map_or("no".into(), |n| n.to_string()),
                second["molecules"],
                if keep { "kept" } else { "the first attempt stays" }
            ));
            keep
        },
    )?;
    let note = match &retry {
        Retry::NotRun if skipped => Some(json!({"skipped": "too_many_linear", "first_linear_molecules": open, "max_linear": SHALLOW_RETRY_MAX_LINEAR})),
        Retry::NotRun => None,
        Retry::KeptSecond => Some(json!({"fold": SHALLOW_GATE_FOLD, "first_linear_molecules": open, "kept": true})),
        Retry::KeptFirst => Some(json!({"fold": SHALLOW_GATE_FOLD, "first_linear_molecules": open, "kept": false})),
        Retry::Failed { disk_full, error } => Some(json!({
            "fold": SHALLOW_GATE_FOLD, "first_linear_molecules": open, "kept": false,
            "second_attempt_failed": error, "disk_full": disk_full,
        })),
    };
    if let Some(note) = note {
        report["shallow_gate_retry"] = note;
        write_json(&cfg.out.join("summary.json"), &report)?;
    }
    Ok(report)
}

/// The `--recruit-cache` of the lower-gate attempt: `<cache>.lower_gate` beside the one given
/// (each recruitment needs a new folder, `replay::Replay::new`).
fn lower_gate_cache(cache: &Path) -> PathBuf {
    let mut name = cache.file_name().map(|n| n.to_os_string()).unwrap_or_else(|| "cache".into());
    name.push(".lower_gate");
    cache.with_file_name(name)
}

const GRAPH_END_ADDBACK_DIR: &str = "graph-end-addback";
const CROSS_MOLECULE_ADDBACK_DIR: &str = "cross-molecule-addback";

/// The files whose sequence counts as represented when unplaced graph segments are exported:
/// the representatives and their reported configurations (`linearize` writes both).
fn represented_fastas(molecules: &Path) -> [PathBuf; 2] {
    [molecules.to_path_buf(), crate::linearize::configuration_fasta_path(molecules)]
}
const MAX_MTPT_ADDBACK_ROUNDS: usize = 4;

fn addback_walks(dir: &Path, g: &crate::evidence::Graph) -> Result<Vec<(Vec<crate::evidence::Oriented>, bool)>> {
    let linear = read_json(&dir.join("linearization.json"))?;
    let index: BTreeMap<_, _> = g.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    let oriented = |s: &str| {
        let name = s.strip_suffix(['+', '-'])?;
        Some((*index.get(name)?, s.ends_with('+')))
    };
    Ok(molecules_of(&linear).into_iter().filter_map(|m| {
        let walk = m["path"].as_str()?.split_whitespace().map(oriented).collect::<Option<Vec<_>>>()?;
        Some((walk, m["circular"].as_bool()?))
    }).collect())
}

/// Fingerprint the representative paths and sequences, not downstream FASTA annotations.
/// `solve chromosomes` adds chromosome/conformation/share to each header in place.
fn representative_digest(path: &Path) -> Result<String> {
    use sha2::{Digest, Sha256};
    let mut hash = Sha256::new();
    for (header, seq) in parse_fasta_records(path)? {
        let fields = |key| header.split_whitespace().find_map(|field| field.strip_prefix(key)).unwrap_or("");
        let path = fields("path=").as_bytes();
        hash.update([u8::from(fields("circular=") == "true")]);
        hash.update((path.len() as u64).to_le_bytes());
        hash.update(path);
        hash.update((seq.len() as u64).to_le_bytes());
        hash.update(seq);
    }
    Ok(format!("{:x}", hash.finalize()))
}

fn finalize_graph_end_addback(dir: &Path, status: &str) -> Result<()> {
    let audit_path = dir.join(GRAPH_END_ADDBACK_DIR).join("rescue.json");
    let mut audit = read_json(&audit_path)?;
    let fasta = dir.join("molecules.fasta");
    let final_digest = (status == "assembled" && fasta.is_file())
        .then(|| representative_digest(&fasta)).transpose()?;
    let matches = final_digest.as_deref().zip(audit["retry_representative_sha256"].as_str())
        .is_some_and(|(a, b)| a == b);
    audit["kept"] = json!(matches);
    audit["representative_superseded"] = json!(final_digest.is_some() && !matches);
    audit["final_representative_sha256"] = json!(final_digest);
    write_json(&audit_path, &audit)
}

fn protein_seeds_profile(out: &Path) -> Option<Value> {
    let text = fs::read_to_string(out.join("protein-seeds/protein_seeds.json")).ok()?;
    let v: Value = serde_json::from_str(&text).ok()?;
    Some(json!({
        "elapsed_seconds": v["elapsed_seconds"],
        "cpu_seconds": v["cpu_seconds"],
        "stage_peak_rss_mb": v["stage_peak_rss_mb"],
        "peak_rss_mb": v["peak_rss_mb"],
        "stages": v["stages"],
    }))
}

fn add_back_at_graph_ends(
    cfg: &RunConfig,
    attempts: &GraphAttempts<'_>,
    initial: &Outcome,
    plastid: &FinishedPlastid<'_>,
    partial: Option<&Path>,
    bases: u64,
    mtpt_only: bool,
    mtpt_min_reads: usize,
) -> Result<Option<(Outcome, Vec<PathBuf>)>> {
    let sub = attempts.dir.join(GRAPH_END_ADDBACK_DIR);
    let mut chosen = add_back_graph_end_round(cfg, attempts, initial, plastid, partial, bases, bases, &sub, mtpt_only, mtpt_min_reads)?;
    let mut used = 0;
    let mut rounds = 1;
    while let Some((outcome, reads, mtpt, added)) = chosen.as_ref() {
        used += added;
        if !mtpt || outcome.open_ends == 0 || rounds >= MAX_MTPT_ADDBACK_ROUNDS { break; }
        // All rounds share the original add-back budget, and a read ID already
        // assembled in an earlier round cannot contribute again in a later round.
        let remaining = bases.saturating_sub((used as f64 / crate::tip_rescue::MAX_SHARE).ceil() as u64);
        if remaining == 0 { break; }
        let next = sub.join(format!("round-{}", rounds + 1));
        let next_attempt = GraphAttempts { reads, ..*attempts };
        let Some(retry) = add_back_graph_end_round(
            cfg, &next_attempt, outcome, plastid, partial, bases, remaining, &next, true, mtpt_min_reads,
        )? else { break; };
        let mut summary = read_json(&sub.join("rescue.json"))?;
        let accepted = read_json(&next.join("rescue.json"))?;
        rounds += 1;
        summary["rounds"] = rounds.into();
        for field in ["retry_representative_sha256", "dead_ends_after", "circular_bases_after", "endpoints_after"] {
            summary[field] = accepted[field].clone();
        }
        write_json(&sub.join("rescue.json"), &summary)?;
        chosen = Some(retry);
    }
    Ok(chosen.map(|(outcome, reads, _, _)| (outcome, reads)))
}

#[allow(clippy::too_many_arguments)]
fn add_back_graph_end_round(
    cfg: &RunConfig,
    attempts: &GraphAttempts<'_>,
    initial: &Outcome,
    plastid: &FinishedPlastid<'_>,
    partial: Option<&Path>,
    bases: u64,
    budget_basis: u64,
    sub: &Path,
    mtpt_only: bool,
    mtpt_min_reads: usize,
) -> Result<Option<(Outcome, Vec<PathBuf>, bool, u64)>> {
    let graph_name = if attempts.filter.is_some() { "assembly.filtered.gfa" } else { "assembly.gfa" };
    let graph = parse_gfa(&attempts.dir.join(graph_name))?;
    let ends = crate::graph_end_addback::ends(&graph);
    if ends.is_empty() { return Ok(None); }
    let mut pools = plastid.pools.to_vec();
    pools.extend(partial.map(Path::to_path_buf));
    pools.retain(|p| p.is_file());
    let mut blocked = plastid.words.clone();
    if plastid.plastid_pool.is_file() {
        crate::graph_end_addback::mask_plastid_pool(
            &graph, &ends, &mut blocked, &plastid.bait, &plastid.calibration, &plastid.plastid_pool,
        )?;
    } else {
        blocked.extend(plastid.bait.iter().copied());
    }
    let depth = (bases as f64 / initial.total_length.max(1) as f64)
        .min(cfg.recruit_max_depth.unwrap_or(f64::INFINITY))
        .min(cfg.recruit_depth.unwrap_or(f64::INFINITY));
    // An MTPT-only round (narrow rescue kept, or a later round) without an MTPT end has nothing
    // to collect: leave no audit directory, so such runs keep the files they had before.
    if mtpt_only && !crate::graph_end_addback::has_mtpt_tips(&graph, &ends, &blocked) {
        return Ok(None);
    }
    fs::create_dir_all(sub)?;
    let rescued = sub.join("reads.fastq");
    let report = crate::graph_end_addback::collect(
        &graph, &ends, &blocked, &pools, attempts.reads, depth, budget_basis, &rescued, mtpt_only,
        mtpt_min_reads,
    )?;
    let mut audit = json!({"selection": report, "target_depth": depth, "rounds": 0, "kept": false});
    log(&format!(
        "graph-end add-back: {} ends, {} anchored reads, {} concordant reads; {} reads ({} bp, cap {} bp) retained at {} ends ({} MTPT)",
        report.open_ends, report.anchored_reads, report.supported_reads, report.reads,
        report.bases, report.cap_bases, report.supported_ends, report.mtpt_supported_ends,
    ));
    if report.reads == 0 {
        write_json(&sub.join("rescue.json"), &audit)?;
        return Ok(None);
    }
    let mut with = attempts.reads.to_vec();
    with.push(rescued);
    let mut retry = GraphAttempts { reads: &with, dir: sub, rescued_repeat_copies: true, ..*attempts };
    audit["rounds"] = 1.into();
    let outcome = match retry.attempt(Some(initial.k)) {
        Ok(outcome) => outcome,
        Err(err) => {
            log(&format!("graph-end add-back retry failed; initial assembly retained: {err:#}"));
            audit["error"] = format!("{err:#}").into();
            write_json(&sub.join("rescue.json"), &audit)?;
            return Ok(None);
        }
    };
    let mut kept = false;
    if outcome.accepted() && outcome.open_ends <= initial.open_ends {
        let after_graph = parse_gfa(&sub.join(graph_name))?;
        let after_ends = crate::graph_end_addback::ends(&after_graph);
        let before = parse_fasta_records(&attempts.dir.join("molecules.fasta"))?;
        let after = parse_fasta_records(&sub.join("molecules.fasta"))?;
        let extended = crate::graph_end_addback::extended_ends(&graph, &ends, &blocked, &report, &before, &after);
        let walks = addback_walks(attempts.dir, &graph)?;
        // In an MTPT round, a previous adjacency the retry still reports as one of its
        // configurations is not lost: Carex laevigata closed both MTPT ends into one 1.63 Mb
        // unitig and kept the old repeat exit only in configuration 1.2.1.
        let mut family = after.clone();
        let configurations = sub.join("molecules.configurations.fasta");
        if report.mtpt_supported_ends > 0 && configurations.is_file() {
            family.extend(parse_fasta_records(&configurations)?);
        }
        let lost = crate::graph_end_addback::lost_junctions(&graph, &walks, &family);
        kept = !extended.is_empty() && lost.is_empty()
            && crate::graph_end_addback::preserves_mitochondrion_with(
                &before, &after, &blocked,
                report.mtpt_supported_ends > 0 && outcome.open_ends < initial.open_ends,
            );
        audit["extended_ends"] = json!(extended);
        audit["lost_junctions"] = json!(lost);
        audit["endpoints_after"] = after_ends.len().into();
    }
    log(&format!("graph-end add-back retry: {} GFA dead ends, {} circular bp; {}",
        outcome.open_ends, outcome.circular_bases,
        if kept { "kept" } else { "initial assembly retained" }));
    audit["dead_ends_after"] = outcome.open_ends.into();
    audit["circular_bases_after"] = outcome.circular_bases.into();
    audit["retry_accepted"] = kept.into();
    if kept {
        audit["retry_representative_sha256"] = json!(representative_digest(&sub.join("molecules.fasta"))?);
    }
    write_json(&sub.join("rescue.json"), &audit)?;
    if !kept { return Ok(None); }
    install_addback_attempt(sub, attempts.dir, graph_name)?;
    Ok(Some((outcome, with, report.mtpt_supported_ends > 0, report.bases)))
}

fn install_addback_attempt(sub: &Path, dir: &Path, graph_name: &str) -> Result<()> {
    // Linearization stores absolute FASTA paths; update them before installation.
    let linear_path = sub.join("linearization.json");
    let mut linear = read_json(&linear_path)?;
    let evidence_path = sub.join("evidence.json");
    let mut evidence = read_json(&evidence_path)?;
    evidence["graph"] = json!(path_str(&dir.join(graph_name)));
    write_json(&evidence_path, &evidence)?;
    linear["graph"] = evidence["graph"].clone();
    linear["evidence"] = json!(path_str(&dir.join("evidence.json")));
    for (key, file) in [
        ("configurations_fasta", "molecules.configurations.fasta"),
        ("partial_fasta", "molecules.partial.fasta"),
    ] {
        if linear[key].is_string() {
            linear[key] = json!(path_str(&dir.join(file)));
        }
    }
    write_json(&linear_path, &linear)?;
    for f in ATTEMPT_FILES {
        let (from, to) = (sub.join(f), dir.join(f));
        if from.exists() { fs::rename(&from, &to)?; }
        else if to.exists() { fs::remove_file(&to)?; }
    }
    Ok(())
}

fn add_back_cross_molecule_span(
    attempts: &GraphAttempts<'_>,
    initial: &Outcome,
    plastid: &crate::graph_end_addback::Words,
    pool: &Path,
    bases: u64,
) -> Result<Option<(Outcome, Vec<PathBuf>)>> {
    use crate::cross_molecule_addback::{collect, MAX_POOL_BYTES};
    if !(2..=6).contains(&initial.molecules)
        || initial.open_ends != 0
        || initial.circular_bases != initial.molecule_bases
        || initial.molecule_bases > 2_000_000
        || fs::metadata(pool)?.len() > MAX_POOL_BYTES
    {
        return Ok(None);
    }
    let before_path = attempts.dir.join("molecules.fasta");
    let before = parse_fasta_records(&before_path)?;
    let sub = attempts.dir.join(CROSS_MOLECULE_ADDBACK_DIR);
    fs::create_dir_all(&sub)?;
    let rescued = sub.join("reads.fastq");
    let cap = (bases.saturating_mul(16) / 100).min(20_000_000);
    let Some(selected) = collect(&before, plastid, pool, attempts.reads, &rescued, cap)? else {
        return Ok(None);
    };
    log(&format!(
        "cross-molecule add-back: {} spanning reads, {} bp interval, {} reads ({} bp) retained",
        selected.witnesses, selected.span_bp, selected.reads, selected.bases,
    ));
    let mut with = attempts.reads.to_vec();
    with.push(rescued);
    let mut retry = GraphAttempts {
        reads: &with, dir: &sub, rescued_repeat_copies: true, ..*attempts
    };
    let mut audit = json!({
        "spanning_reads": selected.witnesses, "span_bp": selected.span_bp,
        "added_reads": selected.reads, "added_bases": selected.bases,
        "spanning_read_ids": selected.witness_ids,
        "novel_words": selected.novel.len(), "kept": false,
    });
    let ladder = match k_ladder(&mut retry, true, Some(initial.k)) {
        Ok(ladder) => ladder,
        Err(error) => {
            log(&format!("cross-molecule add-back retry failed: {error:#}"));
            audit["error"] = json!(format!("{error:#}"));
            write_json(&sub.join("rescue.json"), &audit)?;
            return Ok(None);
        }
    };
    let outcome = *ladder.result();
    let after_path = sub.join("molecules.fasta");
    let after = if ladder.accepted && after_path.is_file() {
        parse_fasta_records(&after_path)?
    } else {
        Vec::new()
    };
    let embedded = selected.novel.intersection(&crate::graph_end_addback::plastid_words(&after)).count();
    let kept = embedded * 4 >= selected.novel.len() * 3
        && outcome.molecule_bases <= initial.molecule_bases + 3 * selected.span_bp as u64
        && crate::graph_end_addback::preserves_mitochondrion(&before, &after, plastid);
    audit["represented_novel_words"] = json!(embedded);
    audit["kept"] = json!(kept);
    log(&format!("cross-molecule add-back retry: {embedded} recovered words, kept={kept}"));
    if kept {
        let previous = sub.join("previous_molecules.fasta");
        fs::copy(&before_path, &previous)?;
        audit["previous_molecules"] = json!(path_str(&previous));
        let graph_name = if attempts.filter.is_some() { "assembly.filtered.gfa" } else { "assembly.gfa" };
        install_addback_attempt(&sub, attempts.dir, graph_name)?;
    }
    write_json(&sub.join("rescue.json"), &audit)?;
    Ok(kept.then_some((outcome, with)))
}

const SHALLOW_MT_DRAFT_RECRUITMENT: &str = "shallow-mitochondrial-draft-recruitment";

/// A local protein seed can miss long intergenic stretches when the entire
/// mitochondrial depth cohort lies below the nuclear peak. Give the assembled
/// draft one bounded chance to find original reads beyond those seed crops.
fn retry_shallow_mitochondrion_from_draft(
    cfg: &RunConfig,
    attempts: &GraphAttempts<'_>,
    initial: &Outcome,
    plastid: &FinishedPlastid<'_>,
    gate: &crate::seedfree::DepthGate,
    bases: u64,
) -> Result<Option<(Outcome, Vec<PathBuf>)>> {
    let Some(band) = gate.report.plant_mitochondrial_band else {
        return Ok(None);
    };
    let nuclear = f64::from(gate.nuclear_peak_depth);
    if nuclear <= band.high || initial.open_ends == 0 || initial.molecule_bases < 100_000 {
        return Ok(None);
    }

    let sub = attempts.dir.join(SHALLOW_MT_DRAFT_RECRUITMENT);
    let recruit_dir = sub.join("recruit");
    fs::create_dir_all(&sub)?;
    let draft = attempts.dir.join("molecules.fasta");
    let max_bases = cfg
        .recruit_max_bases
        .unwrap_or(u64::MAX)
        .min(bases.saturating_add(bases / 2));
    let mut mito_seed = OsString::from("mitochondrion=");
    mito_seed.push(&draft);
    let mut plastid_seed = OsString::from("plastid=");
    plastid_seed.push(&plastid.molecules_path);

    let mut retry_gate = gate.clone();
    retry_gate.report.plant_mitochondrial_band = None;
    // A majority of each read must match the assembled draft. The lower depth
    // floor admits unbaited flanks while the finished plastid competes for them.
    retry_gate.set_depth_fold(0.60_f64.min(band.core / nuclear));
    let mut argv = Argv::new("find recruit")
        .opt("--preset", "hifi")
        .arg("--extend-gate")
        .opt("--min-cover", "0.55")
        .opt("--iterations", "6")
        .opt("--max-bases", max_bases.to_string())
        .opt("--salt", cfg.salt.to_string())
        .opt("--seed", mito_seed)
        .opt("--seed", plastid_seed)
        .opt("--out", &recruit_dir)
        .each("--reads", &cfg.reads);
    if cfg.auto_recruit_cache {
        if let Some(cache) = default_recruit_cache(
            &cfg.reads,
            cfg.read_type,
            &sub,
            &recruit_dir,
            AutomaticReplay::OnDemand,
        )? {
            argv = argv.opt("--recruit-cache", cache);
        }
    }
    if let Some(max_depth) = cfg.recruit_max_depth {
        argv = argv.opt("--max-read-depth", max_depth.to_string());
    }
    if let Some(depth) = cfg.recruit_depth {
        argv = argv.opt("--target-depth", depth.to_string());
    }
    if cfg.placeholder_recruit_qualities {
        argv = argv.arg("--no-restore-qualities");
    }
    log("mitochondrion: trying the assembled draft as bait for the shallow seed cohort");
    let audit_path = sub.join("rescue.json");
    let mut audit = json!({"kept": false, "previous_molecule_bases": initial.molecule_bases});
    if let Err(error) = crate::run_recruit_with_gate(&argv.0, Some(retry_gate), false, None, &[], true) {
        log(&format!("mitochondrion: draft recruitment failed: {error:#}"));
        audit["error"] = json!(format!("{error:#}"));
        write_json(&audit_path, &audit)?;
        return Ok(None);
    }
    let report_path = recruit_dir.join("recruit.json");
    let report = read_json(&report_path)?;
    let mt = report["outputs"].as_array().into_iter().flatten()
        .find(|row| row["name"] == "mitochondrion");
    audit["recruitment"] = json!(path_str(&report_path));
    let Some(row) = mt else {
        write_json(&audit_path, &audit)?;
        return Ok(None);
    };
    let found = row["recruited_bases"].as_u64().unwrap_or(0);
    audit["recruited_bases"] = json!(found);
    if found <= bases || found > max_bases || row["stop_reason"] == "growing" {
        write_json(&audit_path, &audit)?;
        return Ok(None);
    }

    let before = parse_fasta_records(&draft)?;
    let reads = vec![recruit_dir.join("mitochondrion.fastq")];
    let mut retry = GraphAttempts {
        reads: &reads,
        dir: &sub,
        depth_reference: Some(&draft),
        ..*attempts
    };
    let ladder = match k_ladder(&mut retry, true, Some(initial.k)) {
        Ok(ladder) => ladder,
        Err(error) => {
            log(&format!("mitochondrion: draft recruitment assembly failed: {error:#}"));
            audit["error"] = json!(format!("{error:#}"));
            write_json(&audit_path, &audit)?;
            return Ok(None);
        }
    };
    let outcome = *ladder.result();
    let enough_growth = outcome.molecule_bases >= initial.molecule_bases + initial.molecule_bases / 25;
    let bounded_growth = outcome.molecule_bases <= initial.molecule_bases + initial.molecule_bases / 4;
    let kept = ladder.accepted
        && enough_growth
        && bounded_growth
        && crate::graph_end_addback::preserves_mitochondrion(
            &before, &parse_fasta_records(&sub.join("molecules.fasta"))?, &plastid.words,
        );
    log(&format!(
        "mitochondrion: draft recruitment gave {} molecules of {} bp, kept={kept}",
        outcome.molecules, outcome.molecule_bases,
    ));
    audit["kept"] = json!(kept);
    audit["molecule_bases"] = json!(outcome.molecule_bases);
    if kept {
        let previous = sub.join("previous_molecules.fasta");
        fs::copy(&draft, &previous)?;
        audit["previous_molecules"] = json!(path_str(&previous));
        let graph_name = if attempts.filter.is_some() {
            "assembly.filtered.gfa"
        } else {
            "assembly.gfa"
        };
        install_addback_attempt(&sub, attempts.dir, graph_name)?;
    }
    write_json(&audit_path, &audit)?;
    Ok(kept.then_some((outcome, reads)))
}

/// Whether `assemble_organelle` reads the plastid's words from the recruited plastid reads
/// (`graph_end_addback::plastid_read_words`): a `--organelle mitochondrion` HiFi run of the whole
/// genome, which recruits the plastid's reads beside the mitochondrion's in this very run and
/// assembles no plastid. A run of both organelles without a finished plastid (the plastid not
/// assembled, or assembled after the mitochondrion) keeps the gene rule, and so does a run of
/// target reads (`--read-set target`, the long-read paths), whose `--out` may hold another run's
/// `recruit/plastid.fastq`.
fn recruited_plastid_words_apply(cfg: &RunConfig, organelle: &str, finished_plastid: bool) -> bool {
    !finished_plastid
        && organelle == "mitochondrion"
        && cfg.organelle == OrganelleChoice::Mitochondrion
        && cfg.read_type == ReadType::Hifi
        && cfg.read_set == ReadSet::WholeGenome
}

fn assemble_organelle(
    cfg: &RunConfig,
    organelle: &str,
    recruited: &Recruited,
    dir: &Path,
    mut files: BTreeMap<String, String>,
    sr_min_graph_bases: Option<u64>,
    experimental_deep_bubble_fraction: Option<f64>,
    pooled_phase: crate::assemble::PooledPhaseInput<'_>,
    other_reads: &[PathBuf],
    shared_gate: Option<&crate::seedfree::DepthGate>,
    finished_plastid: Option<&FinishedPlastid<'_>>,
    retained_replay_dir: Option<&Path>,
    pan_plastid: Option<components::PanPlastid>,
) -> Result<Value> {
    let overall_guard = StageGuard::start(format!("{organelle}:assembly"));
    let mut stage_profiles: Vec<StageRecord> = Vec::new();
    let attempt_profiles = std::cell::RefCell::new(Vec::new());
    fs::create_dir_all(dir)?;
    let mut filter = if recruited.discovered {
        log(&format!(
            "keeping the graph components that are the {organelle}"
        ));
        Some(ComponentFilter::new(
            organelle,
            cfg.component_panel.as_deref(),
        )?)
    } else if cfg.other_organelle_filter {
        log(&format!("removing the graph components whose genes are not the {organelle}'s"));
        Some(ComponentFilter::other_organelle(organelle)?)
    } else if cfg.prune_gene_free && organelle == "mitochondrion" {
        Some(ComponentFilter::gene_free(organelle, cfg.seed_lineage.name(), !cfg.shallow_seeds)?)
    } else if cfg.seed_lineage.has_builtin() {
        Some(ComponentFilter::safety_net(organelle, cfg.seed_lineage.name(), !cfg.shallow_seeds)?)
    } else {
        None
    };
    if cfg.read_type == ReadType::Sr && cfg.ovseed_protein.ovseed_compete_kingdoms {
        let pack = cfg.ovseed.as_deref().context("short-read competition requires a .ovseed library")?;
        let (guard, panel) = crate::seed_detect_cli::first_round::ShortGuard::load(pack, cfg.seed_lineage,
            cfg.ovseed_protein.ovseed_genetic_code, cfg.ovseed_protein.ovseed_bins, filter.is_none())?;
        if let Some(existing) = &mut filter {
            existing.short_guard = Some(guard);
        } else {
            filter = Some(ComponentFilter { organelle: organelle.to_owned(), panel: panel.expect("guard-only panel"),
                params: ComponentParams::default(), short_guard: Some(guard), pan_plastid: None });
        }
    }
    if let Some(filter) = &mut filter {
        filter.pan_plastid = pan_plastid;
    }
    let start = match cfg.read_type {
        ReadType::Hifi => cfg.assemble_k.or_else(|| start_k(&recruited.recruitment)),
        ReadType::Sr => None,
    };
    // a mitochondrion-only HiFi run assembles no plastid but recruits its reads beside the
    // mitochondrion: their words tell the filter a plastid copy from an MTPT-rich mitochondrial
    // component (`graph_end_addback::plastid_read_words`)
    let recruited_plastid_words = if recruited_plastid_words_apply(cfg, organelle, finished_plastid.is_some()) {
        let reads = cfg.out.join("recruit").join("plastid.fastq");
        if fs::metadata(&reads).is_ok_and(|m| m.len() > 0) {
            // the file only helps the filter: a read error leaves the gene rule as it was
            match crate::graph_end_addback::plastid_read_words(&reads) {
                Ok(words) => {
                    log(&format!("{} plastid words from {} for the component filter", words.len(), reads.display()));
                    Some(words).filter(|w| !w.is_empty())
                }
                Err(e) => {
                    log(&format!("plastid words not read from {} ({e:#}); the component filter goes by genes", reads.display()));
                    None
                }
            }
        } else {
            None
        }
    } else {
        None
    };
    let mut attempts = GraphAttempts {
        high_error: cfg.high_error,
        reads: &recruited.reads,
        read_context: cfg.read_context.as_deref(),
        dir,
        read_type: cfg.read_type,
        filter: filter.as_ref(),
        nuclear_share: nuclear_share(&recruited.recruitment),
        // without a reference of its own, the seeds the reads were recruited by: the nodes they
        // share with the graph are the organelle's, whatever else the reads hold (fewer than
        // `assemble::DEPTH_REFERENCE_MIN_NODES` leave the depth to the node counts)
        depth_reference: cfg
            .depth_reference
            .get(organelle)
            .or_else(|| cfg.seeds.get(organelle).and_then(|v| v.first()))
            .map(PathBuf::as_path),
        experimental_deep_bubble_fraction,
        pooled_phase,
        master_circle: master_circle_rule(cfg, organelle),
        rescued_repeat_copies: false,
        finished_plastid_words: finished_plastid.map(|pt| &pt.words).or(recruited_plastid_words.as_ref()),
        // Methylation profiles use the original graph-cleaning target. The indexed tip
        // protection is for the optional mitochondrial assembly path without profiling.
        tip_recovery_plastid: finished_plastid
            .filter(|_| cfg.recover_mito_paths && !cfg.methylation && organelle == "mitochondrion")
            .map(|pt| pt.molecules_path.as_path()),
        profiles: &attempt_profiles,
        unitig_cap: None,
    };
    let k_ladder_guard = StageGuard::start("k_ladder");
    let mut ladder = match cfg.read_type {
        ReadType::Hifi => k_ladder(&mut attempts, true, start)?,
        ReadType::Sr => sr_ladder_with_evidence_floor(&mut attempts, sr_min_graph_bases, organelle == "plastid")?,
    };
    stage_profiles.push(k_ladder_guard.finish_with(json!({
        "tried": ladder.tried.iter().map(|o| o.k).collect::<Vec<_>>(),
        "chosen_k": ladder.result().k,
        "accepted": ladder.accepted,
        "min_explained_fraction": MIN_EXPLAINED,
    })));
    crate::metrics::trim_allocator();
    let primary_k_profiles = attempt_profiles.borrow().clone();
    // reads the open ends of the mitochondrion's graph left among the NUMT candidates
    // (`tip_rescue`): assembled again with them, kept when that closes open ends
    let mut reads_used = recruited.reads.clone();
    let pool = recruited.recruitment["numt_pool"]
        .as_str()
        .map(PathBuf::from)
        .filter(|p| fs::metadata(p).is_ok_and(|m| m.len() > 0));
    // Preserve successful narrow rescue from the mt NUMT pool. Only widen to mixed
    // pools if the established route did not actually improve the first assembly.
    let _rescue_reads = cleanup_rescue_reads(dir);
    let mut narrow_rescue_kept = false;
    let mut graph_end_retry_accepted = false;
    if let (ReadType::Hifi, "mitochondrion", true, Some(pool), Some((_, bases))) =
        (cfg.read_type, organelle, ladder.accepted, &pool, recruited.kept)
    {
        let open = ladder.result().open_ends;
        if open > 0 {
            let tip_guard = StageGuard::start("tip_rescue");
            let graph = if filter.is_some() {
                dir.join("assembly.filtered.gfa")
            } else {
                dir.join("assembly.gfa")
            };
            let sub = dir.join(OPEN_END_RESCUE_DIR);
            fs::create_dir_all(&sub)?;
            let rescued = sub.join("reads.fastq");
            let cap = (crate::tip_rescue::MAX_SHARE * bases as f64) as u64;
            let depth = recruited.recruitment["read_depth"].as_f64();
            let nuclear = recruited.recruitment["depth_gate"]["nuclear_peak_depth"].as_f64();
            let priority_seeds: Vec<PathBuf> = cfg
                .seeds
                .get(organelle)
                .cloned()
                .unwrap_or_else(|| attempts.depth_reference.map(|p| vec![p.to_path_buf()]).unwrap_or_default());
            let r = crate::tip_rescue::collect_prioritized(&graph, &pool, other_reads, &priority_seeds, depth, nuclear, &rescued, cap)?;
            log(&format!(
                "{open} open end(s): {} read(s) ({} bp) of the NUMT candidates at them in {} round(s){}",
                r.reads,
                r.bases,
                r.rounds,
                if r.capped { ", stopped at the cap" } else { "" }
            ));
            let mut kept = false;
            if r.reads > 0 && !r.capped {
                let mut with = recruited.reads.clone();
                with.push(rescued.clone());
                let mut again = GraphAttempts {
                    high_error: cfg.high_error,
                    reads: &with,
                    dir: &sub,
                    ..attempts
                };
                let l = k_ladder(&mut again, true, start)?;
                let o = l.result();
                let prev = ladder.result();
                kept = l.accepted
                    && (o.open_ends < open
                        || (o.circular_bases > prev.circular_bases
                            && o.molecule_bases.saturating_mul(100) >= prev.molecule_bases.saturating_mul(95)));
                log(&format!(
                    "with them: {} open end(s), {} molecule(s) of {} bp; {}",
                    o.open_ends,
                    o.molecules,
                    o.molecule_bases,
                    if kept { "kept" } else { "the first assembly stays" }
                ));
                if kept {
                    for f in ATTEMPT_FILES {
                        let (from, to) = (sub.join(f), dir.join(f));
                        if to.exists() {
                            fs::remove_file(&to)?;
                        }
                        if from.exists() {
                            fs::rename(&from, &to)?;
                        }
                    }
                    ladder = l;
                    reads_used = with;
                    narrow_rescue_kept = true;
                }
            }
            write_json(
                &sub.join("rescue.json"),
                &json!({"open_ends": open, "rounds": r.rounds, "reads": r.reads, "bases": r.bases,
                    "capped": r.capped, "kept": kept, "pool": pool}),
            )?;
            if !kept {
                fs::remove_dir_all(&sub)?;
            }
            stage_profiles.push(tip_guard.finish());
            crate::metrics::trim_allocator();
        }
    }
    if let ("mitochondrion", true, Some(plastid), Some((_, bases))) =
        (organelle, ladder.accepted, finished_plastid, recruited.kept)
    {
        let addback_guard = StageGuard::start("graph_end_addback");
        let current = GraphAttempts { reads: &reads_used, ..attempts };
        if let Some((outcome, with)) = add_back_at_graph_ends(
            cfg, &current, ladder.result(), plastid, pool.as_deref(), bases, narrow_rescue_kept,
            crate::graph_end_addback::mtpt_min_reads(effective_mt_nuclear_depths(recruited).map(|(_, nuclear)| nuclear)),
        )? {
            ladder.chosen = ladder.tried.len();
            ladder.tried.push(outcome);
            reads_used = with;
            graph_end_retry_accepted = true;
        }
        stage_profiles.push(addback_guard.finish());
        crate::metrics::trim_allocator();
    }
    if graph_end_retry_accepted
        && cfg.read_type == ReadType::Hifi
        && cfg.seed_lineage == crate::seeddb::Lineage::Landplants
        && !cfg.gated_recruit && !cfg.methylation && !cfg.recover_mito_paths
    {
        if let (Some(pool), Some(plastid), Some((_, bases))) = (&pool, finished_plastid, recruited.kept) {
            let guard = StageGuard::start("cross_molecule_addback");
            let current = GraphAttempts { reads: &reads_used, ..attempts };
            if let Some((outcome, with)) = add_back_cross_molecule_span(
                &current, ladder.result(), &plastid.words, pool, bases,
            )? {
                ladder.chosen = ladder.tried.len();
                ladder.tried.push(outcome);
                reads_used = with;
            }
            let audit = dir.join(CROSS_MOLECULE_ADDBACK_DIR).join("rescue.json");
            if audit.is_file() {
                files.insert("cross_molecule_addback".into(), path_str(&audit));
            }
            stage_profiles.push(guard.finish());
            crate::metrics::trim_allocator();
        }
    }
    if organelle == "mitochondrion"
        && ladder.accepted
        && !graph_end_retry_accepted
        && cfg.seed_lineage == crate::seeddb::Lineage::Landplants
        && post_plastid_addback(cfg)
        && cfg.recruit_gate_fold.is_none()
        && cfg.recruit_nuclear_depth.is_none()
        && cfg.recruit_genome_size.is_none()
        && !cfg.recover_mito_paths
        && !cfg.methylation
        && cfg.max_read_methylation.is_none()
    {
        if let (Some(gate), Some(plastid), Some((_, bases))) = (shared_gate, finished_plastid, recruited.kept) {
            let retry_guard = StageGuard::start(SHALLOW_MT_DRAFT_RECRUITMENT);
            let current = GraphAttempts { reads: &reads_used, ..attempts };
            if let Some((outcome, reads)) = retry_shallow_mitochondrion_from_draft(
                cfg, &current, ladder.result(), plastid, gate, bases,
            )? {
                ladder.chosen = ladder.tried.len();
                ladder.tried.push(outcome);
                reads_used = reads;
            }
            let audit = dir.join(SHALLOW_MT_DRAFT_RECRUITMENT).join("rescue.json");
            if audit.is_file() {
                files.insert("shallow_mitochondrial_draft_recruitment".into(), path_str(&audit));
                stage_profiles.push(retry_guard.finish());
            }
        }
    }
    let is_mt_hifi_landplant = cfg.read_type == ReadType::Hifi
        && organelle == "mitochondrion"
        && cfg.seed_lineage == crate::seeddb::Lineage::Landplants
        && cfg.gated_recruit
        && ladder.accepted;
    let primary_gfa_path = if filter.is_some() && dir.join("assembly.filtered.gfa").exists() {
        dir.join("assembly.filtered.gfa")
    } else {
        dir.join("assembly.gfa")
    };
    let (primary_components, primary_mt_genes) = if is_mt_hifi_landplant {
        let comps = parse_gfa(&primary_gfa_path).map_or(1, |g| gfa_components_and_ends(&g).1.len());
        let mols = parse_fasta_records(&dir.join("molecules.fasta")).unwrap_or_default();
        let mt_genes = if mols.is_empty() {
            0
        } else {
            let panel = Panel::embedded(6, &[])?;
            let panel_p = crate::panel::PanelParams {
                min_gene_segments: 1,
                ..crate::panel::PanelParams::default()
            };
            let slices: Vec<&[u8]> = mols.iter().map(|(_, s)| s.as_slice()).collect();
            crate::panel::sequence_genes(slices, &panel, &panel_p).0.genes
        };
        (comps, mt_genes)
    } else {
        (0, 0)
    };
    let stop_reason = recruited.recruitment["stop_reason"].as_str().unwrap_or("");
    let run_auto_rescue = is_mt_hifi_landplant
        && should_run_autonomous_circle_rescue(
            ladder.result().open_ends,
            primary_components,
            primary_mt_genes,
            stop_reason,
        );

    let mut mt_vet_storage: Option<(crate::seedfree::DepthGate, Option<crate::bait::BaitSet>, f64, f64, Option<f64>)> = None;
    if is_mt_hifi_landplant && (run_auto_rescue || primary_components > 1 || ladder.result().open_ends > 0) {
        if let Some((d_mt, d_nuc)) = effective_mt_nuclear_depths(recruited) {
            if d_mt >= 3.0 * d_nuc {
                let mut gate = match shared_gate {
                    Some(g) => g.clone(),
                    None => crate::seedfree::DepthGate::long_reads(&cfg.reads)?,
                };
                gate.set_nuclear_depth((d_nuc.round() as u32).max(1), "autonomous_rescue");
                if let Some(f) = cfg.recruit_gate_fold {
                    gate.set_depth_fold(f);
                }
                let other_bait = build_other_organelle_bait(cfg, other_reads)?;
                let mt_gc = reference_mt_gc(&dir.join("molecules.fasta"))?;
                mt_vet_storage = Some((gate, other_bait, d_mt, d_nuc, mt_gc));
            }
        }
    }

    // Pillar 3 (tri-seed): autonomous closed-circle topological rescue for non-coding minicircles.
    if let Some((ref gate, ref other_bait, d_mt, d_nuc, mt_gc)) = mt_vet_storage {
        let vet = MtVetContext {
            gate,
            other_bait: other_bait.as_ref(),
            d_mt,
            d_nuc,
            mt_gc,
        };
        if run_auto_rescue {
        let auto_guard = StageGuard::start("autonomous_circle_rescue");
        let sub_auto = dir.join(AUTONOMOUS_CIRCLE_RESCUE_DIR);
        if let Some((verified_fq, n_circ, bp_circ)) = rescue_autonomous_closed_circles(
            cfg,
            recruited,
            other_reads,
            &vet,
            &dir.join("molecules.fasta"),
            &sub_auto,
            retained_replay_dir,
        )? {
            log(&format!(
                "tri-seed autonomous rescue: found {n_circ} closed non-coding mitochondrial circle(s) ({bp_circ} bp); merging into assembly"
            ));
            let pre_mols = parse_fasta_records(&dir.join("molecules.fasta"))?;
            let mut pre_kmers: FxHashSet<u64> = FxHashSet::default();
            for (_, seq) in &pre_mols {
                for (_, km) in crate::kmer::CanonicalKmers::new(seq, 31) {
                    pre_kmers.insert(km);
                }
            }
            let merged_dir = sub_auto.join("merged");
            fs::create_dir_all(&merged_dir)?;
            let mut with = reads_used.clone();
            with.push(verified_fq);
            let mut again = GraphAttempts {
                high_error: cfg.high_error,
                reads: &with,
                dir: &merged_dir,
                ..attempts
            };
            let l = k_ladder(&mut again, true, start)?;
            if l.accepted && l.result().molecule_bases > ladder.result().molecule_bases {
                let merged_mols = parse_fasta_records(&merged_dir.join("molecules.fasta"))?;
                let panel = Panel::embedded(6, &[])?;
                let panel_p = crate::panel::PanelParams {
                    min_gene_segments: 1,
                    ..crate::panel::PanelParams::default()
                };
                let (mut vetted_new_bp, mut flagged_new_bp) = (0u64, 0u64);
                for (_, seq) in &merged_mols {
                    let mut tot = 0usize;
                    let mut hit = 0usize;
                    for (_, km) in crate::kmer::CanonicalKmers::new(seq, 31) {
                        tot += 1;
                        if pre_kmers.contains(&km) {
                            hit += 1;
                        }
                    }
                    let shared_pre = if tot == 0 { 0.0 } else { hit as f64 / tot as f64 };
                    if shared_pre < 0.50 {
                        let (mt_rep, pt_rep) =
                            crate::panel::sequence_genes([seq.as_slice()], &panel, &panel_p);
                        let other_frac = vet
                            .other_bait
                            .map_or(0.0, |b| bait_hit_fraction(b, seq));
                        let has_rdna = crate::protein_seed::has_nuclear_rdna_signature(seq);
                        let prof = vet.gate.profile_detailed_at(
                            seq,
                            standalone_component_min_depth(vet.d_mt, vet.d_nuc),
                        );
                        if let Some(reason) = classify_standalone_mt_component(
                            seq.len(),
                            prof,
                            None,
                            other_frac,
                            vet.d_mt,
                            vet.d_nuc,
                            mt_rep.genes,
                            pt_rep.genes,
                            has_rdna,
                            gc_fraction(&[seq.as_slice()]),
                            vet.mt_gc,
                        ) {
                            flagged_new_bp += seq.len() as u64;
                            log(&format!(
                                "tri-seed autonomous merge flagged newly added molecule ({} bp, depth={}, other={other_frac:.3}): {reason}",
                                seq.len(),
                                prof.map_or_else(|| "?".into(), |p| format!("{:.1}x", p.median)),
                            ));
                        } else {
                            vetted_new_bp += seq.len() as u64;
                        }
                    }
                }
                if vetted_new_bp > 0 && flagged_new_bp < vetted_new_bp {
                    for f in ATTEMPT_FILES {
                        let (from, to) = (merged_dir.join(f), dir.join(f));
                        if to.exists() {
                            fs::remove_file(&to)?;
                        }
                        if from.exists() {
                            fs::rename(&from, &to)?;
                        }
                    }
                    ladder = l;
                    reads_used = with;
                } else {
                    log(&format!(
                        "tri-seed autonomous merge skipped: vetted_new={vetted_new_bp} bp, flagged_new={flagged_new_bp} bp"
                    ));
                }
            }
        }
        stage_profiles.push(auto_guard.finish());
        crate::metrics::trim_allocator();
        }
        let prune_guard = StageGuard::start("prune_contaminant_mt_components");
        let _ = prune_contaminant_mt_components(
            cfg,
            &reads_used,
            dir,
            filter.is_some(),
            &vet,
            &mut ladder,
            finished_plastid,
        )?;
        stage_profiles.push(prune_guard.finish());
    }
    if cfg.read_type == ReadType::Hifi
        && organelle == "mitochondrion"
        && ladder.accepted
        && ladder.result().open_ends > 0
    {
        let close_guard = StageGuard::start("close_open_mt_components");
        let vet_ref = mt_vet_storage.as_ref().map(|(gate, other_bait, d_mt, d_nuc, mt_gc)| {
            MtVetContext {
                gate,
                other_bait: other_bait.as_ref(),
                d_mt: *d_mt,
                d_nuc: *d_nuc,
                mt_gc: *mt_gc,
            }
        });
        let _ = close_remaining_open_mt_components(
            cfg,
            recruited,
            other_reads,
            &reads_used,
            dir,
            filter.is_some(),
            vet_ref.as_ref(),
            finished_plastid.map(|pt| crate::graph_end_addback::MtptReadSupport::new(&pt.words, &reads_used)).as_ref(),
        )?;
        stage_profiles.push(close_guard.finish());
    }
    drop(mt_vet_storage);
    // the rescues' read files (Carex laevigata v3 kept 1.36 GB) are deleted when this function
    // returns (`_rescue_reads`, `cleanup_rescue_reads`), not here: a merged rescue leaves its
    // `verified.fastq` in `reads_used`, which the steps below still read (oat SAMEA111508737
    // stopped on "cannot read .../verified.fastq")
    if let Some(floor) = sr_min_graph_bases {
        write_json(&dir.join("pan_retry_floor.json"), &json!({
            "floor_bases": floor, "chosen": ladder.chosen, "accepted": ladder.accepted,
            "basis": if organelle == "mitochondrion" {
                "acceptance uses graph length after coalescing overlaps, with a minimum of half the reference span covered by complete target reads; full ranking credit at 95% graph span also requires accepted molecules with total length at least the full span"
            } else {
                "uniquely placed reference bases covered by complete target reads: an attempt qualifies at half of them and attempts are ranked by how many of them their graph holds; a retry guard, not a genome size, proof of origin or completeness"
            },
            "attempts": ladder.tried.iter().map(|o| json!({"k": o.k, "graph_bases": o.graph_bases(),
                "molecules": o.molecules, "molecule_bases": o.molecule_bases,
                "passes_floor": o.graph_bases() >= floor / 2})).collect::<Vec<_>>(),
        }))?;
    }
    if ladder.result().total_length == 0 {
        bail!("no k gave the {organelle} reads an assembly graph (every node under the threshold)");
    }
    let assembly = read_json(&dir.join("assembly.json"))?;
    let has_pooled_phases = assembly["pooled_or_heteroplasmic"]["phase_blocks"]
        .as_array()
        .is_some_and(|blocks| !blocks.is_empty());
    let evidence = read_json(&dir.join("evidence.json"))?;
    let mut linear = read_json(&dir.join("linearization.json"))?;
    if cfg.recover_mito_paths {
        for path in [dir.join("detached-plastid.json"),
            dir.join(AUTONOMOUS_CIRCLE_RESCUE_DIR).join("read-backed-circles.tsv")] {
            if path.is_file() {
                files.insert(file_name(&path), path_str(&path));
            }
        }
    }
    // the graph evidence, molecules and the unified graph are about
    let graph = if filter.is_some() {
        dir.join("assembly.filtered.gfa")
    } else {
        dir.join("assembly.gfa")
    };
    let component_filter = match &filter {
        Some(_) => Some(component_filter_summary(&read_json(
            &dir.join("components.json"),
        )?)),
        None => None,
    };
    log("exporting the unified organelle graph");
    let unify_guard = StageGuard::start("unify");
    Argv::new("assemble unify")
        .opt("--gfa", &graph)
        .opt("--sample", &cfg.sample)
        .opt("--backend", "ovasm")
        .opt("--organelle", organelle)
        .opt("--max-alternatives", "3")
        .opt("--out", dir.join("organelle.gfa"))
        .opt("--out-json", dir.join("organelle.json"))
        .opt("--evidence", dir.join("evidence.json"))
        .opt("--linearization", dir.join("linearization.json"))
        .run()?;
    stage_profiles.push(unify_guard.finish());
    // chromosomes and their conformations among the molecules (`ovasm solve chromosomes`); the
    // depth is that of the kept reads, so a shallow component is only to be checked
    // HiFi reads too shallow to self-correct were assembled as they are: at about 5x the k-mers
    // of a homopolymer run's two lengths are each held by a few reads, and the graph's way
    // through it need not be the reads' majority. Sterechinus neumayeri (PMAT2 panel, v3 draw):
    // 9 mitochondrial reads, depth ~4, k 201; five runs came out one base long (G x5 at 7,083:
    // reads 4 x 4, 2 x 5), each read with HiFi accuracy. The molecules' runs are set from the
    // recruited reads (`hp_polish`, its error model learned from them) where a run is read
    // `SHALLOW_POLISH_MIN_OBS` times: four of the five came back to the reads' majority; the
    // A x10 at 342, read 16 x 9 and 11 x 10, stays 10. Deep HiFi runs, which correct, are not polished.
    // A judged run changes only where the model and the lower median of its calls agree
    // (`hp_polish::polish_shallow`): Gibbula magus (v3 draw, 8 reads) had three right runs moved
    // by the model on a tie or a split.
    // a single molecule's gap between the ends of its longest anchor, from the reads across it
    // where the graph laid it otherwise (`span_fill`); before the polish, which then sees it
    // The legacy edits vote on spans independently. On a resolved pool that
    // could replace a phased allele with a different individual's allele.
    let span_fill = if !has_pooled_phases && cfg.read_type == ReadType::Hifi && dir.join("molecules.fasta").exists() {
        let span_guard = StageGuard::start("span_fill");
        let anchors = crate::span_fill::anchors_of(&graph, &linear)?;
        let molecules_fa = dir.join("molecules.fasta");
        let filled = dir.join("molecules.span_fill.fasta");
        let res = match crate::span_fill::fill(&molecules_fa, &anchors, &reads_used, &filled)? {
            Some(rep) => {
                if rep.filled {
                    let prefill = dir.join("molecules.prefill.fasta");
                    fs::rename(&molecules_fa, &prefill)?;
                    fs::rename(&filled, &molecules_fa)?;
                    files.insert("prefill_molecules".into(), path_str(&prefill));
                }
                log(&format!(
                    "span fill: {} (anchor {} {} bp; {} reads across, majority {}, laid {}; {} and {} reads entering)",
                    rep.reason,
                    rep.anchor,
                    rep.anchor_length,
                    rep.spanning_gaps.len(),
                    rep.majority_gap.map_or("-".into(), |x| format!("{x} bp")),
                    rep.laid_gap.map_or("- (linear)".into(), |x| format!("{x} bp")),
                    rep.entering_left,
                    rep.entering_right
                ));
                Some(serde_json::to_value(&rep)?)
            }
            None => None,
        };
        stage_profiles.push(span_guard.finish());
        res
    } else {
        None
    };
    let homopolymer_polish = if !has_pooled_phases && cfg.read_type == ReadType::Hifi
        && (assembly["uncorrected_shallow"].as_bool() == Some(true)
            || (assembly["corrected_reads"].is_string()
                && assembly["node_depth"].as_f64().is_some_and(|d| d < SHALLOW_CORRECTED_MAX_DEPTH)))
        && dir.join("molecules.fasta").exists()
    {
        let hp_guard = StageGuard::start("hp_polish");
        let molecules_fa = dir.join("molecules.fasta");
        let unpolished = dir.join("molecules.unpolished.fasta");
        log(&format!("polishing the homopolymer runs of the {organelle} molecules with the recruited reads (assembled uncorrected at low depth)"));
        fs::rename(&molecules_fa, &unpolished)?;
        let (rep, model) = crate::hp_polish::polish_shallow(&unpolished, &reads_used, &molecules_fa, SHALLOW_POLISH_MIN_OBS, None)?;
        // master-circle isoforms (`master::finish` appends them to the molecules later): the same
        // reads, the molecules' error model and the same median rule, so a run they share with the
        // molecules gets the same length
        let iso_fa = crate::linearize::isoform_fasta_path(&molecules_fa);
        let iso_rep = if iso_fa.exists() {
            let iso_unpolished = dir.join("molecules.isoforms.unpolished.fasta");
            fs::rename(&iso_fa, &iso_unpolished)?;
            let (r, _) = crate::hp_polish::polish_shallow(&iso_unpolished, &reads_used, &iso_fa, SHALLOW_POLISH_MIN_OBS, Some(&model))?;
            files.insert("unpolished_isoforms".into(), path_str(&iso_unpolished));
            Some(r)
        } else {
            None
        };
        let (added, removed) = rep.molecules.iter().fold((0, 0), |a, m| (a.0 + m.bases_added, a.1 + m.bases_removed));
        log(&format!(
            "{} runs judged from {} reads; {} bases added, {} removed; {} held, the model and the median apart",
            rep.molecules.iter().map(|m| m.runs_judged).sum::<usize>(),
            rep.reads_placed,
            added,
            removed,
            rep.runs_held_model_and_median_apart
        ));
        files.insert("unpolished_molecules".into(), path_str(&unpolished));
        let mut v = serde_json::to_value(&rep)?;
        if let Some(r) = iso_rep {
            v["isoforms"] = serde_json::to_value(&r)?;
        }
        stage_profiles.push(hp_guard.finish());
        Some(v)
    } else {
        None
    };
    // stretches most of the reads hold otherwise (`tile_polish`): a low-count path through a short
    // repeat at a fallback k or node threshold, which neither of the above sees
    let tile_polish = if !has_pooled_phases && cfg.read_type == ReadType::Hifi && dir.join("molecules.fasta").exists() {
        let tile_guard = StageGuard::start("tile_polish");
        let molecules_fa = dir.join("molecules.fasta");
        let before = dir.join("molecules.pretile.fasta");
        fs::rename(&molecules_fa, &before)?;
        let rep = crate::tile_polish::polish(&before, &reads_used, &molecules_fa)?;
        log(&format!(
            "tile polish: {} of {} tiles read, {} edit(s){}",
            rep.tiles_read,
            rep.tiles,
            rep.edits.len(),
            rep.edits.iter().map(|e| format!("; {} {} {}->{} ({}/{} reads)", e.molecule, e.at, e.from, e.to, e.holding_new, e.reads)).collect::<String>()
        ));
        if rep.edits.is_empty() {
            fs::rename(&before, &molecules_fa)?;
        } else {
            files.insert("pretile_molecules".into(), path_str(&before));
        }
        stage_profiles.push(tile_guard.finish());
        Some(serde_json::to_value(&rep)?)
    } else {
        None
    };
    let plastid_repeat_polish = if !has_pooled_phases && cfg.read_type == ReadType::Hifi
        && organelle == "plastid" && dir.join("molecules.fasta").is_file()
    {
        let guard = StageGuard::start("plastid_repeat_polish");
        let fasta = dir.join("molecules.fasta");
        let fixed = dir.join("molecules.ir_polished.fasta");
        let (span_reads, probe_bases, retained_reads) = if cfg.read_set == ReadSet::WholeGenome {
            (cfg.reads.as_slice(), Some(crate::plastid_layout::RAW_PLASTID_PROBE_BASES), reads_used.as_slice())
        } else {
            (reads_used.as_slice(), None, &[][..])
        };
        let edits = crate::plastid_layout::polish_repeat_fasta(
            &fasta, span_reads, probe_bases, retained_reads, &fixed,
        )?;
        if !edits.is_empty() {
            let before = dir.join("molecules.pre_ir_polish.fasta");
            fs::rename(&fasta, &before)?;
            fs::rename(&fixed, &fasta)?;
            files.insert("pre_ir_polish_molecules".into(), path_str(&before));
            let lsc = edits.iter().filter(|e| e["region"] == "LSC").count();
            if lsc == 0 {
                log(&format!("plastid repeat polish: {} spans corrected in both copies", edits.len()));
            } else {
                log(&format!("plastid repeat polish: {} IR spans corrected in both copies and {lsc} LSC spans",
                    edits.len() - lsc));
            }
        }
        stage_profiles.push(guard.finish());
        edits
    } else {
        Vec::new()
    };
    // the molecules' lengths and topology after the steps above (a gap rebuilt into a circle,
    // runs polished) into the linearization, which chromosomes and the summary read
    if sync_molecules_with_fasta(&mut linear, &dir.join("molecules.fasta"))? {
        write_json(&dir.join("linearization.json"), &linear)?;
    }
    log("calling chromosomes and conformations");
    let chrom_guard = StageGuard::start("chromosomes");
    // a short-read run does not deliver free fragments without seed sequence
    // (`chromosomes::WITHHOLD_READS` read lengths)
    let median_read = median_read_length(&reads_used);
    let withhold = median_read
        .filter(|_| cfg.read_type == ReadType::Sr)
        .map(|l| PathBuf::from((l * crate::chromosomes::WITHHOLD_READS).to_string()));
    // a circle beside a longer molecule of its component is delivered apart only from one
    // median read up, with reads across its closing junction (`chromosomes::SUBCIRCLE_RULE`)
    let min_subcircle = median_read.map(|l| PathBuf::from(l.to_string()));
    Argv::new("solve chromosomes")
        .opt("--gfa", &graph)
        .opt("--evidence", dir.join("evidence.json"))
        .opt("--linearization", dir.join("linearization.json"))
        .opt("--molecules", dir.join("molecules.fasta"))
        .opt("--organelle-gfa", dir.join("organelle.gfa"))
        .each("--seeds", cfg.seeds.get(organelle).map_or(&[][..], Vec::as_slice))
        .each("--withhold-under", withhold.as_slice())
        .each("--min-subcircle", min_subcircle.as_slice())
        .opt("--out-json", dir.join("chromosomes.json"))
        .run()?;
    stage_profiles.push(chrom_guard.finish());
    let chromosomes = read_json(&dir.join("chromosomes.json"))?;
    let withheld: BTreeSet<u64> = chromosomes["withheld"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|w| w["molecule"].as_u64())
        .collect();
    // low-copy components beside the organelle: where their reads go past their ends
    // (`low_copy::judge`); a NUMT-like one without genes leaves molecules.fasta
    let low_copy = if cfg.read_type == ReadType::Hifi {
        let low_guard = StageGuard::start("low_copy");
        let t = Instant::now();
        let judged = crate::low_copy::judge(dir, &graph, &reads_used, &recruited.recruitment)?;
        if let Some(j) = &judged {
            log(&format!(
                "low-copy components: {} judged, {} low confidence ({} bp, {}), {} reads scanned in {:.1}s",
                j.summary["components"].as_array().map_or(0, Vec::len),
                j.summary["low_confidence"]["count"],
                j.summary["low_confidence"]["length"],
                crate::low_copy::LOW_CONFIDENCE_FASTA,
                j.summary["reads_scanned"],
                t.elapsed().as_secs_f64()
            ));
        }
        stage_profiles.push(low_guard.finish());
        judged
    } else {
        None
    };
    // what the run's own files say about the result, no other tool (`ovasm check assess`)
    log("assessing the assembly from its own evidence");
    let assess_guard = StageGuard::start("assess");
    Argv::new("check assess")
        .opt("--gfa", &graph)
        .opt("--evidence", dir.join("evidence.json"))
        .opt("--linearization", dir.join("linearization.json"))
        .opt("--chromosomes", dir.join("chromosomes.json"))
        .opt("--molecules", dir.join("molecules.fasta"))
        .opt("--organelle", organelle)
        .opt("--out-json", dir.join("assessment.json"))
        .run()?;
    stage_profiles.push(assess_guard.finish());
    let assessment = assessment_summary(&read_json(&dir.join("assessment.json"))?);
    // circular plastid molecules in the conventional layout (`plastid_layout`) before methylation
    // coordinate projection so `methylation.bed` uses the final LSC-IRb-SSC-IRa coordinates.
    let fasta = dir.join("molecules.fasta");
    let plastid_layout_summary = if organelle == "plastid" && fasta.exists() {
        let g = StageGuard::start("plastid_layout");
        let panel = Panel::embedded(6, &[])?;
        let res = Some(json!(crate::plastid_layout::rewrite_fasta(&fasta, &panel)?));
        stage_profiles.push(g.finish());
        res
    } else {
        None
    };
    // plant mitochondrion: the master circle from its anchor gene, isoforms appended (`master`);
    // like the plastid layout, before methylation projects coordinates onto molecules.fasta
    let master_circle_summary = if master_circle_rule(cfg, organelle) {
        let g = StageGuard::start("master_circle");
        let panel = Panel::embedded(6, &[])?;
        let res = Some(crate::master::finish(dir, &panel)?);
        stage_profiles.push(g.finish());
        res
    } else {
        fs::remove_file(crate::linearize::isoform_fasta_path(&fasta)).ok();
        None
    };
    let meth_bams: Vec<PathBuf> = if !cfg.methylation_bam.is_empty() {
        cfg.methylation_bam.clone()
    } else {
        cfg.reads.iter().filter(|p| crate::methylation::is_bam_path(p)).cloned().collect()
    };
    let methylation_summary = if cfg.methylation && !meth_bams.is_empty() && dir.join("molecules.fasta").exists() {
        log("profiling organelle base modifications and NUMT/NUPT separation");
        let meth_guard = StageGuard::start("methylation");
        let meth_dir = dir.join("methylation");
        let mut cmd = Argv::new("check methylation")
            .opt("--target", dir.join("molecules.fasta"))
            .opt("--gfa", dir.join("organelle.gfa"))
            .opt("--lineage", cfg.seed_lineage.name())
            .each("--bam", &meth_bams)
            .opt("--out", &meth_dir);
        if let Some(m) = cfg.max_read_methylation {
            cmd = cmd.opt("--max-cg-methylation", m.to_string());
        }
        cmd.run()?;
        files.insert("methylation_bed".into(), path_str(&meth_dir.join("methylation.bed")));
        files.insert("methylation_json".into(), path_str(&meth_dir.join("methylation.json")));
        files.insert("methylation_gfa".into(), path_str(&meth_dir.join("organelle.methyl.gfa")));
        let res = Some(read_json(&meth_dir.join("methylation.json"))?);
        stage_profiles.push(meth_guard.finish());
        res
    } else {
        None
    };
    let replicates = match cfg.mode {
        Mode::Fast => Value::Null,
        Mode::Standard => {
            // the result came from below the automatic k, or from a given start: start the
            // replicates there
            let rep_guard = StageGuard::start("replicates");
            let k = ladder.result().k;
            let res = run_replicates(
                cfg,
                &reads_used,
                dir,
                &assembly,
                (ladder.chosen > 0 || start.is_some()).then_some(k),
                &graph,
                filter.as_ref(),
            )?;
            stage_profiles.push(rep_guard.finish());
            res
        }
    };
    let mode = match (cfg.mode, replicates["status"].as_str()) {
        (Mode::Standard, Some("done")) => "standard",
        _ => "fast",
    };

    let molecules: Vec<&Value> = molecules_of(&linear)
        .into_iter()
        .enumerate()
        .filter(|(i, _)| !withheld.contains(&(*i as u64 + 1)))
        .map(|(_, m)| m)
        .filter(|m| !low_copy.as_ref().is_some_and(|j| j.moved_paths.contains(m["path"].as_str().unwrap_or_default())))
        .collect();
    let n_links = evidence["links"].as_array().map_or(0, Vec::len);
    for (key, name) in [
        ("assembly_graph", "assembly.gfa"),
        ("organelle_graph", "organelle.gfa"),
        ("graph_metadata", "organelle.json"),
        ("evidence", "evidence.json"),
        ("linearization", "linearization.json"),
        ("chromosomes", "chromosomes.json"),
        ("assessment", "assessment.json"),
        ("summary", "summary.json"),
    ] {
        files.insert(key.into(), path_str(&dir.join(name)));
    }
    if component_filter.is_some() {
        files.insert("filtered_assembly_graph".into(), path_str(&graph));
        files.insert(
            "component_filter".into(),
            path_str(&dir.join("components.json")),
        );
    }
    // what no cover explains, as partial paths (not molecules: see `ovasm solve linearize`)
    let partial_paths = linear["partial_paths"].as_array().map_or(0, Vec::len);
    let partial_lengths: Vec<u64> = linear["partial_paths"].as_array().into_iter().flatten()
        .filter_map(|p| p["length"].as_u64()).collect();
    let partial_bases: u64 = partial_lengths.iter().sum();
    if partial_paths > 0 {
        if let Some(f) = linear["partial_fasta"].as_str() {
            files.insert("partial_fasta".into(), f.to_string());
        }
    }
    if !molecules.is_empty() {
        files.insert(
            "assembly_fasta".into(),
            path_str(&dir.join("molecules.fasta")),
        );
    }
    if let Some(f) = linear["configurations_fasta"].as_str() {
        files.insert("configurations_fasta".into(), f.to_string());
    }
    if low_copy.as_ref().is_some_and(|j| j.summary["low_confidence"]["count"].as_u64() > Some(0)) {
        files.insert("low_confidence_fasta".into(), path_str(&dir.join(crate::low_copy::LOW_CONFIDENCE_FASTA)));
    }
    let mut report = json!({
        "backend": "ovasm",
        "organelle": organelle,
        "read_set": match cfg.read_set {
            ReadSet::WholeGenome => "whole_genome",
            ReadSet::Target => "target_reads",
        },
        "read_type": match cfg.read_type {
            ReadType::Hifi => "hifi_only",
            ReadType::Sr => "short_read",
        },
        "seed_database": recruited.seed_info,
        "recruited_reads": recruited.kept.map(|k| k.0),
        "recruited_bases": recruited.kept.map(|k| k.1),
        "recruitment": recruited.recruitment,
        "k": ladder.result().k,
        "k_tried": ladder
            .tried
            .iter()
            .enumerate()
            .map(|(i, o)| {
                let ap = primary_k_profiles.get(i).filter(|p| p.k == o.k);
                let mut item = json!({
                    "k": o.k,
                    "molecules": o.molecules,
                    "molecule_bases": o.molecule_bases,
                    "total_length": o.total_length,
                    "explained": o.explained(),
                    "accepted": o.accepted(),
                });
                if let Some(bp) = o.blunt_bases {
                    item["blunt_graph_bases"] = json!(bp);
                }
                if let Some(p) = ap {
                    item["elapsed_seconds"] = json!(p.elapsed_seconds);
                    item["assemble_seconds"] = json!(p.assemble_seconds);
                    item["filter_seconds"] = json!(p.filter_seconds);
                    item["evidence_seconds"] = json!(p.evidence_seconds);
                    item["linearize_seconds"] = json!(p.linearize_seconds);
                    item["stage_peak_rss_mb"] = json!(p.stage_peak_rss_mb);
                }
                item
            })
            .collect::<Vec<_>>(),
        // false: no k explained MIN_EXPLAINED of its graph with molecules; the files are those
        // of the attempt that came closest and the molecules are not to be trusted
        "k_accepted": ladder.accepted,
        "min_explained": MIN_EXPLAINED,
        "kept_attempt": ladder.chosen,
        "unitigs": assembly["unitigs"],
        "supported_links": evidence["links_supported"],
        "adjacency_supported_links": evidence["adjacency_supported_links"],
        "links": n_links,
        "molecules": molecules.len(),
        "lengths": molecules.iter().map(|m| m["length"].clone()).collect::<Vec<_>>(),
        "circular": molecules.iter().map(|m| m["circular"].clone()).collect::<Vec<_>>(),
        // paths the reads join where no cover of molecules was found: not molecules
        "partial_paths": partial_paths,
        "partial_bases": partial_bases,
        "partial_lengths": partial_lengths,
        "partial_scope": "Unresolved graph paths retained as sequence evidence; not complete molecules or certified organelle origin. Bases can overlap.",
        "component_filter": component_filter,
        "decisive": linear["decisive"],
        "unsolved_components": linear["unsolved_components"],
        "unbridged_anchors": linear["unbridged_anchors"],
        "skipped_anchors": linear["skipped_anchors"],
        "search_truncated": linear["search_truncated"],
        // how many chromosomes the molecules are (a range when the reads cannot tell), each with
        // its conformations and their shares, and the evidence (`ovasm solve chromosomes`)
        "chromosomes": chromosomes,
        // low-copy components and where their reads go past their ends (`low_copy::judge`)
        "low_copy": low_copy.as_ref().map(|j| j.summary.clone()),
        // copy number, junction reads, complexity, genes, plastid structure (assessment.json)
        "assessment": assessment,
        "scope": SCOPE,
        "mode_requested": match cfg.mode {
            Mode::Fast => "fast",
            Mode::Standard => "standard",
        },
        "mode": mode,
        "replicates": replicates,
        "sample": cfg.sample,
        "files": files,
        "peak_rss_mb": peak_rss_mb(),
    });
    report["stage_profiles"] = json!(stage_profiles);
    report["attempt_profiles"] = json!(*attempt_profiles.borrow());
    if dir == cfg.out {
        if let Some(ps) = protein_seeds_profile(&cfg.out) {
            report["protein_seeds"] = ps;
        }
    }
    if let Some(pl) = plastid_layout_summary {
        report["plastid_layout"] = pl;
    }
    if !plastid_repeat_polish.is_empty() {
        report["plastid_repeat_polish"] = json!(plastid_repeat_polish);
    }
    if let Some(f) = span_fill {
        report["span_fill"] = f;
    }
    if let Some(t) = tile_polish {
        report["tile_polish"] = t;
    }
    if let Some(mc) = master_circle_summary {
        report["master_circle"] = mc;
    }
    if let Some(h) = homopolymer_polish {
        report["homopolymer_polish"] = h;
        // the polished molecules' lengths, in the same order
        let polished: Vec<usize> = crate::reconstruct::read_fasta(&dir.join("molecules.fasta"))?
            .into_iter()
            .map(|(_, s)| s.len())
            .collect();
        if polished.len() == molecules.len() {
            report["lengths"] = json!(polished);
        }
    }
    if let Some(m) = methylation_summary {
        report["methylation"] = m;
    }
    // whether this is the organelle's result: the k ladder's acceptance, and the panel genes on
    // the molecules (`is_other_organelle`)
    let (status, status_reason) = if molecules.is_empty() || !fasta.exists() {
        ("no_molecules", String::new())
    } else {
        let seqs: Vec<Vec<u8>> = crate::reconstruct::read_fasta(&fasta)?.into_iter().map(|(_, s)| s).collect();
        let (target_genes, other_genes) = organelle_genes(organelle, seqs.iter().map(Vec::as_slice))?;
        if is_other_organelle(target_genes, other_genes) {
            ("failed_other_organelle", format!(
                "the molecules hold {other_genes} genes of the other organelle and {target_genes} of the {organelle}"))
        } else if !ladder.accepted {
            ("failed_untrustworthy", format!(
                "no k gave molecules explaining {:.0}% of the graph", MIN_EXPLAINED * 100.0))
        } else {
            ("assembled", String::new())
        }
    };
    crate::run_log::detail(format_args!(
        "[ovasm:linearize] selected | {organelle} | status: {status} | reason: {} | k: {} | graph: {} | supported links: {}/{} | decisive: {} | molecule lengths: {} bp | unresolved paths: {}",
        if status_reason.is_empty() { status } else { &status_reason },
        ladder.result().k,
        linear["graph"].as_str().unwrap_or_else(|| graph.to_str().unwrap_or("unavailable")),
        report["supported_links"], report["links"], report["decisive"], report["lengths"], report["partial_paths"]
    ));
    if graph_end_retry_accepted { finalize_graph_end_addback(dir, status)?; }
    if let ("assembled", Some(pt)) = (status, finished_plastid) {
        let g = parse_gfa(&graph)?;
        let walks = addback_walks(dir, &g)?;
        // The representatives and every reported configuration: a minor configuration's
        // junction is represented even when no representative passes through it.
        let represented = crate::graph_end_addback::represented_words(&represented_fastas(&fasta))?;
        let unplaced = crate::graph_end_addback::unplaced_segments(&g, &walks, &evidence, &pt.words, &represented);
        if !unplaced.is_empty() {
            // These are real graph segments, not inferred configurations or extra chromosomes.
            // They go to a file of their own beside the representatives, never into molecules.fasta.
            let unplaced_fasta = dir.join("molecules.unplaced.fasta");
            let mut writer = BufWriter::new(fs::File::create(&unplaced_fasta)?);
            let mut fragments = Vec::new();
            for i in unplaced {
                let name = format!("unplaced.{}", g.names[i]);
                let seq = &g.seqs[i];
                writeln!(writer, ">{name} circular=false length={} graph_segment={} status=unplaced_graph_segment", seq.len(), g.names[i])?;
                for line in seq.chunks(80) { writer.write_all(line)?; writer.write_all(b"\n")?; }
                fragments.push(json!({"name": name, "segment": g.names[i], "length": seq.len()}));
            }
            writer.flush()?;
            log(&format!("exported {} read-linked unplaced graph segment(s) -> {}", fragments.len(), unplaced_fasta.display()));
            let mut graph_report = read_json(&dir.join("linearization.json"))?;
            graph_report["unplaced_graph_segments"] = json!(fragments);
            write_json(&dir.join("linearization.json"), &graph_report)?;
            report["unplaced_graph_segments"] = graph_report["unplaced_graph_segments"].clone();
        }
    }
    if status == "assembled" && cfg.recover_mito_paths && organelle == "mitochondrion" {
        let nuclear = recruited.recruitment["depth_gate"]["nuclear_peak_depth"].as_f64();
        if let Some((plastid, nuclear)) = finished_plastid.zip(nuclear) {
            let supported = supported_repeat_context::publish(
                &parse_gfa(&graph)?, &graph, &fasta, &evidence, &linear, &plastid.words, nuclear,
            )?;
            if !supported.is_empty() {
                log(&format!(
                    "exported {} open graph fragment(s) linked to a published mitochondrial anchor",
                    supported.len(),
                ));
                report["read_supported_repeat_fragments"] = json!(supported);
            }
        }
    }
    if cfg.recover_mito_paths && cfg.read_type == ReadType::Hifi
        && cfg.seed_lineage == crate::seeddb::Lineage::Landplants
        && organelle == "mitochondrion" && status == "assembled"
    {
        let started = Instant::now();
        if let Some(placement) = graph_placement::partition(dir, organelle, &graph, &fasta, &cfg.sample, &evidence, &linear)? {
            for (key, file) in [
                ("unpartitioned_organelle_graph", graph_placement::ORIGINAL),
                ("unresolved_organelle_graph", graph_placement::SIDE),
                ("graph_placement", graph_placement::PLACEMENT),
            ] {
                report["files"][key] = json!(path_str(&dir.join(file)));
            }
            log(&format!("retained {} unresolved mitochondrial graph segment(s) in {} ({:.2}s)",
                placement["unresolved_segments"].as_array().map_or(0, Vec::len),
                graph_placement::SIDE, started.elapsed().as_secs_f64()));
            report["graph_placement"] = placement;
        }
    }
    report["status"] = json!(status);
    report["status_reason"] = json!(status_reason);
    if let Some(pooled) = assembly.get("pooled_or_heteroplasmic") {
        log("allelic bubbles suggest pooled or heteroplasmic reads; see assembly-report.txt");
        report["pooled_or_heteroplasmic"] = pooled.clone();
        if has_pooled_phases {
            report["pooled_or_heteroplasmic"]["unphased_polishing_skipped"] = json!(true);
        }
    }
    if matches!(pooled_phase, crate::assemble::PooledPhaseInput::HiFi(_))
        && status == "assembled"
        && fasta.is_file()
        && !recruited.reads.is_empty()
    {
        crate::pooled_phase::resolve_molecules(dir, &fasta, &recruited.reads, false, &mut report)?;
    }
    let timing = overall_guard.finish();
    report["elapsed_seconds"] = json!(timing.elapsed_seconds);
    report["cpu_seconds"] = json!(timing.cpu_seconds);
    report["stage_peak_rss_mb"] = json!(timing.stage_peak_rss_mb);
    write_json(&dir.join("summary.json"), &report)?;
    let mut message = format!(
        "{organelle}: {} representative molecules; supported links {}/{n_links}; decisive={}",
        molecules.len(),
        evidence["links_supported"],
        linear["decisive"]
    );
    if molecules.is_empty() {
        message += "; no representative sequence, inspect the graph and evidence";
    } else if !ladder.accepted {
        message += &format!(
            "; NOT TRUSTWORTHY: no k gave molecules explaining {:.0}% of the graph (best: {:.0}% at k={})",
            MIN_EXPLAINED * 100.0,
            ladder.result().explained() * 100.0,
            ladder.result().k
        );
    }
    if status == "failed_other_organelle" {
        message += &format!("; FAILED: {status_reason}, not the {organelle}");
    }
    if let Some(f) = &component_filter {
        if f["removed_components"].as_u64().unwrap_or(0) > 0 {
            message += &format!(
                "; {} graph components ({} bp) removed as not the {organelle}",
                f["removed_components"], f["removed_length"]
            );
        }
    }
    log(&message);
    crate::metrics::trim_allocator();
    Ok(report)
}

/// Genes of the other organelle that, at twice the target's, make an assembly the other
/// organelle's (`find classify`'s `min_genes` and margin).
pub(crate) const OTHER_ORGANELLE_GENES: usize = 5;

/// Whether molecules with these panel genes are the other organelle's (`OTHER_ORGANELLE_GENES`).
pub(crate) fn is_other_organelle(target_genes: usize, other_genes: usize) -> bool {
    other_genes >= OTHER_ORGANELLE_GENES && other_genes >= 2 * target_genes
}

/// Panel genes on `seqs`: (of `organelle`, of the other organelle), one stretch enough.
pub(crate) fn organelle_genes<'a>(organelle: &str, seqs: impl IntoIterator<Item = &'a [u8]>) -> Result<(usize, usize)> {
    let panel = Panel::embedded(6, &[])?;
    let p = crate::panel::PanelParams { min_gene_segments: 1, ..crate::panel::PanelParams::default() };
    let (mito, plastid) = crate::panel::sequence_genes(seqs, &panel, &p);
    Ok(if organelle == "plastid" { (plastid.genes, mito.genes) } else { (mito.genes, plastid.genes) })
}

/// `ovasm run`'s delivery: an organelle whose run failed (`status` failed_*) keeps its molecules
/// as `molecules.failed.fasta`, not as the organelle's `molecules.fasta`; summary.json says so.
fn withhold_failed(out: &Path, report: &mut Value) -> Result<()> {
    let mut changed = false;
    let keys: Vec<Option<String>> = match report["organelles"].as_object() {
        Some(m) => m.keys().cloned().map(Some).collect(),
        None => vec![None],
    };
    for key in keys {
        let dir = key.as_ref().map_or_else(|| out.to_path_buf(), |o| out.join(o));
        let entry = match &key {
            Some(o) => &mut report["organelles"][o.as_str()],
            None => &mut *report,
        };
        if !entry["status"].as_str().is_some_and(|s| s.starts_with("failed_")) {
            continue;
        }
        let (from, to) = (dir.join("molecules.fasta"), dir.join("molecules.failed.fasta"));
        if from.exists() {
            fs::rename(&from, &to)?;
            entry["withheld_fasta"] = json!(to.to_string_lossy());
            changed = true;
            if key.is_some() {
                write_json(&dir.join("summary.json"), entry)?;
            }
        }
    }
    if changed {
        write_json(&out.join("summary.json"), report)?;
    }
    Ok(())
}

/// The filter's report as it goes into `summary.json`: the counts and, for each removed
/// component, what it was and why (`components.json` has every component).
fn component_filter_summary(report: &Value) -> Value {
    let removed: Vec<Value> = report["components"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|c| c["kept"] == false)
        .map(|c| {
            json!({
                "segments": c["segments"].as_array().map_or(0, Vec::len),
                "length": c["length"],
                "depth": c["depth"],
                "target_genes": c["target_genes"].as_array().map_or(0, Vec::len),
                "other_genes": c["other_genes"].as_array().map_or(0, Vec::len),
                "reason": c["reason"],
            })
        })
        .collect();
    let gene_free: Vec<Value> = report["components"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|c| c["reason"] == "gene_free" || c["reason"] == "gene_free_shallow")
        .map(|c| json!({"segments": c["segments"], "length": c["length"], "depth": c["depth"], "shallow": c["reason"] == "gene_free_shallow"}))
        .collect();
    json!({
        "reference_depth": report["reference_depth"],
        "gene_free": gene_free,
        "excluded_gfa": report["excluded_gfa"],
        "kept_components": report["kept_components"],
        "kept_length": report["kept_length"],
        "removed_components": report["removed_components"],
        "removed_length": report["removed_length"],
        "removed": removed,
    })
}

fn validate(cfg: &RunConfig) -> Result<()> {
    if cfg.recover_mito_paths
        && (cfg.read_type != ReadType::Hifi || cfg.seed_lineage != crate::seeddb::Lineage::Landplants
            || cfg.organelle == OrganelleChoice::Plastid)
    {
        bail!("--recover-mito-paths requires land-plant HiFi input and a mitochondrial target");
    }
    if cfg.read_source_exclusions.is_some()
        && (cfg.read_set != ReadSet::WholeGenome || cfg.recruit != RecruitBy::Seeds)
    {
        bail!("--read-source-exclusions requires whole-genome recruitment with --recruit seeds");
    }
    if cfg.recruit_cache.is_some()
        && (cfg.read_set == ReadSet::Target || cfg.recruit == RecruitBy::Discover)
    {
        bail!("--recruit-cache requires whole-genome seed recruitment (seeds or both)");
    }
    for r in &cfg.reads {
        if !r.is_file() {
            bail!(
                "reads not found: {} (a FASTQ/FASTA file, optionally .gz)",
                r.display()
            );
        }
    }
    for (name, paths) in &cfg.seeds {
        if name != "mitochondrion" && name != "plastid" {
            bail!("--seeds: organelle must be mitochondrion or plastid, got {name:?}");
        }
        for p in paths {
            if !p.is_file() {
                bail!("seed FASTA not found: {}", p.display());
            }
        }
    }
    if !(1..=replicate::MAX_REPLICATES).contains(&cfg.replicates)
        || !(cfg.replicates..=replicate::MAX_REPLICATES).contains(&cfg.max_replicates)
    {
        bail!(
            "--replicates must be 1..={} and --max-replicates between it and {}",
            replicate::MAX_REPLICATES,
            replicate::MAX_REPLICATES
        );
    }
    if cfg.replicate_depth.is_some_and(|d| d.is_nan() || d <= 0.0) {
        bail!("--replicate-depth must be positive");
    }
    if cfg.read_set == ReadSet::Target {
        if cfg.organelle == OrganelleChoice::Both {
            bail!(
                "--read-set target takes the reads of one organelle; run mitochondrion and \
                 plastid each on their own reads"
            );
        }
        if cfg.recruit != RecruitBy::Seeds {
            bail!("--recruit {:?} needs --read-set whole-genome", cfg.recruit);
        }
        return Ok(());
    }
    if cfg.recruit != RecruitBy::Seeds && cfg.read_type != ReadType::Hifi {
        bail!("seed-free discovery (--recruit discover|both) supports HiFi reads only");
    }
    if cfg.recruit == RecruitBy::Discover {
        return Ok(());
    }
    let wanted: &[&str] = match cfg.organelle {
        OrganelleChoice::Mitochondrion => &["mitochondrion"],
        OrganelleChoice::Plastid => &["plastid"],
        OrganelleChoice::Both => &["mitochondrion", "plastid"],
    };
    for o in wanted {
        if !cfg.seeds.contains_key(*o) {
            bail!(
                "whole-genome reads need seeds for the {o}: give --seeds {o}=<fasta> (`ovasm \
                 run` takes the built-in seed library when --seeds is left out), or use \
                 --recruit discover, or give the target reads with --read-set target"
            );
        }
    }
    // Only lineages with a plastid need the competing seed: an animal or fungal mitochondrion
    // has no plastid genome to run into.
    if wanted.len() == 1 && !cfg.single_seed && cfg.seed_lineage == crate::seeddb::Lineage::Landplants {
        let other = other_organelle(wanted[0]);
        if !cfg.seeds.contains_key(other) {
            bail!(
                "give --seeds {other}=<fasta> as well: the other organelle is seeded too, so \
                 that its reads are claimed by their own target (mitochondrial seeds alone \
                 extend into the much deeper plastid genome through shared MTPT stretches). \
                 --single-seed recruits without it"
            );
        }
    }
    Ok(())
}

/// Run the pipeline; returns what was written to `<out>/summary.json`. With `--organelle both`
/// that is `{"organelles": {name: summary or {"error": ...}}}` and each organelle's own
/// summary is in its directory.
pub fn run(cfg: &RunConfig) -> Result<Value> {
    run_with_pooled(cfg, crate::assemble::PooledPhaseInput::Off)
}

pub(crate) fn run_with_pooled(cfg: &RunConfig, phase: crate::assemble::PooledPhaseInput<'_>) -> Result<Value> {
    let mut report = run_assembly(cfg, None, None, phase, None)?;
    withhold_failed(&cfg.out, &mut report)?;
    Ok(report)
}

pub(crate) fn run_with_sr_evidence_floor(cfg: &RunConfig, sr_min_graph_bases: Option<u64>) -> Result<Value> {
    run_with_experimental_deep_bubble(cfg, sr_min_graph_bases, None, None)
}

struct RetainedReplayCache(Option<PathBuf>);

impl Drop for RetainedReplayCache {
    fn drop(&mut self) {
        if let Some(dir) = self.0.take() {
            let _ = crate::replay::Replay::remove_dir(&dir);
        }
    }
}

pub(crate) fn run_with_experimental_deep_bubble(
    cfg: &RunConfig,
    sr_min_graph_bases: Option<u64>,
    experimental_deep_bubble_fraction: Option<f64>,
    pan_plastid: Option<components::PanPlastid>,
) -> Result<Value> {
    run_assembly(cfg, sr_min_graph_bases, experimental_deep_bubble_fraction, crate::assemble::PooledPhaseInput::Off, pan_plastid)
}

fn run_assembly(
    cfg: &RunConfig,
    sr_min_graph_bases: Option<u64>,
    experimental_deep_bubble_fraction: Option<f64>,
    pooled_phase: crate::assemble::PooledPhaseInput<'_>,
    mut pan_plastid: Option<components::PanPlastid>,
) -> Result<Value> {
    if let Some(f) = experimental_deep_bubble_fraction {
        if cfg.read_type != ReadType::Sr || !(f > 0.0 && f <= 1.0) { bail!("experimental deep bubble fraction requires short reads and a value in (0, 1]"); }
    }
    let t0 = Instant::now();
    let pipeline_guard = StageGuard::start("pipeline");
    validate(cfg)?;
    crate::run_log::detail(format_args!(
        "[ovasm:run] {:?} | {:?} | {:?} | {:?} mode | lineage: {} | threads: {} | input files: {} | sample: {}",
        cfg.read_type, cfg.read_set, cfg.organelle, cfg.mode, cfg.seed_lineage.name(),
        rayon::current_num_threads(), cfg.reads.len(), cfg.sample
    ));
    fs::create_dir_all(&cfg.out)?;
    let retained_replay_dir = if cfg.read_type == ReadType::Hifi
        && cfg.gated_recruit
        && cfg.placeholder_recruit_qualities
    {
        match cfg.shared_replay.as_ref().and_then(|m| m.lock().ok()) {
            Some(mut g) => match g.as_mut() {
                Some(r) => {
                    r.set_defer_remove(true)?;
                    Some(r.dir().to_path_buf())
                }
                None => None,
            },
            None => None,
        }
    } else {
        None
    };
    let _retained_replay = RetainedReplayCache(retained_replay_dir.clone());
    let organelles: &[&'static str] = match cfg.organelle {
        OrganelleChoice::Mitochondrion => &["mitochondrion"],
        OrganelleChoice::Plastid => &["plastid"],
        OrganelleChoice::Both => &["mitochondrion", "plastid"],
    };
    if let [organelle] = organelles {
        if shallow_retry_applies(cfg) {
            let report = shallow_gate_retry(cfg, organelle, sr_min_graph_bases, experimental_deep_bubble_fraction, pooled_phase);
            if report.is_ok() {
                pipeline_guard.finish();
            }
            return report;
        }
    }
    let preserve_pools = post_plastid_addback(cfg);
    let pools = UndownsampledPools(if preserve_pools {
        organelles.iter().map(|o| crate::recruit::pre_downsample_path(&cfg.out.join("recruit"), o)).collect()
    } else { Vec::new() });
    let mut files = BTreeMap::new();
    let mut shared_gate = cfg.shared_depth_gate.clone();
    let mut plastid_bait = crate::graph_end_addback::Words::default();
    let mut recruit_profile: Option<StageRecord> = None;
    let mut recruited: BTreeMap<&'static str, Result<Recruited>> = match cfg.read_set {
        ReadSet::Target => {
            log("using the supplied target reads; whole-genome recruitment was not run");
            if !cfg.seeds.is_empty() {
                log("note: --seeds are not used for recruitment with --read-set target");
            }
            organelles
                .iter()
                .map(|&o| {
                    (
                        o,
                        Ok(Recruited {
                            reads: cfg.reads.clone(),
                            kept: None,
                            seed_info: json!({"source": "none"}),
                            discovered: false,
                            recruitment: Value::Null,
                        }),
                    )
                })
                .collect()
        }
        ReadSet::WholeGenome => {
            if cfg.recruit == RecruitBy::Discover && !cfg.seeds.is_empty() {
                log("note: --seeds are not used with --recruit discover");
            }
            let rec_guard = StageGuard::start(if organelles.len() > 1 {
                "shared_recruitment"
            } else {
                "organelle_recruitment"
            });
            let r = recruit_all(cfg, organelles, &mut files, &mut shared_gate, &mut plastid_bait)?;
            recruit_profile = Some(rec_guard.finish());
            crate::metrics::trim_allocator();
            r
        }
    };
    if let [organelle] = organelles {
        let r = recruited
            .remove(organelle)
            .expect("one entry per organelle")?;
        let report = assemble_organelle(cfg, organelle, &r, &cfg.out, files, sr_min_graph_bases, experimental_deep_bubble_fraction, pooled_phase, &[], shared_gate.as_deref(), None, retained_replay_dir.as_deref(), pan_plastid);
        if report.is_ok() {
            pipeline_guard.finish();
        }
        return report;
    }
    let mut results = Map::new();
    let mut failed = Vec::new();
    // each organelle's reads, for the other's open-end rescue (`tip_rescue`)
    let reads_of: BTreeMap<&str, Vec<PathBuf>> = recruited
        .iter()
        .filter_map(|(o, r)| r.as_ref().ok().map(|r| (*o, r.reads.clone())))
        .collect();
    let mut finished_plastid = None;
    let ordered = if preserve_pools { &["plastid", "mitochondrion"][..] } else { organelles };
    for &organelle in ordered {
        let pan_plastid = if organelle == "mitochondrion" { pan_plastid.take() } else { None };
        let other_reads = reads_of
            .get(other_organelle(organelle))
            .cloned()
            .unwrap_or_default();
        let result = recruited
            .remove(organelle)
            .expect("one entry per organelle")
            .and_then(|r| {
                assemble_organelle(cfg, organelle, &r, &cfg.out.join(organelle), files.clone(), sr_min_graph_bases, experimental_deep_bubble_fraction, pooled_phase, &other_reads, shared_gate.as_deref(), finished_plastid.as_ref(), retained_replay_dir.as_deref(), pan_plastid)
            });
        match result {
            Ok(report) => {
                if preserve_pools && organelle == "plastid" && report["status"] == "assembled" {
                    if let Some(fasta) = report["files"]["assembly_fasta"].as_str() {
                        let molecules = parse_fasta_records(Path::new(fasta))?;
                        let mut words = crate::graph_end_addback::plastid_words(&molecules);
                        if !words.is_empty() {
                            let molecule_words = if cfg.recover_mito_paths { words.clone() }
                                else { Default::default() };
                            let calibration = crate::graph_end_addback::pool_calibration(&molecules);
                            if let Some(graph) = report["files"]["filtered_assembly_graph"].as_str()
                                .or_else(|| report["files"]["assembly_graph"].as_str())
                            {
                                words.extend(plastid_graph_words(Path::new(graph))?);
                            }
                            let plastid_pool = crate::recruit::pre_downsample_path(&cfg.out.join("recruit"), "plastid");
                            finished_plastid = Some(FinishedPlastid {
                                words, molecule_words, molecules_path: PathBuf::from(fasta),
                                bait: std::mem::take(&mut plastid_bait),
                                calibration, plastid_pool, pools: &pools.0,
                            });
                        }
                    }
                }
                results.insert(organelle.into(), report);
            }
            Err(e) => {
                let message = format!("{e:#}");
                log(&format!("{organelle} failed: {message}"));
                results.insert(organelle.into(), json!({"error": message}));
                failed.push(organelle);
            }
        }
    }
    let cross_guard = StageGuard::start("cross_organelle");
    let cross_organelle = crate::retained::cross_organelle(&cfg.out, &cfg.out, crate::kmer::MAX_K)?;
    let cross_organelle_profile = cross_guard.finish();
    let overall = pipeline_guard.finish();
    let mut report = json!({
        "backend": "ovasm",
        "organelles": results,
        "cross_organelle_candidates": cross_organelle,
        "failed": failed,
        "elapsed_seconds": t0.elapsed().as_secs_f64(),
        "cpu_seconds": overall.cpu_seconds,
        "stage_peak_rss_mb": overall.stage_peak_rss_mb,
        "peak_rss_mb": peak_rss_mb(),
        "recruit_profile": recruit_profile,
        "cross_organelle_profile": cross_organelle_profile,
    });
    if let Some(ps) = protein_seeds_profile(&cfg.out) {
        report["protein_seeds"] = ps;
    }
    write_json(&cfg.out.join("summary.json"), &report)?;
    if !failed.is_empty() {
        bail!(
            "{} failed (see {}); the other organelle's results are in its directory",
            failed.join(" and "),
            cfg.out.join("summary.json").display()
        );
    }
    Ok(report)
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_finished_run_loses_only_its_own_recorded_intermediates() {
        let base = std::env::temp_dir().join(format!("ovasm-intermediates-{}", std::process::id()));
        let _ = fs::remove_dir_all(&base);
        let out = base.join("run");
        let write = |p: &Path, n: usize| {
            fs::create_dir_all(p.parent().unwrap()).unwrap();
            fs::write(p, vec![b'@'; n]).unwrap();
        };
        // a recruitment folder as recruit writes it, its recruit.json naming its files
        let recruit_tree = |dir: &Path| {
            let sc = dir.join("source_candidates");
            for (f, n) in [
                ("numt_candidates.fastq", 1000),
                (".pass.mitochondrion.fastq", 300),
                ("mitochondrion.fastq", 500),
                ("plastid.fastq", 400),
                ("recruit.json", 0),
                ("source_candidates/mitochondrion.fastq", 200),
                ("source_candidates/plastid.fastq", 100),
                ("source_candidates/mt-pt-shared-reads.fastq", 50),
                ("source_candidates/summary.json", 20),
                ("source_candidates/nuclear-insertion-candidates.jsonl", 30),
                ("input-cache/sequence.bin", 700),
            ] {
                write(&dir.join(f), n);
            }
            let report = json!({
                "numt_output": dir.join("numt_candidates.fastq"),
                "targets": [{"name": "mitochondrion"}, {"name": "plastid"}],
                "outputs": [{"output": dir.join("mitochondrion.fastq")}, {"output": dir.join("plastid.fastq")}],
                "source_candidates": {
                    "mt_pt_shared_fastq": sc.join("mt-pt-shared-reads.fastq"),
                    "original_merged_pool": dir.join("numt_candidates.fastq"),
                    "target_files": [{"fastq": sc.join("mitochondrion.fastq")}, {"fastq": sc.join("plastid.fastq")}],
                },
            });
            write_json(&dir.join("recruit.json"), &report).unwrap();
        };
        recruit_tree(&out.join("recruit"));
        recruit_tree(&out.join("recruit/round2"));
        let pid = 4242u32;
        recruit_tree(&out.join(format!("{RUN_DIR_PREFIX}{pid}-1/recruit")));
        // left alone: another process's staging folder, another sample's run, an old tree, and a
        // recruit.json naming a file outside its folder
        recruit_tree(&out.join(format!("{RUN_DIR_PREFIX}{}/recruit", pid + 1)));
        recruit_tree(&out.join("other-sample/recruit"));
        recruit_tree(&out.join("old/recruit/round1"));
        write(&base.join("elsewhere.fastq"), 10);
        let stray = out.join("recruit/round3");
        write(&stray.join("x"), 1);
        write_json(&stray.join("recruit.json"), &json!({"numt_output": base.join("elsewhere.fastq")})).unwrap();
        let (removed, freed, errors) = remove_intermediates_of(&out, pid);
        assert!(errors.is_empty(), "{errors:?}");
        let ours = |dir: &Path| {
            vec![
                dir.join("numt_candidates.fastq"),
                dir.join(".pass.mitochondrion.fastq"),
                dir.join("source_candidates/mitochondrion.fastq"),
                dir.join("source_candidates/plastid.fastq"),
                dir.join("source_candidates/mt-pt-shared-reads.fastq"),
                dir.join("input-cache"),
            ]
        };
        let mut want: Vec<PathBuf> = Vec::new();
        for d in [out.join("recruit"), out.join("recruit/round2"), out.join(format!("{RUN_DIR_PREFIX}{pid}-1/recruit"))] {
            want.extend(ours(&d));
        }
        let mut got = removed.clone();
        got.sort();
        want.sort();
        assert_eq!(got, want);
        assert_eq!(freed, 3 * (1000 + 300 + 200 + 100 + 50 + 700));
        for p in &want {
            assert!(fs::symlink_metadata(p).is_err(), "{} removed", p.display());
        }
        for d in [out.join("recruit"), out.join("recruit/round2")] {
            for f in ["mitochondrion.fastq", "plastid.fastq", "recruit.json", "source_candidates/summary.json", "source_candidates/nuclear-insertion-candidates.jsonl"] {
                assert!(d.join(f).exists(), "{} kept", d.join(f).display());
            }
        }
        for d in [out.join(format!("{RUN_DIR_PREFIX}{}/recruit", pid + 1)), out.join("other-sample/recruit"), out.join("old/recruit/round1")] {
            for f in ["numt_candidates.fastq", ".pass.mitochondrion.fastq", "source_candidates/plastid.fastq", "input-cache/sequence.bin"] {
                assert!(d.join(f).exists(), "{} untouched", d.join(f).display());
            }
        }
        assert!(base.join("elsewhere.fastq").exists(), "a path outside the folder is not removed");
        // nothing left of ours a second time; a missing folder is no error
        assert_eq!(remove_intermediates_of(&out, pid).1, 0);
        assert_eq!(remove_intermediates_of(&base.join("absent"), pid).1, 0);
        // a link is removed, not what it points at
        #[cfg(unix)]
        {
            let target = base.join("target.fastq");
            fs::write(&target, b"@x").unwrap();
            std::os::unix::fs::symlink(&target, out.join("recruit/numt_candidates.fastq")).unwrap();
            remove_intermediates_of(&out, pid);
            assert!(target.exists() && fs::symlink_metadata(out.join("recruit/numt_candidates.fastq")).is_err());
        }
        fs::remove_dir_all(&base).ok();
    }

    #[test]
    fn only_this_pids_staging_folders_are_cleaned_and_a_bad_report_is_a_warning() {
        let base = std::env::temp_dir().join(format!("ovasm-intermediates-pid-{}", std::process::id()));
        let _ = fs::remove_dir_all(&base);
        let out = base.join("run");
        let numt = |name: &str| out.join(name).join("recruit/numt_candidates.fastq");
        for name in [".ovasm_run_12", ".ovasm_run_12-3", ".ovasm_run_123", ".ovasm_run_12x", ".ovasm_run_12-", ".ovasm_run_12-3x"] {
            let p = numt(name);
            fs::create_dir_all(p.parent().unwrap()).unwrap();
            fs::write(&p, b"@r\n").unwrap();
            write_json(&p.parent().unwrap().join("recruit.json"), &json!({"numt_output": p, "targets": [{"name": "../escape"}]})).unwrap();
        }
        // a target name that would lead out of the folder is not followed
        fs::write(out.join(".ovasm_run_12/escape.fastq"), b"x").unwrap();
        fs::write(out.join(".ovasm_run_12/recruit/..escape.fastq"), b"x").unwrap();
        let (removed, _, errors) = remove_intermediates_of(&out, 12);
        assert!(errors.is_empty(), "{errors:?}");
        let mut got = removed;
        got.sort();
        assert_eq!(got, vec![numt(".ovasm_run_12"), numt(".ovasm_run_12-3")]);
        for name in [".ovasm_run_123", ".ovasm_run_12x", ".ovasm_run_12-", ".ovasm_run_12-3x"] {
            assert!(numt(name).exists(), "{name} untouched");
        }
        assert!(out.join(".ovasm_run_12/escape.fastq").exists());
        // a recruit.json that does not parse: a warning, the rest still removed, the run unharmed
        let bad = out.join("recruit");
        fs::create_dir_all(bad.join("input-cache")).unwrap();
        fs::write(bad.join("input-cache/sequence.bin"), b"0123").unwrap();
        fs::write(bad.join("recruit.json"), b"{ not json").unwrap();
        fs::write(bad.join("numt_candidates.fastq"), b"@r\n").unwrap();
        write_json(&out.join("summary.json"), &json!({"backend": "ovasm"})).unwrap();
        let (removed, freed, errors) = remove_intermediates_of(&out, 99);
        assert_eq!(removed, vec![bad.join("input-cache")]);
        assert_eq!(freed, 4);
        assert_eq!(errors.len(), 1, "{errors:?}");
        assert!(bad.join("numt_candidates.fastq").exists(), "unnamed by a report, kept");
        fs::create_dir_all(bad.join("input-cache")).unwrap();
        let _ = finish_intermediates(&out, "complete", false);
        let summary: Value = serde_json::from_str(&fs::read_to_string(out.join("summary.json")).unwrap()).unwrap();
        assert_eq!(summary["intermediates_removed"]["errors"].as_array().unwrap().len(), 1);
        // a summary.json that does not parse is left as it is
        fs::write(out.join("summary.json"), b"[broken").unwrap();
        let _ = finish_intermediates(&out, "complete", false);
        assert_eq!(fs::read(out.join("summary.json")).unwrap(), b"[broken");
        fs::remove_dir_all(&base).ok();
    }

    #[test]
    fn only_a_complete_or_partial_run_removes_intermediates_and_says_so() {
        let out = std::env::temp_dir().join(format!("ovasm-finish-intermediates-{}", std::process::id()));
        let _ = fs::remove_dir_all(&out);
        let numt = out.join("recruit/numt_candidates.fastq");
        let make = || {
            fs::create_dir_all(out.join("recruit")).unwrap();
            fs::write(&numt, b"@r\nA\n+\nI\n").unwrap();
            fs::write(out.join("recruit/mitochondrion.fastq"), b"@m\nA\n+\nI\n").unwrap();
            write_json(&out.join("recruit/recruit.json"), &json!({"numt_output": numt})).unwrap();
            write_json(&out.join("summary.json"), &json!({"backend": "ovasm"})).unwrap();
        };
        for status in ["failed", "no_molecule", "", "complete", "partial"] {
            make();
            assert_eq!(finish_intermediates(&out, status, true), 0, "--keep-intermediates keeps them ({status})");
            assert!(numt.exists());
            let freed = finish_intermediates(&out, status, false);
            let summary: Value = serde_json::from_str(&fs::read_to_string(out.join("summary.json")).unwrap()).unwrap();
            if matches!(status, "complete" | "partial") {
                assert!(freed > 0 && !numt.exists(), "{status}: removed");
                assert_eq!(summary["intermediates_removed"]["paths"][0], path_str(&numt));
            } else {
                assert!(freed == 0 && numt.exists(), "{status}: kept for debugging");
                assert!(summary.get("intermediates_removed").is_none());
            }
            assert!(out.join("recruit/mitochondrion.fastq").exists());
        }
        fs::remove_dir_all(&out).ok();
    }

    /// A test `--out` with an attempt writer: `write(dir, fasta)` writes what a single-organelle
    /// attempt leaves at the top of its folder (the FASTA, linearization, evidence, graph and a
    /// summary naming them by path) and returns the summary.
    fn staged_fixture(tag: &str) -> std::path::PathBuf {
        let out = std::env::temp_dir().join(format!("ovasm-staged-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        std::fs::create_dir_all(&out).unwrap();
        out
    }

    fn write_attempt(dir: &std::path::Path, fasta: &str, circular: bool) -> serde_json::Value {
        use super::write_json;
        use serde_json::json;
        use std::fs;
        fs::create_dir_all(dir.join("recruit")).unwrap();
        fs::write(dir.join("recruit/reads.fastq"), fasta).unwrap();
        let fasta_path = dir.join("molecules.fasta");
        let graph_path = dir.join("assembly.gfa");
        fs::write(&fasta_path, fasta).unwrap();
        fs::write(&graph_path, fasta).unwrap();
        write_json(&dir.join("linearization.json"), &json!({ "fasta": &fasta_path, "of": fasta })).unwrap();
        write_json(&dir.join("evidence.json"), &json!({ "gfa": graph_path, "of": fasta })).unwrap();
        let s = json!({
            "status": "complete", "lengths": [fasta.len()], "circular": [circular],
            "molecules": 1, "fasta": fasta_path, "of": fasta,
        });
        write_json(&dir.join("summary.json"), &s).unwrap();
        s
    }

    /// C17 #1: the first attempt (one long linear molecule) stays when the second (a shorter
    /// circle) does not replace it. Every file at the top of `--out` is the first's, the FASTA,
    /// linearization.json and evidence.json included, and every report names `--out`; when the
    /// second attempt fails after writing part of its files, the same. The second stays when it
    /// is preferred, whole.

    #[test]
    fn shallow_retry_runs_for_a_few_linear_molecules_only() {
        assert_eq!(shallow_retry_plan(0), RetryPlan::NotNeeded);
        assert_eq!(shallow_retry_plan(1), RetryPlan::Retry);
        assert_eq!(shallow_retry_plan(SHALLOW_RETRY_MAX_LINEAR), RetryPlan::Retry);
        assert_eq!(shallow_retry_plan(SHALLOW_RETRY_MAX_LINEAR + 1), RetryPlan::TooManyLinear);
        // Larix sibirica: 31 linear of 35 at the default gate
        assert_eq!(shallow_retry_plan(31), RetryPlan::TooManyLinear);
    }

    #[test]
    fn the_attempt_kept_comes_out_whole_with_its_fasta_and_its_reports_naming_out() {
        use super::{prefer_retry, staged_run};
        use std::fs;
        for second_fails in [false, true] {
            let out = staged_fixture(if second_fails { "first-fails2" } else { "first-stays" });
            let (report, kept) = staged_run(
                &out,
                |d| Ok(write_attempt(d, &"A".repeat(100), false)),
                |_, d| {
                    let s = write_attempt(d, &"B".repeat(90), true);
                    if second_fails {
                        fs::remove_file(d.join("molecules.fasta")).unwrap();
                        return Some(Err(anyhow::anyhow!("failed after removing its FASTA")));
                    }
                    Some(Ok(s))
                },
                prefer_retry,
            )
            .unwrap();
            assert_eq!(kept, if second_fails { super::Retry::Failed { disk_full: false, error: "failed after removing its FASTA".into() } } else { super::Retry::KeptFirst });
            let a = "A".repeat(100);
            assert_eq!(fs::read_to_string(out.join("molecules.fasta")).unwrap(), a);
            assert_eq!(fs::read_to_string(out.join("recruit/reads.fastq")).unwrap(), a);
            let fasta = out.join("molecules.fasta").to_string_lossy().into_owned();
            for f in ["linearization.json", "summary.json"] {
                let v: serde_json::Value = serde_json::from_str(&fs::read_to_string(out.join(f)).unwrap()).unwrap();
                assert_eq!((v["fasta"].as_str().unwrap(), v["of"].as_str().unwrap()), (fasta.as_str(), a.as_str()), "{f}");
            }
            let ev: serde_json::Value = serde_json::from_str(&fs::read_to_string(out.join("evidence.json")).unwrap()).unwrap();
            assert_eq!(ev["gfa"].as_str().unwrap(), out.join("assembly.gfa").to_string_lossy());
            assert_eq!(report["fasta"].as_str().unwrap(), fasta);
            let left: Vec<_> = fs::read_dir(&out).unwrap().flatten().map(|e| e.file_name().to_string_lossy().into_owned()).collect();
            assert!(left.iter().all(|n| !n.starts_with(".ovasm_run_")), "{left:?}");
            fs::remove_dir_all(&out).unwrap();
        }
        let out = staged_fixture("second-stays");
        let (report, kept) = staged_run(
            &out,
            |d| Ok(write_attempt(d, &"A".repeat(100), false)),
            |_, d| Some(Ok(write_attempt(d, &"C".repeat(120), true))),
            prefer_retry,
        )
        .unwrap();
        assert_eq!(kept, super::Retry::KeptSecond);
        let c = "C".repeat(120);
        for f in ["molecules.fasta", "assembly.gfa", "recruit/reads.fastq"] {
            assert_eq!(fs::read_to_string(out.join(f)).unwrap(), c, "{f}");
        }
        assert_eq!(report["fasta"].as_str().unwrap(), out.join("molecules.fasta").to_string_lossy());
        fs::remove_dir_all(&out).unwrap();
    }

    /// C17 #2: files another process puts in `--out` while the run is made (a top-level
    /// reference.json during the second attempt, seeds/foreign.txt during the first, in a folder
    /// of the name the run writes too) are never moved or deleted, whichever attempt stays.
    #[test]
    fn files_others_put_in_out_during_the_run_are_never_moved_or_deleted() {
        use super::{prefer_retry, staged_run};
        use std::fs;
        for second_len in [90, 120] {
            let out = staged_fixture(&format!("foreign-{second_len}"));
            fs::write(out.join("notes.txt"), "mine").unwrap();
            let (_, kept) = staged_run(
                &out,
                |d| {
                    fs::create_dir_all(out.join("seeds")).unwrap();
                    fs::write(out.join("seeds/foreign.txt"), "theirs").unwrap();
                    let s = write_attempt(d, &"A".repeat(100), false);
                    fs::create_dir_all(d.join("seeds")).unwrap();
                    fs::write(d.join("seeds/seed.fa"), "run").unwrap();
                    Ok(s)
                },
                |_, d| {
                    fs::write(out.join("reference.json"), "{\"theirs\": true}").unwrap();
                    Some(Ok(write_attempt(d, &"B".repeat(second_len), true)))
                },
                prefer_retry,
            )
            .unwrap();
            let kept = kept == super::Retry::KeptSecond;
            assert_eq!(kept, second_len > 100);
            assert_eq!(fs::read_to_string(out.join("reference.json")).unwrap(), "{\"theirs\": true}");
            assert_eq!(fs::read_to_string(out.join("seeds/foreign.txt")).unwrap(), "theirs");
            assert_eq!(fs::read_to_string(out.join("notes.txt")).unwrap(), "mine");
            assert_eq!(out.join("seeds/seed.fa").exists(), !kept, "the first's seeds come out only with it");
            fs::remove_dir_all(&out).unwrap();
        }
    }

    /// C17: when the first attempt fails part-way (its FASTA cleared, summary not yet written),
    /// `--out` keeps the earlier run's summary and FASTA as they were, and the failed attempt's
    /// files are kept in the run's own folder. An existing `.ovasm_run_<pid>` folder (a crashed
    /// run with the same process number) is not reused or touched.
    #[test]
    fn a_failed_first_attempt_leaves_out_as_it_was() {
        use super::{prefer_retry, staged_run};
        use std::fs;
        let out = staged_fixture("first-fails");
        fs::write(out.join("summary.json"), "{\"earlier\": true}").unwrap();
        fs::write(out.join("molecules.fasta"), ">earlier\nACGT\n").unwrap();
        let crashed = out.join(format!(".ovasm_run_{}", std::process::id()));
        fs::create_dir_all(&crashed).unwrap();
        fs::write(crashed.join("left.txt"), "crashed").unwrap();
        let r = staged_run(
            &out,
            |d| {
                fs::write(d.join("assembly.gfa"), "partial").unwrap();
                Err(anyhow::anyhow!("failed before the summary"))
            },
            |_, _| panic!("no second attempt after a failed first"),
            prefer_retry,
        );
        assert!(r.is_err());
        assert_eq!(fs::read_to_string(out.join("summary.json")).unwrap(), "{\"earlier\": true}");
        assert_eq!(fs::read_to_string(out.join("molecules.fasta")).unwrap(), ">earlier\nACGT\n");
        assert!(!out.join("assembly.gfa").exists());
        assert_eq!(fs::read_to_string(crashed.join("left.txt")).unwrap(), "crashed");
        let failed = out.join(format!(".ovasm_run_{}-1/default_gate/assembly.gfa", std::process::id()));
        assert_eq!(fs::read_to_string(failed).unwrap(), "partial");
        fs::remove_dir_all(&out).unwrap();
    }

    /// C28 (1): publishing clears what the attempt clears in place, through the same function and
    /// list. An earlier run's molecules.fasta, partial FASTA, configurations, filtered graph,
    /// components report and backbone graph go when the attempt kept has none of them, exactly as
    /// `GraphAttempts::attempt` leaves an organelle folder in place; an earlier file of another
    /// name stays; a dangling link named molecules.fasta stays in both.
    #[test]
    fn publishing_clears_the_earlier_results_the_attempt_clears_in_place() {
        use super::{clear_stale_results, prefer_retry, staged_run, Retry, STALE_RESULTS};
        use std::fs;
        let earlier = |dir: &std::path::Path| {
            for n in STALE_RESULTS {
                fs::write(dir.join(n), "earlier").unwrap();
            }
            fs::write(dir.join("my_notes.txt"), "mine").unwrap();
        };
        let listing = |dir: &std::path::Path| {
            let mut v: Vec<String> = fs::read_dir(dir).unwrap().flatten().map(|e| e.file_name().to_string_lossy().into_owned()).collect();
            v.sort();
            v
        };
        let in_place = staged_fixture("stale-in-place");
        earlier(&in_place);
        clear_stale_results(&in_place, |_| false).unwrap();
        let out = staged_fixture("stale");
        earlier(&out);
        let (_, retry) = staged_run(
            &out,
            |d| {
                fs::write(d.join("summary.json"), "{}").unwrap();
                Ok(serde_json::json!({"status": "no_molecule", "circular": []}))
            },
            |_, _| None,
            prefer_retry,
        )
        .unwrap();
        assert_eq!(retry, Retry::NotRun);
        let mut published = listing(&out);
        published.retain(|n| n != "summary.json");
        assert_eq!(published, listing(&in_place));
        assert_eq!(published, vec!["my_notes.txt".to_string()]);
        #[cfg(unix)]
        {
            for d in [&in_place, &out] {
                std::os::unix::fs::symlink(d.join("gone.fasta"), d.join("molecules.fasta")).unwrap();
            }
            clear_stale_results(&in_place, |_| false).unwrap();
            staged_run(&out, |_| Ok(serde_json::json!({"circular": []})), |_, _| None, prefer_retry).unwrap();
            for d in [&in_place, &out] {
                assert!(fs::symlink_metadata(d.join("molecules.fasta")).is_ok(), "{} keeps the dangling link", d.display());
            }
        }
        fs::remove_dir_all(&in_place).unwrap();
        fs::remove_dir_all(&out).unwrap();
    }

    /// C28 (4): an earlier entry of replicates/ is replaced only where the attempt kept has one of
    /// that name; a file someone put in replicates/ during the run and an earlier run's other
    /// replicate stay.
    #[test]
    fn publishing_replaces_only_the_replicates_the_run_made() {
        use super::{prefer_retry, staged_run};
        use std::fs;
        let out = staged_fixture("replicates");
        fs::create_dir_all(out.join("replicates/r1/sub")).unwrap();
        fs::write(out.join("replicates/r1/sub/old.json"), "earlier").unwrap();
        fs::create_dir_all(out.join("replicates/r9")).unwrap();
        fs::write(out.join("replicates/r9/old.json"), "earlier").unwrap();
        staged_run(
            &out,
            |d| {
                fs::write(out.join("replicates/notes.txt"), "theirs").unwrap();
                fs::create_dir_all(d.join("replicates/r1/sub")).unwrap();
                fs::write(d.join("replicates/r1/sub/new.json"), "run").unwrap();
                fs::write(d.join("replicates/summary.json"), "run").unwrap();
                Ok(serde_json::json!({"circular": []}))
            },
            |_, _| None,
            prefer_retry,
        )
        .unwrap();
        assert_eq!(fs::read_to_string(out.join("replicates/notes.txt")).unwrap(), "theirs");
        assert_eq!(fs::read_to_string(out.join("replicates/r9/old.json")).unwrap(), "earlier");
        assert!(!out.join("replicates/r1/sub/old.json").exists());
        assert_eq!(fs::read_to_string(out.join("replicates/r1/sub/new.json")).unwrap(), "run");
        assert_eq!(fs::read_to_string(out.join("replicates/summary.json")).unwrap(), "run");
        fs::remove_dir_all(&out).unwrap();
    }

    /// C28 (2): both attempt folders exist before their attempt starts, so the disk under the
    /// lower-gate one can be asked for room for the read cache; an explicit --recruit-cache under a
    /// --out not made yet gets its parent made, and the lower-gate attempt its own new folder.
    #[test]
    fn the_read_cache_finds_its_disk_and_its_folder_for_both_attempts() {
        use super::{lower_gate_cache, prefer_retry, staged_run};
        use std::fs;
        let out = staged_fixture("cache");
        staged_run(
            &out,
            |d| {
                assert!(d.is_dir());
                Ok(serde_json::json!({"circular": [false]}))
            },
            |_, d| {
                assert!(d.is_dir(), "the lower-gate folder is made before its attempt");
                #[cfg(all(target_os = "linux", target_pointer_width = "64"))]
                assert!(super::free_bytes(d).is_some());
                None
            },
            prefer_retry,
        )
        .unwrap();
        let cache = out.join("new-out/recruit/cache");
        crate::replay::Replay::new(&cache).unwrap();
        assert!(cache.is_dir());
        let lower = lower_gate_cache(&cache);
        assert_eq!(lower, out.join("new-out/recruit/cache.lower_gate"));
        crate::replay::Replay::new(&lower).unwrap();
        assert!(crate::replay::Replay::new(&cache).is_err(), "a used cache folder is still refused");
        fs::remove_dir_all(&out).unwrap();
    }

    /// A lower-gate attempt that runs out of disk is reported as such: the first stays for want
    /// of room, which says nothing of the lower gate.
    #[test]
    fn a_second_attempt_out_of_disk_is_reported_as_such() {
        use super::{disk_full, prefer_retry, staged_run, Retry};
        let enospc = || anyhow::Error::from(std::io::Error::from_raw_os_error(28)).context("writing the recruited reads");
        assert!(disk_full(&enospc()));
        assert!(disk_full(&anyhow::anyhow!("ovasm find recruit: No space left on device (os error 28)")));
        assert!(!disk_full(&anyhow::anyhow!("reads not found")));
        let out = staged_fixture("enospc");
        let (_, retry) = staged_run(
            &out,
            |d| Ok(write_attempt(d, &"A".repeat(100), false)),
            |_, _| Some(Err(enospc())),
            prefer_retry,
        )
        .unwrap();
        assert!(matches!(retry, Retry::Failed { disk_full: true, .. }), "{retry:?}");
        assert_eq!(std::fs::read_to_string(out.join("molecules.fasta")).unwrap(), "A".repeat(100));
        std::fs::remove_dir_all(&out).unwrap();
    }

    /// The lower-gate attempt stays only when it did not fail, its molecules add up to at least
    /// the first's bases, and it leaves fewer linear molecules.
    #[test]
    fn the_shallow_retry_keeps_neither_a_failed_nor_a_shrunk_second_attempt() {
        use super::prefer_retry;
        use serde_json::json;
        let first = json!({"status": "complete", "lengths": [134194], "circular": [false]});
        let closed = json!({"status": "complete", "lengths": [156349], "circular": [true]});
        assert!(prefer_retry(&first, &closed));
        // a small circle in place of the longer linear molecule
        let small = json!({"status": "complete", "lengths": [21000], "circular": [true]});
        assert!(!prefer_retry(&first, &small));
        // failed, however it looks
        let failed = json!({"status": "failed_untrustworthy", "lengths": [156349], "circular": [true]});
        assert!(!prefer_retry(&first, &failed));
        // as many linear molecules as before
        let same = json!({"status": "complete", "lengths": [140000], "circular": [false]});
        assert!(!prefer_retry(&first, &same));
        // no molecules at all
        let none = json!({"status": "complete", "lengths": [], "circular": []});
        assert!(!prefer_retry(&first, &none));
    }

    /// The median read length is that of every read, so neither the order of the files nor the
    /// order of the reads within a file changes it (it was the first reads of each file).
    #[test]
    fn the_median_read_length_does_not_follow_the_order_of_the_files_or_of_their_reads() {
        use super::median_read_length;
        use std::fs;
        let d = std::env::temp_dir().join(format!("ovasm-median-len-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        let rec = |len: usize| format!("@r\n{}\n+\n{}\n", "A".repeat(len), "I".repeat(len));
        let fq = |name: &str, lens: &[usize]| {
            let p = d.join(name);
            fs::write(&p, lens.iter().map(|&l| rec(l)).collect::<String>()).unwrap();
            p
        };
        // one file, the same reads in two orders: three short first, or five long first
        let short_first = fq("short_first.fq", &[100, 100, 100, 200, 200, 200, 200, 200]);
        let long_first = fq("long_first.fq", &[200, 200, 200, 200, 200, 100, 100, 100]);
        assert_eq!(median_read_length(&[short_first.clone()]), Some(200));
        assert_eq!(median_read_length(&[long_first.clone()]), Some(200));
        // and across files, in either order
        let (short, long) = (fq("short.fq", &[100; 3]), fq("long.fq", &[200; 5]));
        assert_eq!(median_read_length(&[short.clone(), long.clone()]), Some(200));
        assert_eq!(median_read_length(&[long.clone(), short.clone()]), Some(200));
        let empty = d.join("empty.fq");
        fs::write(&empty, "").unwrap();
        assert_eq!(median_read_length(&[empty.clone(), short.clone(), long.clone()]), Some(200));
        assert_eq!(median_read_length(&[empty.clone()]), None);
        assert_eq!(median_read_length(&[d.join("missing.fq")]), None);
        // the upper median of an even count, as the sorted list's element n / 2
        let even = fq("even.fq", &[100, 300]);
        assert_eq!(median_read_length(&[even]), Some(300));
        // at a scale where the first 50,000 reads of a file would say otherwise: 60,000 reads of
        // 10 bp, then 100,000 of 20 bp (every read: 20; the first 50,000: 10), and reversed
        let many = |name: &str, first: (usize, usize), then: (usize, usize)| {
            let p = d.join(name);
            let mut s = String::with_capacity(5_000_000);
            for (len, n) in [first, then] {
                let r = rec(len);
                for _ in 0..n {
                    s.push_str(&r);
                }
            }
            fs::write(&p, s).unwrap();
            p
        };
        let short_first = many("short_first_many.fq", (10, 60_000), (20, 100_000));
        let long_first = many("long_first_many.fq", (20, 100_000), (10, 60_000));
        assert_eq!(median_read_length(&[short_first.clone()]), Some(20));
        assert_eq!(median_read_length(&[long_first.clone()]), Some(20));
        assert_eq!(median_read_length(&[short_first, long_first]), Some(20));
        fs::remove_dir_all(&d).unwrap();
    }

    /// A merged rescue's `verified.fastq` stays readable for every later reader of `reads_used`
    /// and is deleted only when the guard goes (oat SAMEA111508737); other files stay.
    #[test]
    fn rescue_reads_outlive_their_last_reader() {
        use super::{RemoveFastqOnDrop, AUTONOMOUS_CIRCLE_RESCUE_DIR, LOCAL_OPEN_CLOSE_DIR};
        use std::fs;
        let dir = std::env::temp_dir().join(format!("ovasm-spent-rescue-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let verified = dir.join(AUTONOMOUS_CIRCLE_RESCUE_DIR).join("verified.fastq");
        let nested = dir.join(LOCAL_OPEN_CLOSE_DIR).join("c1").join("base.fq");
        let kept = dir.join(AUTONOMOUS_CIRCLE_RESCUE_DIR).join("merged").join("molecules.fasta");
        for f in [&verified, &nested, &kept] {
            fs::create_dir_all(f.parent().unwrap()).unwrap();
            fs::write(f, "@r\nACGT\n+\nIIII\n").unwrap();
        }
        let reads_used = vec![verified.clone()];
        {
            let _spent = RemoveFastqOnDrop(
                [AUTONOMOUS_CIRCLE_RESCUE_DIR, LOCAL_OPEN_CLOSE_DIR].map(|s| dir.join(s)).to_vec(),
            );
            // the steps after the graph is final still open every read file
            for r in &reads_used {
                assert!(fs::read_to_string(r).unwrap().starts_with("@r"));
            }
        }
        assert!(!verified.exists() && !nested.exists());
        assert!(kept.exists());
        fs::remove_dir_all(&dir).unwrap();
    }

    /// Entries are matched to records by name, not position: component A holds a 100 bp and a
    /// 10 kb molecule, B an 80 kb one, and molecules.fasta is by length (B's first). A gap rebuilt
    /// into a circle in A's 10 kb molecule changes that entry only, and the top-level best (B's)
    /// keeps its own record's values; entries without a name match by a unique path.
    #[test]
    fn molecule_entries_follow_their_own_record_not_their_position() {
        use serde_json::json;
        let dir = std::env::temp_dir().join(format!("ovasm-sync-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("m.fa");
        let rec = |name: &str, circ: bool, path: &str, len: usize| {
            format!(">{name} circular={circ} length={len} path={path}\n{}\n", "A".repeat(len))
        };
        // B's 80 kb first, then A's 10 kb (now a 10,050 bp circle), then A's 100 bp
        std::fs::write(&fa, rec("linear.1", true, "u9+", 80_000) + &rec("linear.2", true, "u0+,u1+", 10_050) + &rec("linear.3", false, "u2+", 100)).unwrap();
        let mut lin = json!({
            "components": [
                {"best": {"molecules": [
                    {"name": "linear.2", "path": "u0+ u1+", "length": 10_000, "circular": false},
                    {"name": "linear.3", "path": "u2+", "length": 100, "circular": false}]}},
                {"best": {"molecules": [{"name": "linear.1", "path": "u9+", "length": 80_000, "circular": true}]}}
            ],
            "best": {"name": "linear.1", "path": "u9+", "length": 80_000, "circular": true}
        });
        assert!(super::sync_molecules_with_fasta(&mut lin, &fa).unwrap());
        let a = &lin["components"][0]["best"]["molecules"];
        assert_eq!((a[0]["length"].clone(), a[0]["circular"].clone()), (json!(10_050), json!(true)));
        assert_eq!((a[1]["length"].clone(), a[1]["circular"].clone()), (json!(100), json!(false)));
        let b = &lin["components"][1]["best"]["molecules"][0];
        assert_eq!((b["length"].clone(), b["circular"].clone()), (json!(80_000), json!(true)));
        assert_eq!(lin["best"]["length"], json!(80_000));
        assert!(!super::sync_molecules_with_fasta(&mut lin, &fa).unwrap());
        // an older report without names: matched by a unique path, the top-level best too
        let mut old = json!({
            "components": [{"best": {"molecules": [{"path": "u0+ u1+", "length": 10_000, "circular": false}]}}],
            "best": {"path": "u0+ u1+", "length": 10_000, "circular": false}
        });
        assert!(super::sync_molecules_with_fasta(&mut old, &fa).unwrap());
        assert_eq!(old["best"]["length"], json!(10_050));
        assert_eq!(old["best"]["circular"], json!(true));
        assert_eq!(old["components"][0]["best"]["molecules"][0]["length"], json!(10_050));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Review C24: an entry whose name two records carry, or whose record is a header without
    /// sequence, is left as it is (not the first record's values, not 0 bp); so is an entry
    /// without a name whose path two records carry.
    #[test]
    fn ambiguous_or_empty_records_leave_entries_as_they_are() {
        use serde_json::json;
        let dir = std::env::temp_dir().join(format!("ovasm-sync-amb-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("m.fa");
        std::fs::write(&fa, ">linear.1 circular=true path=u1+\nAAAA\n>linear.1 circular=false path=u2+\nAAAAAA\n>linear.2 circular=true path=u3+\n>linear.3 circular=true path=u4+\nAA\n>linear.4 circular=true path=u4+\nAAA\n").unwrap();
        let mut lin = json!({
            "components": [{"best": {"molecules": [
                {"name": "linear.1", "path": "u1+", "length": 3, "circular": false},
                {"name": "linear.2", "path": "u3+", "length": 7, "circular": false},
                {"path": "u4+", "length": 9, "circular": false}]}}],
            "best": {"name": "linear.1", "path": "u1+", "length": 3, "circular": false}
        });
        let before = lin.clone();
        assert!(!super::sync_molecules_with_fasta(&mut lin, &fa).unwrap());
        assert_eq!(lin, before);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn c43_standard_downsamples_addback_before_cleanup() {
        use super::*;
        let dir = tmpdir("addback-downsample");
        let rescue = dir.join(GRAPH_END_ADDBACK_DIR);
        fs::create_dir_all(&rescue).unwrap();
        let fq = rescue.join("reads.fastq");
        let audit = rescue.join("rescue.json");
        fs::write(&fq, "@r\nACGT\n+\nIIII\n").unwrap();
        fs::write(&audit, "{}").unwrap();
        {
            let _cleanup = cleanup_rescue_reads(&dir);
            assert_eq!(replicate::downsample(&[fq.clone()], 1.0, 0, &dir.join("replicate.fastq")).unwrap(), (1, 4));
        }
        assert!(!fq.exists());
        assert!(audit.exists());
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn c43_audit_separates_the_accepted_retry_from_the_delivered_representative() {
        use super::*;
        let dir = tmpdir("addback-audit");
        let rescue = dir.join(GRAPH_END_ADDBACK_DIR);
        fs::create_dir_all(&rescue).unwrap();
        let audit = rescue.join("rescue.json");
        let fasta = dir.join("molecules.fasta");
        fs::write(&fasta, ">m circular=true path=u0+,u1+\nACGT\n").unwrap();
        write_json(&audit, &json!({"retry_accepted": true, "retry_representative_sha256": representative_digest(&fasta).unwrap()})).unwrap();
        fs::write(&fasta, ">m circular=true path=u0+,u1+ chromosome=1 conformation=2 share=1.000\nACGT\n").unwrap();
        finalize_graph_end_addback(&dir, "assembled").unwrap();
        assert_eq!(read_json(&audit).unwrap()["kept"], true);
        // A different path with identical bases is still a different representative.
        fs::write(&fasta, ">m circular=true path=u0+,u2+ chromosome=1 conformation=2 share=1.000\nACGT\n").unwrap();
        finalize_graph_end_addback(&dir, "assembled").unwrap();
        let report = read_json(&audit).unwrap();
        assert_eq!(report["retry_accepted"], true);
        assert_eq!(report["representative_superseded"], true);
        assert_eq!(report["kept"], false);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn recruitment_summary_preserves_depth_uncertainty() {
        let report = serde_json::json!({
            "outputs": [{}], "warnings": [],
            "depth_gate": {
                "nuclear_peak_depth": 85,
                "nuclear_peak_shape_supported": false,
                "nuclear_depth_warning": "No supported nuclear peak; supply nuclear depth"
            }
        });
        let summary = recruitment_summary(&report, 0, "mitochondrion", true);
        assert_eq!(summary["depth_gate"]["nuclear_peak_shape_supported"], false);
        assert_eq!(summary["depth_gate"]["nuclear_depth_warning"],
            report["depth_gate"]["nuclear_depth_warning"]);
        let old = recruitment_summary(&serde_json::json!({"outputs": [{}]}), 0,
            "mitochondrion", true);
        assert!(old["depth_gate"].is_null());
    }

    use super::*;
    use crate::evidence::revcomp;

    // ---- the k ladder, with scripted attempts -------------------------------------------

    /// Attempts whose outcome is scripted: `first_k` is the automatic choice, `outcomes` maps
    /// a k to (molecules, molecule bases); every graph is `GRAPH` bases long.
    struct Scripted {
        first_k: usize,
        outcomes: Vec<(usize, usize, u64)>,
        asked: Vec<Option<usize>>,
        events: Vec<&'static str>,
        /// (k, open ends); 0 for a k not listed
        open: Vec<(usize, usize)>,
    }

    const GRAPH: u64 = 1000;

    impl Scripted {
        fn new(first_k: usize, outcomes: &[(usize, usize, u64)]) -> Self {
            Scripted {
                first_k,
                outcomes: outcomes.to_vec(),
                asked: Vec::new(),
                events: Vec::new(),
                open: Vec::new(),
            }
        }
    }

    impl Attempts for Scripted {
        fn attempt(&mut self, k: Option<usize>) -> Result<Outcome> {
            self.asked.push(k);
            self.events.push("attempt");
            let used = k.unwrap_or(self.first_k);
            let (molecules, molecule_bases) = self
                .outcomes
                .iter()
                .find(|o| o.0 == used)
                .map_or((0, 0), |o| (o.1, o.2));
            Ok(Outcome {
                k: used,
                molecules,
                molecule_bases,
                circular_bases: 0,
                pieces: molecules,
                total_length: GRAPH,
                blunt_bases: None,
                unitigs: 1,
                open_ends: self.open.iter().find(|o| o.0 == used).map_or(0, |o| o.1),
            })
        }
        fn stash(&mut self) -> Result<()> {
            self.events.push("stash");
            Ok(())
        }
        fn restore(&mut self) -> Result<()> {
            self.events.push("restore");
            Ok(())
        }
        fn drop_stash(&mut self) -> Result<()> {
            self.events.push("drop");
            Ok(())
        }
    }

    fn ks(l: &Ladder) -> Vec<usize> {
        l.tried.iter().map(|o| o.k).collect()
    }

    #[test]
    fn retry_restore_keeps_the_isoforms_of_the_chosen_molecules() {
        let dir = tmpdir("isoform-restore");
        let reads = Vec::new();
        let test_profiles = std::cell::RefCell::new(Vec::new());
        let mut attempts = GraphAttempts {reads: &reads, read_context: None, dir: &dir,
            read_type: ReadType::Hifi, filter: None, nuclear_share: None, depth_reference: None,
            experimental_deep_bubble_fraction: None, pooled_phase: Default::default(), master_circle: true, rescued_repeat_copies: false, high_error: false, finished_plastid_words: None, tip_recovery_plastid: None, profiles: &test_profiles, unitig_cap: None};
        let mol = dir.join("molecules.fasta");
        let iso = crate::linearize::isoform_fasta_path(&mol);
        assert!(ATTEMPT_FILES.contains(&iso.file_name().unwrap().to_str().unwrap()));
        // the best attempt had isoforms; a later, rejected attempt wrote other ones
        fs::write(&mol, "best molecules").unwrap();
        fs::write(&iso, "best isoforms").unwrap();
        attempts.stash().unwrap();
        assert!(!mol.exists() && !iso.exists());
        fs::write(&mol, "rejected molecules").unwrap();
        fs::write(&iso, "rejected isoforms").unwrap();
        attempts.restore().unwrap();
        assert_eq!(fs::read_to_string(&mol).unwrap(), "best molecules");
        assert_eq!(fs::read_to_string(&iso).unwrap(), "best isoforms");
        // the best attempt had none: the rejected attempt's isoforms must not stay
        fs::remove_file(&iso).unwrap();
        attempts.stash().unwrap();
        fs::write(&mol, "rejected molecules").unwrap();
        fs::write(&iso, "rejected isoforms").unwrap();
        attempts.restore().unwrap();
        assert_eq!(fs::read_to_string(&mol).unwrap(), "best molecules");
        assert!(!iso.exists());
        fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn retry_restore_keeps_only_the_chosen_configuration_family() {
        let dir=tmpdir("configuration-family-restore");
        let reads=Vec::new();
        let test_profiles=std::cell::RefCell::new(Vec::new());
        let mut attempts=GraphAttempts {reads:&reads,read_context:None,dir:&dir,
            read_type:ReadType::Hifi,filter:None,nuclear_share:None,depth_reference:None,experimental_deep_bubble_fraction:None,pooled_phase:Default::default(),master_circle:false,rescued_repeat_copies:false,high_error:false,finished_plastid_words:None,tip_recovery_plastid:None,profiles:&test_profiles,unitig_cap:None};
        // Restoring a retry must restore its family, including the absence of one.
        let family=dir.join("molecules.configurations.fasta");
        fs::write(&family,"best family").unwrap();
        attempts.stash().unwrap();assert!(!family.exists());
        fs::write(&family,"later inferior family").unwrap();
        attempts.restore().unwrap();assert_eq!(fs::read_to_string(&family).unwrap(),"best family");
        fs::remove_file(&family).unwrap();
        attempts.stash().unwrap();fs::write(&family,"stale family").unwrap();
        attempts.restore().unwrap();assert!(!family.exists());
        fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn a_molecule_explains_half_the_graph_or_it_does_not_count() {
        let o = |molecules, molecule_bases, total_length| Outcome {
            k: 701,
            molecules,
            molecule_bases,
            circular_bases: 0,
            pieces: molecules,
            total_length,
            blunt_bases: None,
            unitigs: 1,
            open_ends: 0,
        };
        assert!(o(1, 500, 1000).accepted(), "exactly half is enough");
        assert!(!o(1, 499, 1000).accepted());
        assert!(
            o(1, 2000, 1000).accepted(),
            "repeats counted twice: above one"
        );
        assert!(!o(0, 0, 1000).accepted());
        assert!(!o(2, 0, 1000).accepted());
        assert!(!o(1, 500, 0).accepted(), "an empty graph explains nothing");
        assert_eq!(o(0, 700, 1000).explained(), 0.0);
        assert_eq!(o(2, 250, 1000).explained(), 0.25);
    }

    #[test]
    fn a_small_open_graph_from_the_start_k_tries_the_automatic_k() {
        // k 1001 accepted but open (Rhizosphaera kalkhoffii); the automatic k (201) closes it
        let mut a = Scripted::new(201, &[(1001, 1, 900), (201, 1, 1000)]);
        a.open = vec![(1001, 2)];
        let l = k_ladder(&mut a, true, Some(1001)).unwrap();
        assert_eq!(a.asked, [Some(1001), None]);
        assert_eq!(l.result().k, 201);
        assert_eq!(a.events, ["attempt", "stash", "attempt", "drop"]);
        // the automatic k no better: the start's files come back
        let mut b = Scripted::new(1001, &[(1001, 1, 900)]);
        b.open = vec![(1001, 2)];
        let l = k_ladder(&mut b, true, Some(1001)).unwrap();
        assert_eq!(l.result().k, 1001);
        assert_eq!(l.chosen, 0);
        assert_eq!(b.events, ["attempt", "stash", "attempt", "restore"]);
        // closed, or no start k: nothing more
        let mut c = Scripted::new(1001, &[(1001, 1, 900)]);
        k_ladder(&mut c, true, Some(1001)).unwrap();
        assert_eq!(c.asked, [Some(1001)]);
        let mut d = Scripted::new(1001, &[(1001, 1, 900)]);
        d.open = vec![(1001, 2)];
        k_ladder(&mut d, true, None).unwrap();
        assert_eq!(d.asked, [None]);
    }

    #[test]
    fn a_ladder_can_start_at_a_given_k_and_still_step_down() {
        let mut a = Scripted::new(251, &[(1001, 0, 0), (701, 1, 1000)]);
        let l = k_ladder(&mut a, true, Some(1001)).unwrap();
        assert_eq!(a.asked, [Some(1001), Some(701)]);
        assert_eq!(ks(&l), [1001, 701]);
        assert!(l.accepted);
    }

    #[test]
    fn multi_unitig_low_circularity_steps_down_k_when_circular_or_open_ends_improve() {
        struct Multi(Vec<Outcome>, Vec<usize>);
        impl Attempts for Multi {
            fn attempt(&mut self, k: Option<usize>) -> Result<Outcome> {
                let k = k.unwrap_or(1001);
                self.1.push(k);
                Ok(*self.0.iter().find(|o| o.k == k).unwrap())
            }
            fn stash(&mut self) -> Result<()> { Ok(()) }
            fn restore(&mut self) -> Result<()> { Ok(()) }
            fn drop_stash(&mut self) -> Result<()> { Ok(()) }
        }
        let mk = |k, mol_bp, circ_bp, unitigs, open_ends| Outcome {
            k,
            molecules: 2,
            molecule_bases: mol_bp,
            circular_bases: circ_bp,
            pieces: 2,
            total_length: 1000,
            blunt_bases: None,
            unitigs,
            open_ends,
        };
        // Good improvement at k=701 (>=95% bases, closed circles & open ends), stops early once closed >=50%.
        let mut m1 = Multi(
            vec![mk(1001, 1000, 0, 12, 2), mk(701, 960, 960, 4, 0), mk(501, 960, 960, 4, 0)],
            vec![],
        );
        let l1 = k_ladder(&mut m1, true, Some(1001)).unwrap();
        assert_eq!(m1.1, [1001, 701]);
        assert_eq!(l1.result().k, 701);

        // Rejects stepdown at k=701 if molecule_bases drops below 95% (< 950).
        let mut m2 = Multi(
            vec![
                mk(1001, 1000, 0, 12, 2),
                mk(701, 900, 900, 4, 0),
                mk(501, 940, 940, 4, 0),
                mk(351, 940, 940, 4, 0),
            ],
            vec![],
        );
        let l2 = k_ladder(&mut m2, true, Some(1001)).unwrap();
        assert_eq!(l2.result().k, 1001);
    }

    #[test]
    fn multi_unitig_stepdown_requires_strictly_more_circular_bases() {
        struct Multi {
            outcomes: Vec<Outcome>,
            calls: Vec<usize>,
            active: Option<usize>,
            stashed: Option<usize>,
        }
        impl Multi {
            fn new(outcomes: Vec<Outcome>) -> Self {
                Self { outcomes, calls: vec![], active: None, stashed: None }
            }
        }
        impl Attempts for Multi {
            fn attempt(&mut self, k: Option<usize>) -> Result<Outcome> {
                let k = k.unwrap_or(1001);
                self.calls.push(k);
                self.active = Some(k);
                Ok(*self.outcomes.iter().find(|o| o.k == k).unwrap())
            }
            fn stash(&mut self) -> Result<()> {
                self.stashed = self.active;
                Ok(())
            }
            fn restore(&mut self) -> Result<()> {
                self.active = self.stashed;
                Ok(())
            }
            fn drop_stash(&mut self) -> Result<()> {
                self.stashed = None;
                Ok(())
            }
        }
        let mk = |k, mol_bp, circ_bp, unitigs, open_ends| Outcome {
            k,
            molecules: 2,
            molecule_bases: mol_bp,
            circular_bases: circ_bp,
            pieces: 2,
            total_length: 1000,
            blunt_bases: None,
            unitigs,
            open_ends,
        };
        // (1) Rejects smaller k that only lowers open_ends without increasing circular_bases (Hedera_helix pattern).
        let mut open_only = Multi::new(vec![
            mk(1001, 1000, 0, 13, 5),
            mk(701, 1000, 0, 14, 4),
            mk(501, 1000, 0, 14, 1),
            mk(351, 1000, 0, 12, 0),
        ]);
        let l1 = k_ladder(&mut open_only, true, Some(1001)).unwrap();
        assert_eq!(open_only.calls, [1001, 701, 501, 351]);
        assert_eq!(l1.result().k, 1001);
        assert_eq!(open_only.active, Some(1001));

        // (2) Rejects open_ends-only improvement from non-zero circular_bases, accepts strict circular_bases increase (>= 95% orig_bases).
        let mut circ_up = Multi::new(vec![
            mk(1001, 1000, 200, 12, 3),
            mk(701, 990, 200, 10, 2),
            mk(501, 960, 450, 10, 3),
            mk(351, 960, 450, 8, 1),
        ]);
        let l2 = k_ladder(&mut circ_up, true, Some(1001)).unwrap();
        assert_eq!(circ_up.calls, [1001, 701, 501, 351]);
        assert_eq!(l2.result().k, 501);
        assert_eq!(l2.result().circular_bases, 450);
        assert_eq!(circ_up.active, Some(501));
    }

    #[test]
    fn recruited_reads_deep_enough_start_at_the_largest_k() {
        let r = |depth: f64, fraction: f64| json!({"read_depth": depth, "sampling_fraction": fraction});
        // Medicago polymorpha's mitochondrion: 3,014x, 8.3% kept, about 250x
        assert_eq!(start_k(&r(3014.0, 0.083)), Some(1001));
        assert_eq!(start_k(&r(111.0, 1.0)), Some(1001));
        assert_eq!(start_k(&r(40.0, 1.0)), None, "shallow reads: automatic k");
        assert_eq!(start_k(&Value::Null), None, "no recruitment: automatic k");
        // the nuclear share: Medicago truncatula A17's mitochondrion, 84x against 623x
        let gated = json!({"depth_gate": {"nuclear_peak_depth": 84}, "core_depth": 623.0});
        assert!((nuclear_share(&gated).unwrap() - 84.0 / 623.0).abs() < 1e-12);
        assert_eq!(nuclear_share(&json!({"depth_gate": null, "core_depth": 623.0})), None);
        assert_eq!(nuclear_share(&json!({"depth_gate": {"nuclear_peak_depth": 84}, "core_depth": null})), None);
        assert_eq!(nuclear_share(&json!({"depth_gate": {"nuclear_peak_depth": 224}, "core_depth": 302})), None);
    }

    #[test]
    fn a_first_attempt_that_is_accepted_is_not_retried() {
        let mut a = Scripted::new(1001, &[(1001, 1, 1000), (701, 1, 1000)]);
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!(ks(&l), [1001]);
        assert_eq!((l.chosen, l.accepted), (0, true));
        assert_eq!(
            a.asked,
            [None],
            "the first attempt leaves k to the assembler"
        );
        assert_eq!(a.events, ["attempt"]);
    }

    #[test]
    fn no_molecule_goes_to_the_next_smaller_k_and_stops_at_the_first_accepted() {
        // the Zou AT101 plastid: nothing at 1001, one circle at 701
        let mut a = Scripted::new(1001, &[(701, 1, 900), (501, 1, 900)]);
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!(ks(&l), [1001, 701]);
        assert_eq!((l.result().k, l.accepted), (701, true));
        assert_eq!(a.asked, [None, Some(701)]);
        // 1001 explained nothing (ratio 0 = the best so far), so it was set aside once
        assert_eq!(a.events, ["attempt", "stash", "attempt", "drop"]);
    }

    #[test]
    fn molecules_that_explain_little_of_the_graph_are_rejected_and_the_ladder_goes_on() {
        // Carex: nothing at 1001..351, two small molecules at 251 (349 + 11,560 bp of a
        // 2.76 Mb graph, here scaled to 1000), the real ones at 201
        let mut a = Scripted::new(1001, &[(251, 2, 40), (201, 1, 950)]);
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!(ks(&l), [1001, 701, 501, 351, 251, 201]);
        assert_eq!(
            l.tried.iter().map(|o| o.accepted()).collect::<Vec<_>>(),
            [false, false, false, false, false, true]
        );
        assert_eq!((l.result().k, l.accepted), (201, true));
        assert_eq!(
            a.asked[1..],
            [Some(701), Some(501), Some(351), Some(251), Some(201)]
        );
        assert_eq!(a.events.last(), Some(&"drop"));
        assert!(!a.events.contains(&"restore"));
    }

    #[test]
    fn the_ladder_continues_from_the_automatic_k_not_from_the_top() {
        // low depth: automatic k was 351; only 201 works
        let mut a = Scripted::new(351, &[(201, 1, 900)]);
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!(ks(&l), [351, 251, 201]);
        assert_eq!(l.result().k, 201);
        assert_eq!(a.asked, [None, Some(251), Some(201)]);
    }

    #[test]
    fn when_no_k_is_accepted_the_attempt_that_explains_most_is_kept_and_flagged() {
        // best ratio in the middle (501: 0.4); the first (0.1) and last (0.3) are worse
        let mut a = Scripted::new(
            801,
            &[
                (801, 1, 100),
                (701, 1, 200),
                (501, 2, 400),
                (351, 1, 300),
                (251, 0, 0),
            ],
        );
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!(ks(&l), [801, 701, 501, 351, 251, 201, 151, 101]);
        assert!(l.tried.iter().all(|o| !o.accepted()));
        assert_eq!((l.chosen, l.result().k, l.accepted), (2, 501, false));
        assert_eq!(a.events.last(), Some(&"restore"));
        // the best so far was set aside each time a better one came: 801, 701, 501
        assert_eq!(a.events.iter().filter(|e| **e == "stash").count(), 3);
        assert!(!a.events.contains(&"drop"));
    }

    #[test]
    fn when_the_last_attempt_is_the_best_unaccepted_one_its_files_stay() {
        let mut a = Scripted::new(
            251,
            &[(251, 1, 100), (201, 1, 200), (151, 1, 300), (101, 1, 400)],
        );
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!(ks(&l), [251, 201, 151, 101]);
        assert_eq!((l.result().k, l.accepted), (101, false));
        assert_eq!(a.events.last(), Some(&"drop"), "nothing to put back");
    }

    #[test]
    fn equal_explained_shares_keep_the_earliest_attempt() {
        let mut a = Scripted::new(351, &[(351, 1, 200), (251, 1, 200), (201, 1, 200)]);
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!((l.chosen, l.result().k, l.accepted), (0, 351, false));
        assert_eq!(a.events.last(), Some(&"restore"));
        assert_eq!(a.events.iter().filter(|e| **e == "stash").count(), 1);
    }

    #[test]
    fn nothing_at_all_keeps_the_first_attempt() {
        let mut a = Scripted::new(1001, &[]);
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!(ks(&l), K_LADDER);
        assert_eq!((l.chosen, l.accepted), (0, false));
        assert_eq!(a.events.last(), Some(&"restore"));
    }

    #[test]
    fn the_smallest_k_has_nothing_to_fall_back_to() {
        let mut a = Scripted::new(101, &[]);
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!(ks(&l), [101]);
        assert_eq!((l.chosen, l.accepted), (0, false));
        assert_eq!(a.events, ["attempt"]);
    }

    #[test]
    fn dense_assembly_is_not_retried() {
        // short reads: k comes from the read length (here 127), smaller ladder values exist
        let mut a = Scripted::new(127, &[(101, 1, 900)]);
        let l = k_ladder(&mut a, false, None).unwrap();
        assert_eq!(ks(&l), [127]);
        assert_eq!((l.chosen, l.accepted), (0, false));
        assert_eq!(a.events, ["attempt"]);
    }

    #[test]
    fn short_reads_go_down_their_ladder_and_keep_the_fewest_pieces() {
        // (k, molecules, bases): GRAPH is 1,000, so 500 bases explain half of it
        let mut a = Scripted::new(127, &[(127, 4, 990), (99, 2, 1000), (77, 2, 998), (55, 1, 980)]);
        let l = sr_ladder(&mut a).unwrap();
        assert_eq!(ks(&l), [127, 99, 77, 55]);
        // Scripted counts every molecule a piece: 55 has the fewest
        assert_eq!((l.chosen, l.accepted), (3, true));
        assert_eq!(a.events.last(), Some(&"restore"));
    }

    #[test]
    fn pan_read_covered_reference_floor_retries_a_tiny_single_graph() {
        struct Sized { outcomes: Vec<Outcome>, calls: Vec<usize> }
        impl Attempts for Sized {
            fn attempt(&mut self, k: Option<usize>) -> Result<Outcome> {
                let k = k.unwrap_or(127); self.calls.push(k);
                Ok(*self.outcomes.iter().find(|v| v.k == k).unwrap())
            }
            fn stash(&mut self) -> Result<()> { Ok(()) }
            fn restore(&mut self) -> Result<()> { Ok(()) }
            fn drop_stash(&mut self) -> Result<()> { Ok(()) }
        }
        let o = |k, graph, molecules, bases| Outcome { k, total_length: graph, blunt_bases: None,
            molecules, molecule_bases: bases, circular_bases: 0, pieces: molecules, unitigs: 1, open_ends: 0 };
        let candidates = vec![o(127, 8931, 1, 5006), o(99, 220562, 3, 224833), o(77, 224785, 2, 230798), o(55, 226854, 1, 232196)];
        let mut a = Sized { outcomes: candidates.clone(), calls: vec![] };
        let r = sr_ladder_with_evidence_floor(&mut a, Some(244954), false).unwrap();
        assert_eq!(a.calls, [127, 99, 77, 55]); assert_eq!(r.result().k, 55); assert!(r.accepted);
        let mut b = Sized { outcomes: candidates.clone(), calls: vec![] };
        let r = sr_ladder_with_evidence_floor(&mut b, Some(600000), false).unwrap();
        assert_eq!(b.calls, [127, 99, 77, 55]); assert!(!r.accepted);
        let mut c = Sized { outcomes: candidates, calls: vec![] };
        let r = sr_ladder(&mut c).unwrap(); assert_eq!(c.calls, [127]); assert!(r.accepted);
        // neither accepted: the one whose molecules hold more, not the one with fewer pieces
        let rice = vec![o(127, 8_000, 0, 0), o(99, 400_000, 4, 20_000), o(77, 495_635, 9, 54_837), Outcome { pieces: 0, ..o(55, 729_616, 1, 1_717) }];
        let mut d = Sized { outcomes: rice, calls: vec![] };
        let r = sr_ladder_with_evidence_floor(&mut d, Some(358_928), false).unwrap();
        assert!(!r.accepted);
        assert_eq!(r.result().k, 77);
        // rice SAMEA115396715: every k qualifies; k 127 has the fewest pieces but holds half the
        // read-covered reference, so k 99 is kept
        let rice715 = vec![o(127, 212_904, 39, 195_347), o(99, 437_956, 42, 427_935), o(77, 440_727, 45, 426_827), o(55, 437_272, 59, 421_238)];
        let mut e = Sized { outcomes: rice715, calls: vec![] };
        let r = sr_ladder_with_evidence_floor(&mut e, Some(357_616), false).unwrap();
        assert!(r.accepted);
        assert_eq!(r.result().k, 99);
        // A shorter k can inflate the graph while producing less sequence in many
        // more fragments. The read-covered pan span is 372,097 bp.
        let hp436 = vec![o(127, 357_399, 21, 355_308), o(99, 357_538, 2, 376_023),
                         o(77, 359_126, 29, 355_337), o(55, 361_667, 38, 356_105)];
        let mut f = Sized { outcomes: hp436, calls: vec![] };
        let r = sr_ladder_with_evidence_floor(&mut f, Some(372_097), false).unwrap();
        assert_eq!(r.result().k, 99);
        // GP58's k=99 graph had many overlapping unitigs. After coalescing
        // those overlaps it holds more of the observed span than k=127.
        let k99 = o(99, 770_957, 25, 347_204);
        assert!(!k99.accepted());
        let overlap_aware = vec![
            Outcome { blunt_bases: Some(359_424), ..o(127, 465_608, 26, 337_369) },
            Outcome { blunt_bases: Some(409_210), ..k99 },
            Outcome { blunt_bases: Some(427_618), ..o(77, 1_049_669, 33, 348_440) },
            o(55, 1_129_201, 33, 343_925),
        ];
        let mut g = Sized { outcomes: overlap_aware, calls: vec![] };
        let result = sr_ladder_with_evidence_floor(&mut g, Some(364_082), false).unwrap();
        assert!(result.accepted);
        assert_eq!(result.result().k, 99);
        // rice SAMEA115396710's plastid: k 127 one linear molecule in a graph with an open end
        // (the junction from the LSC into the inverted repeat lost), k 99 one in a closed graph
        let p710 = vec![Outcome { open_ends: 1, ..o(127, 113_758, 1, 113_758) }, o(99, 113_698, 1, 113_698), o(77, 113_700, 1, 113_700)];
        let mut f = Sized { outcomes: p710.clone(), calls: vec![] };
        let r = sr_ladder_with_evidence_floor(&mut f, None, true).unwrap();
        assert_eq!((f.calls.as_slice(), r.result().k), ([127, 99].as_slice(), 99));
        // not a single circle (a mitochondrion): the first single molecule ends the ladder as before
        let mut g = Sized { outcomes: p710, calls: vec![] };
        let r = sr_ladder_with_evidence_floor(&mut g, None, false).unwrap();
        assert_eq!((g.calls.as_slice(), r.result().k), ([127].as_slice(), 127));
    }

    #[test]
    fn short_reads_stop_at_a_single_molecule() {
        let mut a = Scripted::new(127, &[(127, 2, 900), (99, 1, 950), (77, 1, 990)]);
        let l = sr_ladder(&mut a).unwrap();
        assert_eq!(ks(&l), [127, 99]);
        assert_eq!(l.chosen, 1);
        // equal pieces: the most bases, then the larger k
        let mut a = Scripted::new(127, &[(127, 2, 900), (99, 2, 900), (77, 2, 800), (55, 0, 0)]);
        let l = sr_ladder(&mut a).unwrap();
        assert_eq!((ks(&l).len(), l.chosen), (4, 0));
        assert_eq!(a.events, ["attempt", "stash", "attempt", "attempt", "attempt", "restore"]);
    }

    #[test]
    fn a_k_between_ladder_values_continues_below_it() {
        let mut a = Scripted::new(801, &[(501, 1, 900)]);
        let l = k_ladder(&mut a, true, None).unwrap();
        assert_eq!(ks(&l), [801, 701, 501]);
    }

    // ---- replicate depth rule -------------------------------------------------------------

    #[test]
    fn replicates_take_half_the_depth_and_need_thirty() {
        assert_eq!(replicate_depth(150.0, None), Ok(75.0));
        assert_eq!(replicate_depth(60.0, None), Ok(30.0));
        assert_eq!(replicate_depth(1000.0, None), Ok(REPLICATE_DEPTH_CAP));
        assert!(replicate_depth(59.0, None).unwrap_err().contains("too low"));
        assert!(replicate_depth(0.0, None).unwrap_err().contains("empty"));
        // a requested depth is taken as given, up to half of the reads
        assert_eq!(replicate_depth(59.0, Some(20.0)), Ok(20.0));
        assert_eq!(replicate_depth(400.0, Some(200.0)), Ok(200.0));
        assert!(replicate_depth(100.0, Some(60.0))
            .unwrap_err()
            .contains("more than half"));
    }

    // ---- small recruitment pieces ---------------------------------------------------------

    #[test]
    fn too_few_recruited_bases_stop_the_run_and_say_why() {
        let min = MIN_RECRUITED_BASES;
        assert!(require_enough("plastid", 900, MIN_RECRUITED_BASES, "seed.fa", min).is_ok());
        assert!(require_enough("mitochondrion", 11, 74_797, "seed.fa", 30_000).is_ok());
        assert_eq!(
            min_recruited_bases(crate::seeddb::Lineage::Metazoa),
            30_000
        );
        let e = require_enough("mitochondrion", 4, 4000, "seed.fa", min)
            .unwrap_err()
            .to_string();
        assert!(e.contains("recruited 4 reads (4000 bp) for the mitochondrion from seed.fa"));
        assert!(e.contains("too little to assemble anything"));
        assert!(e.contains("closer reference seed") && e.contains("seed-free discovery"));
        // under the floor but with enough for contigs: assembled, noted as below the minimum
        assert!(below_minimum("plastid", 900, min, "seed.fa", min).unwrap().is_none());
        let note = below_minimum("mitochondrion", 11, 77_606, "seed.fa", min).unwrap().unwrap();
        assert_eq!((note["recruited_bases"].as_u64(), note["min_bases"].as_u64()), (Some(77_606), Some(min)));
        let text = note["note"].as_str().unwrap();
        assert!(text.contains("assembled from 11 reads (77606 bp)") && text.contains("partial"), "{text}");
        assert!(!text.contains("too little to assemble anything"), "{text}");
        assert!(below_minimum("mitochondrion", 4, 4000, "seed.fa", min).is_err());
        assert!(below_minimum("mitochondrion", 4, 29_999, "seed.fa", 30_000).is_err());
    }

    #[test]
    fn the_recruitment_cache_reserves_twenty_gb() {
        const GB: u64 = 1_000_000_000;
        assert!(!cache_fits(0, None), "unknown free space: no cache");
        assert!(cache_fits(0, Some(20 * GB)));
        assert!(!cache_fits(0, Some(19 * GB)), "a small input still needs 20 GB besides it");
        assert!(cache_fits(57 * GB, Some(79 * GB)));
        assert!(!AutomaticReplay::OnDemand.fits(57 * GB, Some(79 * GB)));
        assert!(AutomaticReplay::OnDemand.fits(57 * GB, Some(114 * GB)));
        assert!(cache_fits(57 * GB, Some(77 * GB)));
        assert!(!cache_fits(57 * GB, Some(77 * GB - 1)));
        assert!(!cache_fits(u64::MAX, Some(u64::MAX)));
        assert!(cache_fits(10 * GB, Some(30 * GB)), "and 20 GB besides it");
        assert!(!cache_fits(10 * GB, Some(29 * GB)));
    }

    #[test]
    fn disk_quality_budget_allows_sub_1gb_gzipped_inputs_and_respects_disk_limits() {
        use flate2::{write::GzEncoder, Compression};

        const GB: u64 = 1_000_000_000;
        let dir = tmpdir("disk-qual-budget");
        let small_gz = dir.join("small.fastq.gz");
        let empty_gz = dir.join("empty.fastq.gz");
        let plain_fq = dir.join("plain.fastq");

        let mut raw = Vec::new();
        for i in 0..40 {
            let seq = "ACGTACGTACGTACGTACGTACGTACGTACGT";
            let qual = "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
            raw.extend_from_slice(format!("@r{i}\n{seq}\n+\n{qual}\n").as_bytes());
        }
        {
            let f = fs::File::create(&small_gz).unwrap();
            let mut enc = GzEncoder::new(f, Compression::best());
            std::io::Write::write_all(&mut enc, &raw).unwrap();
            enc.finish().unwrap();
        }
        fs::write(&empty_gz, []).unwrap();
        fs::write(&plain_fq, &raw).unwrap();

        let small_len = fs::metadata(&small_gz).unwrap().len();
        assert!(small_len > 0 && small_len < 1_000_000_000);
        let budget = disk_quality_budget_for_free(std::slice::from_ref(&small_gz), Some(25 * GB))
            .unwrap()
            .expect("sub-1GB .fastq.gz should get a disk quality sidecar budget");
        assert_eq!(budget, 16 << 20);
        assert!(budget >= small_len);

        // Tight or unknown free disk space still declines the sidecar.
        assert_eq!(disk_quality_budget_for_free(std::slice::from_ref(&small_gz), Some(19 * GB)).unwrap(), None);
        assert_eq!(disk_quality_budget_for_free(std::slice::from_ref(&small_gz), None).unwrap(), None);
        // Empty gzip or uncompressed FASTQ declines the sidecar.
        assert_eq!(disk_quality_budget_for_free(std::slice::from_ref(&empty_gz), Some(25 * GB)).unwrap(), None);
        assert_eq!(disk_quality_budget_for_free(std::slice::from_ref(&plain_fq), Some(25 * GB)).unwrap(), None);

        // Build replay with this sub-1GB budget and confirm qualities.bin is populated and avoids re-reads.
        let cache_dir = dir.join("cache");
        let (replay, _sketch, _stage) = crate::replay::Replay::build_with_gate_sketch_for(
            &cache_dir,
            std::slice::from_ref(&small_gz),
            true,
            Some(budget),
            false,
        )
        .unwrap();
        let stats = replay.stats(1, 0).unwrap();
        if free_bytes(&dir).is_some_and(|free| free >= CACHE_DISK_RESERVE + budget) {
            assert!(replay.has_qual_cache());
            assert!(stats.disk_quality_bytes.is_some_and(|b| b > 0));
        } else {
            assert!(!replay.has_qual_cache());
            assert_eq!(stats.disk_quality_bytes, None);
        }
        replay.remove().unwrap();
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn cache_estimate_covers_measured_hifi_and_short_read_ratios() {
        let dir = tmpdir("cache-est");
        let gz = dir.join("reads.fastq.gz");
        let fq = dir.join("reads.fastq");
        fs::write(&gz, vec![b'a'; 10_000]).unwrap();
        fs::write(&fq, vec![b'a'; 10_000]).unwrap();

        // Measured Carex distans HiFi sequence.bin / gz = 0.97x.
        let hifi_gz = cache_estimate(std::slice::from_ref(&gz), ReadType::Hifi).unwrap();
        assert_eq!(hifi_gz, 10_000);
        assert!(hifi_gz >= 9_700, "must cover 0.97x HiFi gz ratio");
        assert_eq!(cache_estimate(std::slice::from_ref(&fq), ReadType::Hifi).unwrap(), 5_000);

        // Measured Arabidopsis ERR1399732 short-read sequence.bin / gz = 1.26x.
        let sr_gz = cache_estimate(std::slice::from_ref(&gz), ReadType::Sr).unwrap();
        assert_eq!(sr_gz, 14_000);
        assert!(sr_gz >= 12_600, "must cover 1.26x short-read gz ratio");
        assert_eq!(cache_estimate(std::slice::from_ref(&fq), ReadType::Sr).unwrap(), 10_000);

        // Check the reserve against two measured sequence-to-input ratios.
        const GB: u64 = 1_000_000_000;
        let hifi_actual = 19_400_000_000u64; // 0.97x of 20.0 GB gz
        let hifi_est = 20 * GB;
        assert!(cache_fits(hifi_est, Some(2 * hifi_est)));
        assert!(2 * hifi_est - hifi_actual >= 20 * GB);

        let sr_actual = 3_760_000_000u64; // 1.26x of 2.98 GB gz
        let sr_est = 2_980_000_000u64 * 14 / 10;
        let min_free_sr = sr_est + 20 * GB;
        assert!(cache_fits(sr_est, Some(min_free_sr)));
        assert!(min_free_sr - sr_actual >= 20 * GB);

        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn sampled_gz_cache_estimate_bounds_hifi_and_falls_back_on_non_gz() {
        use flate2::{write::GzEncoder, Compression};
        let dir = tmpdir("sampled-cache-est");
        let gz = dir.join("hifi_high_entropy_qual.fastq.gz");
        let fake_gz = dir.join("invalid_large.fastq.gz");
        let raw_fq = dir.join("plain_sample.fastq");

        // Build >1 MiB gzipped HiFi FASTQ where incompressible Phred qualities inflate .fastq.gz
        // well above 2-bit packed `sequence.bin`.
        let mut raw_buf = Vec::new();
        let mut s = 0x9E37_79B9_7F4A_7C15u64;
        for i in 0..160 {
            let mut seq = vec![b'A'; 10_000];
            let mut qual = vec![b'I'; 10_000];
            for j in 0..10_000 {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                seq[j] = b"ACGT"[((s >> 60) & 3) as usize];
                qual[j] = 33 + ((s >> 48) % 60) as u8;
            }
            std::io::Write::write_all(&mut raw_buf, format!("@read_{i}\n").as_bytes()).unwrap();
            raw_buf.extend_from_slice(&seq);
            std::io::Write::write_all(&mut raw_buf, b"\n+\n").unwrap();
            raw_buf.extend_from_slice(&qual);
            std::io::Write::write_all(&mut raw_buf, b"\n").unwrap();
        }
        fs::write(&raw_fq, &raw_buf).unwrap();
        {
            let f = fs::File::create(&gz).unwrap();
            let mut enc = GzEncoder::new(f, Compression::fast());
            std::io::Write::write_all(&mut enc, &raw_buf).unwrap();
            enc.finish().unwrap();
        }
        let gz_size = fs::metadata(&gz).unwrap().len();
        assert!(gz_size >= 1_000_000, "fixture must trigger sampling: {gz_size}");

        // Actual encoded bytes for 160 reads of id `read_{i}` + 10_000 bases (packed 2_500 bytes).
        let actual_seq_bin: u64 = (0..160)
            .map(|i| 17 + format!("read_{i}").len() as u64 + 2500)
            .sum();
        let est = cache_estimate(std::slice::from_ref(&gz), ReadType::Hifi).unwrap();
        assert!(est > actual_seq_bin, "estimate {est} must exceed actual {actual_seq_bin}");
        assert!(
            est * 100 < gz_size * 55,
            "estimate {est} should be <0.55x of high-entropy qual gz ({gz_size})"
        );
        // Simulate Durio-like headroom: 1.08x gz_size free fails static 2*gz, passes with sampled est.
        const GB: u64 = 1_000_000_000;
        let scaled_free = (gz_size as f64 * 1.08) as u64 + 25 * GB;
        let scaled_need = est + 10;
        assert!(cache_fits(scaled_need, Some(scaled_free)));

        // A non-gzip file named .gz still falls back to the static estimate.
        fs::write(&fake_gz, vec![b'X'; 1_050_000]).unwrap();
        assert_eq!(
            cache_estimate(std::slice::from_ref(&fake_gz), ReadType::Hifi).unwrap(),
            1_050_000
        );
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn unplaced_export_reads_the_configurations_linearize_writes() {
        let dir = tmpdir("represented-fastas");
        let molecules = dir.join("molecules.fasta");
        let [first, second] = represented_fastas(&molecules);
        assert_eq!(first, molecules);
        // the name `linearize` writes and an attempt carries, not the master-circle isoforms
        assert_eq!(second, dir.join("molecules.configurations.fasta"));
        assert!(ATTEMPT_FILES.contains(&second.file_name().unwrap().to_str().unwrap()));
        assert_ne!(second, crate::linearize::isoform_fasta_path(&molecules));
        let unit = "ACGTTGCAAGCTTAGGCTAACGTCGATCGGATCCATGCAGT";
        fs::write(&first, format!(">a circular=false\n{}\n", &unit[..25])).unwrap();
        let only = crate::graph_end_addback::represented_words(&represented_fastas(&molecules)).unwrap();
        fs::write(&second, format!(">c circular=false\n{unit}\n")).unwrap();
        let both = crate::graph_end_addback::represented_words(&represented_fastas(&molecules)).unwrap();
        assert!(both.len() > only.len() && only.iter().all(|k| both.contains(k)));
        fs::remove_dir_all(dir).ok();
    }

    fn tmpdir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("ovasm-run-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn pooling_keeps_each_read_once_by_its_name() {
        let dir = tmpdir("pool");
        let (a, b, empty) = (dir.join("a.fq"), dir.join("b.fq"), dir.join("empty.fq"));
        fs::write(&a, "@r1 first\nACGT\n+\nIIII\n@r2\nAACC\n+\nIIII\n").unwrap();
        fs::write(&b, "@r2 again\nAACC\n+\nIIII\n@r3\nGGTTA\n+\nIIIII\n").unwrap();
        fs::write(&empty, "").unwrap();
        let out = dir.join("recruit/pooled.fq");
        let (reads, bases) = pool_fastq(&[a, empty, b], &out).unwrap();
        assert_eq!((reads, bases), (3, 13));
        assert_eq!(
            fs::read_to_string(&out).unwrap(),
            "@r1 first\nACGT\n+\nIIII\n@r2\nAACC\n+\nIIII\n@r3\nGGTTA\n+\nIIIII\n"
        );
        fs::remove_dir_all(&dir).ok();
    }

    // ---- the whole flow on synthetic reads ------------------------------------------------

    fn seq(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed;
        (0..n)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(s >> 62) as usize]
            })
            .collect()
    }

    /// Reads tiled over a circular genome, alternating strands.
    fn tile(genome: &[u8], len: usize, step: usize, tag: &str) -> Vec<(String, Vec<u8>)> {
        let circ = [genome, &genome[..len]].concat();
        (0..genome.len())
            .step_by(step)
            .enumerate()
            .map(|(i, st)| {
                let r = circ[st..st + len].to_vec();
                (
                    format!("{tag}{i}"),
                    if i % 2 == 0 { r } else { revcomp(&r) },
                )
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

    fn config(reads: PathBuf, organelle: OrganelleChoice, out: PathBuf) -> RunConfig {
        RunConfig {
            recover_small_mitochondrion: false,
            reads: vec![reads],
            high_error: false,
            organelle,
            out,
            read_type: ReadType::Hifi,
            read_set: ReadSet::Target,
            seeds: BTreeMap::new(),
            ovseed: None,
            ovseed_protein: Default::default(),
            builtin_seeds: BTreeSet::new(),
            seed_source_audits: BTreeMap::new(),
            read_admission_manifest: None,
            read_source_exclusions: None,
            seed_lineage: crate::seeddb::Lineage::Landplants,
            recruit: RecruitBy::Seeds,
            recruit_depth: None,
            recruit_cache: None,
            // `ovasm run`'s defaults
            auto_recruit_cache: true,
            gated_recruit: true,
            recruit_gate_fold: None,
            recruit_nuclear_depth: None,
            recruit_genome_size: None,
            assemble_k: None,
            recruit_max_depth: Some(250.0),
            recruit_max_bases: Some(1_000_000_000),
            recruit_iterations: None,
            read_context: None,
            single_seed: false,
            mode: Mode::Fast,
            replicates: 3,
            max_replicates: 5,
            replicate_depth: None,
            salt: 0,
            sample: "desktop".into(),
            component_panel: None,
            prune_gene_free: false,
            other_organelle_filter: false,
            shallow_seeds: false,
            depth_reference: Default::default(),
            methylation: false,
            methylation_bam: Vec::new(),
            max_read_methylation: None,
            recover_mito_paths: false,
            shared_depth_gate: None,
            shared_replay: None,
            placeholder_recruit_qualities: false,
        }
    }

    fn is_rotation(circle: &[u8], genome: &[u8]) -> bool {
        if circle.len() != genome.len() {
            return false;
        }
        let doubled = [genome, genome].concat();
        let rc = revcomp(circle);
        doubled
            .windows(genome.len())
            .any(|w| w == circle || w == rc.as_slice())
    }

    fn molecule(dir: &Path) -> Vec<u8> {
        let text = fs::read_to_string(dir.join("molecules.fasta")).unwrap();
        text.lines()
            .filter(|l| !l.starts_with('>'))
            .collect::<String>()
            .into_bytes()
    }

    #[test]
    fn whole_genome_reads_give_both_organelles_from_one_recruitment() {
        // a 30 kb mitochondrion at 80x, a 20 kb plastid at 240x, nuclear reads at 1x
        let dir = tmpdir("both");
        let (mito, plastid, nuclear) = (seq(30_000, 101), seq(20_000, 202), seq(400_000, 303));
        let mut reads = tile(&mito, 4000, 50, "m");
        reads.extend(tile(&plastid, 4000, 17, "p"));
        reads.extend(
            (0..nuclear.len() - 4000)
                .step_by(4000)
                .enumerate()
                .map(|(i, st)| (format!("n{i}"), nuclear[st..st + 4000].to_vec())),
        );
        let wgs = dir.join("wgs.fa");
        fasta(&wgs, &reads);
        let (mt_seed, pt_seed) = (dir.join("mt.fa"), dir.join("pt.fa"));
        fasta(&mt_seed, &[("mt".into(), mito.clone())]);
        fasta(&pt_seed, &[("pt".into(), plastid.clone())]);
        let mut cfg = config(wgs.clone(), OrganelleChoice::Both, dir.join("out"));
        cfg.read_set = ReadSet::WholeGenome;
        cfg.seeds.insert("mitochondrion".into(), vec![mt_seed]);
        cfg.seeds.insert("plastid".into(), vec![pt_seed]);
        // whether this host's temporary disk has room for the default cache (`cache_fits`: 20 GB
        // besides it); forageseed-235's root disk had 16 GB free on 11-15 and the run read the
        // input files, as it should
        let cached = AutomaticReplay::OnDemand.fits(
            cache_estimate(&[wgs], cfg.read_type).unwrap(),
            free_bytes(&dir),
        );
        let report = run(&cfg).unwrap();
        assert_eq!(report["failed"], json!([]));
        for (organelle, genome, n_reads) in
            [("mitochondrion", &mito, 600), ("plastid", &plastid, 1177)]
        {
            let d = cfg.out.join(organelle);
            for f in [
                "assembly.gfa",
                "assembly.json",
                "evidence.json",
                "linearization.json",
                "molecules.fasta",
                "organelle.gfa",
                "organelle.json",
                "summary.json",
            ] {
                assert!(d.join(f).is_file(), "{organelle}/{f}");
            }
            let s = read_json(&d.join("summary.json")).unwrap();
            assert_eq!(s["lengths"], report["organelles"][organelle]["lengths"]);
            assert_eq!(s["recruited_reads"], json!(n_reads), "{organelle}");
            assert_eq!(s["molecules"], json!(1));
            assert_eq!(s["lengths"], json!([genome.len()]));
            assert_eq!(s["circular"], json!([true]));
            assert_eq!(s["read_set"], "whole_genome");
            assert_eq!(s["read_type"], "hifi_only");
            assert_eq!(s["seed_database"]["source"], "custom");
            assert_eq!(
                s["seed_database"]["competing_seed"]["organelle"],
                other_organelle(organelle)
            );
            assert_eq!(s["k_tried"].as_array().unwrap().len(), 1);
            assert_eq!(s["k_tried"][0]["k"], s["k"]);
            assert_eq!(s["k_accepted"], json!(true));
            assert_eq!(s["k_tried"][0]["accepted"], json!(true));
            assert!(s["k_tried"][0]["explained"].as_f64().unwrap() >= MIN_EXPLAINED);
            assert_eq!(s["mode"], "fast");
            // seed-recruited reads: the gene-free safety net only, which removes nothing here
            assert_eq!(s["component_filter"]["removed_components"], json!(0), "{organelle}");
            assert!(is_rotation(&molecule(&d), genome), "{organelle}");
            let unified = fs::read_to_string(d.join("organelle.gfa")).unwrap();
            assert!(unified.contains("\nP\tdesktop#1#"), "a PanSN path");
            // HiFi defaults: gated recruitment, below the read-depth cap (80x and 234x)
            let r = &s["recruitment"];
            assert_eq!(r["extend_gate"], json!(true), "{organelle}");
            assert_eq!(r["bootstrap"], json!(true), "{organelle}");
            assert_eq!(r["stop_reason"], "saturated", "{organelle}");
            assert_eq!(r["recruitment_state"], "unresolved", "{organelle}");
            assert_eq!(r["converged"], json!(false), "{organelle}");
            assert_eq!(r["sampled_by"], Value::Null, "{organelle}");
            assert!(r["read_depth"].as_f64().unwrap() < 250.0, "{organelle}");
        }
        let recruitment = read_json(&cfg.out.join("recruit/recruit.json")).unwrap();
        assert_eq!(recruitment["auto_shallow_edge_support"], json!(true));
        assert_eq!(recruitment["input_replay"].is_object(), cached, "the reads were cached when they fit");
        assert!(!cfg.out.join("recruit/input-cache").exists(), "and the cache removed");
        assert_eq!(recruitment["iterations_requested"], json!(GATED_RECRUIT_PASSES));
        assert!(recruitment["iterations_run"].as_u64().unwrap() < 10, "both stopped growing");
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn summary_says_whether_the_seeds_were_the_built_in_library_or_the_users() {
        // the mitochondrial seed stands in for the library, the plastid seed is the user's own
        let dir = tmpdir("seed-source");
        let (mito, plastid, nuclear) = (seq(30_000, 101), seq(20_000, 202), seq(400_000, 303));
        let mut reads = tile(&mito, 4000, 50, "m");
        reads.extend(tile(&plastid, 4000, 17, "p"));
        reads.extend(
            (0..nuclear.len() - 4000)
                .step_by(4000)
                .enumerate()
                .map(|(i, st)| (format!("n{i}"), nuclear[st..st + 4000].to_vec())),
        );
        let wgs = dir.join("wgs.fa");
        fasta(&wgs, &reads);
        let (mt_seed, pt_seed) = (dir.join("mt.fa"), dir.join("pt.fa"));
        fasta(&mt_seed, &[("mt".into(), mito)]);
        fasta(&pt_seed, &[("pt".into(), plastid)]);
        let mut cfg = config(wgs, OrganelleChoice::Both, dir.join("out"));
        cfg.read_set = ReadSet::WholeGenome;
        cfg.seeds.insert("mitochondrion".into(), vec![mt_seed]);
        cfg.seeds.insert("plastid".into(), vec![pt_seed]);
        cfg.builtin_seeds.insert("mitochondrion".into());
        run(&cfg).unwrap();

        let mito_summary = read_json(&cfg.out.join("mitochondrion/summary.json")).unwrap();
        assert_eq!(mito_summary["seed_database"]["source"], "builtin");
        assert_eq!(
            mito_summary["seed_database"]["version"],
            crate::seeddb::VERSION
        );
        assert_eq!(
            mito_summary["seed_database"]["competing_seed"]["source"],
            "custom"
        );

        let plastid_summary = read_json(&cfg.out.join("plastid/summary.json")).unwrap();
        assert_eq!(plastid_summary["seed_database"]["source"], "custom");
        assert!(plastid_summary["seed_database"].get("version").is_none());
        assert_eq!(
            plastid_summary["seed_database"]["competing_seed"]["source"],
            "builtin"
        );
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn too_little_recruited_stops_before_assembly() {
        // the seed matches nothing in the reads
        let dir = tmpdir("empty");
        let wgs = dir.join("wgs.fa");
        fasta(&wgs, &tile(&seq(20_000, 1), 3000, 100, "x"));
        let (mt_seed, pt_seed) = (dir.join("mt.fa"), dir.join("pt.fa"));
        fasta(&mt_seed, &[("mt".into(), seq(5000, 2))]);
        fasta(&pt_seed, &[("pt".into(), seq(5000, 3))]);
        let mut cfg = config(wgs, OrganelleChoice::Mitochondrion, dir.join("out"));
        cfg.read_set = ReadSet::WholeGenome;
        cfg.seeds
            .insert("mitochondrion".into(), vec![mt_seed.clone()]);
        // the other organelle's seed is asked for
        let e = format!("{:#}", run(&cfg).unwrap_err());
        assert!(e.contains("--seeds plastid=<fasta> as well"), "{e}");
        cfg.seeds.insert("plastid".into(), vec![pt_seed]);
        let e = format!("{:#}", run(&cfg).unwrap_err());
        assert!(
            e.contains("recruited 0 reads (0 bp) for the mitochondrion from mt.fa"),
            "{e}"
        );
        assert!(
            !cfg.out.join("assembly.gfa").exists(),
            "nothing was assembled"
        );
        assert!(!cfg.out.join("summary.json").exists());
        fs::remove_dir_all(&dir).ok();
    }

    /// A circular genome with a 3 kb repeat in two copies (direct), unique stretches between.
    fn repeat_genome() -> Vec<u8> {
        let (a, r, b) = (seq(22_000, 11), seq(3000, 12), seq(17_000, 13));
        [&a[..], &r[..], &b[..], &r[..]].concat()
    }

    #[test]
    fn standard_mode_reports_each_junction_s_share_of_replicates() {
        // 45 kb at about 160x: replicates at 80x; 6 kb reads cross the 3 kb repeat
        let dir = tmpdir("standard");
        let genome = repeat_genome();
        let reads = dir.join("target.fa");
        fasta(&reads, &tile(&genome, 6000, 40, "r"));
        let mut cfg = config(reads, OrganelleChoice::Mitochondrion, dir.join("out"));
        cfg.mode = Mode::Standard;
        let s = run(&cfg).unwrap();
        assert_eq!(s["read_set"], "target_reads");
        assert_eq!(s["recruited_reads"], Value::Null);
        assert_eq!(s["molecules"], json!(1));
        assert_eq!(s["lengths"], json!([genome.len()]));
        assert!(is_rotation(&molecule(&cfg.out), &genome));
        assert_eq!(s["mode"], "standard");
        let rep = &s["replicates"];
        assert_eq!(rep["status"], "done", "{rep}");
        assert_eq!(rep["run"], json!(3));
        assert_eq!(rep["converged"], json!(true));
        assert!((rep["sampling_fraction"].as_f64().unwrap() - 0.5).abs() < 1e-9);
        // the repeat is collapsed: two ways in and two ways out, four junctions
        assert_eq!(rep["junctions_of_representative"], json!(4));
        assert_eq!(rep["junctions_reproduced_by_all"], json!(4));
        let links = rep["links"].as_array().unwrap();
        assert_eq!(links.len(), 4);
        for l in links {
            assert_eq!(l["replicates"].as_str().unwrap().len(), 3);
            assert_eq!(l["support"], json!(1.0), "{l}");
            assert!(l["reads"].as_u64().unwrap() > 0);
        }
        assert_eq!(rep["replicate_only_junctions"], json!([]));
        // replicate draws use different salts and are themselves reported
        let per = rep["per_replicate"].as_array().unwrap();
        assert_eq!(
            per.iter()
                .map(|r| r["salt"].as_u64().unwrap())
                .collect::<Vec<_>>(),
            [1, 2, 3]
        );
        assert!(per.iter().all(|r| r["k"] == rep["k"]));
        assert!(cfg.out.join("replicates/junctions.tsv").is_file());
        assert!(!cfg.out.join("replicates/r1/reads.fastq").exists());
        // every link of the unified graph carries the share
        let unified = fs::read_to_string(cfg.out.join("organelle.gfa")).unwrap();
        let tagged = unified
            .lines()
            .filter(|l| l.starts_with("L\t") && l.contains("\trs:f:1.000\trn:i:3"))
            .count();
        assert_eq!(json!(tagged), rep["unified_links_tagged"]);
        assert!(tagged > 0);
        // the same run again gives the same replicate table (explicit salts only)
        let again = run(&cfg).unwrap();
        assert_eq!(again["replicates"]["links"], rep["links"]);
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn standard_mode_falls_back_to_fast_when_the_depth_is_too_low_and_says_so() {
        // 20 kb at 40x: half would be 20x, under the 30x a replicate needs
        let dir = tmpdir("shallow");
        let genome = seq(20_000, 77);
        let reads = dir.join("target.fa");
        fasta(&reads, &tile(&genome, 4000, 100, "r"));
        let mut cfg = config(reads, OrganelleChoice::Plastid, dir.join("out"));
        cfg.mode = Mode::Standard;
        let s = run(&cfg).unwrap();
        assert_eq!(s["molecules"], json!(1));
        assert_eq!(s["mode_requested"], "standard");
        assert_eq!(s["mode"], "fast");
        assert_eq!(s["replicates"]["status"], "fell_back_to_fast");
        assert!(s["replicates"]["reason"]
            .as_str()
            .unwrap()
            .contains("too low"));
        assert!(!cfg.out.join("replicates").exists());
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn short_reads_take_the_dense_graph_and_standard_mode_says_it_fell_back() {
        // 12 kb at 75x in 150 bp reads: k is the read length minus 23, and is not retried
        let dir = tmpdir("short");
        let genome = seq(12_000, 55);
        let reads = dir.join("target.fa");
        fasta(&reads, &tile(&genome, 150, 2, "r"));
        let mut cfg = config(reads, OrganelleChoice::Mitochondrion, dir.join("out"));
        cfg.read_type = ReadType::Sr;
        cfg.mode = Mode::Standard;
        let s = run(&cfg).unwrap();
        assert_eq!(s["read_type"], "short_read");
        assert_eq!(s["k"], json!(127));
        assert_eq!(s["k_tried"].as_array().unwrap().len(), 1);
        assert_eq!(s["k_tried"][0]["k"], json!(127));
        assert_eq!(s["k_tried"][0]["molecules"], json!(1));
        assert_eq!(s["k_accepted"], json!(true));
        assert_eq!(s["lengths"], json!([genome.len()]));
        assert_eq!(s["circular"], json!([true]));
        assert!(is_rotation(&molecule(&cfg.out), &genome));
        assert_eq!(s["mode"], "fast");
        assert_eq!(s["replicates"]["status"], "fell_back_to_fast");
        assert!(s["replicates"]["reason"].as_str().unwrap().contains("HiFi"));
        fs::remove_dir_all(&dir).ok();
    }

    /// A deterministic protein of `n` residues, and DNA that translates to it plus a stop
    /// (one codon per residue).
    fn gene(seed: u64) -> Vec<u8> {
        const RESIDUES: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
        const CODONS: [&[u8; 3]; 20] = [
            b"GCT", b"TGT", b"GAT", b"GAA", b"TTT", b"GGT", b"CAT", b"ATT", b"AAA", b"CTT", b"ATG",
            b"AAT", b"CCT", b"CAA", b"CGT", b"TCT", b"ACT", b"GTT", b"TGG", b"TAT",
        ];
        let mut dna = Vec::new();
        for &r in &protein(200, seed) {
            dna.extend(CODONS[RESIDUES.iter().position(|&x| x == r).unwrap()]);
        }
        dna.extend(b"TAA");
        dna
    }

    fn protein(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        (0..n)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                b"ACDEFGHIKLMNPQRSTVWY"[(s % 20) as usize]
            })
            .collect()
    }

    #[test]
    fn graphs_of_discovered_reads_lose_the_components_that_are_not_the_target() {
        // a 25 kb mitochondrion with two panel genes at 80x, beside a 15 kb circle without
        // genes at 25x (what a depth cluster brings along: nuclear repeats)
        let dir = tmpdir("filter");
        let genome = [seq(8000, 1), gene(1), seq(8000, 2), gene(2), seq(8000, 3)].concat();
        let other = seq(15_000, 9);
        let mut reads = tile(&genome, 4000, 50, "m");
        reads.extend(tile(&other, 4000, 160, "n"));
        let fa = dir.join("reads.fa");
        fasta(&fa, &reads);
        let panel = dir.join("panel.fa");
        fs::write(
            &panel,
            format!(
                ">mito|cox1|Sp_one\n{}\n>mito|atp1|Sp_one\n{}\n",
                String::from_utf8(protein(200, 1)).unwrap(),
                String::from_utf8(protein(200, 2)).unwrap()
            ),
        )
        .unwrap();
        let mut cfg = config(fa.clone(), OrganelleChoice::Mitochondrion, dir.join("out"));
        cfg.component_panel = Some(panel);
        let recruited = Recruited {
            reads: vec![fa],
            kept: None,
            seed_info: json!({"source": "discover"}),
            discovered: true,
            recruitment: Value::Null,
        };
        let s = assemble_organelle(&cfg, "mitochondrion", &recruited, &cfg.out, BTreeMap::new(), None, None, Default::default(), &[], None, None, None, None)
            .unwrap();
        let filter = &s["component_filter"];
        assert_eq!(filter["kept_components"], json!(1), "{filter}");
        assert!(
            filter["removed_components"].as_u64().unwrap() >= 1,
            "{filter}"
        );
        assert_eq!(filter["removed"][0]["reason"], "depth_below_reference");
        assert_eq!(filter["removed"][0]["target_genes"], json!(0));
        // the molecules are the genome, and the ladder judged them against the kept graph
        assert_eq!(s["molecules"], json!(1), "{s}");
        assert_eq!(s["lengths"], json!([genome.len()]));
        assert!(is_rotation(&molecule(&cfg.out), &genome));
        assert_eq!(s["k_tried"][0]["total_length"], filter["kept_length"]);
        assert!(s["k_tried"][0]["explained"].as_f64().unwrap() >= MIN_EXPLAINED);
        assert_eq!(s["k_accepted"], json!(true));
        let assembly = read_json(&cfg.out.join("assembly.json")).unwrap();
        assert!(
            assembly["total_length"].as_u64() > filter["kept_length"].as_u64(),
            "the removed circle is in the assembly graph only"
        );
        // files: the full graph, the kept one, the report; unify and evidence used the kept one
        let n_segments = |f: &str| {
            fs::read_to_string(cfg.out.join(f))
                .unwrap()
                .lines()
                .filter(|l| l.starts_with("S\t"))
                .count()
        };
        assert!(n_segments("assembly.filtered.gfa") < n_segments("assembly.gfa"));
        let components = read_json(&cfg.out.join("components.json")).unwrap();
        assert!(components["reference_component"].is_u64(), "{components}");
        assert!(components["components"].as_array().unwrap().len() >= 2);
        let unified = fs::read_to_string(cfg.out.join("organelle.gfa")).unwrap();
        for c in components["components"].as_array().unwrap() {
            for name in c["segments"].as_array().unwrap() {
                let line = format!("S\tdesktop.{}\t", name.as_str().unwrap());
                assert_eq!(
                    unified.contains(&line),
                    c["kept"] == true,
                    "segment {name} of a component the filter {}",
                    c["reason"]
                );
            }
        }
        assert_eq!(
            s["files"]["filtered_assembly_graph"],
            json!(path_str(&cfg.out.join("assembly.filtered.gfa")))
        );
        assert_eq!(
            s["files"]["component_filter"],
            json!(path_str(&cfg.out.join("components.json")))
        );
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn target_reads_of_both_organelles_at_once_are_refused() {
        let dir = tmpdir("refuse");
        let reads = dir.join("target.fa");
        fasta(&reads, &[("r".into(), seq(100, 1))]);
        let cfg = config(reads, OrganelleChoice::Both, dir.join("out"));
        let e = run(&cfg).unwrap_err().to_string();
        assert!(e.contains("reads of one organelle"), "{e}");
        fs::remove_dir_all(&dir).ok();
    }

    fn detailed_prof(
        median: f64,
        organelle_like: bool,
        distinct_frac: f64,
        q10: f64,
        high_frac: f64,
        spread: f64,
        q3: f64,
        supported: usize,
    ) -> crate::seedfree::DetailedDepth {
        crate::seedfree::DetailedDepth {
            sampled: 200,
            supported,
            distinct_frac,
            high_frac,
            spread,
            q10,
            q1: q10.max(median * 0.8),
            median,
            q3,
            organelle_like,
        }
    }

    #[test]
    fn a_deep_gene_less_circle_is_rejected() {
        let s = seq(20_000, 77);
        let deep = detailed_prof(90.0, true, 0.95, 70.0, 0.96, 1.15, 100.0, 200);
        assert_eq!(
            vet_candidate_mt_circle(&s, Some(deep), 0.0, 38.0, 7.0, 0, 0, None, 500_000),
            Some("depth_above_2x_mt_without_genes")
        );
        assert_eq!(vet_candidate_mt_circle(&s, Some(deep), 0.0, 38.0, 7.0, 2, 0, None, 500_000), None);
    }

    #[test]
    fn vet_candidate_mt_circle_accepts_mt_and_rejects_contaminants() {
        let s_80k = seq(80_000, 1);
        let bal_gc = gc_fraction(&[&s_80k]);
        let mt_prof = Some(detailed_prof(32.0, true, 0.95, 22.0, 0.96, 1.15, 36.0, 200));
        assert_eq!(vet_candidate_mt_circle(&s_80k, mt_prof, 0.0, 38.0, 7.0, 0, 0, bal_gc, 500_000), None);

        let repeat_18k = seq(17_930, 2);
        let high_prof = Some(detailed_prof(180.0, true, 0.95, 140.0, 0.98, 1.2, 210.0, 200));
        assert_eq!(
            vet_candidate_mt_circle(&repeat_18k, high_prof, 0.0, 38.0, 7.0, 0, 0, bal_gc, 500_000),
            Some("depth_above_mt_band")
        );

        let at_rich_18k = b"AATATTTAGCAT".repeat(1500);
        assert_eq!(
            vet_candidate_mt_circle(&at_rich_18k, mt_prof, 0.0, 38.0, 7.0, 0, 0, Some(0.41), 500_000),
            Some("gc_out_of_mt_band")
        );
        assert_eq!(
            vet_candidate_mt_circle(&at_rich_18k, mt_prof, 0.0, 38.0, 7.0, 1, 0, Some(0.41), 500_000),
            None
        );

        let nuc_prof = Some(detailed_prof(11.0, true, 0.95, 8.0, 0.90, 1.2, 13.0, 200));
        assert_eq!(
            vet_candidate_mt_circle(&s_80k, nuc_prof, 0.0, 38.0, 7.0, 0, 0, bal_gc, 500_000),
            Some("depth_below_mt_band")
        );

        let not_like = Some(detailed_prof(35.0, false, 0.95, 8.0, 0.60, 1.3, 40.0, 200));
        assert_eq!(
            vet_candidate_mt_circle(&s_80k, not_like, 0.0, 38.0, 7.0, 0, 0, bal_gc, 500_000),
            Some("not_organelle_like")
        );

        let low_q10_flank = Some(detailed_prof(35.0, true, 0.95, 1.0, 0.85, 1.3, 40.0, 180));
        assert_eq!(
            vet_candidate_mt_circle(&s_80k, low_q10_flank, 0.0, 38.0, 7.0, 0, 0, bal_gc, 500_000),
            Some("nuclear_flank_fragment")
        );

        assert_eq!(
            vet_candidate_mt_circle(&s_80k, mt_prof, 0.95, 38.0, 7.0, 0, 0, bal_gc, 500_000),
            Some("plastid_kmer_overlap")
        );
        assert_eq!(
            vet_candidate_mt_circle(&s_80k, mt_prof, 0.0, 38.0, 7.0, 0, 3, bal_gc, 500_000),
            Some("plastid_genes")
        );
        let rdna_seq = b"ACGTACCTGGTTGATCCTGCCAGTAGTCATATGCTTGTCTCAAAGATTAAGCCATGCATGT".repeat(200);
        assert_eq!(
            vet_candidate_mt_circle(&rdna_seq, mt_prof, 0.0, 38.0, 7.0, 0, 0, None, 500_000),
            Some("nuclear_rdna")
        );
        // Existing large open mt component closure supports up to 5 Mb when max_circle_len allows it
        assert_eq!(
            vet_candidate_mt_circle(&vec![b'A'; 600_000], mt_prof, 0.0, 38.0, 7.0, 1, 0, None, 5_000_000),
            None
        );
    }

    #[test]
    fn classify_standalone_mt_component_covers_all_nine_rules() {
        let pt_prof = Some(detailed_prof(3972.0, true, 0.98, 3500.0, 1.0, 1.1, 4200.0, 200));
        assert_eq!(
            classify_standalone_mt_component(6_361, pt_prof, Some(3972.0), 0.99, 38.0, 7.0, 4, 2, false, Some(0.30), Some(0.41)),
            Some("plastid_fragment")
        );
        let nuc_prof = Some(detailed_prof(11.0, false, 0.95, 7.0, 0.20, 1.3, 13.0, 200));
        assert_eq!(
            classify_standalone_mt_component(1_772, nuc_prof, Some(11.0), 0.0, 38.0, 7.0, 0, 0, false, Some(0.41), Some(0.41)),
            Some("nuclear_depth_fragment")
        );
        // Rule 4 catches 0-1x nuclear singletons where supported == 0
        let zero_one_x = Some(detailed_prof(0.0, false, 0.95, 0.0, 0.0, f64::INFINITY, 0.0, 0));
        assert_eq!(
            classify_standalone_mt_component(42_000, zero_one_x, Some(1.0), 0.0, 38.0, 7.0, 0, 0, false, Some(0.41), Some(0.41)),
            Some("nuclear_depth_fragment")
        );
        let hi_prof = Some(detailed_prof(333.0, true, 0.95, 250.0, 0.99, 1.2, 390.0, 200));
        assert_eq!(
            classify_standalone_mt_component(22_311, hi_prof, None, 0.0, 83.0, 14.0, 0, 0, false, Some(0.41), Some(0.42)),
            Some("high_copy_repeat")
        );
        // Rule 3: nuclear rDNA
        let mt_prof = Some(detailed_prof(32.0, true, 0.95, 25.0, 0.95, 1.15, 36.0, 200));
        assert_eq!(
            classify_standalone_mt_component(12_000, mt_prof, None, 0.0, 38.0, 7.0, 0, 0, true, Some(0.41), Some(0.41)),
            Some("nuclear_rdna")
        );
        // Rule 6: low k-mer diversity
        let tandem = Some(detailed_prof(45.0, true, 0.45, 35.0, 0.95, 1.2, 55.0, 200));
        assert_eq!(
            classify_standalone_mt_component(15_000, tandem, None, 0.0, 38.0, 7.0, 0, 0, false, Some(0.41), Some(0.41)),
            Some("low_kmer_diversity")
        );
        // Rule 7: extreme depth spread with high q3 spike
        let spike = Some(detailed_prof(45.0, true, 0.90, 25.0, 0.95, 3.2, 220.0, 200));
        assert_eq!(
            classify_standalone_mt_component(25_000, spike, None, 0.0, 38.0, 7.0, 0, 0, false, Some(0.41), Some(0.41)),
            Some("extreme_depth_spread")
        );
        // Rule 8: GC out of band WITHOUT <30 kb cap
        assert_eq!(
            classify_standalone_mt_component(45_000, mt_prof, None, 0.0, 38.0, 7.0, 0, 0, false, Some(0.335), Some(0.408)),
            Some("gc_out_of_mt_band")
        );
        // Rule 9: nuclear flank chimeric tail (low q10) or low GFA dp:f:
        let flank = Some(detailed_prof(32.0, false, 0.95, 1.0, 0.65, 1.3, 36.0, 150));
        assert_eq!(
            classify_standalone_mt_component(28_000, flank, Some(3.0), 0.0, 38.0, 7.0, 0, 0, false, Some(0.41), Some(0.41)),
            Some("nuclear_flank_fragment")
        );
        // Real shallow sublimon >= 2.5*d_nuc stays accepted; real MTPT/circle stays accepted
        let sublimon = Some(detailed_prof(18.0, true, 0.95, 12.0, 0.85, 1.2, 21.0, 200));
        assert_eq!(
            classify_standalone_mt_component(40_000, sublimon, Some(18.0), 0.0, 38.0, 7.0, 0, 0, false, Some(0.41), Some(0.41)),
            None
        );
        let mtpt_prof = Some(detailed_prof(47.0, true, 0.95, 35.0, 0.95, 1.15, 52.0, 200));
        assert_eq!(
            classify_standalone_mt_component(128_787, mtpt_prof, Some(47.0), 0.01, 38.0, 7.0, 0, 0, false, Some(0.40), Some(0.41)),
            None
        );
    }

    #[test]
    fn autonomous_rescue_gate_and_linearization_sync_work() {
        assert!(!should_run_autonomous_circle_rescue(0, 1, 35, "saturated"));
        assert!(!should_run_autonomous_circle_rescue(0, 4, 30, "bait_complete"));
        assert!(should_run_autonomous_circle_rescue(1, 1, 35, "saturated"));
        assert!(should_run_autonomous_circle_rescue(0, 5, 35, "saturated"));
        assert!(should_run_autonomous_circle_rescue(0, 1, 29, "saturated"));
        assert!(should_run_autonomous_circle_rescue(0, 1, 35, "iteration_limit"));

        let gfa = "S\tu1\tACGT\tdp:f:12.500\nS\tu2\tTTTTGGGG\tdp:f:2.500\n";
        let dp = parse_gfa_dp_tags(gfa);
        assert_eq!(
            component_gfa_depth(&[0, 1], &["u1".into(), "u2".into()], &[b"ACGT".to_vec(), b"TTTTGGGG".to_vec()], &dp),
            Some((12.5 * 4.0 + 2.5 * 8.0) / 12.0)
        );

        let mut lin = json!({
            "molecules": 3,
            "best": {
                "molecules": [
                    {"path": "u1+", "length": 1000, "circular": false},
                    {"path": "u2+", "length": 500, "circular": false},
                    {"path": "u3+", "length": 2000, "circular": true}
                ]
            },
            "components": [
                {
                    "molecules": 2,
                    "best": {
                        "molecules": [
                            {"path": "u1+", "length": 1000, "circular": false},
                            {"path": "u2+", "length": 500, "circular": false}
                        ]
                    }
                },
                {
                    "molecules": 1,
                    "best": {
                        "molecules": [
                            {"path": "u3+", "length": 2000, "circular": true}
                        ]
                    }
                }
            ]
        });
        sync_linearization_with_closed_molecules(&mut lin, &[(0, String::new(), 1600, 501)], &[(1, String::new())]);
        assert_eq!(lin["molecules"], json!(2));
        assert_eq!(lin["components"][0]["molecules"], json!(1));
        assert_eq!(lin["components"][0]["best"]["molecules"].as_array().unwrap().len(), 1);
        assert_eq!(lin["components"][0]["best"]["molecules"][0]["length"], json!(1600));
        assert_eq!(lin["components"][0]["best"]["molecules"][0]["circular"], json!(false));
        assert_eq!(lin["components"][0]["best"]["molecules"][0]["local_k"], json!(501));
    }

    #[test]
    fn supported_cycle_can_close_beside_a_shallow_open_end() {
        let graph = crate::evidence::Graph {
            names: ["a", "b", "tip"].into_iter().map(str::to_owned).collect(),
            seqs: vec![vec![b'A'; 3_000], vec![b'C'; 3_000], vec![b'G'; 300]],
            links: vec![((0, true), (1, true)), ((1, true), (0, true)), ((1, true), (2, true))],
            overlaps: vec![0; 3],
        };
        let with_support = |closing| RescueGraphEvidence {
            links: [("a+", "b+", 20), ("b+", "a+", closing), ("b+", "tip+", 18)]
                .into_iter().map(|(from, to, reads)| RescueLinkEvidence {
                    from: from.to_owned(), to: to.to_owned(), reads,
                }).collect(),
        };
        let mut depths = [("a".to_owned(), 90.0), ("b".to_owned(), 92.0), ("tip".to_owned(), 11.0)]
            .into_iter().collect();
        let cycles = read_backed_mito_cycles(&graph, &depths, with_support(22), 40.0, 8);
        assert_eq!(cycles.len(), 1);
        assert_eq!(cycles[0].path, "b+,a+");
        assert_eq!(cycles[0].seq.len(), 6000);
        assert_eq!(cycles[0].min_link_reads, 20);
        assert!(read_backed_mito_cycles(&graph, &depths, with_support(7), 40.0, 8).is_empty());
        depths.insert("tip".to_owned(), 45.0);
        assert!(read_backed_mito_cycles(&graph, &depths, with_support(22), 40.0, 8).is_empty());
    }

    /// Review C41: closing A long (linear.1) and dropping A short (linear.3, path c+) also drops
    /// A's configurations through c+ (the witness [a+, d+, c+], the ambiguity [c+], the
    /// alternative [a+, c+]); [a+, e+] and B stay. `assemble unify` on the result writes no path
    /// through c.
    #[test]
    fn local_closure_drops_configurations_through_the_dropped_molecule() {
        let mol = |p: &str| json!({"path": p, "circular": true});
        let mut lin = json!({
            "molecules": 3,
            "components": [
                {"molecules": 2, "decisive": false,
                 "best": {"molecules": [
                    {"path": "a+", "length": 1000, "circular": true, "name": "linear.1"},
                    {"path": "c+", "length": 100, "circular": true, "name": "linear.3"}], "score": 0.0},
                 "witness_configurations": [{"molecules": [mol("a+"), mol("d+"), mol("c+")], "score": 0.0},
                                            {"molecules": [mol("a+"), mol("e+")], "score": 0.0}],
                 "ambiguity_configurations": [{"molecules": [mol("c+")], "score": 0.0}],
                 "alternatives": [{"molecules": [mol("a+"), mol("c+")], "score": 0.0}]},
                {"molecules": 1, "decisive": true,
                 "best": {"molecules": [{"path": "b+", "length": 800, "circular": true, "name": "linear.2"}], "score": 0.0}}
            ]
        });
        sync_linearization_with_closed_molecules(&mut lin, &[(0, "linear.1".into(), 1050, 301)], &[(2, "linear.3".into())]);
        let c0 = &lin["components"][0];
        assert_eq!(c0["witness_configurations"], json!([{"molecules": [mol("a+"), mol("e+")], "score": 0.0}]));
        assert_eq!(c0["ambiguity_configurations"], json!([]));
        assert_eq!(c0["alternatives"], json!([]));
        assert_eq!(lin["components"][1]["best"]["molecules"][0]["name"], json!("linear.2"));
        // unify writes no path through c
        let dir = std::env::temp_dir().join(format!("ovasm-closure-unify-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut gfa = String::new();
        for (k, name) in ["a", "b", "c", "d", "e"].iter().enumerate() {
            let sq: String = (0..300 + 17 * k).map(|j| b"ACGT"[(j * 7 + k * 13 + j / 5 + j / 11) % 4] as char).collect();
            gfa.push_str(&format!("S\t{name}\t{sq}\nL\t{name}\t+\t{name}\t+\t0M\n"));
        }
        std::fs::write(dir.join("g.gfa"), gfa).unwrap();
        std::fs::write(dir.join("lin.json"), lin.to_string()).unwrap();
        let report = crate::unify::run(&dir.join("g.gfa"), None, Some(&dir.join("lin.json")),
            &crate::unify::UnifyParams { sample: "s", backend: "ovasm", organelle: "mitochondrion", molecule: "mt", max_alternatives: 3 },
            &dir.join("out.gfa"), &dir.join("out.json")).unwrap();
        let text = std::fs::read_to_string(dir.join("out.gfa")).unwrap();
        let c_seq: String = (0..300 + 17 * 2).map(|j| b"ACGT"[(j * 7 + 2 * 13 + j / 5 + j / 11) % 4] as char).collect();
        let c_pieces: Vec<&str> = text.lines().filter(|l| l.starts_with("S\t"))
            .filter_map(|l| { let f: Vec<&str> = l.split('\t').collect(); (c_seq.contains(f[2]) && f[2].len() > 50).then_some(f[1]) }).collect();
        assert!(!c_pieces.is_empty(), "{text}");
        for l in text.lines().filter(|l| l.starts_with("P\t")) {
            let steps: Vec<&str> = l.split('\t').nth(2).unwrap().split(',').map(|x| &x[..x.len() - 1]).collect();
            assert!(!steps.iter().any(|x| c_pieces.contains(x)), "{l} {:?}", report.paths);
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Review C37: A long (linear.1) and A short (linear.3) in one component, B (linear.2) in
    /// another; the FASTA is A long, B, A short. Closing A long and dropping A short (FASTA
    /// position 2) leaves B, the third entry in component order.
    #[test]
    fn local_closure_drops_the_record_it_names() {
        let mut lin = json!({
            "molecules": 3,
            "components": [
                {"molecules": 2, "best": {"molecules": [
                    {"path": "u1+", "length": 1000, "circular": false, "name": "linear.1"},
                    {"path": "u3+", "length": 100, "circular": false, "name": "linear.3"}]}},
                {"molecules": 1, "best": {"molecules": [
                    {"path": "u2+", "length": 800, "circular": true, "name": "linear.2"}]}}
            ]
        });
        sync_linearization_with_closed_molecules(&mut lin, &[(0, "linear.1".into(), 1050, 301)], &[(2, "linear.3".into())]);
        assert_eq!(lin["molecules"], json!(2));
        let names = |c: usize| -> Vec<String> { lin["components"][c]["best"]["molecules"].as_array().unwrap()
            .iter().map(|m| m["name"].as_str().unwrap().to_string()).collect() };
        assert_eq!(names(0), vec!["linear.1"]);
        assert_eq!(names(1), vec!["linear.2"]);
        assert_eq!(lin["components"][0]["best"]["molecules"][0]["length"], json!(1050));
        assert_eq!(lin["components"][1]["best"]["molecules"][0]["length"], json!(800));
        assert_eq!(lin["components"][0]["molecules"], json!(1));
        assert_eq!(lin["components"][1]["molecules"], json!(1));
    }

    #[test]
    fn a_local_closure_graph_is_evaluated_up_to_its_cap_and_given_up_over_it() {
        assert_eq!(LOCAL_CLOSE_MAX_UNITIGS, 150);
        assert!(!over_unitig_cap(150, Some(LOCAL_CLOSE_MAX_UNITIGS)));
        assert!(over_unitig_cap(151, Some(LOCAL_CLOSE_MAX_UNITIGS)));
        assert!(!over_unitig_cap(1_000_000, None), "no cap, every graph is evaluated");
        // the closure judges a graph the attempt gave up on as it judged an evaluated one over 150
        let (unitigs, total, max_bases) = (151usize, 10u64, 1_500_000u64);
        assert!(unitigs > LOCAL_CLOSE_MAX_UNITIGS || total > max_bases);
    }

    #[test]
    fn other_organelle_filter_drops_extra_gene_free_components_beside_closed_plastid_only() {
        let pt_filter = ComponentFilter::other_organelle("plastid").unwrap();
        let mt_filter = ComponentFilter::other_organelle("mitochondrion").unwrap();
        assert!(pt_filter.params.reject_beside_closed_reference);
        assert!(!mt_filter.params.reject_beside_closed_reference);

        let mk_stat = |length, depth, target_genes, closed| components::Stat {
            length,
            depth: Some(depth),
            target_genes,
            other_genes: 0,
            closed,
            target_names: (0..target_genes).map(|i| format!("g{i}")).collect(),
            nuclear_rdna_bp: 0,
            other_kmer_share: None,
        };

        // Closed plastid reference drops disconnected gene-free contaminant (e.g. 45S rDNA).
        let (pt_ref_closed, pt_calls_closed) =
            components::decide(&[mk_stat(154_500, 50.0, 61, true), mk_stat(8_000, 90.0, 0, false)], &pt_filter.params);
        assert_eq!(pt_ref_closed, Some(0));
        assert_eq!(pt_calls_closed, vec![(true, "reference"), (false, "no_genes_beside_closed_reference")]);

        // Open plastid reference keeps extra components so pan_scaffold can still recover missing IR/SC gaps.
        let (pt_ref_open, pt_calls_open) =
            components::decide(&[mk_stat(110_000, 50.0, 45, false), mk_stat(20_000, 50.0, 0, false)], &pt_filter.params);
        assert_eq!(pt_ref_open, Some(0));
        assert_eq!(pt_calls_open, vec![(true, "reference"), (true, "depth_not_judged")]);

        // Mitochondria retain gene-free components even beside a closed reference (multipartite circles).
        let (mt_ref_closed, mt_calls_closed) =
            components::decide(&[mk_stat(300_000, 50.0, 30, true), mk_stat(40_000, 45.0, 0, true)], &mt_filter.params);
        assert_eq!(mt_ref_closed, Some(0));
        assert_eq!(mt_calls_closed, vec![(true, "reference"), (true, "depth_not_judged")]);
    }

}
