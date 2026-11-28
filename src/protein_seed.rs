//! Protein seeds: the sample's own organelle reads as recruitment seeds, found by depth and
//! conserved proteins instead of nucleotide similarity to a seed library (`ovasm find
//! protein-seeds`, `ovasm run hifi --protein-seeds`).
//!
//! Nucleotide seeds start recruitment only where the sample shares 21-mers with a library genome.
//! With the land-plant library's two bryophytes left out, its seeds recruited none of the
//! mitochondrial reads of three of five mosses even after 60 passes, while the same mosses'
//! organelle proteins were found at once (leave-out test, 2026-11-05). Protein sequence stays
//! recognisable far beyond nucleotide k-mers, so the seeds are taken from the reads themselves:
//!
//! 1. Depth: the cluster scan starts from reads with deep and uniform sampled k-mer counts
//!    (`DepthGate`, the test of `find discover`). Equal-depth or high-copy nuclear homologs
//!    can pass this gate. The whole-read fallback also scans reads outside the gate.
//! 2. Clusters: those reads are grouped by median depth. Sources can share a depth cluster.
//! 3. Proteins: up to `sample` reads of each cluster are translated in six frames and their
//!    stop-free stretches assigned to the protein panel's genes (`ovasm find classify`).
//! 4. Reads: a read is of a class when at least `min_read_stretches` of its gene stretches are of
//!    that class and more than of the other; a single stretch is too weak a sign.
//! 5. Call: a class counts in a cluster only when the cluster's reads of that class hold many
//!    distinct genes at many stretches per scanned read (`min_genes`, `min_density`, as in
//!    `panel::call_from`); a deep repeat cluster with a few gene-bearing reads seeds nothing
//!    (Polytrichum commune: a 6,317x cluster with 24 mitochondrial hits in 3,000 reads). Both
//!    classes can count in one cluster where parts of both genomes share a depth (Ulota crispa:
//!    much of the mitochondrion at the plastid's 1,878x).
//! 6. Seeds: the counting classes' reads, cropped to the span of their class's stretches plus
//!    `flank` bases on each side.
//!
//! The same reads reversed (not complemented) are scanned as a control of chance hits: a gene
//! counts with its stretches in excess of the control's (`excess_over_control`), and a class that
//! counts in the control seeds nothing there (`class_seeds`). An organelle
//! without a called cluster gets no protein seeds; `run` then seeds it from the library.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};
use std::io::{BufRead, BufReader, Write};
use std::sync::OnceLock;
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::Result;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::Serialize;
use sha2::{Digest, Sha256};

use crate::panel::{self, ClassReport, Panel, PanelParams};
use crate::recruit::{peak_rss_mb, read_batches, Rec};
use crate::seedfree::{depth_peaks, DepthGate, GateReport};

pub const ORGANELLES: [&str; 2] = ["mitochondrion", "plastid"];

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum SeedMode {
    Legacy,
    GeneSetAudit,
    PairedCandidates,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum SampleOrder {
    #[default]
    Legacy,
    StableRecord,
}

impl SampleOrder {
    fn is_legacy(&self) -> bool {
        *self == Self::Legacy
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct ProteinSeedParams {
    /// Maximum input-record occurrences scanned per depth cluster.
    pub sample: usize,
    #[serde(skip_serializing_if = "SampleOrder::is_legacy")]
    pub sample_order: SampleOrder,
    /// Bases kept on each side of a seed read's gene stretches.
    pub flank: usize,
    /// Reads a depth peak needs to become a cluster.
    pub min_cluster_reads: usize,
    /// Gene stretches of one class a read needs to be of that class (and more than of the other):
    /// a single stretch is too weak (Polytrichum commune: 84 of 1,452 such mitochondrial seeds were
    /// on no organelle).
    pub min_read_stretches: usize,
    /// The depth gate's nuclear peak, given instead of judged (`find recruit --nuclear-depth`).
    pub nuclear_depth: Option<u32>,
    /// The nuclear genome's collapsed size: the nuclear peak is the sketched bases over it
    /// (`find recruit --genome-size`), when no `nuclear_depth` is given.
    pub genome_size: Option<u64>,
    /// The depth gate's organelle threshold in multiples of the nuclear peak (default 3).
    pub depth_fold: Option<f64>,
    pub panel: PanelParams,
}

impl Default for ProteinSeedParams {
    fn default() -> Self {
        Self {
            sample: 3000,
            sample_order: SampleOrder::Legacy,
            flank: 2000,
            min_cluster_reads: 20,
            min_read_stretches: 2,
            nuclear_depth: None,
            genome_size: None,
            depth_fold: None,
            panel: PanelParams::default(),
        }
    }
}

#[derive(Serialize)]
pub struct PanelGeneSet {
    pub organelle: &'static str,
    pub family_count: usize,
    pub families: Vec<String>,
}

#[derive(Serialize)]
pub struct ClusterGeneCount {
    pub organelle: &'static str,
    pub family: String,
    pub forward_stretches: u64,
    pub reversed_stretches: u64,
    pub forward_records: u64,
    pub reversed_records: u64,
    /// Input records contributing this family in both orientations.
    pub both_orientation_records: u64,
}

/// Search-panel coverage and directionality, before any physical-source assessment.
#[derive(Debug, PartialEq, Serialize)]
struct GeneSetEvidence {
    organelle: &'static str,
    panel_families: usize,
    observed_forward_families: Vec<String>,
    supported_families: Vec<String>,
    support_fraction: Option<f64>,
}

fn gene_set_evidence(
    counts: &[ClusterGeneCount],
    organelles: &[&'static str],
    min_gene_segments: u64,
) -> Vec<GeneSetEvidence> {
    organelles.iter().map(|&organelle| {
        let families: Vec<_> = counts.iter().filter(|c| c.organelle == organelle).collect();
        let observed_forward_families = families.iter()
            .filter(|c| c.forward_stretches >= min_gene_segments && c.forward_records > 0)
            .map(|c| c.family.clone())
            .collect();
        // Compare discordant records within each family. The intersection cancels in the
        // difference, even when forward and reversed hits are on the same original record.
        let supported_families: Vec<_> = families.iter().filter(|c| {
            c.forward_records > c.reversed_records
                && c.forward_stretches.saturating_sub(c.reversed_stretches) >= min_gene_segments
        }).map(|c| c.family.clone()).collect();
        let panel_families = families.len();
        GeneSetEvidence {
            organelle,
            panel_families,
            observed_forward_families,
            support_fraction: (panel_families != 0)
                .then(|| supported_families.len() as f64 / panel_families as f64),
            supported_families,
        }
    }).collect()
}

fn nominated_organelle_sets(
    evidence: &[GeneSetEvidence],
    want: &[&'static str],
    min_genes: usize,
) -> Vec<&'static str> {
    evidence.iter()
        .filter(|row| want.contains(&row.organelle) && row.supported_families.len() >= min_genes)
        .map(|row| row.organelle)
        .collect()
}

#[derive(Serialize)]
struct PairedClusterSelection {
    organelles: Vec<&'static str>,
    legacy_organelle_calls: Vec<&'static str>,
    crop_records: usize,
}

#[derive(Serialize)]
struct CandidateCrops {
    source_qualification: &'static str,
    records: FxHashMap<&'static str, usize>,
    bases: FxHashMap<&'static str, u64>,
    files: FxHashMap<&'static str, PathBuf>,
}

#[derive(Serialize)]
pub struct ClusterCall {
    /// Centre of the depth peak (sketch depth).
    pub depth: f64,
    /// Organelle-like reads nearest this peak.
    pub reads: u64,
    /// The sequence those reads stand for: their bases over the depth (`MIN_CLUSTER_SPAN`).
    pub span_bp: u64,
    pub scanned: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    stable_sample: Option<StableSampleReport>,
    /// Each class's genes by their stretches in excess of the reversed control's
    /// (`excess_over_control`); the densities and the call are of these.
    pub mitochondrion: ClassReport,
    pub plastid: ClassReport,
    pub mitochondrion_density: f64,
    pub plastid_density: f64,
    /// "mitochondrion", "plastid", "mixed" or "none" (`panel::call_from`).
    pub call: &'static str,
    /// The classes that count in this cluster and seed from its reads of that class.
    pub seeded: Vec<&'static str>,
    /// The call of the same reads reversed, not complemented: "none" unless chance or
    /// low-complexity sequence fakes genes.
    pub reversed_control_call: &'static str,
    pub reversed_control_genes: (usize, usize),
    /// The reversed control's stretches per gene (both classes, most first).
    pub reversed_control_segments: Vec<(String, u64)>,
    /// Per-family counts after assigning each record a class, before subtraction or filtering.
    pub gene_evidence: Vec<ClusterGeneCount>,
    #[serde(skip_serializing_if = "Option::is_none")]
    gene_set_evidence: Option<Vec<GeneSetEvidence>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    paired_candidate_selection: Option<PairedClusterSelection>,
    /// Seed reads this cluster gave.
    pub seed_reads: usize,
    /// Reads of a seeded class that were no seed: their class rested on copies of one stretch
    /// (`distinct_stretch_genes`).
    #[serde(skip_serializing_if = "is_zero")]
    pub repeated_copy_reads: usize,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

/// Shortest stretch length (bases) and word length for `distinct_stretch_genes`.
const COPY_WORD: usize = 15;
/// Share of a stretch's words found in an earlier stretch of the same gene that makes it a copy.
const COPY_SHARE: f64 = 0.9;

/// The genes of a read's stretches, each repeated copy of an earlier stretch of the same gene left
/// out: a copy is a stretch whose words (`COPY_WORD`, either strand) lie at least `COPY_SHARE` in
/// one such earlier stretch. A copy repeats evidence the read already gave. A gene's exons, or the
/// stretches a frameshift splits it into, are different sequences and each still counts. Ulmus
/// glabra (HiFi): the nuclear 45S rDNA unit (10.4 kb, 18S-5.8S-28S, hundreds of copies at the
/// plastid's depth) holds a 240 bp ndhD-like stretch; a 16.8 kb read over two units held it twice,
/// two plastid stretches, became a plastid seed, and recruitment followed it into the tandem array:
/// an 11.6 kb rDNA molecule in the plastid output.
fn distinct_stretch_genes(seq: &[u8], stretches: &[(u16, usize, usize)]) -> Vec<u16> {
    let words = |a: usize, b: usize| -> rustc_hash::FxHashSet<u64> {
        let s = &seq[a.min(seq.len())..b.min(seq.len())];
        let code = |c: u8| match c { b'A' | b'a' => Some(0u64), b'C' | b'c' => Some(1), b'G' | b'g' => Some(2), b'T' | b't' => Some(3), _ => None };
        s.windows(COPY_WORD)
            .filter_map(|w| {
                let (mut f, mut r) = (0u64, 0u64);
                for (i, &c) in w.iter().enumerate() {
                    let x = code(c)?;
                    f = f << 2 | x;
                    r |= (3 - x) << (2 * i);
                }
                Some(f.min(r))
            })
            .collect()
    };
    let mut kept: Vec<(u16, rustc_hash::FxHashSet<u64>)> = Vec::new();
    let mut genes = Vec::new();
    for &(g, a, b) in stretches {
        let w = words(a, b);
        let copy = !w.is_empty()
            && kept.iter().any(|(kg, kw)| {
                *kg == g && w.iter().filter(|x| kw.contains(x)).count() as f64 >= COPY_SHARE * w.len() as f64
            });
        if !copy {
            genes.push(g);
            kept.push((g, w));
        }
    }
    genes
}

#[derive(Serialize)]
pub struct ProteinSeedReport {
    pub tool: &'static str,
    pub version: &'static str,
    pub params: ProteinSeedParams,
    pub panel_proteins: usize,
    pub panel_genes: usize,
    /// Effective family identities after panel exclusions, separated by organelle.
    pub panel_gene_sets: Vec<PanelGeneSet>,
    /// Records are FASTX input records, with no claim of original-molecule deduplication.
    pub gene_evidence_record_unit: &'static str,
    /// Scan scope for paired evidence, including the optional whole-read fallback audit.
    pub gene_evidence_scope: &'static str,
    pub reverse_control: &'static str,
    /// The alignment E-value a gene stretch needs (`panel::Panel::max_evalue`); null: shared
    /// k-mers alone decide.
    pub panel_max_evalue: Option<f64>,
    pub gate: GateReport,
    pub reads: u64,
    pub organelle_like_reads: u64,
    pub clusters: Vec<ClusterCall>,
    /// Per organelle: seed reads, their bases and the FASTA (none without seeds).
    pub seed_reads: FxHashMap<&'static str, usize>,
    pub seed_bases: FxHashMap<&'static str, u64>,
    pub seeds: FxHashMap<&'static str, PathBuf>,
    #[serde(skip_serializing_if = "Option::is_none")]
    candidate_crops: Option<CandidateCrops>,
    /// The scan of every read for the organelles no depth cluster seeded (`whole_read_seeds`).
    pub whole_read_scan: Option<WholeReadScan>,
    pub elapsed_seconds: f64,
    pub cpu_seconds: Option<f64>,
    pub stage_peak_rss_mb: Option<f64>,
    pub peak_rss_mb: Option<f64>,
    pub stages: Vec<crate::metrics::StageRecord>,
}

/// Seeds found without the depth gate: every read scanned, a read a seed when it holds at least
/// `min_read_stretches` stretches of at least `WHOLE_READ_MIN_GENES` distinct genes of the class.
#[derive(Serialize)]
pub struct WholeReadScan {
    /// The organelles it looked for (those without depth-cluster seeds).
    pub organelles: Vec<&'static str>,
    pub reads: u64,
    pub bases: u64,
    /// Seed reads per organelle (cropped to their genes and flanks, as cluster seeds).
    pub seed_reads: FxHashMap<&'static str, usize>,
    /// Eligible gene-supported crops before depth rejection or the output cap, when the
    /// conservative two-population policy applies. Otherwise use the legacy seed counts.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gene_supported_crops: Option<FxHashMap<&'static str, usize>>,
    /// A lower-depth cohort corroborated by the protein scan, not by nuclear peaks alone.
    #[serde(skip_serializing_if = "FxHashMap::is_empty")]
    recovered_cohorts: FxHashMap<&'static str, CropRecoveryReport>,
    /// Of the evaluated crops, those called organelle-like (sketch depth above the gate).
    /// The scan runs when no depth cluster was seeded, which happens for two reasons: the organelle
    /// is no deeper than the nucleus, or it is deep but its clusters' sampled reads called no class
    /// (Acanthosoma haemorrhoidale: mitochondrion at 312x over a 4x nucleus, clusters called none).
    /// Only the first is shallow.
    pub seed_reads_above_gate: FxHashMap<&'static str, usize>,
    /// Of the evaluated crops, those whose median sketch depth reaches the organelle threshold
    /// (`whole_read_seed_depth`), uniformly deep or not.
    pub seed_reads_at_gate_depth: FxHashMap<&'static str, usize>,
    /// The depth gate's nuclear peak stands for less sequence than a nuclear genome
    /// (`seedfree::MIN_NUCLEAR_GENOME`): the nucleus does not show in the sketch, and the gate's
    /// threshold, a multiple of that peak, sets nothing apart.
    pub gate_without_nucleus: bool,
    pub seconds: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    paired_gene_evidence: Option<WholeReadGeneEvidence>,
}

#[derive(Serialize)]
struct WholeReadGeneEvidence {
    counts: Vec<ClusterGeneCount>,
    gene_set_evidence: Vec<GeneSetEvidence>,
}

#[derive(Debug, Clone, Serialize)]
struct CropRecoveryReport {
    floor: f64,
    sub_global_crops: usize,
    recovered: bool,
}

/// A second seed threshold can be considered only for copy-compatible spectra.
const COLLAPSED_SEED_MARGIN: f64 = 1.1;
const MIN_RECOVERY_CROPS: usize = 20;

fn recovery_floor(gate: &DepthGate) -> Option<f64> {
    gate.copy_ratio()?.1?;
    let single = f64::from(gate.report.single_copy_peak_depth?);
    let floor = (gate.report.depth_fold * single)
        .max(COLLAPSED_SEED_MARGIN * f64::from(gate.nuclear_peak_depth));
    (floor < gate.organelle_min_depth).then_some(floor)
}

fn supported_recovery(sub_global: usize, eligible: usize) -> bool {
    sub_global >= MIN_RECOVERY_CROPS && sub_global > eligible / 2
}

impl WholeReadScan {
    /// Some organelle has gene-supported crops, and at most half pass the depth gate or it has no
    /// nucleus to judge them against. Gliophorus irrigatus (organelle ~10x; nuclear peak 2x
    /// standing for 0.8 Mb): 13 of 21 cropped seeds passed a 6x threshold, recruitment was
    /// gated over the usual passes and took in nuclear repeats above it (59 molecules, 927 kb,
    /// none of the 46.5 kb mitochondrion); judged shallow, 27 kb of it at 99.7% identity.
    ///
    /// Nor is an organelle shallow whose seeds mostly stand at the gate's threshold by their median
    /// depth, though not nine tenths of their k-mers (`whole_read_seed_depth`): a seed read is the
    /// organelle by its genes, so its depth is the organelle's. Ceratobasidium cereale (PMAT2
    /// benchmark, 0.33 Gb: mitochondrion of 153 kb at 12-38x, nuclear peak 8x over 26 Mb,
    /// threshold 24x): none of 84 seeds was uniformly above 24x; called shallow and recruited in
    /// one ungated pass, 149 reads standing for 71 kb gave an 82 kb piece, where the gated passes
    /// take 231 reads, 223 of the 249 mitochondrial ones. Orcinus orca and Acipenser ruthenus
    /// (mitochondrion 3x and 7x, as deep as the nucleus) have their seeds below the threshold.
    fn shallow(&self) -> bool {
        let eligible = self.gene_supported_crops.as_ref().unwrap_or(&self.seed_reads);
        eligible.iter().any(|(o, &n)| {
            let above = |m: &FxHashMap<&'static str, usize>| m.get(o).copied().unwrap_or(0);
            n > 0
                && (self.gate_without_nucleus
                    || (2 * above(&self.seed_reads_above_gate) <= n
                        && 2 * above(&self.seed_reads_at_gate_depth) <= n))
        })
    }

    /// Count evidence independently of export. Keep the legacy capped scan for
    /// ordinary spectra; with depth rejection, assess every eligible crop.
    fn consider_seed(&mut self, gate: &DepthGate, class: &'static str, crop: &[u8]) -> (bool, Option<f64>) {
        let written = self.seed_reads.entry(class).or_default();
        if let Some(eligible) = &mut self.gene_supported_crops {
            *eligible.entry(class).or_default() += 1;
        } else if *written >= WHOLE_READ_MAX_SEEDS {
            return (false, None);
        }
        let (admitted, above, at_depth, median) = whole_read_seed_depth(gate, crop);
        if above {
            *self.seed_reads_above_gate.entry(class).or_default() += 1;
        }
        if at_depth {
            *self.seed_reads_at_gate_depth.entry(class).or_default() += 1;
        }
        if admitted && *written < WHOLE_READ_MAX_SEEDS {
            *written += 1;
            (true, median)
        } else {
            (false, median)
        }
    }
}

/// Admission and depth counters use the same conservative gate as the primary screen.
/// Ordinary spectra can still seed a shallow organelle on gene evidence alone.
fn whole_read_seed_depth(gate: &DepthGate, crop: &[u8]) -> (bool, bool, bool, Option<f64>) {
    let profile = gate.profile(crop);
    let at_depth = profile.as_ref().is_some_and(|d| d.median >= gate.organelle_min_depth);
    let admitted = gate.report.single_copy_peak_depth.is_none() || at_depth;
    let above = admitted && profile.as_ref().is_some_and(|d| d.organelle_like);
    (admitted, above, at_depth, profile.map(|d| d.median))
}

/// Distinct genes of its class a read needs in the whole-read scan. Without the depth gate a
/// nuclear copy of organelle DNA (NUMT, NUPT) is not set apart by depth, and most are a few kb of
/// one or two genes; an animal mitochondrial HiFi read of 10 kb holds five or more.
pub const WHOLE_READ_MIN_GENES: usize = 3;
/// Shared k-mers each counted stretch needs with its gene in the whole-read scan. A chance stretch
/// of a nuclear read reaches 5-8 (transposon ORFs, low-complexity peptides), a mitochondrial gene
/// 13-140 on its best stretch (references of the PMAT2 benchmark scanned with the metazoa panel);
/// with 2 genes at 5 hits, 1,514 of 74,216 Gibbula magus reads passed, of 19 mitochondrial ones.
pub const WHOLE_READ_MIN_HITS: u32 = 12;
/// Seed reads kept per organelle in the whole-read scan (in input order).
pub const WHOLE_READ_MAX_SEEDS: usize = 3000;

impl ProteinSeedReport {
    /// Whether an organelle is no deeper than the nucleus in these reads, so recruitment should not
    /// gate on depth either: its seeds came from the whole-read scan and at most half of them pass
    /// the depth gate (the gate's own test, applied to the organelle's own reads).
    pub fn shallow(&self) -> bool {
        self.whole_read_scan.as_ref().is_some_and(WholeReadScan::shallow)
    }

    /// A shallow diagnosis must not undo conservative admission for ambiguous spectra.
    pub(crate) fn allows_ungated_recruitment(&self) -> bool {
        self.whole_read_scan.as_ref().is_some_and(|scan| {
            scan.gene_supported_crops.is_none() && scan.shallow()
        })
    }

    /// One line for the terminal.
    pub fn summary(&self) -> String {
        if let Some(candidates) = &self.candidate_crops {
            return format!(
                "[ovasm] paired protein candidates: {} mitochondrial and {} plastid crops; source qualification pending ({:.0} s)",
                candidates.records.get("mitochondrion").copied().unwrap_or(0),
                candidates.records.get("plastid").copied().unwrap_or(0),
                self.elapsed_seconds
            );
        }
        let calls: Vec<String> = self
            .clusters
            .iter()
            .map(|c| format!("{:.0}x {} ({} reads, seeds {})", c.depth, c.call, c.reads, c.seeded.join("+")))
            .collect();
        let whole = match &self.whole_read_scan {
            Some(w) => format!(
                "; whole-read scan for {} ({} reads): {} seed reads, {} above the depth gate, {} at its depth by median{}",
                w.organelles.join(" and "),
                w.reads,
                w.seed_reads.values().sum::<usize>(),
                w.seed_reads_above_gate.values().sum::<usize>(),
                w.seed_reads_at_gate_depth.values().sum::<usize>(),
                if self.shallow() { " (shallow)" } else { "" }
            ),
            None => String::new(),
        };
        format!(
            "[ovasm] protein seeds: {} organelle-like reads in {} clusters [{}]{}; seeds: mitochondrion {}, plastid {} reads ({:.0} s)",
            self.organelle_like_reads,
            self.clusters.len(),
            calls.join(", "),
            whole,
            self.seed_reads.get("mitochondrion").copied().unwrap_or(0),
            self.seed_reads.get("plastid").copied().unwrap_or(0),
            self.elapsed_seconds
        )
    }
}

/// One scanned read: its cluster, its gene stretches, the genes of its reversed control, and its
/// id and sequence when it has stretches (a seed candidate).
struct Scanned {
    cluster: usize,
    stretches: Vec<(u16, usize, usize)>,
    control: Vec<u16>,
    read: Option<(Vec<u8>, Vec<u8>)>,
}

/// The cluster of each organelle-like read: the depth peak nearest its median (log2 units).
fn nearest(peaks: &[f64], median: f64) -> usize {
    let lm = median.log2();
    (0..peaks.len())
        .min_by(|&a, &b| (peaks[a] - lm).abs().total_cmp(&(peaks[b] - lm).abs()))
        .expect("peaks is not empty")
}

/// Legacy selection: every `step`-th record in cluster input order, up to `sample`.
fn sample_reads(
    candidates: &[(u64, usize)],
    clusters: usize,
    sample: usize,
) -> FxHashMap<u64, usize> {
    let mut size = vec![0usize; clusters];
    for &(_, c) in candidates {
        size[c] += 1;
    }
    let step: Vec<usize> = size.iter().map(|&n| (n / sample.max(1)).max(1)).collect();
    let (mut seen, mut taken) = (vec![0usize; clusters], vec![0usize; clusters]);
    let mut picked = FxHashMap::default();
    for &(ordinal, c) in candidates {
        if seen[c] % step[c] == 0 && taken[c] < sample {
            picked.insert(ordinal, c);
            taken[c] += 1;
        }
        seen[c] += 1;
    }
    picked
}

/// A read's class: the organelle of at least `min` of its gene stretches and more than the other's.
fn read_class(genes: &[u16], panel: &Panel, min: usize) -> Option<&'static str> {
    let mito = genes
        .iter()
        .filter(|&&g| panel.gene_organelle(g) == "mitochondrion")
        .count();
    let plastid = genes.len() - mito;
    if mito >= min && mito > plastid {
        Some("mitochondrion")
    } else if plastid >= min && plastid > mito {
        Some("plastid")
    } else {
        None
    }
}

const RECORD_PRIORITY_VERSION: &str = "sha256_raw_fastx_record_v1";

struct RankedRecord {
    digest: [u8; 32],
    raw: Rec,
}

impl RankedRecord {
    fn new(raw: Rec) -> Self {
        Self { digest: raw_record_priority(&raw), raw }
    }
}

fn raw_record_priority(raw: &Rec) -> [u8; 32] {
    let mut hash = Sha256::new();
    hash.update(b"ovasm.protein-cluster-sample.v1\0");
    for field in [&raw.id, &raw.seq] {
        hash.update((field.len() as u64).to_be_bytes());
        hash.update(field);
    }
    match &raw.qual {
        None => hash.update([0]),
        Some(quality) => {
            hash.update([1]);
            hash.update((quality.len() as u64).to_be_bytes());
            hash.update(quality);
        }
    }
    hash.finalize().into()
}

impl Ord for RankedRecord {
    fn cmp(&self, other: &Self) -> Ordering {
        self.digest.cmp(&other.digest)
            .then_with(|| self.raw.id.cmp(&other.raw.id))
            .then_with(|| self.raw.seq.cmp(&other.raw.seq))
            .then_with(|| self.raw.qual.cmp(&other.raw.qual))
    }
}

impl PartialOrd for RankedRecord {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for RankedRecord {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for RankedRecord {}

struct Multiplicity {
    selected: usize,
    observed: usize,
}

#[derive(Serialize)]
struct StableSampleReport {
    priority: &'static str,
    eligible_record_occurrences: usize,
    selected_record_occurrences: usize,
    selected_distinct_exact_records: usize,
    selected_repeated_exact_records: usize,
    selected_occurrences_of_repeated_records: usize,
    observed_occurrences_of_selected_repeated_records: usize,
    exact_records_split_at_cutoff: usize,
    selected_ids_with_distinct_exact_records: usize,
    selected_sequences_with_distinct_ids: usize,
}

/// Keep the lowest-priority record occurrences. Identical records share storage while each
/// occurrence still counts against the limit and is scanned if selected.
#[derive(Default)]
struct StableSample {
    picked: BTreeMap<RankedRecord, Multiplicity>,
    selected: usize,
    eligible: usize,
}

impl StableSample {
    fn offer(&mut self, record: RankedRecord, cap: usize) {
        self.eligible += 1;
        if cap == 0 {
            return;
        }
        // The worst selected priority can only improve. An identity still selected at the
        // end could never have been discarded entirely, so its observed count is exact.
        if let Some(counts) = self.picked.get_mut(&record) {
            counts.observed += 1;
        }
        if self.selected == cap {
            let mut worst = self.picked.last_entry().expect("the full sample has a record");
            if &record >= worst.key() {
                return;
            }
            worst.get_mut().selected -= 1;
            if worst.get().selected == 0 {
                worst.remove_entry();
            }
        } else {
            self.selected += 1;
        }
        self.picked.entry(record)
            .and_modify(|counts| counts.selected += 1)
            .or_insert(Multiplicity { selected: 1, observed: 1 });
    }

    fn finish(self) -> (Vec<Rec>, StableSampleReport) {
        let mut ids = FxHashMap::default();
        let mut sequences = FxHashMap::default();
        let mut report = StableSampleReport {
            priority: RECORD_PRIORITY_VERSION,
            eligible_record_occurrences: self.eligible,
            selected_record_occurrences: self.selected,
            selected_distinct_exact_records: self.picked.len(),
            selected_repeated_exact_records: 0,
            selected_occurrences_of_repeated_records: 0,
            observed_occurrences_of_selected_repeated_records: 0,
            exact_records_split_at_cutoff: 0,
            selected_ids_with_distinct_exact_records: 0,
            selected_sequences_with_distinct_ids: 0,
        };
        for (record, counts) in &self.picked {
            let id = record.raw.id.as_slice();
            *ids.entry(id).or_insert(0usize) += 1;
            let (first_id, multiple_ids) = sequences.entry(record.raw.seq.as_slice()).or_insert((id, false));
            *multiple_ids |= *first_id != id;
            if counts.observed > 1 {
                report.selected_repeated_exact_records += 1;
                report.selected_occurrences_of_repeated_records += counts.selected;
                report.observed_occurrences_of_selected_repeated_records += counts.observed;
                report.exact_records_split_at_cutoff += usize::from(counts.selected < counts.observed);
            }
        }
        report.selected_ids_with_distinct_exact_records = ids.values().filter(|&&n| n > 1).count();
        report.selected_sequences_with_distinct_ids = sequences.values().filter(|(_, multiple)| *multiple).count();
        let mut reads = Vec::with_capacity(self.selected);
        for (record, counts) in self.picked {
            let mut raw = record.raw;
            raw.qual = None; // Quality binds the ranking key; translation uses only sequence.
            reads.extend(std::iter::repeat_with(|| raw.clone()).take(counts.selected - 1));
            reads.push(raw);
        }
        (reads, report)
    }
}

/// Visit the eligible ordinals in the existing FASTX pass. The ordinal locates an observation
/// in this pass; it never ranks it or resolves different exact records with equal hashes.
fn stable_cluster_samples(
    inputs: &[PathBuf],
    candidates: Vec<(u64, usize)>,
    expected_reads: u64,
    clusters: usize,
    cap: usize,
) -> Result<Vec<StableSample>> {
    let mut samples: Vec<_> = (0..clusters).map(|_| StableSample::default()).collect();
    if candidates.is_empty() {
        return Ok(samples);
    }
    let mut candidates = candidates.into_iter().peekable();
    let (rx, reader) = read_batches(inputs);
    let mut ordinal = 0u64;
    for batch in rx {
        let first = ordinal;
        ordinal += batch.len() as u64;
        let eligible: Vec<_> = batch.into_iter().enumerate().filter_map(|(i, record)| {
            if candidates.peek().is_some_and(|&(o, _)| o == first + i as u64) {
                let (_, cluster) = candidates.next().expect("matched eligible ordinal");
                Some((cluster, record))
            } else {
                None
            }
        }).collect();
        let ranked: Vec<_> = eligible.into_par_iter()
            .map(|(cluster, record)| (cluster, RankedRecord::new(record))).collect();
        for (cluster, record) in ranked {
            samples[cluster].offer(record, cap);
        }
    }
    reader.join().expect("reader thread panicked")?;
    anyhow::ensure!(
        ordinal == expected_reads && candidates.next().is_none(),
        "protein seed input record count changed between depth and sampling passes"
    );
    Ok(samples)
}

fn scan_records(
    mine: Vec<(usize, Rec)>,
    panel: &Panel,
    p: &ProteinSeedParams,
) -> Vec<Scanned> {
    mine.into_par_iter()
        .map_init(
            || vec![0u32; panel.gene_count()],
            |hits, (cluster, r)| {
                let stretches = panel::gene_stretches(&r.seq, panel, &p.panel, hits);
                let reversed: Vec<u8> = r.seq.iter().rev().copied().collect();
                let control = panel::gene_stretches(&reversed, panel, &p.panel, hits)
                    .into_iter()
                    .map(|x| x.0)
                    .collect();
                let read = (!stretches.is_empty()).then(|| (r.id, r.seq));
                Scanned { cluster, stretches, control, read }
            },
        )
        .collect()
}

/// The seed of a read: the span of its stretches of `organelle`'s genes plus `flank` bases each
/// side, None without such stretches.
fn crop(
    len: usize,
    stretches: &[(u16, usize, usize)],
    organelle: &str,
    panel: &Panel,
    flank: usize,
) -> Option<(usize, usize)> {
    let mine = stretches
        .iter()
        .filter(|&&(g, _, _)| panel.gene_organelle(g) == organelle);
    let (lo, hi) = mine.fold((usize::MAX, 0), |(lo, hi), &(_, a, b)| (lo.min(a), hi.max(b)));
    (lo < hi).then(|| (lo.saturating_sub(flank), hi.saturating_add(flank).min(len)))
}

/// Fewest bases a depth cluster must stand for (its reads' bases over its depth) to seed: a deep
/// nuclear repeat with organelle-derived genes stands for a few hundred bases at most (Orcinus
/// orca, the PMAT2 benchmark's 1 Gb: a 101,070x cluster of 356 reads, 3.6 Mb, about 36 bp, with
/// atp8/nad3/nad4 hits, where the whole read set held 19 mitochondrial reads); the smallest
/// mitochondrial genomes are about 6 kb.
pub const MIN_CLUSTER_SPAN: f64 = 4000.0;

/// Each gene's stretches in excess of the reversed control's: the forward count less the control's
/// where the forward count is at least twice the control's, else none. The reversed reads (not
/// complemented) keep the cluster's composition and low-complexity runs but not real codon order,
/// so their stretches per gene are what chance alone assigns that gene in this cluster; a gene is
/// present only where the reads hold it beyond that level. Chance hits gather on the short,
/// divergent, hydrophobic animal genes the metazoa panel holds most proteins of (atp8 197, nad6
/// 102, nad4l 95, nad2 52, nad3 32 of 551), whose larger k-mer space low-complexity peptides hit
/// more often. Acipenser ruthenus (PMAT2 benchmark, first 1.9 Gb), the 332x cluster with
/// forward/control nad6 52/97, nad4l 17/4, nad2 6/0, atp8 3/3, nad4 3/12: 5 genes forwards, 2 in
/// excess (none of its recruited reads mitochondrial); Coccinella septempunctata 256x: 13 genes,
/// all in excess (12 at 165-402 against at most 2, atp8 15/3); Bugula neritina 91x: 12 genes, 11
/// in excess (nad6 54/39 is not).
fn excess_over_control(forward: &[u64], control: &[u64]) -> Vec<u64> {
    forward
        .iter()
        .zip(control)
        .map(|(&f, &c)| if f >= 2 * c { f - c } else { 0 })
        .collect()
}

/// Share of a class's panel genes from which a cluster holding them is that organelle at a diluted
/// density (`class_seeds`).
pub const NEAR_COMPLETE_GENES: f64 = 0.75;
/// Lowest stretches per read of such a near-complete class, as a share of `min_density`.
pub const DILUTED_DENSITY: f64 = 0.25;

/// Whether a class seeds from a depth cluster: its (genes, stretches per read) count
/// (`PanelParams::min_genes`, `min_density`), the cluster stands for at least `MIN_CLUSTER_SPAN`,
/// and the same reads reversed (not complemented) do not count for the class too. Reversal keeps a
/// read's composition and its low-complexity runs but destroys the order of real codons, so a
/// protein-coding organelle gives genes only forwards; a class that counts both ways is chance
/// hits of hydrophobic, low-complexity peptides on repeats, which match the short, divergent
/// animal genes the panel holds most of (atp8, nad6, nad4l). PMAT2 benchmark, 8bb78d1: the three
/// seeded clusters whose control counted were Acipenser ruthenus 140x and 70x (7 and 6 genes, mostly
/// nad6/nad4l/atp8; controls 5 and 9 genes; 646 recruited reads, none mitochondrial, the
/// mitochondrion about 5x) and Canis lupus 49x (its mitochondrion the 332x cluster); the controls
/// of all 76 other seeded clusters (69 samples) counted no class.
///
/// A class also counts below `min_density` (down to `DILUTED_DENSITY` of it) when the cluster holds
/// nearly its whole panel gene set (`NEAR_COMPLETE_GENES` of `panel_genes`) at at least twice the
/// other class's density (`other_density`): a large mitochondrion sharing its depth with other
/// reads spreads its genes thin, but no repeat holds most of an organelle's genes. Carex
/// laevigata (DToL): the 664x cluster, 2.9 Mb, 34 of 42 mitochondrial genes at 0.195 against
/// plastid insertions' 0.063, reversed control none, the only mitochondrial cluster and so no
/// protein seeds without this (the whole-read scan's 1,142 reads at about 15x, 0.02 of the Oatk
/// molecule). Plastid genes in mitochondrial clusters (insertions) reach 23 of 70.
fn class_seeds(
    forward: (&ClassReport, f64),
    reversed: (&ClassReport, f64),
    span: f64,
    panel_genes: usize,
    other_density: f64,
    p: &PanelParams,
) -> bool {
    let counts = |(r, d): (&ClassReport, f64)| r.genes >= p.min_genes && d >= p.min_density;
    let (r, d) = forward;
    let diluted = r.genes >= p.min_genes
        && r.genes as f64 >= NEAR_COMPLETE_GENES * panel_genes as f64
        && d >= DILUTED_DENSITY * p.min_density
        && d >= 2.0 * other_density;
    (counts(forward) || diluted) && !counts(reversed) && span >= MIN_CLUSTER_SPAN
}

/// Largest span (bases over depth) a depth cluster may stand for to seed the mitochondrion by its
/// genes' spread (`spread_mitochondrion_seeds`): about twice the largest mitochondrial genomes
/// known (Cathaya argyrophylla 19.0 Mb in 9 chromosomes, Musa hybrid 18.2 Mb), so that a cluster
/// of nuclear reads, hundreds of megabases, never seeds by it whatever genes its NUMTs hold.
pub const MAX_SPREAD_SPAN: f64 = 40.0e6;
/// Share of the stretches per read its genes would give once each over the cluster's span that a
/// spread mitochondrion must reach (`spread_mitochondrion_seeds`).
pub const SPREAD_SHARE: f64 = 0.5;

/// Whether the mitochondrion seeds from a cluster whose genes are spread thin over a large genome:
/// at least `min_genes` genes (in excess of the reversed control), the reversed control not
/// counting, the cluster at most `MAX_SPREAD_SPAN`, and its stretches per read `d` at least
/// `SPREAD_SHARE` of what its genes give where each lies once in the cluster's span: a read of
/// length `read_len` holds a given gene with probability about read_len / span, so g genes give
/// g * read_len / span stretches per read (more where a long read holds a gene's stretches in
/// several frames or exons). The mitochondrion's genes stay about forty while its size runs from
/// 200 kb to 19 Mb, so `class_seeds`' fixed densities (0.3 per read, or a quarter of it for a
/// near-complete set) stop at about 3 Mb: Silene noctiflora (DToL, 10 Gb), the 35x cluster of
/// 5.8 Mb with 22 genes at 0.066 per read (0.035 expected, 1.9 times); Larix sibirica, 83x,
/// 13.2 Mb, 26 genes at 0.052 (0.027 expected, 1.9 times); neither seeded, both mitochondria
/// came out under 1% (the reference's 20 and 9 chromosomes covered by reads at 26-43x). A
/// repeat holding a few genes many times over is far below: the Larix 42,495x cluster seeded the
/// mitochondrion by `class_seeds` with 5 genes at 0.56 per read over 9.3 kb, where once each they
/// give 8.0 (0.07 of it); its reads are none of the mitochondrion (59 kb assembled, nothing of the
/// reference). Mitochondria the fixed densities seed stand at 1.4 (Musa hybrid 197x, 37 genes,
/// 1.1 Mb) to 7.8 (Amborella trichopoda, 41 genes, 3.4 Mb). The plastid, at most 1.4 Mb and
/// dense in genes, is not judged so: its genes in a mitochondrial cluster's insertions would
/// count. Nor are the animal and fungal panels (`landplant` false): their mitochondria are tens
/// of kilobases, and a cluster of a megabase holding their genes is nuclear (NUMTs). Saved
/// reports of 662 runs: only animal clusters would newly seed without that, Meta bourneti 49x
/// (315 kb, 11 genes), Acanthosoma haemorrhoidale 197x (1.1 Mb, 12), Pheosia 25x (989 kb, 11),
/// Athalia rosae 21x (2.5 Mb, 12), against mitochondria of 15-17 kb; of 530 land-plant runs none
/// but Carex laevigata 664x, which the diluted density already seeds.
fn spread_mitochondrion_seeds(
    forward: (&ClassReport, f64),
    reversed: (&ClassReport, f64),
    span: f64,
    read_len: f64,
    landplant: bool,
    p: &PanelParams,
) -> bool {
    let spread = |(r, d): (&ClassReport, f64)| {
        r.genes >= p.min_genes
            && span > 0.0
            && d >= SPREAD_SHARE * r.genes as f64 * read_len / span
    };
    let counts = |(r, d): (&ClassReport, f64)| r.genes >= p.min_genes && d >= p.min_density;
    landplant
        && (MIN_CLUSTER_SPAN..=MAX_SPREAD_SPAN).contains(&span)
        && spread(forward)
        && !counts(reversed)
        && !spread(reversed)
}

/// Most times a mitochondrion's own repeats stand deeper than its single-copy sequence, as
/// `recruit::HIGH_COPY_FOLD` takes it: a mitochondrial cluster deeper than that against a cluster
/// whose genes' spread seeds the mitochondrion is a repeat (`repeat_of_spread_mitochondrion`).
pub const MITOCHONDRION_REPEAT_FOLD: f64 = 10.0;

/// The depth of the mitochondrion a cluster at `depth` is a repeat of, where its genes do not
/// spread as a genome's (`spread` false) and it is over `MITOCHONDRION_REPEAT_FOLD` times as deep
/// as the shallowest cluster whose do (`spread_depths`). The Larix sibirica 42,495x cluster seeded
/// the mitochondrion by `class_seeds` (5 genes at 0.56 per read over 9.3 kb, 0.07 of their
/// once-each density) beside the 83x one its 26 genes' spread seeds; its seeds recruited 26,474
/// reads of it, the target's read depth came out at 35,228x ("standing for 24 kb") and the output
/// kept 354 of 51,648 recruited reads (fraction 0.007), 60 kb assembled of an 11.7 Mb genome. A
/// mitochondrion's own repeats stand within the fold: Juncus bufonius 1,878x beside 939x (7 genes,
/// 0.29), Rubus caesius 1,448x beside 470x (14 genes, 0.22) stay seeds. Of the saved reports of
/// land-plant runs, only Larix's call goes.
fn repeat_of_spread_mitochondrion(depth: f64, spread: bool, spread_depths: &[f64]) -> Option<f64> {
    let anchor = spread_depths.iter().copied().min_by(f64::total_cmp)?;
    (!spread && depth > MITOCHONDRION_REPEAT_FOLD * anchor).then_some(anchor)
}

/// Pure seed calls that can veto the corresponding class in a mixed cluster.
fn pure_seed_evidence<'a>(
    clusters: impl Iterator<Item = (&'a [&'static str], usize, Option<f64>)>,
) -> (Vec<&'static str>, Option<usize>) {
    let mut alone = Vec::new();
    let mut strongest_mt: Option<usize> = None;
    for (calls, mt_genes, repeat_anchor) in clusters {
        let &[organelle] = calls else { continue };
        if organelle == "mitochondrion" {
            if repeat_anchor.is_some() {
                continue;
            }
            strongest_mt = Some(strongest_mt.map_or(mt_genes, |n| n.max(mt_genes)));
        }
        alone.push(organelle);
    }
    (alone, strongest_mt)
}

/// Drops from a cluster's `calls`, where both classes count in it, each class some other cluster
/// seeds alone (`alone`), except the mitochondrial call in a reciprocal veto if the mixed
/// cluster has strictly more mitochondrial gene families than every pure mitochondrial seed
/// cluster. Returns the dropped classes. A cluster at the mitochondrion's depth holds plastid
/// genes in its plastid insertions (MTPTs); where the plastid has a cluster of its own, those are
/// insertions, and a seed cropped around them (`crop`, the genes and `flank` bases each side) is
/// mitochondrial sequence the plastid's bait then holds: the reads of the mitochondrion around the
/// insertion fit the plastid better and are lost to it. Convolvulus arvensis (DToL): its 470x
/// cluster seeded both, beside plastid clusters at 10,624x and 5,312x; 274 of the 337 reads
/// entering the mitochondrion's 6.6 kb gap around a 664 bp insertion from one side went to the
/// plastid, 29 to both. Bellardia viscosa likewise (558x, plastid at 16,384x; a 7.9 kb gap).
fn insertion_calls(
    calls: &mut Vec<&'static str>,
    alone: &[&'static str],
    mt_genes: usize,
    strongest_pure_mt: Option<usize>,
) -> Vec<&'static str> {
    if calls.len() < 2 {
        return Vec::new();
    }
    let keep_mt = alone.contains(&"plastid") && strongest_pure_mt.is_some_and(|n| mt_genes > n);
    let drop_call = |o: &&str| alone.contains(o) && !(*o == "mitochondrion" && keep_mt);
    let dropped = calls.iter().copied().filter(drop_call).collect();
    calls.retain(|o| !drop_call(o));
    dropped
}

fn panel_gene_sets(panel: &Panel) -> Vec<PanelGeneSet> {
    ORGANELLES
        .iter()
        .map(|&organelle| {
            let mut families: Vec<_> = (0..panel.gene_count())
                .map(|gene| gene as u16)
                .filter(|&gene| panel.gene_organelle(gene) == organelle)
                .map(|gene| panel.gene_name(gene).to_owned())
                .collect();
            families.sort_unstable();
            PanelGeneSet {
                organelle,
                family_count: families.len(),
                families,
            }
        })
        .collect()
}

struct GeneTally {
    stretches: Vec<u64>,
    records: Vec<u64>,
    last_record: Vec<Option<usize>>,
}

impl GeneTally {
    fn new(genes: usize) -> Self {
        Self {
            stretches: vec![0; genes],
            records: vec![0; genes],
            last_record: vec![None; genes],
        }
    }

    fn add(
        &mut self,
        panel: &Panel,
        record: usize,
        class: Option<&str>,
        genes: impl Iterator<Item = u16>,
        mut on_first_in_record: impl FnMut(usize),
    ) {
        for gene in genes {
            if Some(panel.gene_organelle(gene)) != class {
                continue;
            }
            let gene = usize::from(gene);
            self.stretches[gene] += 1;
            if self.last_record[gene] != Some(record) {
                self.records[gene] += 1;
                self.last_record[gene] = Some(record);
                on_first_in_record(gene);
            }
        }
    }
}

fn cluster_gene_counts(
    panel: &Panel,
    forward: &GeneTally,
    reversed: &GeneTally,
    both: &[u64],
) -> Vec<ClusterGeneCount> {
    let mut counts: Vec<_> = (0..panel.gene_count())
        .map(|i| {
            let gene = i as u16;
            ClusterGeneCount {
                organelle: panel.gene_organelle(gene),
                family: panel.gene_name(gene).to_owned(),
                forward_stretches: forward.stretches[i],
                reversed_stretches: reversed.stretches[i],
                forward_records: forward.records[i],
                reversed_records: reversed.records[i],
                both_orientation_records: both[i],
            }
        })
        .collect();
    counts.sort_unstable_by(|a, b| {
        a.organelle.cmp(b.organelle).then_with(|| a.family.cmp(&b.family))
    });
    counts
}

/// Protein seeds for the organelles in `want` (the others are not looked for in the whole-read
/// scan; depth clusters may still seed them).

/// Universal eukaryotic nuclear 18S/28S rDNA signature 21-mers (absent from plant mitochondria and
/// plastids) used to veto nuclear 45S rDNA arrays that happen to share an organelle's depth band.
const NUCLEAR_RDNA_PROBES: &[&[u8; 21]] = &[
    b"GTAACAAGGTTTCCGTAGGTG",
    b"CCTGCGGAAGGATCATTGTCG",
    b"CCTGACCTCGGATCAGGTAGG",
    b"TACCTGGTTGATCCTGCCAGT",
    b"GACTCAACACGGGGAAACTCA",
    b"AGAGGAAGTAAAAGTCGTAAC",
    b"CCGCTGAACTTAAGCATATCA",
    b"ACCCGCTGAACTTAAGCATAT",
];

fn nuclear_rdna_probe_set() -> &'static rustc_hash::FxHashSet<u64> {
    static PROBES: OnceLock<rustc_hash::FxHashSet<u64>> = OnceLock::new();
    PROBES.get_or_init(|| {
        let mut probe_set = rustc_hash::FxHashSet::default();
        for &p in NUCLEAR_RDNA_PROBES {
            for (_, km) in crate::kmer::CanonicalKmers::new(p, 21) {
                probe_set.insert(km);
            }
        }
        probe_set
    })
}

pub(crate) fn has_nuclear_rdna_signature(seq: &[u8]) -> bool {
    let probe_set = nuclear_rdna_probe_set();
    let mut hits = 0usize;
    for (_, km) in crate::kmer::CanonicalKmers::new(seq, 21) {
        if probe_set.contains(&km) {
            hits += 1;
            if hits >= 2 {
                return true;
            }
        }
    }
    false
}

fn non_low_complexity_21mer(mut km: u64) -> bool {
    // Require at least 6 distinct 3-mers among the 19 3-mers of a 21-mer (42 bits).
    let mut seen = 0u64;
    let mut prev_base = 255u8;
    let mut run = 0usize;
    for i in 0..21 {
        let b = ((km >> (2 * (20 - i))) & 3) as u8;
        if b == prev_base {
            run += 1;
            if run >= 6 {
                return false;
            }
        } else {
            prev_base = b;
            run = 1;
        }
        if i + 3 <= 21 {
            let tri = (km >> (2 * (18 - i))) & 0x3F;
            seen |= 1u64 << tri;
        }
    }
    let _ = &mut km;
    seen.count_ones() >= 6
}

/// Build (conserved_mt_only_21mers, plastid_21mers) from the embedded 16-mitogenome and 44-plastome
/// land-plant SeedDB (`in >= 3/16 mitos, 0/44 plastids`). Captures mitochondrial rrn26, rrn18,
/// rrn5, tRNAs, group II intron cores and conserved intergenic islands on protein-gene-less circles.
fn build_conserved_landplant_mt_kmers() -> (rustc_hash::FxHashSet<u64>, rustc_hash::FxHashSet<u64>) {
    let parse_records = |bytes: &[u8]| -> Vec<Vec<u8>> {
        let mut out = Vec::new();
        let mut cur = Vec::new();
        for line in bytes.split(|&b| b == b'\n') {
            if line.starts_with(b">") {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                }
            } else {
                cur.extend(line.iter().copied().filter(|b| !b.is_ascii_whitespace()));
            }
        }
        if !cur.is_empty() {
            out.push(cur);
        }
        out
    };
    let mut pt_set = rustc_hash::FxHashSet::default();
    if let Some((_, pt_bytes)) = crate::seeddb::Lineage::Landplants.fasta("plastid") {
        for rec in parse_records(pt_bytes) {
            for (_, km) in crate::kmer::CanonicalKmers::new(&rec, 21) {
                pt_set.insert(km);
            }
        }
    }
    let mut counts: FxHashMap<u64, u8> = FxHashMap::default();
    if let Some((_, mt_bytes)) = crate::seeddb::Lineage::Landplants.fasta("mitochondrion") {
        for rec in parse_records(mt_bytes) {
            let mut per_rec = rustc_hash::FxHashSet::default();
            for (_, km) in crate::kmer::CanonicalKmers::new(&rec, 21) {
                if !pt_set.contains(&km) && non_low_complexity_21mer(km) {
                    per_rec.insert(km);
                }
            }
            for km in per_rec {
                let e = counts.entry(km).or_insert(0);
                *e = e.saturating_add(1);
            }
        }
    }
    let conserved: rustc_hash::FxHashSet<u64> = counts
        .into_iter()
        .filter_map(|(km, c)| (c >= 3).then_some(km))
        .collect();
    (conserved, pt_set)
}

const P2_BIN_WIDTH: f64 = 0.25;
const P2_PER_BIN_CAP: usize = 500;
const P2_MIN_CONSERVED_HITS: usize = 10;
const P2_MIN_HIT_SPAN: usize = 80;
const MAX_RNA_SEED_READS: usize = 2500;

fn deterministic_rank(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[derive(Clone, Eq, PartialEq)]
struct ConservedMtCandidate {
    rank: u64,
    ordinal: u64,
    median_bits: u64,
    short_id: Vec<u8>,
    lo_pos: usize,
    hi_pos: usize,
    seq: Vec<u8>,
}

impl Ord for ConservedMtCandidate {
    fn cmp(&self, other: &Self) -> Ordering {
        self.rank
            .cmp(&other.rank)
            .then_with(|| self.ordinal.cmp(&other.ordinal))
    }
}

impl PartialOrd for ConservedMtCandidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Quarter-log2 depth-binned reservoir (`<= P2_PER_BIN_CAP` crops per bin) populated in Pass 3 so
/// Pillar 2 needs zero extra full-input decompression passes.
#[derive(Default)]
struct ConservedMtReservoir {
    bins: BTreeMap<i64, BinaryHeap<ConservedMtCandidate>>,
}

impl ConservedMtReservoir {
    fn offer(&mut self, median: f64, cand: ConservedMtCandidate) {
        if !(median > 0.0 && median.is_finite()) {
            return;
        }
        let bin = (median.log2() / P2_BIN_WIDTH).floor() as i64;
        let heap = self.bins.entry(bin).or_default();
        if heap.len() < P2_PER_BIN_CAP {
            heap.push(cand);
        } else if heap.peek().is_some_and(|top| cand < *top) {
            heap.pop();
            heap.push(cand);
        }
    }

    fn drain_band(&mut self, lo_d: f64, hi_d: f64) -> Vec<ConservedMtCandidate> {
        let mut out = Vec::new();
        for heap in self.bins.values_mut() {
            for cand in heap.drain() {
                let d = f64::from_bits(cand.median_bits);
                if (lo_d..=hi_d).contains(&d) {
                    out.push(cand);
                }
            }
        }
        out.sort_unstable_by(|a, b| a.rank.cmp(&b.rank).then_with(|| a.ordinal.cmp(&b.ordinal)));
        out
    }
}

/// Build the sample-specific plastid 21-mer set from the flushed `protein_seeds.plastid.fasta`
/// to prevent plastid bleed-through into Pillar 1/2 mitochondrial crops.
fn build_sample_pt_set(pt_path: &Path) -> Result<rustc_hash::FxHashSet<u64>> {
    let mut set = rustc_hash::FxHashSet::default();
    if !pt_path.exists() || std::fs::metadata(pt_path)?.len() == 0 {
        return Ok(set);
    }
    let mut reader = needletail::parse_fastx_file(pt_path)?;
    while let Some(rec) = reader.next() {
        let rec = rec?;
        for (_, km) in crate::kmer::CanonicalKmers::new(&rec.seq(), 21) {
            set.insert(km);
        }
    }
    Ok(set)
}

/// Count `(total_21mers, distinct_21mers, seeddb_pt_hits, sample_pt_hits)` on `seq`.
fn count_kmer_sets(
    seq: &[u8],
    pt_set: &rustc_hash::FxHashSet<u64>,
    sample_pt_set: &rustc_hash::FxHashSet<u64>,
) -> (usize, usize, usize, usize) {
    let mut total = 0usize;
    let mut distinct = rustc_hash::FxHashSet::default();
    let mut pt_hits = 0usize;
    let mut sample_pt_hits = 0usize;
    for (_, km) in crate::kmer::CanonicalKmers::new(seq, 21) {
        total += 1;
        distinct.insert(km);
        if pt_set.contains(&km) {
            pt_hits += 1;
        }
        if sample_pt_set.contains(&km) {
            sample_pt_hits += 1;
        }
    }
    (total, distinct.len(), pt_hits, sample_pt_hits)
}

/// Clamp mitochondrial crop flanks `[a, b]` around core `[lo, hi]` before hitting any `pt_set`
/// or `sample_pt_set` 21-mer outside the core anchor.
fn clamp_mt_flanks_away_from_plastid(
    seq: &[u8],
    lo: usize,
    hi: usize,
    a: usize,
    b: usize,
    pt_set: &rustc_hash::FxHashSet<u64>,
    sample_pt_set: &rustc_hash::FxHashSet<u64>,
) -> (usize, usize) {
    if pt_set.is_empty() && sample_pt_set.is_empty() {
        return (a, b);
    }
    let mut left_bound = 0usize;
    let mut right_bound = seq.len();
    for (pos, km) in crate::kmer::CanonicalKmers::new(seq, 21) {
        if sample_pt_set.contains(&km) || pt_set.contains(&km) {
            let end = pos + 21;
            if end <= lo {
                left_bound = left_bound.max(end);
            } else if pos < lo {
                left_bound = lo;
            }
            if pos >= hi {
                right_bound = right_bound.min(pos);
            } else if end > hi {
                right_bound = hi;
            }
        }
    }
    (a.max(left_bound).min(lo), b.min(right_bound).max(hi))
}

/// Compute mitochondrial seed crop bounds `[a, b]` around `[lo, hi]`.
/// Keeps `base_flank` (clamped before plastid k-mers) when plastid genes/k-mers, nuclear rDNA, or
/// tandem structure are present; widens clean non-plastid HiFi reads to `>= 85%` of `seq.len()` so
/// single-gene Revio reads clear `min_cover = 0.80` on Pass 1.
fn crop_mt_seed_read(
    seq: &[u8],
    lo: usize,
    hi: usize,
    base_flank: usize,
    pt_genes: usize,
    pt_set: &rustc_hash::FxHashSet<u64>,
    sample_pt_set: &rustc_hash::FxHashSet<u64>,
    allow_widen: bool,
) -> (usize, usize) {
    let len = seq.len();
    let mut a = lo.saturating_sub(base_flank);
    let mut b = hi.saturating_add(base_flank).min(len);
    (a, b) = clamp_mt_flanks_away_from_plastid(seq, lo, hi, a, b, pt_set, sample_pt_set);
    if !allow_widen || pt_genes > 0 || len == 0 {
        return (a, b);
    }
    let (total_km, distinct_km, pt_hits, sample_pt_hits) =
        count_kmer_sets(seq, pt_set, sample_pt_set);
    if pt_hits == 0
        && sample_pt_hits == 0
        && total_km > 0
        && (distinct_km as f64 / total_km as f64) >= 0.80
        && !has_nuclear_rdna_signature(seq)
    {
        let target_len = ((0.85 * len as f64).ceil() as usize).min(len);
        if b.saturating_sub(a) < target_len {
            let extra = target_len - (b - a);
            let left_room = a;
            let right_room = len - b;
            let take_left = (extra / 2).min(left_room);
            let take_right = (extra - take_left).min(right_room);
            let take_left = take_left + (extra - take_left - take_right).min(left_room - take_left);
            a -= take_left;
            b += take_right;
        }
    }
    (a, b)
}

/// Evaluate one read during Pass 3 for Pillar 2 conserved mitochondrial non-plastid 21-mer islands.
fn collect_conserved_mt_candidate(
    ordinal: u64,
    median: f64,
    rec: &Rec,
    conserved_mt: &rustc_hash::FxHashSet<u64>,
    pt_set: &rustc_hash::FxHashSet<u64>,
) -> Option<ConservedMtCandidate> {
    let mut total_km = 0usize;
    let mut pt_hits = 0usize;
    let mut mt_distinct = rustc_hash::FxHashSet::default();
    let mut all_distinct = rustc_hash::FxHashSet::default();
    let (mut lo_pos, mut hi_pos) = (usize::MAX, 0usize);
    for (pos, km) in crate::kmer::CanonicalKmers::new(&rec.seq, 21) {
        total_km += 1;
        all_distinct.insert(km);
        if pt_set.contains(&km) {
            pt_hits += 1;
        } else if conserved_mt.contains(&km) {
            mt_distinct.insert(km);
            lo_pos = lo_pos.min(pos);
            hi_pos = hi_pos.max(pos + 21);
        }
    }
    if total_km < 100
        || (all_distinct.len() as f64 / total_km as f64) < 0.80
        || (pt_hits as f64 / total_km as f64) >= 0.05
        || mt_distinct.len() < P2_MIN_CONSERVED_HITS
        || hi_pos <= lo_pos
        || (hi_pos - lo_pos) < P2_MIN_HIT_SPAN
        || has_nuclear_rdna_signature(&rec.seq)
    {
        return None;
    }
    let short_id = rec
        .id
        .split(|&b| b == b' ' || b == b'\t')
        .next()
        .unwrap_or(&rec.id)
        .to_vec();
    Some(ConservedMtCandidate {
        rank: deterministic_rank(ordinal),
        ordinal,
        median_bits: median.to_bits(),
        short_id,
        lo_pos,
        hi_pos,
        seq: rec.seq.clone(),
    })
}

/// Window size (bp) for detecting terminal singleton ligation-chimera tails on self-discovered
/// mitochondrial seed crops.
const CHIMERA_WIN_BP: usize = 250;
/// Minimum contiguous unsupported (`count <= 1`) terminal windows required before trimming
/// (`2 * 250 = 500 bp`, matching `numt_min_block = 500` and well above HiFi error clusters).
const CHIMERA_MIN_TAIL_WINS: usize = 2;
/// Minimum distinct-crop support in the adjacent interior (`500 bp` lookahead) required to
/// treat a terminal `count <= 1` run as a ligation-chimera cliff rather than a low-depth or
/// gradually tapering flank.
const CHIMERA_CLIFF_MIN_SUPPORT: u16 = 10;
/// Number of adjacent interior windows inspected for cliff support.
const CHIMERA_INTERIOR_LOOKAHEAD: usize = 2;
/// Minimum sampled 21-mers in a window to compute its support median (avoids empty/N-run bins).
const CHIMERA_MIN_WIN_KMERS: usize = 3;
/// Deterministic 1-in-4 canonical 21-mer sampling mask (`deterministic_rank(km) & 3 == 0`).
const CHIMERA_SAMPLE_MASK: u64 = 3;

struct MtSeedCrop {
    short_id: Vec<u8>,
    tag: String,
    orig_start: usize,
    core_lo: usize,
    core_hi: usize,
    seq: Vec<u8>,
}

/// Write mitochondrial seed crops in FASTA format and return the total bases written.
fn write_mt_seed_crops(w: &mut impl Write, crops: &[MtSeedCrop]) -> Result<u64> {
    let mut bases = 0u64;
    for crop in crops {
        let orig_end = crop.orig_start + crop.seq.len();
        w.write_all(b">")?;
        w.write_all(&crop.short_id)?;
        writeln!(w, " {} span={}-{}", crop.tag, crop.orig_start, orig_end)?;
        w.write_all(&crop.seq)?;
        w.write_all(b"\n")?;
        bases += crop.seq.len() as u64;
    }
    Ok(bases)
}

/// Trim singleton ligation-chimera tails from self-discovered mitochondrial seed crops.
///
/// Widening raw HiFi mitochondrial reads (`crop_mt_seed_read`) can include a `>= 500 bp`
/// terminal nuclear ligation chimera whose 21-mers occur in only one seed crop (`count <= 1`)
/// immediately adjacent to well-supported mitochondrial sequence (`>= CHIMERA_CLIFF_MIN_SUPPORT`
/// distinct seed crops). Trimming at that cliff removes singleton chimeras without disturbing
/// low-depth loci or multi-read tapered flanks.
fn trim_chimeric_mt_seed_tails(crops: &mut [MtSeedCrop]) -> (usize, u64) {
    if crops.len() < CHIMERA_CLIFF_MIN_SUPPORT as usize {
        return (0, 0);
    }
    let per_crop: Vec<Vec<u64>> = crops
        .par_iter()
        .map(|crop| {
            let mut seen = rustc_hash::FxHashSet::default();
            for (_, km) in crate::kmer::CanonicalKmers::new(&crop.seq, 21) {
                if (deterministic_rank(km) & CHIMERA_SAMPLE_MASK) == 0 {
                    seen.insert(km);
                }
            }
            seen.into_iter().collect()
        })
        .collect();
    let mut counts: FxHashMap<u64, u16> = FxHashMap::default();
    for kms in per_crop {
        for km in kms {
            let e = counts.entry(km).or_insert(0);
            *e = e.saturating_add(1);
        }
    }

    let min_len = CHIMERA_WIN_BP * (CHIMERA_MIN_TAIL_WINS + 1);
    let results: Vec<(usize, u64)> = crops
        .par_iter_mut()
        .map(|crop| {
            let seq_len = crop.seq.len();
            if seq_len < min_len {
                return (0, 0);
            }
            let nwin = seq_len / CHIMERA_WIN_BP;
            let mut sampled: Vec<(usize, u16)> = Vec::new();
            let mut bins: Vec<Vec<u16>> = vec![Vec::new(); nwin];
            for (pos, km) in crate::kmer::CanonicalKmers::new(&crop.seq, 21) {
                if (deterministic_rank(km) & CHIMERA_SAMPLE_MASK) == 0 {
                    let c = counts.get(&km).copied().unwrap_or(0);
                    sampled.push((pos, c));
                    let w = (pos / CHIMERA_WIN_BP).min(nwin - 1);
                    bins[w].push(c);
                }
            }
            let wmeds: Vec<Option<u16>> = bins
                .into_iter()
                .map(|mut b| {
                    if b.len() < CHIMERA_MIN_WIN_KMERS {
                        None
                    } else {
                        b.sort_unstable();
                        Some(b[b.len() / 2])
                    }
                })
                .collect();

            let mut new_start = 0usize;
            let mut new_end = seq_len;

            let mut l = 0usize;
            while l < nwin && wmeds[l].is_some_and(|m| m <= 1) {
                l += 1;
            }
            if l >= CHIMERA_MIN_TAIL_WINS && l < nwin {
                let interior_l = wmeds[l..(l + CHIMERA_INTERIOR_LOOKAHEAD).min(nwin)]
                    .iter()
                    .flatten()
                    .copied()
                    .max()
                    .unwrap_or(0);
                if interior_l >= CHIMERA_CLIFF_MIN_SUPPORT {
                    let lo_scan = (l - 1) * CHIMERA_WIN_BP;
                    let hi_scan = ((l + 1) * CHIMERA_WIN_BP).min(seq_len);
                    let candidate_start = (0..sampled.len())
                        .find(|&i| {
                            let (pos, c) = sampled[i];
                            pos >= lo_scan
                                && pos < hi_scan
                                && c >= 2
                                && sampled.get(i + 1).map_or(true, |n| n.1 >= 2)
                        })
                        .map_or(l * CHIMERA_WIN_BP, |i| sampled[i].0);
                    new_start = candidate_start.min(crop.core_lo);
                }
            }

            let mut r = nwin;
            while r > l && wmeds[r - 1].is_some_and(|m| m <= 1) {
                r -= 1;
            }
            if (nwin - r) >= CHIMERA_MIN_TAIL_WINS && r > 0 {
                let interior_r = wmeds[r.saturating_sub(CHIMERA_INTERIOR_LOOKAHEAD)..r]
                    .iter()
                    .flatten()
                    .copied()
                    .max()
                    .unwrap_or(0);
                if interior_r >= CHIMERA_CLIFF_MIN_SUPPORT {
                    let lo_scan = r.saturating_sub(1) * CHIMERA_WIN_BP;
                    let hi_scan = ((r + 1) * CHIMERA_WIN_BP).min(seq_len);
                    let candidate_end = (0..sampled.len())
                        .rev()
                        .find(|&i| {
                            let (pos, c) = sampled[i];
                            pos >= lo_scan
                                && pos < hi_scan
                                && c >= 2
                                && (i == 0 || sampled[i - 1].1 >= 2)
                        })
                        .map_or(r * CHIMERA_WIN_BP, |i| (sampled[i].0 + 21).min(seq_len));
                    new_end = candidate_end.max(crop.core_hi).min(seq_len);
                }
            }

            if new_start < new_end && (new_start > 0 || new_end < seq_len) {
                let tails = usize::from(new_start > 0) + usize::from(new_end < seq_len);
                let dropped_bases = (seq_len - (new_end - new_start)) as u64;
                crop.orig_start += new_start;
                crop.core_lo = crop.core_lo.saturating_sub(new_start);
                crop.core_hi = crop.core_hi.saturating_sub(new_start).min(new_end - new_start);
                crop.seq = crop.seq[new_start..new_end].to_vec();
                (tails, dropped_bases)
            } else {
                (0, 0)
            }
        })
        .collect();

    results
        .into_iter()
        .fold((0usize, 0u64), |(at, ab), (t, b)| (at + t, ab + b))
}

/// Collect vetted conserved mitochondrial RNA/non-coding 21-mer crops from the Pass 3 reservoir
/// inside `[0.45x, 2.5x]` of the mitochondrial anchor depth, returning `(crops, lo_d, hi_d)`.
fn collect_conserved_mt_seeds_from_reservoir(
    mut reservoir: ConservedMtReservoir,
    already_seeded_ids: &rustc_hash::FxHashSet<Vec<u8>>,
    mt_anchor_depth: f64,
    flank: usize,
    pt_set: &rustc_hash::FxHashSet<u64>,
    sample_pt_set: &rustc_hash::FxHashSet<u64>,
) -> (Vec<MtSeedCrop>, f64, f64) {
    let (lo_d, hi_d) = (0.45 * mt_anchor_depth, 2.50 * mt_anchor_depth);
    let cands = reservoir.drain_band(lo_d, hi_d);
    if cands.is_empty() {
        return (Vec::new(), lo_d, hi_d);
    }
    let vetted: Vec<MtSeedCrop> = cands
        .par_iter()
        .filter_map(|cand| {
            if already_seeded_ids.contains(&cand.short_id) {
                return None;
            }
            if !sample_pt_set.is_empty() {
                let (tot_r, _, _, s_pt_r) = count_kmer_sets(&cand.seq, pt_set, sample_pt_set);
                if tot_r > 0 && (s_pt_r as f64 / tot_r as f64) >= 0.25 {
                    return None;
                }
            }
            let (a, b) = crop_mt_seed_read(
                &cand.seq,
                cand.lo_pos,
                cand.hi_pos,
                flank,
                0,
                pt_set,
                sample_pt_set,
                true,
            );
            if b <= a || (b - a) < P2_MIN_HIT_SPAN {
                return None;
            }
            let crop_seq = &cand.seq[a..b];
            if !sample_pt_set.is_empty() || !pt_set.is_empty() {
                let (c_tot, _, c_pt, c_s_pt) = count_kmer_sets(crop_seq, pt_set, sample_pt_set);
                if c_tot == 0
                    || (c_s_pt as f64 / c_tot as f64) >= 0.02
                    || (c_pt as f64 / c_tot as f64) >= 0.05
                {
                    return None;
                }
            }
            Some(MtSeedCrop {
                short_id: cand.short_id.clone(),
                tag: "rna_conserved=true".to_string(),
                orig_start: a,
                core_lo: cand.lo_pos.saturating_sub(a),
                core_hi: cand.hi_pos.saturating_sub(a),
                seq: crop_seq.to_vec(),
            })
        })
        .collect();
    (vetted.into_iter().take(MAX_RNA_SEED_READS).collect(), lo_d, hi_d)
}

/// Pillar 2 of 3-in-1 seeding: emit vetted conserved mitochondrial RNA/non-coding 21-mer crops from
/// the Pass 3 reservoir inside `[0.45x, 2.5x]` of the mitochondrial anchor depth, vetoing any crop
/// overlapping `sample_pt_set` (`>= 2%`) and stopping flanks before plastid k-mers.
fn emit_conserved_mt_seeds_from_reservoir(
    reservoir: ConservedMtReservoir,
    already_seeded_ids: &rustc_hash::FxHashSet<Vec<u8>>,
    mt_anchor_depth: f64,
    flank: usize,
    pt_set: &rustc_hash::FxHashSet<u64>,
    sample_pt_set: &rustc_hash::FxHashSet<u64>,
    mt_seed_path: &Path,
) -> Result<(usize, u64)> {
    let (out_crops, lo_d, hi_d) = collect_conserved_mt_seeds_from_reservoir(
        reservoir,
        already_seeded_ids,
        mt_anchor_depth,
        flank,
        pt_set,
        sample_pt_set,
    );
    if out_crops.is_empty() {
        return Ok((0, 0));
    }
    let file = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(mt_seed_path)?;
    let mut w = std::io::BufWriter::new(file);
    let added_bases = write_mt_seed_crops(&mut w, &out_crops)?;
    w.flush()?;
    eprintln!(
        "[ovasm] protein seeds (tri-seed): supplemented {} conserved mitochondrial RNA/non-coding seed crops ({} bp) in [{:.0}x, {:.0}x]",
        out_crops.len(), added_bases, lo_d, hi_d
    );
    Ok((out_crops.len(), added_bases))
}

pub fn run(
    inputs: &[PathBuf],
    panel: &Panel,
    p: &ProteinSeedParams,
    want: &[&'static str],
    out_dir: &Path,
    mode: SeedMode,
) -> Result<ProteinSeedReport> {
    run_with_gate(inputs, panel, p, want, out_dir, mode).map(|(r, _)| r)
}

/// Run protein-seed discovery and also return the built `DepthGate` so downstream stages can
/// clone it in O(1) without re-scanning the input FASTQ.
pub fn run_with_gate(
    inputs: &[PathBuf],
    panel: &Panel,
    p: &ProteinSeedParams,
    want: &[&'static str],
    out_dir: &Path,
    mode: SeedMode,
) -> Result<(ProteinSeedReport, DepthGate)> {
    run_with_gate_and_replay(inputs, panel, p, want, out_dir, mode, None, None, None)
}

/// Run protein-seed discovery reading from an already-built `Replay` + `GateSketch` when
/// supplied to avoid redundant `.fastq.gz` decompression passes, recording stage timings.
#[allow(clippy::too_many_arguments)]
pub fn run_with_gate_and_replay(
    inputs: &[PathBuf],
    panel: &Panel,
    p: &ProteinSeedParams,
    want: &[&'static str],
    out_dir: &Path,
    mode: SeedMode,
    replay: Option<&crate::replay::Replay>,
    prebuilt_sketch: Option<crate::seedfree::GateSketch>,
    pre_stage: Option<crate::metrics::StageRecord>,
) -> Result<(ProteinSeedReport, DepthGate)> {
    let t0 = Instant::now();
    let overall_guard = crate::metrics::StageGuard::start("protein_seeds");
    let mut stages: Vec<crate::metrics::StageRecord> = Vec::new();
    if let Some(st) = pre_stage {
        stages.push(st);
    }
    let audit_gene_sets = mode != SeedMode::Legacy;
    let paired_candidates = mode == SeedMode::PairedCandidates;
    anyhow::ensure!(!paired_candidates || p.panel.min_genes > 0,
        "paired candidates require a positive --min-genes");
    let file_prefix = if paired_candidates { "protein_candidates" } else { "protein_seeds" };
    if paired_candidates {
        if let Some(parent) = out_dir.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent)?;
        }
        std::fs::create_dir(out_dir)?;
    } else {
        std::fs::create_dir_all(out_dir)?;
    }
    // passes 1-2: the depth sketch and the nuclear peak (from shared cache/sketch when supplied)
    let gate_guard = crate::metrics::StageGuard::start("depth_gate");
    let mut gate = match (replay, prebuilt_sketch) {
        (Some(cache), Some(s)) => {
            DepthGate::long_reads_from_sketch(s, || cache.sequences(), "shared cache and sketch")?
        }
        (Some(cache), None) => DepthGate::long_reads_from(|| cache.sequences(), "shared cache")?,
        (None, Some(s)) => DepthGate::long_reads_from_sketch(s, || read_batches(inputs), "inputs and sketch")?,
        (None, None) => DepthGate::long_reads(inputs)?,
    };
    match (p.nuclear_depth, p.genome_size) {
        (Some(d), _) => gate.set_nuclear_depth(d, "given"),
        (None, Some(g)) => {
            let d = ((gate.report.sketch_bases as f64 / g as f64).round() as u32).max(1);
            gate.set_nuclear_depth(d, "genome size")
        }
        (None, None) => {
            // Diploid-hybrid / repeat-rich libraries (e.g. Musa hybrid: read-median peak 46x at
            // 2 copies vs k-mer peak 23x at 1 copy, mitochondrial chromosomes at 69-150x): align
            // with `recruit::extension_nuclear` so 3x-nuclear mitochondrial chromosomes enter
            // `liked` instead of being masked behind a single deeper subcircle.
            let (reads_pk, kmers_pk) = (gate.nuclear_peak_depth, gate.report.kmer_peak_depth);
            let ratio = f64::from(reads_pk) / f64::from(kmers_pk.max(1));
            if gate.report.nuclear_source == "reads" && kmers_pk >= 10 && (1.7..=2.5).contains(&ratio) {
                gate.set_nuclear_depth(kmers_pk, "kmer_peak_two_copy");
            }
        }
    }
    if let Some(f) = p.depth_fold {
        gate.set_depth_fold(f);
    }
    stages.push(gate_guard.finish());
    // pass 3: organelle-like reads, their median depths, and (for land plants) Pillar 2 conserved
    // mitochondrial RNA/non-coding 21-mer reservoir in a single pass over the cache or inputs.
    let pass3_guard = crate::metrics::StageGuard::start("pass3_organelle_like");
    let collect_p2 = panel.organelle_gene_count("plastid") > 0
        && !paired_candidates
        && want.contains(&"mitochondrion");
    let (conserved_mt, pt_set) = if collect_p2 {
        build_conserved_landplant_mt_kmers()
    } else {
        (rustc_hash::FxHashSet::default(), rustc_hash::FxHashSet::default())
    };
    let (rx, reader) = match replay {
        Some(cache) => cache.sequences(),
        None => read_batches(inputs),
    };
    let mut liked: Vec<(u64, f64, u64)> = Vec::new();
    let mut p2_reservoir = ConservedMtReservoir::default();
    let mut reads = 0u64;
    for batch in rx {
        let first = reads;
        reads += batch.len() as u64;
        let found: Vec<((u64, f64, u64), Option<ConservedMtCandidate>)> = batch
            .par_iter()
            .enumerate()
            .filter_map(|(i, r)| {
                let d = gate.profile(&r.seq)?;
                if !d.organelle_like {
                    return None;
                }
                let ord = first + i as u64;
                let p2 = if collect_p2 && !conserved_mt.is_empty() {
                    collect_conserved_mt_candidate(ord, d.median, r, &conserved_mt, &pt_set)
                } else {
                    None
                };
                Some(((ord, d.median, r.seq.len() as u64), p2))
            })
            .collect();
        for (item, p2) in found {
            if let Some(cand) = p2 {
                p2_reservoir.offer(item.1, cand);
            }
            liked.push(item);
        }
    }
    reader.join().expect("reader thread panicked")?;
    drop(conserved_mt);
    let medians: Vec<f64> = liked.iter().map(|x| x.1).collect();
    let mut peaks = depth_peaks(&medians, p.min_cluster_reads);
    peaks.sort_by(|a, b| b.total_cmp(a)); // deepest first (usually the plastid)
    let candidates: Vec<(u64, usize)> = if peaks.is_empty() {
        Vec::new()
    } else {
        liked
            .iter()
            .map(|&(o, m, _)| (o, nearest(&peaks, m)))
            .collect()
    };
    let mut cluster_reads = vec![0u64; peaks.len()];
    let mut cluster_bases = vec![0u64; peaks.len()];
    for (&(_, c), &(_, _, len)) in candidates.iter().zip(&liked) {
        cluster_reads[c] += 1;
        cluster_bases[c] += len;
    }
    stages.push(pass3_guard.finish());
    // Pass 4: sample eligible records and scan their gene stretches.
    let pass4_guard = crate::metrics::StageGuard::start("pass4_sample_and_scan");
    let mut scanned: Vec<Scanned> = Vec::new();
    let mut stable_reports = Vec::new();
    if p.sample_order == SampleOrder::StableRecord {
        let samples = stable_cluster_samples(inputs, candidates, reads, peaks.len(), p.sample)?;
        for (cluster, sample) in samples.into_iter().enumerate() {
            let (reads, report) = sample.finish();
            scanned.extend(scan_records(reads.into_iter().map(|r| (cluster, r)).collect(), panel, p));
            stable_reports.push(report);
        }
    } else {
        let picked = sample_reads(&candidates, peaks.len(), p.sample);
        drop(candidates);
        if !picked.is_empty() {
            if let Some(cache) = replay {
                let (rx, reader) = cache.batches_lazy();
                let mut ordinal = 0u64;
                for batch in rx {
                    let first = ordinal;
                    ordinal += batch.len() as u64;
                    let mine = batch
                        .into_iter()
                        .enumerate()
                        .filter_map(|(i, mut entry)| {
                            let c = *picked.get(&(first + i as u64))?;
                            entry.ensure_seq();
                            Some((c, entry.rec))
                        })
                        .collect();
                    scanned.extend(scan_records(mine, panel, p));
                }
                reader.join().expect("reader thread panicked")?;
            } else {
                let (rx, reader) = read_batches(inputs);
                let mut ordinal = 0u64;
                for batch in rx {
                    let first = ordinal;
                    ordinal += batch.len() as u64;
                    let mine = batch.into_iter().enumerate()
                        .filter_map(|(i, r)| picked.get(&(first + i as u64)).map(|&c| (c, r)))
                        .collect();
                    scanned.extend(scan_records(mine, panel, p));
                }
                reader.join().expect("reader thread panicked")?;
            }
        }
    }
    stages.push(pass4_guard.finish());
    let judge_guard = crate::metrics::StageGuard::start("cluster_judge_and_emit");
    let mut stable_reports = stable_reports.into_iter();

    // calls and seeds
    let mut fasta: FxHashMap<&'static str, std::io::BufWriter<std::fs::File>> =
        FxHashMap::default();
    let mut seeds = FxHashMap::default();
    let (mut seed_reads, mut seed_bases) = (FxHashMap::default(), FxHashMap::default());
    let mut already_seeded_mt_ids: rustc_hash::FxHashSet<Vec<u8>> = rustc_hash::FxHashSet::default();
    let mut clusters = Vec::new();
    // Judge each cluster before comparing mixed clusters with pure seed evidence.
    let judged: Vec<_> = peaks.iter().enumerate().map(|(c, &peak)| {
        let mine: Vec<&Scanned> = scanned.iter().filter(|s| s.cluster == c).collect();
        let n = mine.len() as u64;
        // only the stretches of each read's own class count, so a homologous gene of the other
        // organelle (or a plastid insertion in a mitochondrial read) does not add to its class
        let (mut segs, mut ctrl) = (
            GeneTally::new(panel.gene_count()),
            GeneTally::new(panel.gene_count()),
        );
        let classes: Vec<Option<&'static str>> = mine
            .iter()
            .map(|s| {
                let genes: Vec<u16> = s.stretches.iter().map(|x| x.0).collect();
                read_class(&genes, panel, p.min_read_stretches)
            })
            .collect();
        let mut both = vec![0u64; panel.gene_count()];
        for (record, (s, class)) in mine.iter().zip(&classes).enumerate() {
            segs.add(panel, record, *class, s.stretches.iter().map(|x| x.0), |_| {});
            let cclass = read_class(&s.control, panel, p.min_read_stretches);
            ctrl.add(panel, record, cclass, s.control.iter().copied(), |gene| {
                both[gene] += u64::from(segs.last_record[gene] == Some(record));
            });
        }
        let gene_evidence = cluster_gene_counts(panel, &segs, &ctrl, &both);
        let gene_set_evidence = audit_gene_sets.then(|| {
            gene_set_evidence(&gene_evidence, &ORGANELLES, p.panel.min_gene_segments)
        });
        let (mitochondrion, plastid, md, pd, call) = panel::call_segments(
            panel,
            excess_over_control(&segs.stretches, &ctrl.stretches),
            n,
            &p.panel,
        );
        let (cm, cp, cmd, cpd, ccall) = panel::call_segments(panel, ctrl.stretches, n, &p.panel);
        // a class that counts here (enough genes, enough stretches per read) and not in the
        // reversed control seeds from its reads, also where both count (a cluster holding parts of
        // both genomes at one depth)
        let span = cluster_bases[c] as f64 / 2f64.powf(peak);
        let read_len = cluster_bases[c] as f64 / cluster_reads[c].max(1) as f64;
        // the land-plant panel is the one with plastid genes
        let landplant = panel.organelle_gene_count("plastid") > 0;
        let spread = spread_mitochondrion_seeds((&mitochondrion, md), (&cm, cmd), span, read_len, landplant, &p.panel);
        let legacy_calls: Vec<&'static str> = [((&mitochondrion, md), (&cm, cmd), pd), ((&plastid, pd), (&cp, cpd), md)]
            .iter()
            .zip(ORGANELLES)
            .filter(|((fwd, rev, other), o)| {
                class_seeds(*fwd, *rev, span, panel.organelle_gene_count(o), *other, &p.panel)
                    || (*o == "mitochondrion" && spread)
            })
            .map(|(_, o)| o)
            .collect();
        (mine, classes, gene_evidence, gene_set_evidence, mitochondrion, plastid, md, pd, call,
         cm, cp, ccall, span, n, legacy_calls, spread)
    }).collect();
    let spread_depths: Vec<f64> = peaks.iter().zip(&judged)
        .filter(|(_, j)| j.15)
        .map(|(&peak, _)| 2f64.powf(peak))
        .collect();
    // Resolve repeat status once, before comparing clusters, and reuse it at emission.
    let repeat_anchors: Vec<_> = peaks.iter().zip(&judged)
        .map(|(&peak, j)| repeat_of_spread_mitochondrion(2f64.powf(peak), j.15, &spread_depths))
        .collect();
    let (alone, strongest_pure_mt) = pure_seed_evidence(judged.iter().zip(&repeat_anchors)
        .map(|(j, &anchor)| (j.14.as_slice(), j.4.genes, anchor)));
    let mut pending_clusters = Vec::with_capacity(peaks.len());
    for (c, (&peak, j)) in peaks.iter().zip(judged).enumerate() {
        let (mine, classes, gene_evidence, gene_set_evidence, mitochondrion, plastid, md, pd, call,
             cm, cp, ccall, span, n, mut legacy_calls, _) = j;
        let dropped = insertion_calls(
            &mut legacy_calls, &alone, mitochondrion.genes, strongest_pure_mt,
        );
        if !dropped.is_empty() {
            eprintln!("[ovasm] protein seeds: cluster {} ({:.0}x) holds {:?} genes beside its other class, and a cluster of their own seeds them: insertions, not seeds", c + 1, 2f64.powf(peak), dropped);
        }
        if let Some(anchor) = repeat_anchors[c].filter(|_| legacy_calls.contains(&"mitochondrion")) {
            legacy_calls.retain(|&o| o != "mitochondrion");
            eprintln!("[ovasm] protein seeds: cluster {} ({:.0}x) counts mitochondrial genes but is over {MITOCHONDRION_REPEAT_FOLD} times as deep as the mitochondrion its genes' spread seeds ({anchor:.0}x): a repeat, not a seed", c + 1, 2f64.powf(peak));
        }
        let nominated = gene_set_evidence.as_deref().filter(|_| paired_candidates)
            .map(|rows| nominated_organelle_sets(rows, want, p.panel.min_genes));
        let selected = nominated.clone().unwrap_or_else(|| legacy_calls.clone());
        let mut non_mt_given = 0usize;
        let mut repeated_copy_reads = 0usize;
        for (s, class) in mine.iter().zip(&classes) {
            let Some(organelle) = *class else { continue };
            if organelle == "mitochondrion" || !selected.contains(&organelle) {
                continue;
            }
            let Some((id, seq)) = &s.read else { continue };
            // the cluster's tallies keep every stretch; a seed needs its class without copies
            if read_class(&distinct_stretch_genes(seq, &s.stretches), panel, p.min_read_stretches) != Some(organelle) {
                repeated_copy_reads += 1;
                continue;
            }
            let Some((a, b)) = crop(seq.len(), &s.stretches, organelle, panel, p.flank)
            else {
                continue;
            };
            if !fasta.contains_key(organelle) {
                let path = out_dir.join(format!("{file_prefix}.{organelle}.fasta"));
                let file = if paired_candidates {
                    std::fs::File::create_new(&path)?
                } else {
                    std::fs::File::create(&path)?
                };
                fasta.insert(organelle, std::io::BufWriter::new(file));
                seeds.insert(organelle, path);
            }
            let w = fasta.get_mut(organelle).expect("just inserted");
            let short_id = id.split(|&b| b == b' ' || b == b'\t').next().unwrap_or(id);
            w.write_all(b">")?;
            w.write_all(short_id)?;
            writeln!(w, " cluster={} span={}-{}", c + 1, a, b)?;
            w.write_all(&seq[a..b])?;
            w.write_all(b"\n")?;
            non_mt_given += 1;
            *seed_reads.entry(organelle).or_insert(0) += 1;
            *seed_bases.entry(organelle).or_insert(0u64) += (b - a) as u64;
        }
        pending_clusters.push((
            c, peak, mine, classes, gene_evidence, gene_set_evidence, mitochondrion, plastid, md,
            pd, call, cm, cp, ccall, span, n, legacy_calls, nominated, selected, non_mt_given,
            repeated_copy_reads,
        ));
    }
    for (org, mut w) in fasta.drain() {
        let _ = org;
        w.flush()?;
    }
    let sample_pt_set = if let Some(pt_path) = seeds.get("plastid") {
        build_sample_pt_set(pt_path)?
    } else {
        rustc_hash::FxHashSet::default()
    };
    let mut mt_writer: Option<std::io::BufWriter<std::fs::File>> = None;
    let mut mt_crops: Vec<MtSeedCrop> = Vec::new();
    for (c, peak, mine, classes, gene_evidence, gene_set_evidence, mitochondrion, plastid, md, pd,
         call, cm, cp, ccall, span, n, legacy_calls, nominated, selected, non_mt_given,
         mut repeated_copy_reads) in pending_clusters
    {
        let mut mt_given = 0usize;
        if selected.contains(&"mitochondrion") {
            for (s, class) in mine.iter().zip(&classes) {
                if *class != Some("mitochondrion") {
                    continue;
                }
                let Some((id, seq)) = &s.read else { continue };
                if read_class(&distinct_stretch_genes(seq, &s.stretches), panel, p.min_read_stretches) != Some("mitochondrion") {
                    repeated_copy_reads += 1;
                    continue;
                }
                let short_id = id.split(|&b| b == b' ' || b == b'\t').next().unwrap_or(id);
                if paired_candidates {
                    let Some((a, b)) = crop(seq.len(), &s.stretches, "mitochondrion", panel, p.flank) else {
                        continue;
                    };
                    if mt_writer.is_none() {
                        let path = out_dir.join(format!("{file_prefix}.mitochondrion.fasta"));
                        let file = std::fs::File::create_new(&path)?;
                        mt_writer = Some(std::io::BufWriter::new(file));
                        seeds.insert("mitochondrion", path);
                    }
                    let w = mt_writer.as_mut().expect("just opened");
                    already_seeded_mt_ids.insert(short_id.to_vec());
                    w.write_all(b">")?;
                    w.write_all(short_id)?;
                    writeln!(w, " cluster={} span={}-{}", c + 1, a, b)?;
                    w.write_all(&seq[a..b])?;
                    w.write_all(b"\n")?;
                    mt_given += 1;
                    *seed_reads.entry("mitochondrion").or_insert(0) += 1;
                    *seed_bases.entry("mitochondrion").or_insert(0u64) += (b - a) as u64;
                } else {
                    let Some((lo, hi)) = crop(seq.len(), &s.stretches, "mitochondrion", panel, 0) else {
                        continue;
                    };
                    let pt_genes = s
                        .stretches
                        .iter()
                        .filter(|&&(g, _, _)| panel.gene_organelle(g) == "plastid")
                        .count();
                    let (a, b) = crop_mt_seed_read(
                        seq,
                        lo,
                        hi,
                        p.flank,
                        pt_genes,
                        &pt_set,
                        &sample_pt_set,
                        true,
                    );
                    already_seeded_mt_ids.insert(short_id.to_vec());
                    mt_crops.push(MtSeedCrop {
                        short_id: short_id.to_vec(),
                        tag: format!("cluster={}", c + 1),
                        orig_start: a,
                        core_lo: lo.saturating_sub(a),
                        core_hi: hi.saturating_sub(a),
                        seq: seq[a..b].to_vec(),
                    });
                    mt_given += 1;
                }
            }
        }
        let given = non_mt_given + mt_given;
        if repeated_copy_reads > 0 {
            eprintln!("[ovasm] protein seeds: cluster {} ({:.0}x): {} reads of {:?} were no seeds, their stretches copies of one", c + 1, 2f64.powf(peak), repeated_copy_reads, selected);
        }
        let (seeded, paired_candidate_selection) = if let Some(organelles) = nominated {
            (Vec::new(), Some(PairedClusterSelection {
                organelles,
                legacy_organelle_calls: legacy_calls,
                crop_records: given,
            }))
        } else {
            (legacy_calls, None)
        };
        clusters.push(ClusterCall {
            depth: 2f64.powf(peak),
            reads: cluster_reads[c],
            span_bp: span.round() as u64,
            scanned: n,
            stable_sample: stable_reports.next(),
            mitochondrion,
            plastid,
            mitochondrion_density: md,
            plastid_density: pd,
            call,
            seeded,
            reversed_control_call: ccall,
            reversed_control_genes: (cm.genes, cp.genes),
            reversed_control_segments: cm.gene_segments.iter().chain(&cp.gene_segments).cloned().collect(),
            gene_evidence,
            gene_set_evidence,
            paired_candidate_selection,
            seed_reads: if paired_candidates { 0 } else { given },
            repeated_copy_reads,
        });
    }
    if let Some(mut w) = mt_writer {
        w.flush()?;
    }
    // Pillar 2 (tri-seed): when land-plant mitochondrion has a protein-seeded cluster anchor,
    // collect conserved mitochondrial RNA/non-coding 21-mer crops from Pass 3 reservoir, then
    // jointly trim any singleton ligation-chimera tails before writing the mitochondrial seeds.
    let p1_count = mt_crops.len();
    let mut p2_info: Option<(usize, f64, f64)> = None;
    if collect_p2 && !mt_crops.is_empty() {
        let mt_depths: Vec<f64> = clusters
            .iter()
            .filter(|c| c.seeded.contains(&"mitochondrion"))
            .map(|c| c.depth)
            .collect();
        if let Some(&anchor_d) = mt_depths.iter().min_by(|a, b| a.total_cmp(b)) {
            let (p2_crops, lo_d, hi_d) = collect_conserved_mt_seeds_from_reservoir(
                p2_reservoir,
                &already_seeded_mt_ids,
                anchor_d,
                p.flank,
                &pt_set,
                &sample_pt_set,
            );
            if !p2_crops.is_empty() {
                p2_info = Some((p2_crops.len(), lo_d, hi_d));
                mt_crops.extend(p2_crops);
            }
        }
    }
    if !mt_crops.is_empty() {
        let (trimmed_tails, trimmed_bases) = trim_chimeric_mt_seed_tails(&mut mt_crops);
        if trimmed_tails > 0 {
            eprintln!(
                "[ovasm] protein seeds: trimmed {} singleton chimeric tail(s) ({} bp) from {} mitochondrial seed crops",
                trimmed_tails, trimmed_bases, mt_crops.len()
            );
        }
        let mt_path = out_dir.join(format!("{file_prefix}.mitochondrion.fasta"));
        let mut w = std::io::BufWriter::new(std::fs::File::create(&mt_path)?);
        let total_mt_bases = write_mt_seed_crops(&mut w, &mt_crops)?;
        w.flush()?;
        seeds.insert("mitochondrion", mt_path);
        seed_reads.insert("mitochondrion", mt_crops.len());
        seed_bases.insert("mitochondrion", total_mt_bases);
        if let Some((p2_count, lo_d, hi_d)) = p2_info {
            let p2_bases: u64 = mt_crops[p1_count..].iter().map(|c| c.seq.len() as u64).sum();
            eprintln!(
                "[ovasm] protein seeds (tri-seed): supplemented {} conserved mitochondrial RNA/non-coding seed crops ({} bp) in [{:.0}x, {:.0}x]",
                p2_count, p2_bases, lo_d, hi_d
            );
        }
    }
    // organelles no cluster seeded: every read, without the depth gate
    stages.push(judge_guard.finish());
    let missing: Vec<&'static str> = want
        .iter()
        .copied()
        .filter(|o| !seeds.contains_key(o))
        .collect();
    let whole_read_scan = if missing.is_empty() || paired_candidates {
        None
    } else {
        let wr_guard = crate::metrics::StageGuard::start("whole_read_scan");
        let w = whole_read_seeds(inputs, replay, panel, p, &missing, out_dir, &gate, audit_gene_sets)?;
        for (&o, &n) in &w.0.seed_reads {
            if n > 0 {
                seeds.insert(o, out_dir.join(format!("protein_seeds.{o}.fasta")));
                seed_reads.insert(o, n);
                seed_bases.insert(o, w.1.get(o).copied().unwrap_or(0));
            }
        }
        stages.push(wr_guard.finish());
        Some(w.0)
    };
    let candidate_crops = paired_candidates.then(|| CandidateCrops {
        source_qualification: "pending",
        records: std::mem::take(&mut seed_reads),
        bases: std::mem::take(&mut seed_bases),
        files: std::mem::take(&mut seeds),
    });
    let (panel_proteins, panel_genes) = panel.sizes();
    let overall = overall_guard.finish();
    let report = ProteinSeedReport {
        tool: "ovasm find protein-seeds",
        version: env!("CARGO_PKG_VERSION"),
        params: p.clone(),
        panel_proteins,
        panel_genes,
        panel_gene_sets: panel_gene_sets(panel),
        gene_evidence_record_unit: "input_fastx_record",
        gene_evidence_scope: if mode == SeedMode::GeneSetAudit {
            "depth_cluster_records_and_whole_read_fallback_after_orientation_specific_read_qualification"
        } else {
            "depth_cluster_records_after_read_classification"
        },
        reverse_control: "reverse_sequence_without_complement",
        panel_max_evalue: panel.max_evalue(),
        gate: gate.report.clone(),
        reads,
        organelle_like_reads: liked.len() as u64,
        clusters,
        seed_reads,
        seed_bases,
        seeds,
        candidate_crops,
        whole_read_scan,
        elapsed_seconds: t0.elapsed().as_secs_f64(),
        cpu_seconds: overall.cpu_seconds,
        stage_peak_rss_mb: overall.stage_peak_rss_mb,
        peak_rss_mb: peak_rss_mb(),
        stages,
    };
    let report_path = out_dir.join(format!("{file_prefix}.json"));
    let text = serde_json::to_string_pretty(&report)?;
    if paired_candidates {
        // Publish the completed report only after all candidate files have been written.
        let staging = out_dir.join(".protein_candidates.json.partial");
        let mut file = std::fs::File::create_new(&staging)?;
        file.write_all(text.as_bytes())?;
        file.sync_all()?;
        std::fs::hard_link(&staging, report_path)?;
        std::fs::remove_file(staging)?;
    } else {
        std::fs::write(report_path, text)?;
    }
    Ok((report, gate))
}

#[derive(Clone, Copy)]
struct WholeReadHit {
    class: &'static str,
    lo: usize,
    hi: usize,
}

fn whole_read_hit(
    len: usize,
    stretches: &[(u16, usize, usize)],
    panel: &Panel,
    p: &ProteinSeedParams,
    organelles: &[&'static str],
) -> Option<WholeReadHit> {
    let genes: Vec<u16> = stretches.iter().map(|x| x.0).collect();
    let class = read_class(&genes, panel, p.min_read_stretches)?;
    if !organelles.contains(&class) {
        return None;
    }
    let mut distinct = genes;
    distinct.retain(|&g| panel.gene_organelle(g) == class);
    distinct.sort_unstable();
    distinct.dedup();
    if distinct.len() < WHOLE_READ_MIN_GENES {
        return None;
    }
    // Crop to genes and flanks. Sequence elsewhere in a qualifying read can be nuclear.
    let (lo, hi) = crop(len, stretches, class, panel, p.flank)?;
    Some(WholeReadHit { class, lo, hi })
}

type EligibleGenes = Option<(&'static str, Vec<u16>)>;

struct WholeReadEvidence {
    forward: EligibleGenes,
    reversed: EligibleGenes,
}

impl WholeReadEvidence {
    fn eligible(hit: Option<WholeReadHit>, stretches: &[(u16, usize, usize)]) -> EligibleGenes {
        hit.map(|h| (h.class, stretches.iter().map(|s| s.0).collect()))
    }
}

struct WholeReadAudit {
    next_record: usize,
    forward: GeneTally,
    reversed: GeneTally,
    both: Vec<u64>,
}

impl WholeReadAudit {
    fn new(genes: usize) -> Self {
        Self {
            next_record: 0,
            forward: GeneTally::new(genes),
            reversed: GeneTally::new(genes),
            both: vec![0; genes],
        }
    }

    fn add(&mut self, panel: &Panel, evidence: WholeReadEvidence) {
        let record = self.next_record;
        self.next_record += 1;
        if let Some((class, genes)) = evidence.forward {
            self.forward.add(panel, record, Some(class), genes.into_iter(), |_| {});
        }
        if let Some((class, genes)) = evidence.reversed {
            self.reversed.add(panel, record, Some(class), genes.into_iter(), |gene| {
                self.both[gene] += u64::from(self.forward.last_record[gene] == Some(record));
            });
        }
    }

    fn report(self, panel: &Panel, organelles: &[&'static str], min_gene_segments: u64) -> WholeReadGeneEvidence {
        let mut counts = cluster_gene_counts(panel, &self.forward, &self.reversed, &self.both);
        counts.retain(|count| organelles.contains(&count.organelle));
        let gene_set_evidence = gene_set_evidence(&counts, organelles, min_gene_segments);
        WholeReadGeneEvidence { counts, gene_set_evidence }
    }
}

/// Scan each read with the existing fallback qualifier, then handle eligible crops in input order.
fn scan_whole_read_hits(
    inputs: &[PathBuf],
    replay: Option<&crate::replay::Replay>,
    panel: &Panel,
    p: &ProteinSeedParams,
    organelles: &[&'static str],
    audit_gene_sets: bool,
    mut visit: impl FnMut(&crate::recruit::Rec, WholeReadHit) -> Result<()>,
) -> Result<(u64, u64, Option<WholeReadGeneEvidence>)> {
    let (mut reads, mut bases) = (0u64, 0u64);
    let mut audit = audit_gene_sets.then(|| WholeReadAudit::new(panel.gene_count()));
    let strict = PanelParams {
        min_hits: p.panel.min_hits.max(WHOLE_READ_MIN_HITS),
        ..p.panel.clone()
    };
    let (rx, reader) = match replay {
        Some(cache) => cache.sequences(),
        None => read_batches(inputs),
    };
    for batch in rx {
        reads += batch.len() as u64;
        bases += batch.iter().map(|r| r.seq.len() as u64).sum::<u64>();
        let hits: Vec<_> = batch
            .par_iter()
            .enumerate()
            .map_init(
                || vec![0u32; panel.gene_count()],
                |hits, (i, r)| {
                    let stretches = panel::gene_stretches(&r.seq, panel, &strict, hits);
                    let forward = whole_read_hit(r.seq.len(), &stretches, panel, p, organelles);
                    let evidence = if audit_gene_sets {
                        let reversed: Vec<u8> = r.seq.iter().rev().copied().collect();
                        let control = panel::gene_stretches(&reversed, panel, &strict, hits);
                        let reverse_hit = whole_read_hit(reversed.len(), &control, panel, p, organelles);
                        (forward.is_some() || reverse_hit.is_some()).then(|| WholeReadEvidence {
                            forward: WholeReadEvidence::eligible(forward, &stretches),
                            reversed: WholeReadEvidence::eligible(reverse_hit, &control),
                        })
                    } else {
                        None
                    };
                    (forward.is_some() || evidence.is_some()).then_some((i, forward, evidence))
                },
            )
            .flatten()
            .collect();
        for (i, forward, evidence) in hits {
            if let (Some(audit), Some(evidence)) = (&mut audit, evidence) {
                audit.add(panel, evidence);
            }
            if let Some(hit) = forward {
                visit(&batch[i], hit)?;
            }
        }
    }
    reader.join().expect("reader thread panicked")?;
    let evidence = audit.map(|a| a.report(panel, organelles, p.panel.min_gene_segments));
    Ok((reads, bases, evidence))
}

fn write_whole_read_crop(
    writer: &mut impl Write,
    read: &crate::recruit::Rec,
    tag: &str,
    lo: usize,
    hi: usize,
) -> Result<()> {
    writer.write_all(b">")?;
    writer.write_all(read.id.split(|&x| x == b' ' || x == b'\t').next().unwrap_or(&read.id))?;
    writeln!(writer, " {tag} span={lo}-{hi}")?;
    writer.write_all(&read.seq[lo..hi])?;
    writer.write_all(b"\n")?;
    Ok(())
}

fn write_seed_crop(
    writers: &mut FxHashMap<&'static str, std::io::BufWriter<std::fs::File>>,
    class: &'static str,
    path_for: &impl Fn(&'static str) -> PathBuf,
    read: &crate::recruit::Rec,
    lo: usize,
    hi: usize,
) -> Result<()> {
    use std::collections::hash_map::Entry;
    let writer = match writers.entry(class) {
        Entry::Occupied(entry) => entry.into_mut(),
        Entry::Vacant(entry) => entry.insert(std::io::BufWriter::new(std::fs::File::create(path_for(class))?)),
    };
    write_whole_read_crop(writer, read, "whole_read_scan", lo, hi)
}

/// Whole reads as seeds for roles without a called depth cluster.
fn whole_read_seeds(
    inputs: &[PathBuf],
    replay: Option<&crate::replay::Replay>,
    panel: &Panel,
    p: &ProteinSeedParams,
    organelles: &[&'static str],
    out_dir: &Path,
    gate: &DepthGate,
    audit_gene_sets: bool,
) -> Result<(WholeReadScan, FxHashMap<&'static str, u64>)> {
    let t0 = Instant::now();
    let mut scan = WholeReadScan {
        organelles: organelles.to_vec(),
        reads: 0,
        bases: 0,
        seed_reads: organelles.iter().map(|&o| (o, 0)).collect(),
        gene_supported_crops: gate.report.single_copy_peak_depth.map(|_| FxHashMap::default()),
        recovered_cohorts: FxHashMap::default(),
        seed_reads_above_gate: FxHashMap::default(),
        seed_reads_at_gate_depth: FxHashMap::default(),
        gate_without_nucleus: gate.report.peak_window_bases < crate::seedfree::MIN_NUCLEAR_GENOME,
        seconds: 0.0,
        paired_gene_evidence: None,
    };
    let mut writers: FxHashMap<&'static str, std::io::BufWriter<std::fs::File>> = FxHashMap::default();
    let mut seed_bases: FxHashMap<&'static str, u64> = FxHashMap::default();
    let floor = recovery_floor(gate);
    let mut cohort_writers = FxHashMap::default();
    let mut cohort_counts = FxHashMap::<_, (usize, u64)>::default();
    let mut sub_global = FxHashMap::<_, usize>::default();
    let path_for = |class| out_dir.join(format!("protein_seeds.{class}.fasta"));
    let draft_for = |class| out_dir.join(format!(".protein_seeds.{class}.cohort.tmp"));
    let (reads, bases, paired_gene_evidence) = scan_whole_read_hits(
        inputs, replay, panel, p, organelles, audit_gene_sets,
        |read, WholeReadHit { class, lo, hi }| {
            let (admitted, median) = scan.consider_seed(gate, class, &read.seq[lo..hi]);
            if let Some(d) = median.filter(|&d| floor.is_some_and(|f| d >= f)) {
                if d < gate.organelle_min_depth {
                    *sub_global.entry(class).or_default() += 1;
                }
                let (n, b) = cohort_counts.entry(class).or_default();
                if *n < WHOLE_READ_MAX_SEEDS {
                    write_seed_crop(&mut cohort_writers, class, &draft_for, read, lo, hi)?;
                    *n += 1;
                    *b += (hi - lo) as u64;
                }
            }
            if admitted {
                write_seed_crop(&mut writers, class, &path_for, read, lo, hi)?;
                *seed_bases.entry(class).or_default() += (hi - lo) as u64;
            }
            Ok(())
        },
    )?;
    for (_, mut writer) in writers {
        writer.flush()?;
    }
    if let Some(floor) = floor {
        for (class, mut writer) in cohort_writers {
            writer.flush()?;
            drop(writer);
            let n = sub_global.get(class).copied().unwrap_or(0);
            let eligible = scan.gene_supported_crops.as_ref().map_or(0, |m| m[class]);
            let recovered = supported_recovery(n, eligible);
            let draft = draft_for(class);
            if recovered {
                std::fs::rename(draft, path_for(class))?;
                let (reads, bases) = cohort_counts[class];
                scan.seed_reads.insert(class, reads);
                seed_bases.insert(class, bases);
            } else {
                std::fs::remove_file(draft)?;
            }
            eprintln!("[ovasm] protein fallback {class}: cohort floor {floor:.1}x; {n}/{eligible} eligible crops between it and the global gate ({:.1}x); recovered={recovered}", gate.organelle_min_depth);
            scan.recovered_cohorts.insert(class, CropRecoveryReport { floor, sub_global_crops: n, recovered });
        }
    }
    scan.reads = reads;
    scan.bases = bases;
    scan.seconds = t0.elapsed().as_secs_f64();
    scan.paired_gene_evidence = paired_gene_evidence;
    Ok((scan, seed_bases))
}

const WHOLE_READ_CANDIDATE_FILE: &str = "protein_whole_read_candidates";

/// Order canonical FASTA records by bytes without retaining long crops in memory.
fn compare_spooled_crops(left: &Path, right: &Path) -> Result<Ordering> {
    let mut left = BufReader::new(std::fs::File::open(left)?);
    let mut right = BufReader::new(std::fs::File::open(right)?);
    loop {
        let a = left.fill_buf()?;
        let b = right.fill_buf()?;
        let length = a.len().min(b.len());
        if length == 0 {
            return Ok(a.len().cmp(&b.len()));
        }
        let order = a[..length].cmp(&b[..length]);
        if order != Ordering::Equal {
            return Ok(order);
        }
        left.consume(length);
        right.consume(length);
    }
}

struct SpooledCrop {
    slot: u64,
    bytes: u64,
    bases: usize,
    occurrences: usize,
}

#[derive(Serialize)]
struct StableCropExportReport {
    retained_distinct_priority_crops: usize,
    spool_writes: u64,
    peak_spooled_payload_bytes: u64,
}

/// Hold only the lowest-priority occurrences for a role. Payloads stay in the staging
/// directory. Identical priority and output bytes share one spool file and occupy
/// one slot per occurrence.
struct StableCropExport {
    root: PathBuf,
    cap: usize,
    picked: BTreeMap<[u8; 32], Vec<SpooledCrop>>,
    count: usize,
    writes: u64,
    payload_bytes: u64,
    peak_bytes: u64,
}

impl StableCropExport {
    fn new(root: PathBuf, cap: usize) -> Result<Self> {
        std::fs::create_dir(&root)?;
        Ok(Self {
            root,
            cap,
            picked: BTreeMap::new(),
            count: 0,
            writes: 0,
            payload_bytes: 0,
            peak_bytes: 0,
        })
    }

    fn offer(&mut self, read: &Rec, lo: usize, hi: usize) -> Result<()> {
        self.offer_ranked(raw_record_priority(read), read, lo, hi)
    }

    fn offer_ranked(&mut self, key: [u8; 32], read: &Rec, lo: usize, hi: usize) -> Result<()> {
        let full = self.count == self.cap;
        if full && key > *self.picked.last_key_value().expect("full candidate sample").0 {
            return Ok(());
        }
        let slot = self.writes;
        let path = self.root.join(slot.to_string());
        let file = std::fs::File::create_new(&path)?;
        let mut writer = std::io::BufWriter::new(file);
        write_whole_read_crop(&mut writer, read, "whole_read_candidates", lo, hi)?;
        writer.flush()?;
        let bytes = writer.get_ref().metadata()?.len();
        drop(writer);
        self.writes += 1;
        self.payload_bytes += bytes;
        self.peak_bytes = self.peak_bytes.max(self.payload_bytes);

        if full {
            let mut last = self.picked.last_entry().expect("full candidate sample");
            let same_rank = key == *last.key();
            let worst = last.get_mut().last_mut().expect("nonempty rank bucket");
            if same_rank
                && compare_spooled_crops(&path, &self.root.join(worst.slot.to_string()))? != Ordering::Less
            {
                std::fs::remove_file(&path)?;
                self.payload_bytes -= bytes;
                return Ok(());
            }
            worst.occurrences -= 1;
            if worst.occurrences == 0 {
                std::fs::remove_file(self.root.join(worst.slot.to_string()))?;
                self.payload_bytes -= worst.bytes;
                last.get_mut().pop();
                if last.get().is_empty() {
                    last.remove_entry();
                }
            }
        } else {
            self.count += 1;
        }

        let bucket = self.picked.entry(key).or_default();
        let mut index = 0;
        while let Some(existing) = bucket.get_mut(index) {
            match compare_spooled_crops(&path, &self.root.join(existing.slot.to_string()))? {
                Ordering::Less => break,
                Ordering::Equal => {
                    existing.occurrences += 1;
                    std::fs::remove_file(&path)?;
                    self.payload_bytes -= bytes;
                    return Ok(());
                }
                Ordering::Greater => index += 1,
            }
        }
        bucket.insert(index, SpooledCrop { slot, bytes, bases: hi - lo, occurrences: 1 });
        Ok(())
    }

    fn finish(self, mut writer: impl Write) -> Result<(usize, u64, StableCropExportReport)> {
        let report = StableCropExportReport {
            retained_distinct_priority_crops: self.picked.values().map(Vec::len).sum(),
            spool_writes: self.writes,
            peak_spooled_payload_bytes: self.peak_bytes,
        };
        let mut bases = 0;
        for crop in self.picked.into_values().flatten() {
            let path = self.root.join(crop.slot.to_string());
            for _ in 0..crop.occurrences {
                let written = std::io::copy(&mut std::fs::File::open(&path)?, &mut writer)?;
                anyhow::ensure!(written == crop.bytes, "staged candidate crop size changed");
                bases += crop.bases as u64;
            }
            std::fs::remove_file(path)?;
        }
        std::fs::remove_dir(self.root)?;
        Ok((self.count, bases, report))
    }
}


#[derive(Default, Serialize)]
struct WholeReadCandidateRole {
    indexed_families: usize,
    eligible_records: u64,
    exported_records: usize,
    exported_bases: u64,
    omitted_by_cap: u64,
    truncated: bool,
    candidate_fasta: Option<PathBuf>,
    #[serde(skip_serializing_if = "Option::is_none")]
    stable_export: Option<StableCropExportReport>,
}

#[derive(Serialize)]
pub struct WholeReadCandidateReport {
    schema: &'static str,
    source_qualification: &'static str,
    scan_state: &'static str,
    inputs: Vec<PathBuf>,
    reads: u64,
    bases: u64,
    record_unit: &'static str,
    export_order: &'static str,
    min_stretch_hits: u32,
    min_distinct_families: usize,
    min_read_stretches: usize,
    flank: usize,
    export_cap_per_organelle: usize,
    organelles: std::collections::BTreeMap<&'static str, WholeReadCandidateRole>,
    panel_gene_sets: Vec<PanelGeneSet>,
    paired_gene_evidence: Option<WholeReadGeneEvidence>,
    elapsed_seconds: f64,
    peak_rss_mb: Option<f64>,
}

impl WholeReadCandidateReport {
    pub fn summary(&self) -> String {
        let roles = self.organelles.iter()
            .map(|(name, role)| format!("{name} {}/{}", role.exported_records, role.eligible_records))
            .collect::<Vec<_>>()
            .join(", ");
        format!(
            "[ovasm] whole-read protein candidates: {roles} exported/eligible; source qualification pending ({:.1} s)",
            self.elapsed_seconds
        )
    }
}

/// Independent source-pending candidates. This result is never consumed by normal seed recruitment.
pub fn run_whole_read_candidates(
    inputs: &[PathBuf],
    panel: &Panel,
    p: &ProteinSeedParams,
    want: &[&'static str],
    out_dir: &Path,
    cap: usize,
    export_order: SampleOrder,
) -> Result<WholeReadCandidateReport> {
    anyhow::ensure!(cap > 0, "--whole-read-candidate-cap must be at least 1");
    if let Some(parent) = out_dir.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent)?;
    }
    std::fs::create_dir(out_dir)?;
    let staging = out_dir.join(".staging");
    std::fs::create_dir(&staging)?;
    let mut published = Vec::new();
    let result = (|| -> Result<_> {
        let t0 = Instant::now();
        let gene_sets = panel_gene_sets(panel);
        let mut roles: std::collections::BTreeMap<_, _> = want.iter().copied().map(|role| {
            let indexed_families = gene_sets.iter()
                .find(|row| row.organelle == role)
                .map_or(0, |row| row.family_count);
            (role, WholeReadCandidateRole { indexed_families, ..WholeReadCandidateRole::default() })
        }).collect();
        let mut writers = FxHashMap::default();
        let mut stable = BTreeMap::new();
        if export_order == SampleOrder::StableRecord {
            for &role in want {
                stable.insert(role, StableCropExport::new(staging.join(format!("{role}.spool")), cap)?);
            }
        }
        let (reads, bases, paired_gene_evidence) = scan_whole_read_hits(
            inputs, None, panel, p, want, true,
            |read, WholeReadHit { class, lo, hi }| {
                let role = roles.get_mut(class).expect("candidate role was requested");
                role.eligible_records += 1;
                if let Some(selected) = stable.get_mut(class) {
                    return selected.offer(read, lo, hi);
                }
                if role.exported_records == cap {
                    role.omitted_by_cap += 1;
                    role.truncated = true;
                    return Ok(());
                }
                if !writers.contains_key(class) {
                    let filename = format!("{WHOLE_READ_CANDIDATE_FILE}.{class}.fasta");
                    let file = std::fs::File::create_new(staging.join(&filename))?;
                    writers.insert(class, std::io::BufWriter::new(file));
                    role.candidate_fasta = Some(out_dir.join(filename));
                }
                let writer = writers.get_mut(class).expect("candidate writer is present");
                write_whole_read_crop(writer, read, "whole_read_candidates", lo, hi)?;
                role.exported_records += 1;
                role.exported_bases += (hi - lo) as u64;
                Ok(())
            },
        )?;
        for (class, selected) in stable {
            let role = roles.get_mut(class).expect("candidate role was requested");
            let (records, bases, metrics) = if selected.count == 0 {
                selected.finish(std::io::sink())?
            } else {
                let filename = format!("{WHOLE_READ_CANDIDATE_FILE}.{class}.fasta");
                let mut writer = std::io::BufWriter::new(std::fs::File::create_new(staging.join(&filename))?);
                let result = selected.finish(&mut writer)?;
                role.candidate_fasta = Some(out_dir.join(filename));
                writers.insert(class, writer);
                result
            };
            role.exported_records = records;
            role.exported_bases = bases;
            role.omitted_by_cap = role.eligible_records - records as u64;
            role.truncated = role.omitted_by_cap != 0;
            role.stable_export = Some(metrics);
        }
        for (_, mut writer) in writers {
            writer.flush()?;
            writer.get_ref().sync_all()?;
        }
        let report = WholeReadCandidateReport {
            schema: "ovasm.whole-read-protein-candidates.v1",
            source_qualification: "pending",
            scan_state: "complete",
            inputs: inputs.to_vec(),
            reads,
            bases,
            record_unit: "input_fastx_record",
            export_order: match export_order {
                SampleOrder::Legacy => "merged_input_batch_order",
                SampleOrder::StableRecord => RECORD_PRIORITY_VERSION,
            },
            min_stretch_hits: p.panel.min_hits.max(WHOLE_READ_MIN_HITS),
            min_distinct_families: WHOLE_READ_MIN_GENES,
            min_read_stretches: p.min_read_stretches,
            flank: p.flank,
            export_cap_per_organelle: cap,
            organelles: roles,
            panel_gene_sets: gene_sets,
            paired_gene_evidence,
            elapsed_seconds: t0.elapsed().as_secs_f64(),
            peak_rss_mb: peak_rss_mb(),
        };
        let report_name = format!("{WHOLE_READ_CANDIDATE_FILE}.json");
        let staged_report = staging.join(&report_name);
        let mut json = std::fs::File::create_new(&staged_report)?;
        serde_json::to_writer_pretty(&mut json, &report)?;
        json.sync_all()?;
        for role in report.organelles.values() {
            if let Some(path) = &role.candidate_fasta {
                let name = path.file_name().expect("candidate has a file name");
                std::fs::hard_link(staging.join(name), path)?;
                published.push(path.clone());
            }
        }
        let final_report = out_dir.join(report_name);
        std::fs::hard_link(staged_report, &final_report)?;
        Ok(report)
    })();
    if result.is_err() {
        for path in published {
            let _ = std::fs::remove_file(path);
        }
    }
    let _ = std::fs::remove_dir_all(staging);
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stable_candidate_spool_preserves_occurrences_and_breaks_exact_hash_ties() {
        let root = std::env::temp_dir().join(format!("ovasm-stable-crop-{}", std::process::id()));
        std::fs::create_dir(&root).unwrap();
        let names = [b"zeta".as_slice(), b"alpha", b"beta", b"alpha", b"alpha"];
        let mut observed = Vec::new();
        for (i, order) in [[0, 1, 2, 3, 4], [4, 3, 2, 1, 0]].into_iter().enumerate() {
            let mut selected = StableCropExport::new(root.join(i.to_string()), 3).unwrap();
            for n in order {
                let raw = Rec { id: names[n].to_vec(), seq: b"ACGT".repeat(4097), qual: None };
                selected.offer_ranked([0; 32], &raw, 0, raw.seq.len()).unwrap();
                assert!(selected.count <= 3);
                assert!(selected.picked.values().map(Vec::len).sum::<usize>() <= 3);
            }
            let mut output = Vec::new();
            let (count, bases, report) = selected.finish(&mut output).unwrap();
            assert_eq!(count, 3);
            assert_eq!(bases, 3 * 4 * 4097);
            assert_eq!(report.retained_distinct_priority_crops, 1);
            assert_eq!(output.split(|&b| b == b'\n').filter(|line| line.starts_with(b">alpha ")).count(), 3);
            observed.push(output);
        }
        assert_eq!(observed[0], observed[1]);
        std::fs::remove_dir(root).unwrap();
    }


    #[test]
    fn reads_go_to_the_nearest_depth_peak() {
        let peaks = [10f64.log2(), 100f64.log2()];
        assert_eq!(nearest(&peaks, 12.0), 0);
        assert_eq!(nearest(&peaks, 80.0), 1);
    }

    #[test]
    fn the_sample_is_spread_over_each_cluster() {
        // cluster 0: 10 reads, cluster 1: 3 reads, interleaved
        let cands: Vec<(u64, usize)> = (0..13u64)
            .map(|o| (o, if o % 4 == 3 { 1 } else { 0 }))
            .collect();
        let picked = sample_reads(&cands, 2, 4);
        let of = |c: usize| {
            let mut v: Vec<u64> = picked
                .iter()
                .filter(|(_, &x)| x == c)
                .map(|(&o, _)| o)
                .collect();
            v.sort();
            v
        };
        // cluster 0 (ordinals 0,1,2,4,5,6,8,9,10,12): step 10/4 = 2, every second, 4 at most
        assert_eq!(of(0), vec![0, 2, 5, 8]);
        // cluster 1 (3, 7, 11): fewer than the sample, all of them
        assert_eq!(of(1), vec![3, 7, 11]);
    }

    #[test]
    fn stable_sampling_matches_multiset_oracle_in_both_orders_even_on_hash_collision() {
        let raw = |id: &[u8], seq: &[u8], qual: Option<&[u8]>| Rec {
            id: id.to_vec(),
            seq: seq.to_vec(),
            qual: qual.map(|q| q.to_vec()),
        };
        let records = [
            raw(b"same id", b"AAA", Some(b"IIH")),
            raw(b"same id", b"AAA", Some(b"III")),
            raw(b"same id", b"AAC", None),
            raw(b"other", b"AAA", None),
            raw(b"same id", b"AAA", Some(b"III")),
            raw(b"same id", b"AAA", Some(b"III")),
        ];
        let rank = |raw: Rec| RankedRecord { digest: [0; 32], raw };
        for cap in [0, 1, 2, 3, 4, 6, 20] {
            let mut expected: Vec<_> = records.iter().cloned().map(rank).collect();
            expected.sort_unstable();
            expected.truncate(cap);
            for ordered in [records.to_vec(), records.iter().rev().cloned().collect()] {
                let mut sample = StableSample::default();
                for record in ordered {
                    sample.offer(rank(record), cap);
                    assert!(sample.selected <= cap && sample.picked.len() <= cap);
                }
                let actual: Vec<_> = sample.picked.iter().flat_map(|(key, counts)| {
                    assert_eq!(counts.observed,
                        records.iter().cloned().map(rank).filter(|r| r == key).count());
                    std::iter::repeat(key).take(counts.selected)
                }).collect();
                assert!(actual.into_iter().eq(&expected));
            }
        }
    }

    #[test]
    fn stable_sampling_preserves_and_reports_indistinguishable_occurrences() {
        let record = Rec { id: b"id".to_vec(), seq: b"AAA".to_vec(), qual: None };
        let mut sample = StableSample::default();
        for _ in 0..4 {
            sample.offer(RankedRecord::new(record.clone()), 2);
        }
        let (reads, report) = sample.finish();
        assert_eq!(reads.len(), 2);
        assert_eq!(report.eligible_record_occurrences, 4);
        assert_eq!(report.selected_distinct_exact_records, 1);
        assert_eq!(report.selected_repeated_exact_records, 1);
        assert_eq!(report.selected_occurrences_of_repeated_records, 2);
        assert_eq!(report.observed_occurrences_of_selected_repeated_records, 4);
        assert_eq!(report.exact_records_split_at_cutoff, 1);
        assert_ne!(
            RankedRecord::new(record.clone()).digest,
            RankedRecord::new(Rec { qual: Some(Vec::new()), ..record }).digest,
        );
    }

    #[test]
    fn a_read_needs_two_stretches_of_its_class_and_a_majority() {
        let text = ">mito|cox1|Sp\nMAAAAAAAAAAAAAAAAAAAAA\n>plastid|rbcl|Sp\nMCCCCCCCCCCCCCCCCCCCCC\n";
        let panel = Panel::parse(text, 6, &[]).unwrap();
        let (m, pl) = if panel.gene_organelle(0) == "mitochondrion" {
            (0u16, 1u16)
        } else {
            (1, 0)
        };
        assert_eq!(read_class(&[m], &panel, 2), None);
        assert_eq!(read_class(&[m, m], &panel, 2), Some("mitochondrion"));
        assert_eq!(read_class(&[m, m, pl], &panel, 2), Some("mitochondrion"));
        assert_eq!(read_class(&[m, m, pl, pl], &panel, 2), None);
        assert_eq!(read_class(&[pl, pl, pl, m], &panel, 2), Some("plastid"));
    }

    #[test]
    fn copies_of_one_stretch_are_one_piece_of_evidence() {
        let unit = pseudo_random(300, 7);
        let other = pseudo_random(300, 11);
        let spacer = pseudo_random(2_000, 13);
        // the same 300 bp stretch twice (two repeat units), as the Ulmus rDNA read held ndhD
        let mut seq = unit.clone();
        seq.extend(&spacer);
        seq.extend(&unit);
        assert_eq!(distinct_stretch_genes(&seq, &[(3, 0, 300), (3, 2_300, 2_600)]), vec![3]);
        // the copy read on the other strand is still a copy
        let rc: Vec<u8> = unit.iter().rev().map(|&c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
        let mut seq2 = unit.clone();
        seq2.extend(&spacer);
        seq2.extend(&rc);
        assert_eq!(distinct_stretch_genes(&seq2, &[(3, 0, 300), (3, 2_300, 2_600)]), vec![3]);
        // two exons of one gene are different sequences: both count
        let mut seq3 = unit.clone();
        seq3.extend(&spacer);
        seq3.extend(&other);
        assert_eq!(distinct_stretch_genes(&seq3, &[(3, 0, 300), (3, 2_300, 2_600)]), vec![3, 3]);
        // the same sequence under two genes is not a copy of either
        assert_eq!(distinct_stretch_genes(&seq, &[(3, 0, 300), (4, 2_300, 2_600)]), vec![3, 4]);
    }

    #[test]
    fn a_seed_is_its_class_stretches_plus_flanks() {
        let text = ">mito|cox1|Sp\nMAAAAAAAAAAAAAAAAAAAAA\n>plastid|rbcl|Sp\nMCCCCCCCCCCCCCCCCCCCCC\n";
        let panel = Panel::parse(text, 6, &[]).unwrap();
        let (mito, pltd) = if panel.gene_organelle(0) == "mitochondrion" {
            (0u16, 1u16)
        } else {
            (1, 0)
        };
        let stretches = [(mito, 5000, 6000), (pltd, 100, 400), (mito, 9000, 9500)];
        assert_eq!(
            crop(20_000, &stretches, "mitochondrion", &panel, 2000),
            Some((3000, 11_500))
        );
        // flanks stop at the read's ends
        assert_eq!(
            crop(1000, &stretches, "plastid", &panel, 2000),
            Some((0, 1000))
        );
        assert_eq!(crop(1000, &stretches, "plastid", &panel, usize::MAX), Some((0, 1000)));
        assert_eq!(crop(1000, &[(pltd, 1, 2)], "mitochondrion", &panel, 10), None);
    }

    fn class(genes: usize, segments: u64) -> ClassReport {
        ClassReport {
            genes,
            segments,
            gene_segments: Vec::new(),
        }
    }

    #[test]
    fn paired_nomination_needs_distinct_supported_families_of_the_requested_organelle() {
        let family = |organelle, name: &str, forward_records, reversed_records, both| ClusterGeneCount {
            organelle,
            family: name.to_owned(),
            forward_stretches: 20,
            reversed_stretches: 4,
            forward_records,
            reversed_records,
            both_orientation_records: both,
        };
        let counts = [
            family("mitochondrion", "cox1", 8, 4, 3),
            family("mitochondrion", "cob", 3, 3, 3),
            family("plastid", "rbcL", 5, 2, 1),
        ];
        let evidence = gene_set_evidence(&counts, &ORGANELLES, 2);
        assert_eq!(evidence[0].supported_families, ["cox1"]);
        assert_eq!(evidence[0].support_fraction, Some(0.5));
        assert_eq!(
            nominated_organelle_sets(&evidence, &["mitochondrion"], 1),
            ["mitochondrion"]
        );
        assert!(nominated_organelle_sets(&evidence, &ORGANELLES, 2).is_empty());
    }

    #[test]
    fn gene_evidence_reports_effective_per_organelle_panel_sizes() {
        let text = ">mito|cox1|KeepA\nMAAAAAAAAAAAAAAAAAAAAA\n\
                    >mito|cox1|KeepB\nMAAAAAAAAAAAAAAAAAAAAA\n\
                    >mito|nad1|ExcludeA\nMAAAAAAAAAAAAAAAAAAAAA\n\
                    >plastid|cox1|KeepA\nMCCCCCCCCCCCCCCCCCCCCC\n";
        let panel = Panel::parse(text, 6, &[]).unwrap();
        let smaller = Panel::parse(text, 6, &["Exclude".to_owned()]).unwrap();
        let counts = panel_gene_sets(&panel);
        let filtered = panel_gene_sets(&smaller);
        assert_eq!(counts[0].organelle, "mitochondrion");
        assert_eq!(counts[0].family_count, 2);
        assert_eq!(counts[0].families, ["cox1", "nad1"]);
        assert_eq!(counts[1].organelle, "plastid");
        assert_eq!(counts[1].family_count, 1);
        assert_eq!(counts[1].families, ["cox1"]);
        assert_eq!(filtered[0].family_count, 1);
        assert_eq!(filtered[0].families, ["cox1"]);
        assert_eq!(filtered[1].families, ["cox1"]);
    }

    #[test]
    fn gene_evidence_counts_each_orientation_and_record_before_filtering() {
        let text = ">mito|cox1|Sp\nMAAAAAAAAAAAAAAAAAAAAA\n\
                    >mito|nad1|Sp\nMAAAAAAAAAAAAAAAAAAAAA\n\
                    >plastid|rbcL|Sp\nMCCCCCCCCCCCCCCCCCCCCC\n";
        let panel = Panel::parse(text, 6, &[]).unwrap();
        let mut forward = GeneTally::new(panel.gene_count());
        let mut reversed = GeneTally::new(panel.gene_count());
        let mut both = vec![0u64; panel.gene_count()];
        forward.add(&panel, 0, Some("mitochondrion"), [0, 0, 2].into_iter(), |_| {});
        reversed.add(&panel, 0, Some("mitochondrion"), [0, 0, 1, 1].into_iter(), |gene| {
            both[gene] += u64::from(forward.last_record[gene] == Some(0));
        });
        forward.add(&panel, 1, Some("mitochondrion"), [0, 1].into_iter(), |_| {});
        reversed.add(&panel, 1, Some("plastid"), [2].into_iter(), |gene| {
            both[gene] += u64::from(forward.last_record[gene] == Some(1));
        });
        let counts = cluster_gene_counts(&panel, &forward, &reversed, &both);
        assert_eq!(counts[0].family, "cox1");
        assert_eq!(counts[0].forward_stretches, 3);
        assert_eq!(counts[0].forward_records, 2);
        assert_eq!(counts[0].reversed_stretches, 2);
        assert_eq!(counts[0].reversed_records, 1);
        assert_eq!(counts[0].both_orientation_records, 1);
        assert_eq!(counts[1].forward_stretches, 1);
        assert_eq!(counts[1].reversed_stretches, 2);
        assert_eq!(counts[1].reversed_records, 1);
        assert_eq!(counts[1].both_orientation_records, 0);
        assert_eq!(counts[2].family, "rbcL");
        assert_eq!(counts[2].forward_records, 0);
        assert_eq!(counts[2].reversed_records, 1);
        assert_eq!(counts[2].both_orientation_records, 0);
        assert_eq!(
            excess_over_control(&forward.stretches, &reversed.stretches),
            [0, 0, 0]
        );
    }

    #[test]
    fn fallback_gene_sets_use_paired_records_and_effective_panel_members() {
        let text = ">mito|cox1|Sp\nMAAAAAAAAAAAAAAAAAAAAA\n\
                    >mito|nad1|Sp\nMAAAAAAAAAAAAAAAAAAAAA\n\
                    >mito|cob|Sp\nMAAAAAAAAAAAAAAAAAAAAA\n";
        let panel = Panel::parse(text, 6, &[]).unwrap();
        let mut audit = WholeReadAudit::new(panel.gene_count());
        let mt = "mitochondrion";
        audit.add(&panel, WholeReadEvidence {
            forward: Some((mt, vec![0, 0, 1, 1])),
            reversed: Some((mt, vec![0, 1, 1])),
        });
        audit.add(&panel, WholeReadEvidence {
            forward: Some((mt, vec![0, 0, 0])),
            reversed: None,
        });
        audit.add(&panel, WholeReadEvidence {
            forward: None,
            reversed: Some((mt, vec![2, 2])),
        });
        let report = audit.report(&panel, &ORGANELLES, 2);
        let cox1 = report.counts.iter().find(|c| c.family == "cox1").unwrap();
        assert_eq!((cox1.forward_records, cox1.reversed_records, cox1.both_orientation_records), (2, 1, 1));
        let mt = &report.gene_set_evidence[0];
        assert_eq!(mt.panel_families, 3);
        assert_eq!(mt.observed_forward_families, ["cox1", "nad1"]);
        assert_eq!(mt.supported_families, ["cox1"]);
        assert_eq!(mt.support_fraction, Some(1.0 / 3.0));
        assert_eq!(report.gene_set_evidence[1].support_fraction, None);
    }

    #[test]
    fn a_gene_counts_only_beyond_its_reversed_control() {
        // Acipenser ruthenus 332x: nad6, nad4l, nad2, atp8, nad4 forward against reversed
        let fwd = [52, 17, 6, 3, 3];
        let rev = [97, 4, 0, 3, 12];
        assert_eq!(excess_over_control(&fwd, &rev), vec![0, 13, 6, 0, 0]);
        // a mitochondrial gene with a chance background still counts its excess
        assert_eq!(excess_over_control(&[83, 54, 2], &[40, 39, 0]), vec![43, 0, 2]);
        // exactly twice the control: the excess equals the background
        assert_eq!(excess_over_control(&[10], &[5]), vec![5]);
    }

    #[test]
    fn a_class_that_counts_reversed_too_seeds_nothing() {
        let p = PanelParams::default();
        let none = class(0, 0);
        // a mitochondrial cluster: many genes forwards, a few chance ones reversed (Canis lupus 332x)
        let seeds = |f: (&ClassReport, f64), r: (&ClassReport, f64), span: f64, p: &PanelParams| {
            class_seeds(f, r, span, 14, 0.0, p)
        };
        assert!(seeds((&class(12, 4226), 4.17), (&class(3, 12), 0.01), 18_910.0, &p));
        // Acipenser ruthenus 70x: 7 genes at 0.47 forwards, 9 reversed at the same density
        assert!(!seeds((&class(7, 136), 0.47), (&class(9, 140), 0.49), 52_337.0, &p));
        // reversed genes without the density do not count, and do not stop it
        assert!(seeds((&class(7, 136), 0.47), (&class(9, 20), 0.07), 52_337.0, &p));
        // the forward class must count, and the cluster stand for enough sequence
        assert!(!seeds((&class(4, 400), 2.0), (&none, 0.0), 52_337.0, &p));
        assert!(!seeds((&class(10, 400), 0.2), (&none, 0.0), 52_337.0, &p));
        assert!(!seeds((&class(5, 762), 2.14), (&none, 0.0), 23.0, &p));
    }

    #[test]
    fn a_mitochondrial_cluster_far_deeper_than_a_spread_one_is_a_repeat() {
        // Larix sibirica: 42,495x beside the 83x cluster its genes' spread seeds
        assert_eq!(repeat_of_spread_mitochondrion(42_495.0, false, &[83.0]), Some(83.0));
        // the mitochondrion's own repeats: Juncus bufonius 1,878x beside 939x, Rubus caesius 1,448x beside 470x
        assert_eq!(repeat_of_spread_mitochondrion(1_878.0, false, &[939.0]), None);
        assert_eq!(repeat_of_spread_mitochondrion(1_448.0, false, &[470.0]), None);
        // a cluster that spreads itself stays, and none without a spread cluster to weigh against
        assert_eq!(repeat_of_spread_mitochondrion(42_495.0, true, &[83.0]), None);
        assert_eq!(repeat_of_spread_mitochondrion(42_495.0, false, &[]), None);
        // weighed against the shallowest spread cluster
        assert_eq!(repeat_of_spread_mitochondrion(5_000.0, false, &[790.0, 83.0]), Some(83.0));
    }

    #[test]
    fn a_class_seeded_alone_elsewhere_is_no_seed_of_a_mixed_cluster() {
        // Convolvulus arvensis: plastid clusters of their own, the 470x mitochondrial cluster
        // counting plastid insertions too
        let mut mixed = vec!["mitochondrion", "plastid"];
        assert_eq!(insertion_calls(&mut mixed, &["plastid"], 38, None), vec!["plastid"]);
        assert_eq!(mixed, vec!["mitochondrion"]);
        // no cluster of its own: both stay
        let mut mixed = vec!["mitochondrion", "plastid"];
        assert!(insertion_calls(&mut mixed, &[], 38, None).is_empty());
        assert_eq!(mixed.len(), 2);
        // a cluster of one class keeps it
        let mut own = vec!["plastid"];
        assert!(insertion_calls(&mut own, &["plastid"], 0, None).is_empty());
        assert_eq!(own, vec!["plastid"]);
    }

    #[test]
    fn stronger_mitochondrial_gene_evidence_survives_a_reciprocal_insertion_call() {
        // Misopates: mixed cluster 5 has 38 mt and 9 pt genes; pure cluster 6 has 17 mt genes.
        let both = ["mitochondrion", "plastid"];
        for (pure, strongest_mt, expected) in [
            (&both[..], 17, &both[1..]),
            (&both[..], 38, &both[..]),
            (&both[..], 41, &both[..]),
            (&both[..1], 17, &both[..1]),
        ] {
            let mut mixed = both.to_vec();
            assert_eq!(insertion_calls(&mut mixed, pure, 38, Some(strongest_mt)), expected);
            assert_eq!(mixed, both.into_iter().filter(|o| !expected.contains(o)).collect::<Vec<_>>());
        }
    }

    #[test]
    fn rejected_repeat_cannot_veto_mixed_mitochondrial_seeds() {
        let mt = "mitochondrion";
        let pt = "plastid";
        let rows = [(&[pt][..], 0, 400.0, false), (&[mt], 17, 100.0, true),
                    (&[mt, pt], 25, 200.0, false), (&[mt], 30, 2000.0, false)];
        for order in [[0, 1, 2, 3], [3, 2, 1, 0]] {
            let (alone, ceiling) = pure_seed_evidence(order.into_iter().map(|i| {
                let (calls, genes, depth, spread) = rows[i];
                (calls, genes, repeat_of_spread_mitochondrion(depth, spread, &[100.0]))
            }));
            let mut mixed = rows[2].0.to_vec();
            insertion_calls(&mut mixed, &alone, rows[2].1, ceiling);
            assert_eq!(mixed, [mt]);
            assert_eq!(ceiling, Some(17));
        }
    }

    #[test]
    fn a_near_complete_gene_set_seeds_at_a_diluted_density() {
        let p = PanelParams::default();
        let none = class(0, 0);
        // Carex laevigata 664x: 34 of 42 mitochondrial genes at 0.195, plastid insertions 0.063
        assert!(class_seeds((&class(34, 584), 0.195), (&none, 0.0), 2_911_120.0, 42, 0.063, &p));
        // the same density with a partial gene set does not
        assert!(!class_seeds((&class(25, 584), 0.195), (&none, 0.0), 2_911_120.0, 42, 0.063, &p));
        // plastid insertions in a mitochondrial cluster: 23 of 70 genes, below the mitochondrion's
        assert!(!class_seeds((&class(23, 849), 0.283), (&none, 0.0), 542_570.0, 70, 1.2, &p));
        // nearly complete but not twice the other class's density
        assert!(!class_seeds((&class(34, 584), 0.195), (&none, 0.0), 2_911_120.0, 42, 0.12, &p));
        // too thin even for a near-complete set, or counting reversed too
        assert!(!class_seeds((&class(34, 100), 0.05), (&none, 0.0), 2_911_120.0, 42, 0.0, &p));
        assert!(!class_seeds((&class(34, 584), 0.195), (&class(9, 900), 0.4), 2_911_120.0, 42, 0.0, &p));
    }

    #[test]
    fn a_large_mitochondrion_seeds_by_the_spread_of_its_genes() {
        let p = PanelParams::default();
        let none = class(0, 0);
        // Silene noctiflora 35x: 22 genes at 0.066 per read over 5.8 Mb, reads 9.3 kb
        assert!(!class_seeds((&class(22, 198), 0.066), (&none, 0.0), 5_786_754.0, 42, 0.003, &p));
        assert!(spread_mitochondrion_seeds((&class(22, 198), 0.066), (&none, 0.0), 5_786_754.0, 9_261.0, true, &p));
        // Larix sibirica 83x: 26 genes at 0.052 over 13.2 Mb, reads 13.6 kb
        assert!(spread_mitochondrion_seeds((&class(26, 156), 0.052), (&none, 0.0), 13_224_071.0, 13_550.0, true, &p));
        // the Larix 42,495x repeat: 5 genes at 0.56 over 9.3 kb would give 8.0 once each
        assert!(!spread_mitochondrion_seeds((&class(5, 1680), 0.56), (&none, 0.0), 9_347.0, 15_003.0, true, &p));
        // too few genes, or counting reversed too
        assert!(!spread_mitochondrion_seeds((&class(4, 198), 0.066), (&none, 0.0), 5_786_754.0, 9_261.0, true, &p));
        assert!(!spread_mitochondrion_seeds((&class(22, 198), 0.066), (&class(22, 198), 0.066), 5_786_754.0, 9_261.0, true, &p));
        // a nuclear cluster, however its NUMTs spread: beyond the largest mitochondria
        assert!(!spread_mitochondrion_seeds((&class(30, 300), 0.1), (&none, 0.0), 400_000_000.0, 15_000.0, true, &p));
        // Musa hybrid 197x and Amborella trichopoda 790x pass too (they seed by `class_seeds` anyway)
        assert!(spread_mitochondrion_seeds((&class(37, 2000), 0.667), (&none, 0.0), 1_062_304.0, 13_858.0, true, &p));
        assert!(spread_mitochondrion_seeds((&class(41, 6588), 2.196), (&none, 0.0), 3_377_292.0, 23_312.0, true, &p));
        // never for the animal panel: Athalia rosae 21x, 12 genes over 2.5 Mb, its mitochondrion 16 kb
        assert!(spread_mitochondrion_seeds((&class(12, 411), 0.137), (&none, 0.0), 2_481_533.0, 13_000.0, true, &p));
        assert!(!spread_mitochondrion_seeds((&class(12, 411), 0.137), (&none, 0.0), 2_481_533.0, 13_000.0, false, &p));
    }

    fn scan(seeds: &[(&'static str, usize, usize)]) -> WholeReadScan {
        WholeReadScan {
            organelles: seeds.iter().map(|x| x.0).collect(),
            reads: 1000,
            bases: 10_000_000,
            seed_reads: seeds.iter().map(|&(o, n, _)| (o, n)).collect(),
            gene_supported_crops: None,
            recovered_cohorts: FxHashMap::default(),
            seed_reads_above_gate: seeds.iter().map(|&(o, _, a)| (o, a)).collect(),
            seed_reads_at_gate_depth: seeds.iter().map(|&(o, _, a)| (o, a)).collect(),
            gate_without_nucleus: false,
            seconds: 0.0,
            paired_gene_evidence: None,
        }
    }

    #[test]
    fn shallow_is_at_most_half_the_seeds_above_the_gate() {
        // Orcinus orca: the mitochondrion no deeper than the nucleus, no seed above the gate
        assert!(scan(&[("mitochondrion", 19, 0)]).shallow());
        // exactly half: shallow
        assert!(scan(&[("mitochondrion", 20, 10)]).shallow());
        // Acanthosoma haemorrhoidale: deep, its seeds above the gate, only its clusters called none
        assert!(!scan(&[("mitochondrion", 20, 11)]).shallow());
        // no seeds: nothing to judge
        assert!(!scan(&[("mitochondrion", 0, 0)]).shallow());
        // any shallow organelle makes the scan shallow
        assert!(scan(&[("mitochondrion", 20, 20), ("plastid", 4, 1)]).shallow());
        // a gate without a nucleus judges nothing: Gliophorus irrigatus, 13 of 21 above it
        let mut s = scan(&[("mitochondrion", 21, 13)]);
        assert!(!s.shallow());
        s.gate_without_nucleus = true;
        assert!(s.shallow());
        // still nothing to judge without seeds
        let mut s = scan(&[("mitochondrion", 0, 0)]);
        s.gate_without_nucleus = true;
        assert!(!s.shallow());
        // Ceratobasidium cereale: no seed uniformly above the gate, most at its depth by median
        let mut s = scan(&[("mitochondrion", 84, 0)]);
        assert!(s.shallow());
        s.seed_reads_at_gate_depth.insert("mitochondrion", 60);
        assert!(!s.shallow());
        // but not where the gate has no nucleus to judge against
        s.gate_without_nucleus = true;
        assert!(s.shallow());
        // half at its depth by median is still shallow
        let mut s = scan(&[("mitochondrion", 84, 0)]);
        s.seed_reads_at_gate_depth.insert("mitochondrion", 42);
        assert!(s.shallow());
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

    /// Reads of 3 kb every `step` bases along `genome`, as FASTA.
    fn tiled(genome: &[u8], step: usize, tag: &str) -> String {
        (0..genome.len() - 3000)
            .step_by(step)
            .enumerate()
            .map(|(i, st)| {
                format!(">{tag}{i}\n{}\n", std::str::from_utf8(&genome[st..st + 3000]).unwrap())
            })
            .collect()
    }

    #[test]
    fn a_partly_nuclear_seed_read_is_judged_on_its_seed() {
        // nucleus at 30x, organelle at 300x; a read of 3 kb of each, its seed the organelle half
        let nuclear = pseudo_random(200_000, 33);
        let organelle = pseudo_random(20_000, 7);
        let dir = std::env::temp_dir().join(format!("ovasm-seed-gate-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        std::fs::write(&fa, tiled(&nuclear, 100, "n") + &tiled(&organelle, 10, "m")).unwrap();
        let gate = DepthGate::long_reads(&[fa]).unwrap();
        let read: Vec<u8> = [&organelle[8000..11_000], &nuclear[50_000..53_000]].concat();
        assert!(
            !gate.profile(&read).is_some_and(|d| d.organelle_like),
            "the whole read is half nuclear"
        );
        let labels = |crop: &[u8]| {
            let (admitted, above, at_depth, _) = whole_read_seed_depth(&gate, crop);
            (admitted, above, at_depth)
        };
        assert_eq!(labels(&read[..3000]), (true, true, true));
        assert_eq!(labels(&read[3000..6000]), (true, false, false));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn c25_fallback_crops_use_conservative_depth() {
        let dir = std::env::temp_dir().join(format!("ovasm-poly-protein-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let path = dir.join("reads.fa");
        let seqs = [31, 41, 51].map(|seed| pseudo_random(7_000, seed));
        let mut reads = String::new();
        for (i, (seq, copies)) in seqs.iter().zip([45, 66, 150]).enumerate() {
            for copy in 0..copies {
                reads.push_str(&format!(">{i}-{copy}
{}
", std::str::from_utf8(seq).unwrap()));
            }
        }
        std::fs::write(&path, reads).unwrap();
        let mut gate = DepthGate::long_reads(&[path]).unwrap();
        gate.set_nuclear_depth(48, "reads");
        gate.report.single_copy_peak_depth = Some(13);
        let [nuclear, ambiguous, deep] = &seqs;
        assert_eq!(gate.organelle_min_depth, 144.0);
        assert_eq!(gate.median_depth(nuclear), Some(45.0));
        assert_eq!(gate.median_depth(ambiguous), Some(66.0));
        assert_eq!(whole_read_seed_depth(&gate, ambiguous), (false, false, false, Some(66.0)));
        assert_eq!(whole_read_seed_depth(&gate, deep), (true, true, true, Some(150.0)));

        let mt = "mitochondrion";
        let mut evidence = scan(&[]);
        evidence.gene_supported_crops = Some(FxHashMap::default());
        for crop in (0..100).map(|i| if i < 90 { nuclear } else { ambiguous }) {
            assert!(!evidence.consider_seed(&gate, mt, crop).0);
        }
        assert!((recovery_floor(&gate).unwrap() - 52.8).abs() < 1e-9);
        assert!(!supported_recovery(10, 100));
        assert!(!supported_recovery(50, 100));
        assert!(!supported_recovery(19, 20));
        assert!(supported_recovery(444, 607));
        assert_eq!(evidence.gene_supported_crops.as_ref().unwrap()[mt], 100);
        assert_eq!(evidence.seed_reads[mt], 0);
        assert!(evidence.seed_reads_at_gate_depth.is_empty());
        assert!(evidence.shallow());

        // Even if ten candidates really exceed the conservative threshold, 10/100 is shallow.
        let mut mixed = scan(&[]);
        mixed.gene_supported_crops = Some(FxHashMap::default());
        for _ in 0..90 {
            assert!(!mixed.consider_seed(&gate, mt, nuclear).0);
        }
        for _ in 0..10 {
            assert!(mixed.consider_seed(&gate, mt, deep).0);
        }
        assert_eq!(mixed.gene_supported_crops.as_ref().unwrap()[mt], 100);
        assert_eq!(mixed.seed_reads[mt], 10);
        assert_eq!(mixed.seed_reads_at_gate_depth[mt], 10);
        assert!(mixed.shallow());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn crop_mt_seed_read_widens_clean_revio_and_stops_before_plastid_kmers() {
        let mt_seq = pseudo_random(16_000, 101);
        let empty = rustc_hash::FxHashSet::default();
        // Clean single-gene Revio read (gene at 7000..8000): widens >= 85% of 16 kb = 13,600 bp
        let (a, b) = crop_mt_seed_read(&mt_seq, 7000, 8000, 2000, 0, &empty, &empty, true);
        assert!(b - a >= (0.85 * mt_seq.len() as f64).ceil() as usize, "got {}..{}", a, b);

        // Plastid k-mer on right flank (10_500..12_000): keeps flank=2000 & stops before 10_500
        let mut pt_sample = rustc_hash::FxHashSet::default();
        for (_, km) in crate::kmer::CanonicalKmers::new(&mt_seq[9_200..12_000], 21) {
            pt_sample.insert(km);
        }
        let (a2, b2) = crop_mt_seed_read(&mt_seq, 7000, 8000, 2000, 0, &empty, &pt_sample, true);
        assert_eq!(a2, 5000);
        assert!(b2 <= 9_200, "flank must stop before sample_pt_set at 9200, got {b2}");

        // Plastid genes > 0: keeps flank = 2000 without widening
        let (a3, b3) = crop_mt_seed_read(&mt_seq, 7000, 8000, 2000, 1, &empty, &empty, true);
        assert_eq!((a3, b3), (5000, 10_000));
    }

    #[test]
    fn conserved_mt_reservoir_caps_per_bin_and_vetoes_sample_plastid_crops() {
        let mut res = ConservedMtReservoir::default();
        let mt_seq = pseudo_random(4_000, 202);
        let pt_seq = pseudo_random(4_000, 303);
        for i in 0..700u64 {
            res.offer(
                40.0,
                ConservedMtCandidate {
                    rank: deterministic_rank(i),
                    ordinal: i,
                    median_bits: 40.0f64.to_bits(),
                    short_id: format!("mt_{i}").into_bytes(),
                    lo_pos: 1_000,
                    hi_pos: 2_000,
                    seq: mt_seq.clone(),
                },
            );
        }
        res.offer(
            40.0,
            ConservedMtCandidate {
                rank: 0,
                ordinal: 9999,
                median_bits: 40.0f64.to_bits(),
                short_id: b"pt_bleed".to_vec(),
                lo_pos: 1_000,
                hi_pos: 2_000,
                seq: pt_seq.clone(),
            },
        );
        // Same quarter-log2 bin (40x) is capped at 500
        let drained = res.drain_band(18.0, 100.0);
        assert_eq!(drained.len(), P2_PER_BIN_CAP);

        // Build reservoir with 1 clean mt and 1 sample-plastid read, check veto in emit
        let mut res2 = ConservedMtReservoir::default();
        res2.offer(
            40.0,
            ConservedMtCandidate {
                rank: 1,
                ordinal: 1,
                median_bits: 40.0f64.to_bits(),
                short_id: b"clean_mt".to_vec(),
                lo_pos: 1_000,
                hi_pos: 2_000,
                seq: mt_seq,
            },
        );
        res2.offer(
            40.0,
            ConservedMtCandidate {
                rank: 2,
                ordinal: 2,
                median_bits: 40.0f64.to_bits(),
                short_id: b"carex_pt".to_vec(),
                lo_pos: 1_000,
                hi_pos: 2_000,
                seq: pt_seq.clone(),
            },
        );
        let mut sample_pt = rustc_hash::FxHashSet::default();
        for (_, km) in crate::kmer::CanonicalKmers::new(&pt_seq, 21) {
            sample_pt.insert(km);
        }
        let dir = std::env::temp_dir().join(format!("ovasm-p2-res-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mt_fa = dir.join("mt.fasta");
        let empty_ids = rustc_hash::FxHashSet::default();
        let empty_pt = rustc_hash::FxHashSet::default();
        let (n, _) = emit_conserved_mt_seeds_from_reservoir(
            res2,
            &empty_ids,
            40.0,
            2000,
            &empty_pt,
            &sample_pt,
            &mt_fa,
        )
        .unwrap();
        assert_eq!(n, 1);
        let fa_txt = std::fs::read_to_string(&mt_fa).unwrap();
        assert!(fa_txt.contains(">clean_mt"));
        assert!(!fa_txt.contains(">carex_pt"));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn trim_chimeric_mt_seed_tails_cuts_singleton_chimera_at_breakpoint() {
        let mt = pseudo_random(6_000, 777);
        let repeat_unit = pseudo_random(250, 888);
        let chimera_tail: Vec<u8> = repeat_unit.iter().copied().cycle().take(2_000).collect();
        let mut chimera_seq = mt[..4_000].to_vec();
        chimera_seq.extend_from_slice(&chimera_tail);

        let mut crops: Vec<MtSeedCrop> = (0..15)
            .map(|i| MtSeedCrop {
                short_id: format!("clean_{i}").into_bytes(),
                tag: "cluster=1".to_string(),
                orig_start: 0,
                core_lo: 1_000,
                core_hi: 2_000,
                seq: mt.clone(),
            })
            .collect();
        crops.push(MtSeedCrop {
            short_id: b"chimera".to_vec(),
            tag: "rna_conserved=true".to_string(),
            orig_start: 100,
            core_lo: 1_000,
            core_hi: 2_000,
            seq: chimera_seq,
        });

        let (tails, dropped_bp) = trim_chimeric_mt_seed_tails(&mut crops);
        assert_eq!(tails, 1);
        assert!(dropped_bp >= 1_900 && dropped_bp <= 2_100, "dropped_bp={dropped_bp}");
        for crop in &crops[..15] {
            assert_eq!(crop.seq.len(), 6_000);
        }
        let trimmed = &crops[15];
        assert!(
            (3_950..=4_050).contains(&trimmed.seq.len()),
            "unexpected trimmed len {}",
            trimmed.seq.len()
        );
        assert_eq!(trimmed.orig_start, 100);
        assert_eq!(trimmed.seq, mt[..trimmed.seq.len()]);
    }

    #[test]
    fn trim_chimeric_mt_seed_tails_preserves_low_depth_and_tapered_flanks() {
        let rare_seq = pseudo_random(6_000, 111);
        let low_full = pseudo_random(6_000, 222);
        let tapered = pseudo_random(6_000, 333);
        let filler = pseudo_random(4_000, 444);

        let mut crops = Vec::new();
        // Rare single-read locus: count == 1 everywhere -> untouched.
        crops.push(MtSeedCrop {
            short_id: b"rare".to_vec(),
            tag: "cluster=1".to_string(),
            orig_start: 0,
            core_lo: 2_000,
            core_hi: 3_000,
            seq: rare_seq.clone(),
        });
        // Low-depth locus (4 overlapping reads; one extends 2 kb further -> interior 4 < 10).
        for i in 0..3 {
            crops.push(MtSeedCrop {
                short_id: format!("low_{i}").into_bytes(),
                tag: "cluster=1".to_string(),
                orig_start: 0,
                core_lo: 1_000,
                core_hi: 2_000,
                seq: low_full[..4_000].to_vec(),
            });
        }
        crops.push(MtSeedCrop {
            short_id: b"low_ext".to_vec(),
            tag: "cluster=1".to_string(),
            orig_start: 0,
            core_lo: 1_000,
            core_hi: 2_000,
            seq: low_full.clone(),
        });
        // High-depth locus with a gradually tapering 2-read shoulder between core (10x) and tip (1x).
        for i in 0..8 {
            crops.push(MtSeedCrop {
                short_id: format!("tap_core_{i}").into_bytes(),
                tag: "cluster=1".to_string(),
                orig_start: 0,
                core_lo: 1_000,
                core_hi: 2_000,
                seq: tapered[..3_000].to_vec(),
            });
        }
        for i in 0..2 {
            crops.push(MtSeedCrop {
                short_id: format!("tap_mid_{i}").into_bytes(),
                tag: "cluster=1".to_string(),
                orig_start: 0,
                core_lo: 1_000,
                core_hi: 2_000,
                seq: tapered[..4_000].to_vec(),
            });
        }
        crops.push(MtSeedCrop {
            short_id: b"tap_tip".to_vec(),
            tag: "cluster=1".to_string(),
            orig_start: 0,
            core_lo: 1_000,
            core_hi: 2_000,
            seq: tapered.clone(),
        });
        crops.push(MtSeedCrop {
            short_id: b"filler".to_vec(),
            tag: "cluster=1".to_string(),
            orig_start: 0,
            core_lo: 1_000,
            core_hi: 2_000,
            seq: filler,
        });

        let orig_lens: Vec<usize> = crops.iter().map(|c| c.seq.len()).collect();
        let (tails, dropped_bp) = trim_chimeric_mt_seed_tails(&mut crops);
        assert_eq!(tails, 0);
        assert_eq!(dropped_bp, 0);
        let new_lens: Vec<usize> = crops.iter().map(|c| c.seq.len()).collect();
        assert_eq!(new_lens, orig_lens);
    }

    #[test]
    fn trim_chimeric_mt_seed_tails_trims_both_ends_and_protects_core() {
        let mt_mid = pseudo_random(4_000, 999);
        let left_chim = pseudo_random(2_000, 123);
        let right_chim = pseudo_random(2_000, 456);
        let chim_full = [left_chim.as_slice(), mt_mid.as_slice(), right_chim.as_slice()].concat();

        let mut crops: Vec<MtSeedCrop> = (0..12)
            .map(|i| MtSeedCrop {
                short_id: format!("mid_{i}").into_bytes(),
                tag: "cluster=1".to_string(),
                orig_start: 0,
                core_lo: 1_500,
                core_hi: 2_500,
                seq: mt_mid.clone(),
            })
            .collect();
        let orig_core = chim_full[3_500..4_500].to_vec();
        crops.push(MtSeedCrop {
            short_id: b"both_chim".to_vec(),
            tag: "rna_conserved=true".to_string(),
            orig_start: 500,
            core_lo: 3_500,
            core_hi: 4_500,
            seq: chim_full.clone(),
        });

        // Also test core clamping: even when a chimera boundary sits past core_lo, core is kept.
        let mut clamp_crops: Vec<MtSeedCrop> = (0..12)
            .map(|i| MtSeedCrop {
                short_id: format!("clamp_mid_{i}").into_bytes(),
                tag: "cluster=1".to_string(),
                orig_start: 0,
                core_lo: 1_500,
                core_hi: 2_500,
                seq: mt_mid.clone(),
            })
            .collect();
        clamp_crops.push(MtSeedCrop {
            short_id: b"clamped".to_vec(),
            tag: "cluster=1".to_string(),
            orig_start: 0,
            core_lo: 1_200,
            core_hi: 4_500,
            seq: chim_full,
        });

        let (tails, _) = trim_chimeric_mt_seed_tails(&mut crops);
        assert_eq!(tails, 2);
        let c = &crops[12];
        assert!(
            (3_900..=4_100).contains(&c.seq.len()),
            "expected ~4000 bp kept, got {}",
            c.seq.len()
        );
        assert!(
            (2_450..=2_550).contains(&c.orig_start),
            "expected orig_start ~2500, got {}",
            c.orig_start
        );
        assert_eq!(c.core_hi - c.core_lo, 1_000);
        assert_eq!(&c.seq[c.core_lo..c.core_hi], orig_core.as_slice());

        let (clamp_tails, _) = trim_chimeric_mt_seed_tails(&mut clamp_crops);
        assert_eq!(clamp_tails, 2);
        let cc = &clamp_crops[12];
        assert!(cc.orig_start <= 1_200, "core_lo=1200 was violated: orig_start={}", cc.orig_start);
        assert_eq!(cc.core_lo, 1_200 - cc.orig_start);
    }
}
