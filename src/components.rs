//! Stage 2b: which connected components of an assembly graph are the target organelle
//! (`ovasm assemble filter`).
//!
//! Reads pooled from depth clusters (`ovasm find discover`) can hold nuclear high-copy sequence
//! that shares the organelle's depth cluster, and the other organelle's reads; both assemble
//! into components of their own beside the organelle's. Each component gets its total length,
//! its length-weighted mean depth and the panel genes its segments encode (the `find classify`
//! machinery on assembled sequence: one stop-free stretch is enough for a gene here, a read
//! set needs two). The component with the most target genes is the reference. A component is
//! kept when it is the reference, when it holds target genes at a depth that is not far below
//! the reference's, or when it holds no genes and its depth is close to the reference's (the
//! small circles of a multi-chromosome mitochondrion may hold no panel gene at all); it is
//! removed when its genes are the other organelle's or when its depth is elsewhere. Optional
//! original-read context can exclude an unmarked component when every associated read
//! favors nuclear context and those reads cover its full sequence. Missing, shared and
//! unresolved evidence leaves the original rule unchanged. Every component is in the report
//! with its length, depth, genes and the reason.
//!
//! The thresholds were set on cases whose published genomes had been seen (see
//! `ComponentParams`); they are not validated on unseen data.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use anyhow::{bail, Context, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

use crate::evidence::parse_gfa;
use crate::panel::{sequence_genes, Panel, PanelParams};
use crate::seed_detect_cli::first_round::{ComponentSignal, ShortGuard};

/// The factors come from graphs whose published genomes had been seen (v3 holdout and two
/// later Oatk species, reads pooled from seeds and depth clusters), not from unseen data.
#[derive(Debug, Clone, Serialize)]
pub struct ComponentParams {
    /// Original-read context evidence. Without it the existing panel/depth rule applies.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub read_origins: Option<PathBuf>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub out_assigned_gfa: Option<PathBuf>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub out_unassigned_gfa: Option<PathBuf>,
    /// An independent component with only the other organelle's genes is excluded. Target
    /// genes, including a single one, prevent this stricter call; gene-free components still
    /// use the depth rule. Enabled only by the multichrom primary-sequence profile.
    #[serde(skip_serializing_if = "is_false")]
    pub reject_other_only: bool,
    /// When the reference component is closed (every segment end linked), a component is
    /// excluded whose target genes are all on the reference already, none included: animal and
    /// fungal mitochondria after more than one protein-seed recruitment pass (`run`,
    /// `protein_seed_passes`). The later passes go into the nucleus through organelle-derived
    /// inserts and their repeats, which assemble beside the closed chromosome at its depth or
    /// above it (PMAT2 benchmark, ps-c08cf22, 47 graphs: Aporia crataegi a 98 kb component at
    /// 25x with nad2 and nad4l beside the 15.1 kb circle at 34x, Nemoura dubitans a 51 kb one at
    /// 100-167x without genes beside the 15.7 kb circle at 70x; none of the removed sequence on
    /// the published genome). A component with a gene the reference lacks stays (the circles of
    /// a multi-chromosome mitochondrion carry different genes); so does all when the reference
    /// is open, as a gene-free piece may then be the rest of the chromosome.
    #[serde(skip_serializing_if = "is_false")]
    pub reject_beside_closed_reference: bool,
    /// The safety net of the runs no other filter covers (`run` from seeds or protein seeds):
    /// a component that is mostly nuclear rDNA (`is_rdna_array`) goes, whatever its genes; one
    /// with a target gene stays unless nuclear rDNA, depth and gene content together identify an
    /// isolated fragment beside a closed reference. One without stays, reason "gene_free", unless it is a
    /// copy of the other organelle (`min_other_genes` of its genes), holds nuclear-type rRNA
    /// (`NUCLEAR_RDNA_MIN_BP`) or its depth is above `depth_factor` times the reference's (when
    /// `judge_depth`). A gene-free component below the reference's depth stays too, reason
    /// "gene_free_shallow": the net judges what the graph shows, and shallow real chromosome
    /// pieces (Carex depauperata mt, three pieces at 0.24-0.25 of the depth, 97-99.9% of them in
    /// the DToL MITO) would otherwise leave the graph users read. What the net removes is written
    /// to `components.excluded.gfa` beside the report. Gene-free chromosomes are real parts of
    /// mitochondria (Silene noctiflora, Larix: several of 9-20 chromosomes without a protein
    /// gene), so having no gene is no reason to go. Ulmus glabra (HiFi, before the seed copy
    /// rule): the nuclear 45S rDNA array, 10.4 kb at 86-106x, entered the plastid output as a
    /// component of its own (11,584 bp, 11,348 of them nuclear rDNA); the 240 bp ndhD-like
    /// stretch of the unit is a plastid gene to the panel, so it is the rRNA that excludes it.
    #[serde(skip_serializing_if = "is_false")]
    pub gene_free_safety_net: bool,
    /// Components that the gene rules leave are judged on depth against the reference
    /// (`depth_factor`, `gene_depth_factor`). Off where the target is no deeper than the nucleus
    /// in these reads (protein seeds from the whole-read scan, recruited without the depth gate):
    /// depth then does not tell the organelle from the nucleus, and the target's own pieces sit at
    /// a few reads each, so a shallow part of it would go as "depth below the reference".
    #[serde(skip_serializing_if = "is_true")]
    pub judge_depth: bool,
    /// Where no component is the target's (none holds more target genes than the other
    /// organelle's), still remove those whose genes are the other organelle's
    /// (`min_other_genes`, twice the target's), rather than keep every component.
    pub reject_other_without_reference: bool,
    /// A component without genes is kept when its depth is within this factor of the
    /// reference's, either way. Components without genes that are in no published genome sat
    /// at 0.09-0.45 of the reference depth (0.45: a 14.5 kb circle beside the Climacium
    /// mitochondrion) and at 2.5-3.3 times it (the nuclear rDNA unit, a 12.4 kb circle, beside
    /// the Ulota plastome). No published component was without genes in these graphs; those
    /// with genes sat at 0.51-1.36 (0.51: a 19 kb circle of the ten Galeopsis has).
    pub depth_factor: f64,
    /// A component with target genes is kept unless the reference is more than this many times
    /// deeper: organelle-derived sequence in the nuclear genome holds organelle genes too, one
    /// gene at 0.10-0.28 of the reference depth in the Climacium and Luzula mitochondrial
    /// graphs, against 0.51 and more for the published components.
    pub gene_depth_factor: f64,
    /// Genes of the other organelle that make a component the other organelle's, when they
    /// are also at least twice its target genes (the margin of `find classify`'s calls). Fewer are
    /// what organelle-derived inserts leave (plastid genes in a mitochondrial chromosome).
    pub min_other_genes: usize,
    /// Amino-acid k-mer length, shortest stop-free stretch and shared k-mers per stretch of
    /// the gene search (as in `ovasm find classify`).
    pub k: usize,
    pub min_orf: usize,
    pub min_hits: u32,
}

impl Default for ComponentParams {
    fn default() -> Self {
        Self {
            read_origins: None,
            out_assigned_gfa: None,
            out_unassigned_gfa: None,
            reject_other_only: false,
            reject_beside_closed_reference: false,
            gene_free_safety_net: false,
            judge_depth: true,
            reject_other_without_reference: false,
            depth_factor: 2.0,
            gene_depth_factor: 2.5,
            min_other_genes: 5,
            k: 6,
            min_orf: 80,
            min_hits: 5,
        }
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct SegmentOrigin {
    pub segment: String,
    #[serde(skip_serializing)]
    pub sequence: String,
    pub associated_reads: u64,
    pub nuclear_context_reads: u64,
    pub periodic_compatible_reads: u64,
    pub unresolved_reads: u64,
    pub nuclear_covered_intervals: Vec<(usize, usize)>,
}

impl SegmentOrigin {
    fn nuclear_only(&self) -> Result<bool> {
        if self.associated_reads
            != self.nuclear_context_reads + self.periodic_compatible_reads + self.unresolved_reads
        {
            bail!("read-origin counts disagree for {}", self.segment);
        }
        let mut intervals = self.nuclear_covered_intervals.clone();
        for &(a, b) in &intervals {
            if a >= b || b > self.sequence.len() {
                bail!("read-origin interval outside {}", self.segment);
            }
        }
        intervals.sort_unstable();
        let mut end = 0;
        for (a, b) in intervals {
            if a > end {
                return Ok(false);
            }
            end = end.max(b);
        }
        Ok(self.associated_reads > 0
            && self.nuclear_context_reads == self.associated_reads
            && end == self.sequence.len())
    }
}

#[derive(Deserialize)]
struct ReadOrigins {
    schema: String,
    original_reads: String,
    scanned_reads: u64,
    scope: String,
    segments: Vec<SegmentOrigin>,
}

#[derive(Serialize)]
pub struct ReadOriginInput {
    original_reads: String,
    scanned_reads: u64,
    scope: String,
}

fn is_false(value: &bool) -> bool {
    !*value
}

fn is_zero(value: &usize) -> bool {
    *value == 0
}

fn is_true(value: &bool) -> bool {
    *value
}

/// What the rule looks at in one component.
#[derive(Debug, Clone)]
pub struct Stat {
    pub length: usize,
    pub depth: Option<f64>,
    /// Distinct panel genes of the target organelle and of the other one.
    pub target_genes: usize,
    pub other_genes: usize,
    /// Every end of every segment has a link (a circle, or a graph without a loose end).
    pub closed: bool,
    /// The target genes (names) behind `target_genes`.
    pub target_names: Vec<String>,
    /// Bases in runs of k-mers of the nuclear rDNA reference (`nuclear_rdna_bp`); counted for
    /// `ComponentParams::gene_free_safety_net` only.
    pub nuclear_rdna_bp: usize,
    /// Share of the component's 21-mers in the other organelle's finished sequence, when the
    /// run has it (`run_with_other`); `None` leaves the gene rules as they were.
    pub other_kmer_share: Option<f64>,
}

/// A component is a copy of the other organelle by its genes only when it is also mostly that
/// organelle's sequence, if that sequence is known (`Stat::other_kmer_share`). A mitochondrial
/// stretch holding long MTPTs carries plastid genes but few plastid k-mers: Carex laevigata
/// (freeze-1124-v2) lost a 178,002 bp mitochondrial unitig at the mitochondrion's depth (145.8x
/// against 144.1x) with 13 plastid and no mitochondrial panel genes, 6.7% of its 21-mers in the
/// plastid, as "other_organelle_copy"; a leaked plastome or plastid piece shares nearly all.
pub const OTHER_COPY_MIN_KMER_SHARE: f64 = 0.5;

fn other_organelle_copy(s: &Stat, p: &ComponentParams) -> bool {
    s.other_genes >= p.min_other_genes
        && s.other_kmer_share.map_or(true, |f| f >= OTHER_COPY_MIN_KMER_SHARE)
}

/// Nuclear rDNA bases (`nuclear_rdna_bp`) that make a component hold nuclear-type rRNA. The
/// organelles' own rRNA genes (bacterial type) share a few short motifs with it: at most
/// NUCLEAR_RDNA_MAX_ORGANELLE_BP measured in the 26 HiFi plants' graphs; a nuclear rDNA unit
/// gives thousands.
pub const NUCLEAR_RDNA_MIN_BP: usize = 1_000;
/// k of the nuclear rDNA match: long enough that bacterial-type rRNA shares only short motifs.
const NUCLEAR_RDNA_K: usize = 21;
/// One nuclear 45S rDNA unit (18S-5.8S-26S with its spacers): Ulmus glabra, assembled by ovasm
/// from PRJEB73639 HiFi reads (the 10,362 bp circle beside the plastid, 366e052). Land-plant
/// nuclear rRNA genes are conserved enough for 21-mers across the land plants; animal and fungal
/// ones match in the most conserved stretches of 18S and 28S only.
const NUCLEAR_RDNA: &str = include_str!("../data/nuclear_rdna.fa");

fn nuclear_rdna_kmers() -> &'static FxHashSet<u64> {
    static SET: std::sync::OnceLock<FxHashSet<u64>> = std::sync::OnceLock::new();
    SET.get_or_init(|| {
        let seq: Vec<u8> = NUCLEAR_RDNA
            .lines()
            .filter(|l| !l.starts_with('>'))
            .flat_map(|l| l.trim().bytes())
            .collect();
        crate::kmer::CanonicalKmers::new(&seq, NUCLEAR_RDNA_K).map(|(_, k)| k).collect()
    })
}

/// Bases of `seq` in runs of k-mers of the nuclear rDNA reference.
pub fn nuclear_rdna_bp(seq: &[u8]) -> usize {
    let set = nuclear_rdna_kmers();
    let (mut bp, mut run_end) = (0usize, 0usize);
    for (pos, kmer) in crate::kmer::CanonicalKmers::new(seq, NUCLEAR_RDNA_K) {
        if set.contains(&kmer) {
            let end = pos + NUCLEAR_RDNA_K;
            bp += end - run_end.max(pos);
            run_end = end;
        }
    }
    bp
}

/// A component that is a nuclear rDNA array: at least `NUCLEAR_RDNA_MIN_BP` of nuclear rDNA, and
/// at least half of its bases. Organelle chromosomes hold no such stretch of it, so this holds
/// whatever genes the panel finds (a 45S unit may carry an organelle-like stretch).
fn is_rdna_array(s: &Stat) -> bool {
    s.nuclear_rdna_bp >= NUCLEAR_RDNA_MIN_BP && 2 * s.nuclear_rdna_bp >= s.length
}

/// The safety net's call on a component other than the reference
/// (`ComponentParams::gene_free_safety_net`).
fn safety_net_call(s: &Stat, reference: &Stat, p: &ComponentParams) -> (bool, &'static str) {
    if is_rdna_array(s) {
        return (false, "nuclear_rrna");
    }
    if s.target_genes > 0 {
        // A long 45S spacer can make the rDNA minority sequence. Require independent
        // evidence before excluding such a component, and preserve new organelle genes.
        if reference.closed
            && !s.closed
            && s.nuclear_rdna_bp >= NUCLEAR_RDNA_MIN_BP
            && s.other_genes >= s.target_genes
            && p.judge_depth
            && s.depth.zip(reference.depth).is_some_and(|(d, r)| d * p.depth_factor < r)
            && s.target_names.iter().all(|g| reference.target_names.contains(g))
        {
            return (false, "nuclear_rrna_beside_closed_reference");
        }
        return (true, "target_genes");
    }
    if other_organelle_copy(s, p) {
        return (false, "other_organelle_copy");
    }
    if s.nuclear_rdna_bp >= NUCLEAR_RDNA_MIN_BP {
        return (false, "nuclear_rrna");
    }
    match (s.depth, reference.depth) {
        (Some(d), Some(r)) if p.judge_depth && d > r * p.depth_factor => (false, "depth_above_reference"),
        (Some(d), Some(r)) if p.judge_depth && d * p.depth_factor < r => (true, "gene_free_shallow"),
        _ => (true, "gene_free"),
    }
}

/// The reference component and, for every component, whether it stays and why.
pub fn decide(stats: &[Stat], p: &ComponentParams) -> (Option<usize>, Vec<(bool, &'static str)>) {
    // the reference: most target genes, more of them than of the other organelle's, with a
    // depth; the deeper one wins a tie (nuclear repeats are long, not deep), then the earlier
    let reference = stats
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            s.target_genes > 0 && s.target_genes > s.other_genes && s.depth.is_some_and(|d| d > 0.0)
        })
        .max_by(|a, b| {
            (a.1.target_genes.cmp(&b.1.target_genes))
                .then(
                    a.1.depth
                        .unwrap_or(0.0)
                        .total_cmp(&b.1.depth.unwrap_or(0.0)),
                )
                .then(b.0.cmp(&a.0))
        })
        .map(|(i, _)| i);
    let Some(r) = reference else {
        let calls = stats
            .iter()
            .map(|s| {
                if p.gene_free_safety_net && (is_rdna_array(s) || s.target_genes == 0 && s.nuclear_rdna_bp >= NUCLEAR_RDNA_MIN_BP) {
                    (false, "nuclear_rrna")
                } else if p.reject_other_without_reference && s.other_genes >= p.min_other_genes && s.other_genes >= 2 * s.target_genes {
                    (false, "other_organelle_no_reference")
                } else {
                    (true, "no_reference")
                }
            })
            .collect();
        return (None, calls);
    };
    let ref_depth = stats[r].depth.unwrap_or(0.0);
    let calls = stats
        .iter()
        .enumerate()
        .map(|(i, s)| {
            if i == r {
                return (true, "reference");
            }
            if p.gene_free_safety_net {
                return safety_net_call(s, &stats[r], p);
            }
            let Some(d) = s.depth else {
                return (true, "no_depth");
            };
            if p.reject_other_only && s.target_genes == 0 && s.other_genes > 0 {
                (false, "other_organelle_only")
            } else if p.reject_beside_closed_reference
                && stats[r].closed
                && s.target_names.iter().all(|g| stats[r].target_names.contains(g))
            {
                (false, if s.target_genes == 0 {
                    "no_genes_beside_closed_reference"
                } else {
                    "genes_on_closed_reference"
                })
            } else if other_organelle_copy(s, p) && s.other_genes >= 2 * s.target_genes {
                (false, "other_organelle")
            } else if !p.judge_depth {
                (true, "depth_not_judged")
            } else if s.target_genes > 0 {
                if d * p.gene_depth_factor >= ref_depth {
                    (true, "target_genes")
                } else {
                    (false, "target_genes_but_depth_far_below_reference")
                }
            } else if d * p.depth_factor < ref_depth {
                (false, "depth_below_reference")
            } else if d > ref_depth * p.depth_factor {
                (false, "depth_above_reference")
            } else {
                (true, "depth_like_reference")
            }
        })
        .collect();
    (reference, calls)
}

#[derive(Serialize)]
pub struct ComponentReport {
    pub id: usize,
    pub segments: Vec<String>,
    /// Sum of the segments' lengths.
    pub length: usize,
    /// Length-weighted mean of the segments' depths (None when a segment has no depth tag).
    pub depth: Option<f64>,
    /// `depth` over the reference component's.
    pub depth_ratio: Option<f64>,
    /// Panel genes of the target organelle on the segments: gene and stop-free stretches.
    pub target_genes: Vec<(String, u64)>,
    /// The same for the other organelle.
    pub other_genes: Vec<(String, u64)>,
    pub kept: bool,
    /// "reference", "target_genes", "depth_like_reference", "no_reference", "no_depth",
    /// "gene_free", "gene_free_shallow" (kept); "other_organelle", "target_genes_but_depth_far_below_reference",
    /// "depth_below_reference", "depth_above_reference", "no_genes_beside_closed_reference",
    /// "genes_on_closed_reference", "other_organelle_copy", "nuclear_rrna" (removed).
    pub reason: &'static str,
    /// `Stat::nuclear_rdna_bp` (safety net only).
    #[serde(skip_serializing_if = "is_zero")]
    pub nuclear_rdna_bp: usize,
    /// `Stat::other_kmer_share`, when the other organelle's sequence was given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub other_kmer_share: Option<f64>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub read_origin_evidence: Vec<SegmentOrigin>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub read_origin_status: Option<&'static str>,
    /// Source competition can prevent target assignment without excluding sequence.
    pub target_assignment: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    cross_kingdom: Option<GuardEvidence>,
}

#[derive(Serialize)]
struct GuardEvidence {
    status: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    host_depth_ratio: Option<f64>,
    #[serde(flatten)]
    signal: ComponentSignal,
}

/// File name, beside the report, of the components the safety net removed
/// (`ComponentParams::gene_free_safety_net`).
pub const EXCLUDED_GFA: &str = "components.excluded.gfa";
pub(crate) const EXCLUDED_BINS: &str = "components.excluded.bins";
#[derive(Serialize)]

pub struct ComponentsReport {
    pub tool: &'static str,
    pub version: &'static str,
    pub graph: String,
    pub organelle: String,
    pub params: ComponentParams,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub read_origin_input: Option<ReadOriginInput>,
    pub panel_proteins: usize,
    pub panel_genes: usize,
    /// `id` of the reference component (None: the panel/depth rule removes nothing).
    pub reference_component: Option<usize>,
    pub reference_depth: Option<f64>,
    pub kept_components: usize,
    pub kept_segments: usize,
    pub kept_length: usize,
    pub removed_components: usize,
    pub removed_segments: usize,
    pub removed_length: usize,
    /// GFA lines other than S left out because they name a removed segment.
    pub removed_lines: usize,
    /// `EXCLUDED_GFA` when the safety net removed a component.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub excluded_gfa: Option<String>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    guard_bins: BTreeMap<String, String>,
    pub components: Vec<ComponentReport>,
    pub elapsed_seconds: f64,
    pub cpu_seconds: Option<f64>,
    pub stage_peak_rss_mb: Option<f64>,
    pub peak_rss_mb: Option<f64>,
}

/// Connected components of the graph: for each, its segments in graph order; components in
/// the order of their first segment.
fn components_of(segments: usize, links: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..segments).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    for &(a, b) in links {
        let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
        // the smaller index is the root, so a component is found at its first segment
        parent[ra.max(rb)] = ra.min(rb);
    }
    let mut slot = vec![usize::MAX; segments];
    let mut out: Vec<Vec<usize>> = Vec::new();
    for s in 0..segments {
        let r = find(&mut parent, s);
        if slot[r] == usize::MAX {
            slot[r] = out.len();
            out.push(Vec::new());
        }
        out[slot[r]].push(s);
    }
    out
}

/// The GFA without the removed segments and every line that names one (links, containments,
/// jumps, paths); the other lines as they were. Returns the text and the non-S lines left out.
fn filter_gfa(text: &str, removed: &FxHashSet<&str>) -> (String, usize) {
    filter_gfa_with_walks(text, removed, false)
}

fn filter_gfa_with_walks(text: &str, removed: &FxHashSet<&str>, walk_records: bool) -> (String, usize) {
    if removed.is_empty() {
        return (text.to_string(), 0);
    }
    let mut out = String::with_capacity(text.len());
    let mut dropped = 0;
    for line in text.split_inclusive('\n') {
        let f: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
        let gone = |name: &str| removed.contains(name);
        let drop = match f.first().copied() {
            Some("S") => {
                if f.get(1).is_some_and(|n| gone(n)) {
                    continue;
                }
                false
            }
            Some("L" | "C" | "J") => {
                f.get(1).is_some_and(|n| gone(n)) || f.get(3).is_some_and(|n| gone(n))
            }
            Some("P") => f.get(2).is_some_and(|steps| {
                steps
                    .split([',', ';'])
                    .any(|s| gone(s.trim_end_matches(['+', '-'])))
            }),
            Some("W") if walk_records => f.get(6).is_some_and(|steps| steps.split(['<', '>']).any(gone)),
            _ => false,
        };
        if drop {
            dropped += 1;
        } else {
            out.push_str(line);
        }
    }
    (out, dropped)
}

fn protect_physical_tracks(text: &str, names: &[String], links: &mut Vec<(usize, usize)>) {
    let ids: FxHashMap<_, _> = names.iter().enumerate().map(|(i, name)| (name.as_str(), i)).collect();
    let mut add = |names: &mut dyn Iterator<Item = &str>| {
        let mut prior = None;
        for name in names {
            let next = ids.get(name).copied();
            if let (Some(a), Some(b)) = (prior, next) { links.push((a, b)); }
            prior = next;
        }
    };
    for line in text.lines() {
        let f: Vec<_> = line.split('\t').collect();
        match f.first().copied() {
            Some("C" | "J") if f.len() > 3 => add(&mut [f[1], f[3]].into_iter()),
            Some("P") if f.len() > 2 => add(&mut f[2].split([',', ';']).map(|s| s.trim_end_matches(['+', '-']))),
            Some("W") if f.len() > 6 => add(&mut f[6].split(['<', '>']).filter(|s| !s.is_empty())),
            _ => {}
        }
    }
}

fn guard_call(signal: &ComponentSignal, target_gene: bool, ratio: Option<f64>) -> &'static str {
    if signal.host_marker || target_gene {
        "host_evidence"
    } else if signal.conflict {
        "ambiguous_foreign_evidence"
    } else if signal.foreign_source.is_none() {
        "no_foreign_evidence"
    } else if let Some(ratio) = ratio.filter(|r| r.is_finite() && *r > 0.0) {
        let distinct_depth = !(0.5..=2.0).contains(&ratio);
        if signal.independent_foreign_families || signal.strongest_foreign_bp >= 600
            || (distinct_depth && signal.strongest_foreign_bp >= 300)
        {
            "foreign_component"
        } else {
            "insufficient_foreign_evidence_at_component_depth"
        }
    } else {
        "no_depth_against_host_component"
    }
}

fn exclude_foreign_component<'a>(
    component: &mut ComponentReport,
    status: &'static str,
    reason: &'static str,
    foreign_source: Option<String>,
    parts_i: &[usize],
    g: &'a crate::evidence::Graph,
    removed: &mut FxHashSet<&'a str>,
) {
    if let Some(ck) = &mut component.cross_kingdom {
        ck.status = status;
        if let Some(src) = foreign_source {
            ck.signal.foreign_source = Some(src);
        }
    }
    component.kept = false;
    component.reason = reason;
    component.target_assignment = "excluded";
    removed.extend(parts_i.iter().map(|&s| g.names[s].as_str()));
}

fn hash_pair_name(name: &[u8]) -> u64 {
    use std::hash::Hasher as _;
    let mut h = rustc_hash::FxHasher::default();
    h.write(name);
    h.finish()
}

fn read_unique_component(seq: &[u8], kmer_comp: &FxHashMap<u64, u32>) -> Option<usize> {
    if kmer_comp.is_empty() || seq.len() < 31 {
        return None;
    }
    let mut found: Option<usize> = None;
    for (_, kmer) in crate::kmer::CanonicalKmers::new(seq, 31) {
        let Some(&cid) = kmer_comp.get(&kmer) else { continue; };
        let cid = cid as usize;
        match found {
            None => found = Some(cid),
            Some(prev) if prev == cid => {}
            Some(_) => return None,
        }
    }
    found
}

fn paired_component_links(
    g: &crate::evidence::Graph,
    parts: &[Vec<usize>],
    reads: &[PathBuf],
) -> Result<Vec<Vec<(usize, usize)>>> {
    const AMBIGUOUS: u32 = u32::MAX;
    let mut kmer_comp: FxHashMap<u64, u32> = FxHashMap::default();
    for (cid, part) in parts.iter().enumerate() {
        let cid_u32 = cid as u32;
        for &seg in part {
            let seq = &g.seqs[seg];
            for (_, kmer) in crate::kmer::CanonicalKmers::new(seq, 31) {
                kmer_comp.entry(kmer)
                    .and_modify(|prev| if *prev != cid_u32 { *prev = AMBIGUOUS; })
                    .or_insert(cid_u32);
            }
        }
    }
    kmer_comp.retain(|_, &mut v| v != AMBIGUOUS);
    let mut adj = vec![Vec::new(); parts.len()];
    if kmer_comp.is_empty() {
        return Ok(adj);
    }
    let mut pair_first: FxHashMap<u64, u32> = FxHashMap::default();
    let mut mate_links: FxHashMap<(usize, usize), usize> = FxHashMap::default();
    let (rx, worker) = crate::recruit::read_batches(reads);
    for batch in rx {
        for read in batch {
            let key = hash_pair_name(crate::recruit::sample_name(&read.id, true));
            let comp = read_unique_component(&read.seq, &kmer_comp)
                .map_or(AMBIGUOUS, |c| c as u32);
            if let Some(first) = pair_first.remove(&key) {
                if first != AMBIGUOUS && comp != AMBIGUOUS && first != comp {
                    let (a, b) = (first as usize, comp as usize);
                    *mate_links.entry((a, b)).or_default() += 1;
                    *mate_links.entry((b, a)).or_default() += 1;
                }
            } else {
                pair_first.insert(key, comp);
            }
        }
    }
    worker.join().map_err(|_| anyhow::anyhow!("paired component reader panicked"))??;
    for ((a, b), count) in mate_links {
        adj[a].push((b, count));
    }
    Ok(adj)
}

mod pan_plastid;
pub(crate) use pan_plastid::PanPlastid;

fn apply_short_guard_propagation<'a>(
    components: &mut [ComponentReport],
    removed: &mut FxHashSet<&'a str>,
    g: &'a crate::evidence::Graph,
    parts: &[Vec<usize>],
    paired_reads: Option<&[PathBuf]>,
) -> Result<()> {
    // Pass 2: components predicting an already-confirmed foreign source with zero host evidence.
    let mut confirmed_sources: FxHashSet<String> = components.iter()
        .filter_map(|c| c.cross_kingdom.as_ref())
        .filter(|e| e.status == "foreign_component")
        .filter_map(|e| e.signal.foreign_source.clone())
        .collect();
    if confirmed_sources.is_empty() {
        return Ok(());
    }
    for i in 0..components.len() {
        let c = &components[i];
        let weak_gene_only = c.target_genes.iter().map(|(_, n)| *n).sum::<u64>() <= 1;
        if !c.kept || !weak_gene_only {
            continue;
        }
        let Some(ck) = &c.cross_kingdom else { continue; };
        if ck.signal.host_marker {
            continue;
        }
        if !c.target_genes.is_empty() && ck.signal.strongest_foreign_bp < 300 {
            continue;
        }
        let anchor_bp = ck.signal.strongest_foreign_bp.max(ck.signal.strongest_anchor_bp());
        let matches_confirmed = ck.status == "insufficient_foreign_evidence_at_component_depth"
            && anchor_bp >= 99
            && ck.signal.foreign_source.as_ref().is_some_and(|s| confirmed_sources.contains(s));
        if matches_confirmed {
            exclude_foreign_component(
                &mut components[i],
                "foreign_component",
                "cross_kingdom_confirmed_foreign_source",
                None,
                &parts[i],
                g,
                removed,
            );
        }
    }

    // Pass 3: paired-end mate-link propagation onto gene-free components with 0 host mate links.
    let Some(paths) = paired_reads.filter(|p| !p.is_empty()) else { return Ok(()); };
    let existing: Vec<PathBuf> = paths.iter().filter(|p| p.is_file()).cloned().collect();
    if existing.is_empty() {
        return Ok(());
    }
    let has_gene_free_kept = components.iter().any(|c| {
        c.kept && c.target_genes.is_empty() && c.cross_kingdom.as_ref().is_some_and(|ck| {
            !ck.signal.host_marker && matches!(
                ck.status,
                "no_foreign_evidence" | "insufficient_foreign_evidence_at_component_depth"
                    | "no_depth_against_host_component"
            )
        })
    });
    if !has_gene_free_kept {
        return Ok(());
    }
    let adj = paired_component_links(g, parts, &existing)?;

    loop {
        let mut changed = false;
        for i in 0..components.len() {
            let c = &components[i];
            if !c.kept || !c.target_genes.is_empty() || c.nuclear_rdna_bp > 0 {
                continue;
            }
            let Some(ck) = &c.cross_kingdom else { continue; };
            if ck.signal.host_marker || !matches!(
                ck.status,
                "no_foreign_evidence" | "insufficient_foreign_evidence_at_component_depth"
                    | "no_depth_against_host_component"
            ) {
                continue;
            }
            let mut host_mates = 0usize;
            let mut other_kept_mates = 0usize;
            let mut by_source: BTreeMap<String, usize> = BTreeMap::new();
            let mut total_foreign = 0usize;
            for &(nb, cnt) in &adj[i] {
                let nbc = &components[nb];
                if nbc.kept {
                    let protects_host = !nbc.target_genes.is_empty()
                        || nbc.cross_kingdom.as_ref().is_some_and(|e| e.signal.host_marker || e.status == "host_evidence");
                    if protects_host {
                        host_mates += cnt;
                    } else {
                        other_kept_mates += cnt;
                    }
                } else if let Some(src) = nbc.cross_kingdom.as_ref()
                    .filter(|e| e.status == "foreign_component")
                    .and_then(|e| e.signal.foreign_source.as_ref())
                {
                    *by_source.entry(src.clone()).or_default() += cnt;
                    total_foreign += cnt;
                }
            }
            if host_mates > 0 || total_foreign < 3 {
                continue;
            }
            let Some((dom_src, dom_cnt)) = by_source.into_iter().max_by(|(sa, ca), (sb, cb)| ca.cmp(cb).then_with(|| sb.cmp(sa))) else {
                continue;
            };
            if dom_cnt * 10 >= (total_foreign + other_kept_mates) * 9 && confirmed_sources.contains(&dom_src) {
                confirmed_sources.insert(dom_src.clone());
                exclude_foreign_component(
                    &mut components[i],
                    "foreign_component",
                    "cross_kingdom_foreign_mate_linked",
                    Some(dom_src),
                    &parts[i],
                    g,
                    removed,
                );
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    Ok(())
}

pub fn run(
    gfa: &Path,
    organelle: &str,
    panel: &Panel,
    p: &ComponentParams,
    out_gfa: &Path,
    out_json: &Path,
) -> Result<ComponentsReport> {
    run_with_other(gfa, organelle, panel, p, out_gfa, out_json, None)
}

/// `run`, with the other organelle's finished 21-mers (`graph_end_addback::plastid_words`)
/// to tell its copies from target sequence that holds some of its genes
/// (`OTHER_COPY_MIN_KMER_SHARE`).
pub fn run_with_other(
    gfa: &Path,
    organelle: &str,
    panel: &Panel,
    p: &ComponentParams,
    out_gfa: &Path,
    out_json: &Path,
    other_words: Option<&FxHashSet<u64>>,
) -> Result<ComponentsReport> {
    run_with_short_guard(gfa, organelle, panel, p, out_gfa, out_json, other_words, None, None, None)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_with_short_guard(
    gfa: &Path, organelle: &str, panel: &Panel, p: &ComponentParams,
    out_gfa: &Path, out_json: &Path, other_words: Option<&FxHashSet<u64>>,
    guard: Option<&ShortGuard>, pan_plastid: Option<&PanPlastid>, paired_reads: Option<&[PathBuf]>,
) -> Result<ComponentsReport> {
    let stage_guard = crate::metrics::StageGuard::start("components");
    let target_is_mito = match organelle {
        "mitochondrion" => true,
        "plastid" => false,
        other => bail!("organelle {other:?} is neither mitochondrion nor plastid"),
    };
    if p.depth_factor.is_nan()
        || p.gene_depth_factor.is_nan()
        || p.depth_factor < 1.0
        || p.gene_depth_factor < 1.0
    {
        bail!("the depth factors must be at least 1");
    }
    let g = parse_gfa(gfa)?;
    let text = fs::read_to_string(gfa).with_context(|| format!("cannot read {}", gfa.display()))?;
    let tags = crate::unify::segment_tags(&text);
    let depth_of = |s: usize| {
        tags.get(&g.names[s])
            .and_then(|t| crate::unify::depth(t, g.seqs[s].len()))
            .map(|d| d.0)
    };
    // one stretch is a gene on assembled sequence, which holds each gene once
    let ip = PanelParams {
        k: p.k,
        min_orf: p.min_orf,
        min_hits: p.min_hits,
        min_gene_segments: 1,
        ..PanelParams::default()
    };
    let mut links: Vec<(usize, usize)> = g.links.iter().map(|&(a, b)| (a.0, b.0)).collect();
    let native_links = links.len();
    if guard.is_some() || pan_plastid.is_some() {
        protect_physical_tracks(&text, &g.names, &mut links);
    }
    let (plastid_branches, observed_plastid_branches) = if let Some((competition, reads)) =
        pan_plastid.filter(|_| target_is_mito).zip(paired_reads)
    {
        let has_mt_gene = |part: &[usize]| {
            sequence_genes(part.iter().map(|&s| g.seqs[s].as_slice()), panel, &ip).0.genes > 0
        };
        let (observed, protected) = competition.observed_spillover(
            &g, &links[native_links..], &depth_of, reads, &has_mt_gene,
        )?;
        let mut excluded = competition.unanchored_branches(
            &g, &links[..native_links], &links[native_links..], &depth_of, reads, &has_mt_gene,
        )?;
        excluded.extend(observed.iter().copied());
        excluded.retain(|i| !protected.contains(i));
        links.retain(|(a, b)| excluded.contains(a) == excluded.contains(b));
        (excluded, observed)
    } else {
        (FxHashSet::default(), FxHashSet::default())
    };
    let parts = components_of(g.names.len(), &links);
    // segment ends with a link: (segment, right end?); `L a + b +` joins a's right end to b's left
    let mut linked_ends: FxHashSet<(usize, bool)> = FxHashSet::default();
    for &((a, fa), (b, fb)) in &g.links {
        if plastid_branches.contains(&a) == plastid_branches.contains(&b) {
            linked_ends.insert((a, fa));
            linked_ends.insert((b, !fb));
        }
    }
    let mut stats = Vec::new();
    let mut genes = Vec::new();
    for part in &parts {
        let closed = part
            .iter()
            .all(|&s| linked_ends.contains(&(s, true)) && linked_ends.contains(&(s, false)));
        let length: usize = part.iter().map(|&s| g.seqs[s].len()).sum();
        let depth = part
            .iter()
            .map(|&s| depth_of(s).map(|d| d * g.seqs[s].len() as f64))
            .sum::<Option<f64>>()
            .map(|sum| sum / length.max(1) as f64);
        let (mito, plastid) =
            sequence_genes(part.iter().map(|&s| g.seqs[s].as_slice()), panel, &ip);
        let (target, other) = if target_is_mito {
            (mito, plastid)
        } else {
            (plastid, mito)
        };
        stats.push(Stat {
            length,
            depth,
            target_genes: target.genes,
            other_genes: other.genes,
            closed,
            target_names: target.gene_segments.iter().map(|g| g.0.clone()).collect(),
            nuclear_rdna_bp: if p.gene_free_safety_net {
                part.iter().map(|&s| nuclear_rdna_bp(&g.seqs[s])).sum()
            } else {
                0
            },
            other_kmer_share: other_words.map(|words| {
                let (mut total, mut shared) = (0usize, 0usize);
                for &s in part {
                    for (_, key) in crate::kmer::CanonicalKmers::new(&g.seqs[s], crate::graph_end_addback::K) {
                        total += 1;
                        shared += usize::from(words.contains(&key));
                    }
                }
                shared as f64 / total.max(1) as f64
            }),
        });
        genes.push((target.gene_segments, other.gene_segments));
    }
    let (reference, calls) = decide(&stats, p);
    let mut signals = guard.map(|guard| parts.iter().map(|part| {
        guard.signal(organelle, part.iter().map(|&s| (g.names[s].as_str(), g.seqs[s].as_slice())))
    }).collect::<Vec<_>>());
    let guard_depth = signals.as_ref().and_then(|signals| signals.iter().zip(&stats)
        .filter(|(signal, stat)| signal.host_target_marker && stat.depth.is_some_and(|d| d.is_finite() && d > 0.0))
        .max_by_key(|(_, stat)| (stat.target_genes, stat.length)).and_then(|(_, stat)| stat.depth));
    let mut read_origin_input = None;
    let origins: Vec<SegmentOrigin> = if let Some(path) = &p.read_origins {
        let evidence: ReadOrigins = serde_json::from_str(&fs::read_to_string(path)?)?;
        if evidence.schema != "ovasm.read-origins.v1"
            || evidence.original_reads.is_empty()
            || evidence.scanned_reads == 0
        {
            bail!("read-origin evidence needs original reads and a nonzero scanned count");
        }
        let mut seen = FxHashSet::default();
        for origin in &evidence.segments {
            if !seen.insert(&origin.segment) {
                bail!("duplicate read-origin segment {}", origin.segment);
            }
            let Some(i) = g.names.iter().position(|n| n == &origin.segment) else {
                bail!(
                    "read-origin segment {} is absent from graph",
                    origin.segment
                );
            };
            if g.seqs[i] != origin.sequence.as_bytes() {
                bail!(
                    "read-origin sequence differs from graph segment {}",
                    origin.segment
                );
            }
            origin.nuclear_only()?;
        }
        read_origin_input = Some(ReadOriginInput {
            original_reads: evidence.original_reads,
            scanned_reads: evidence.scanned_reads,
            scope: evidence.scope,
        });
        evidence.segments
    } else {
        Vec::new()
    };
    let reference_depth = reference.and_then(|r| stats[r].depth);
    let mut removed: FxHashSet<&str> = FxHashSet::default();
    let mut components = Vec::new();
    let mut signals = signals.take().map(Vec::into_iter);
    for (id, (((part, stat), (target_genes, other_genes)), &(kept, reason))) in
        parts.iter().zip(&stats).zip(genes).zip(&calls).enumerate()
    {
        let read_origin_evidence: Vec<SegmentOrigin> = origins
            .iter()
            .filter(|o| part.iter().any(|&s| g.names[s] == o.segment))
            .cloned()
            .collect();
        let nuclear_only = !part.is_empty()
            && read_origin_evidence.len() == part.len()
            && read_origin_evidence
                .iter()
                .map(|o| o.nuclear_only())
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .all(|v| v);
        // The producer compares one periodic sequence. A multi-segment path or
        // an inversion needs its own competing path model, not a per-unitig circle.
        let periodic_model_applies = part.len() == 1
            && g.links.iter().any(|&(a, b)| a.0 == part[0] && a == b)
            && g.links.iter().all(|&(a, b)| a.0 != part[0] || a == b);
        let read_origin_status = if read_origin_evidence.is_empty() {
            None
        } else if read_origin_evidence.len() != part.len() {
            Some("incomplete_component_evidence")
        } else if !periodic_model_applies {
            Some("unsupported_component_path_model")
        } else if nuclear_only {
            Some(if target_genes.is_empty() && other_genes.is_empty() {
                "nuclear_context_only"
            } else {
                "marker_protected"
            })
        } else if read_origin_evidence
            .iter()
            .any(|o| o.periodic_compatible_reads > 0)
        {
            Some("periodic_compatible_or_shared")
        } else if read_origin_evidence.iter().any(|o| o.unresolved_reads > 0) {
            Some("unresolved_context")
        } else {
            Some("incomplete_nuclear_coverage")
        };
        // A marker-bearing target or any compatible/unresolved original read vetoes removal.
        let (mut kept, mut reason) = if periodic_model_applies
            && nuclear_only
            && target_genes.is_empty()
            && other_genes.is_empty()
        {
            (false, "nuclear_read_context")
        } else {
            (kept, reason)
        };
        let cross_kingdom = signals.as_mut().and_then(Iterator::next).map(|signal| {
            if guard.is_some_and(|guard| guard.guard_only) {
                (kept, reason) = (true, "short_guard_only");
            }
            let ratio = stat.depth.zip(guard_depth).map(|(depth, reference)| depth / reference);
            let uncompeted_weak_gene = target_genes.iter().map(|(_, n)| *n).sum::<u64>() <= 1;
            let foreign_overrides_weak_gene = !signal.host_marker
                && uncompeted_weak_gene
                && !signal.conflict
                && signal.foreign_source.is_some()
                && signal.strongest_foreign_bp >= 300;
            let status = guard_call(&signal, !target_genes.is_empty() && !foreign_overrides_weak_gene, ratio);
            if status == "foreign_component" {
                (kept, reason) = (false, "cross_kingdom_foreign_component");
            } else if signal.host_target_marker && !kept && read_origin_status != Some("nuclear_context_only") {
                (kept, reason) = (true, "cross_kingdom_host_protected");
            }
            GuardEvidence { status, host_depth_ratio: ratio.filter(|r| r.is_finite()), signal }
        });
        if part.iter().any(|i| observed_plastid_branches.contains(i)) {
            (kept, reason) = (false, "pan_observed_plastid_without_host_flank");
        } else if plastid_branches.contains(&part[0]) {
            (kept, reason) = (false, "pan_plastid_spillover_branch");
        }
        if !kept {
            removed.extend(part.iter().map(|&s| g.names[s].as_str()));
        }
        let target_assignment = if !kept {
            "excluded"
        } else if periodic_model_applies
            && read_origin_evidence.len() == part.len()
            && target_genes.is_empty()
            && other_genes.is_empty()
            && read_origin_evidence
                .iter()
                .any(|o| o.nuclear_context_reads > 0)
        {
            // An alternative source is observed. Compatible periodic reads and
            // missing context prevent exclusion, but depth cannot settle origin.
            "unassigned"
        } else {
            "candidate_target"
        };
        components.push(ComponentReport {
            id,
            segments: part.iter().map(|&s| g.names[s].clone()).collect(),
            length: stat.length,
            depth: stat.depth,
            depth_ratio: match (stat.depth, reference_depth) {
                (Some(d), Some(r)) => Some(d / r),
                _ => None,
            },
            target_genes,
            other_genes,
            kept,
            reason,
            nuclear_rdna_bp: stat.nuclear_rdna_bp,
            other_kmer_share: stat.other_kmer_share,
            read_origin_evidence,
            read_origin_status,
            target_assignment,
            cross_kingdom,
        });
    }
    if guard.is_some() {
        apply_short_guard_propagation(
            &mut components, &mut removed, &g, parts.as_slice(), paired_reads,
        )?;
    }
    if let Some(guard) = pan_plastid.filter(|_| target_is_mito) {
        guard.exclude(&g, &parts, &mut components, &mut removed, depth_of, paired_reads)?;
    }
    for (path, assignment) in [
        (&p.out_assigned_gfa, "candidate_target"),
        (&p.out_unassigned_gfa, "unassigned"),
    ] {
        if let Some(path) = path {
            let omit: FxHashSet<&str> = components
                .iter()
                .filter(|c| c.target_assignment != assignment)
                .flat_map(|c| c.segments.iter().map(String::as_str))
                .collect();
            fs::write(path, filter_gfa(&text, &omit).0)?;
        }
    }
    let physical_tracks = guard.is_some() || pan_plastid.is_some();
    let (filtered, removed_lines) = filter_gfa_with_walks(&text, &removed, physical_tracks);
    fs::create_dir_all(out_gfa.parent().unwrap_or(Path::new(".")))?;
    fs::write(out_gfa, filtered)?;
    // the safety net's removed components, kept apart for whoever wants to look at them
    let excluded_gfa = if (p.gene_free_safety_net || guard.is_some() || pan_plastid.is_some()) && !removed.is_empty() {
        let kept_segments: FxHashSet<&str> = components
            .iter()
            .filter(|c| c.kept)
            .flat_map(|c| c.segments.iter().map(String::as_str))
            .collect();
        let path = out_json.with_file_name(EXCLUDED_GFA);
        fs::write(&path, filter_gfa_with_walks(&text, &kept_segments, physical_tracks).0)?;
        Some(EXCLUDED_GFA.to_string())
    } else {
        None
    };
    let mut guard_bins = BTreeMap::new();
    if guard.is_some_and(|guard| guard.export_bins) {
        let mut grouped = BTreeMap::<&str, FxHashSet<&str>>::new();
        for component in &components {
            if let Some(source) = component.cross_kingdom.as_ref()
                .filter(|e| e.status == "foreign_component").and_then(|e| e.signal.foreign_source.as_deref())
            {
                grouped.entry(source).or_default().extend(component.segments.iter().map(String::as_str));
            }
        }
        let dir = out_json.with_file_name(EXCLUDED_BINS);
        for (source, included) in grouped {
            fs::create_dir_all(&dir)?;
            let file = format!("{source}.gfa");
            let omitted = g.names.iter().map(String::as_str).filter(|s| !included.contains(s)).collect();
            fs::write(dir.join(&file), filter_gfa_with_walks(&text, &omitted, true).0)?;
            guard_bins.insert(source.to_owned(), format!("{EXCLUDED_BINS}/{file}"));
        }
    }
    let sum = |kept: bool, f: &dyn Fn(&ComponentReport) -> usize| -> usize {
        components.iter().filter(|c| c.kept == kept).map(f).sum()
    };
    let (panel_proteins, panel_genes) = panel.sizes();
    let report = ComponentsReport {
        tool: "ovasm assemble filter",
        version: env!("CARGO_PKG_VERSION"),
        graph: gfa.display().to_string(),
        organelle: organelle.to_string(),
        params: p.clone(),
        read_origin_input,
        panel_proteins,
        panel_genes,
        reference_component: reference,
        reference_depth,
        kept_components: sum(true, &|_| 1),
        kept_segments: sum(true, &|c| c.segments.len()),
        kept_length: sum(true, &|c| c.length),
        removed_components: sum(false, &|_| 1),
        removed_segments: sum(false, &|c| c.segments.len()),
        removed_length: sum(false, &|c| c.length),
        removed_lines,
        excluded_gfa,
        guard_bins,
        components,
        elapsed_seconds: 0.0,
        cpu_seconds: None,
        stage_peak_rss_mb: None,
        peak_rss_mb: None,
    };
    let stage = stage_guard.finish();
    let mut report = report;
    report.elapsed_seconds = stage.elapsed_seconds;
    report.cpu_seconds = stage.cpu_seconds;
    report.stage_peak_rss_mb = stage.stage_peak_rss_mb;
    report.peak_rss_mb = stage.peak_rss_mb;
    fs::write(out_json, serde_json::to_string_pretty(&report)?)?;
    Ok(report)
}

/// The outcome and one line per removed component for the terminal.
pub fn summary(r: &ComponentsReport) -> String {
    use std::fmt::Write as _;
    let mut s = String::new();
    let _ = writeln!(
        s,
        "[ovasm] {} components: kept {} ({} bp), removed {} ({} bp); reference depth {}",
        r.components.len(),
        r.kept_components,
        r.kept_length,
        r.removed_components,
        r.removed_length,
        r.reference_depth
            .map_or("none".to_string(), |d| format!("{d:.1}")),
    );
    for c in r.components.iter().filter(|c| !c.kept) {
        let _ = writeln!(
            s,
            "[ovasm] removed component {}: {} segments, {} bp, depth {}, {} target / {} other genes: {}",
            c.id,
            c.segments.len(),
            c.length,
            c.depth.map_or("?".to_string(), |d| format!("{d:.1}")),
            c.target_genes.len(),
            c.other_genes.len(),
            c.reason
        );
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn other_only_rule_preserves_target_genes_and_gene_free_chromosomes() {
        let stats = [
            stat(500_000, 100.0, 15, 0),
            stat(20_000, 100.0, 0, 1),
            stat(20_000, 100.0, 0, 0),
            stat(20_000, 100.0, 1, 2),
        ];
        let (_, old) = decide(&stats, &ComponentParams::default());
        assert!(old.iter().all(|x| x.0));
        let (_, new) = decide(
            &stats,
            &ComponentParams {
                reject_other_only: true,
                ..ComponentParams::default()
            },
        );
        assert_eq!(
            new.iter().map(|x| x.0).collect::<Vec<_>>(),
            vec![true, false, true, true]
        );
        assert_eq!(new[1].1, "other_organelle_only");
    }

    const RESIDUES: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    /// One codon per residue, in the order of `RESIDUES`.
    const CODONS: [&[u8; 3]; 20] = [
        b"GCT", b"TGT", b"GAT", b"GAA", b"TTT", b"GGT", b"CAT", b"ATT", b"AAA", b"CTT", b"ATG",
        b"AAT", b"CCT", b"CAA", b"CGT", b"TCT", b"ACT", b"GTT", b"TGG", b"TAT",
    ];

    fn xorshift(s: &mut u64) -> u64 {
        *s ^= *s << 13;
        *s ^= *s >> 7;
        *s ^= *s << 17;
        *s
    }

    /// A deterministic protein of `n` residues.
    fn protein(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        (0..n)
            .map(|_| RESIDUES[(xorshift(&mut s) % 20) as usize])
            .collect()
    }

    /// DNA that translates to protein `seed` of the panel, then a stop.
    fn gene(seed: u64) -> String {
        let mut dna = Vec::new();
        for a in protein(200, seed) {
            dna.extend(CODONS[RESIDUES.iter().position(|&r| r == a).unwrap()]);
        }
        dna.extend(b"TAA");
        String::from_utf8(dna).unwrap()
    }

    /// Sequence without genes: a 22 bp period holding TAA on both strands, so every frame
    /// meets a stop codon within 66 bp.
    fn noncoding(n: usize, seed: u64) -> String {
        let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        let mut out = String::new();
        while out.len() < n {
            out.push_str("TAAGTGAGTTAACTCACTTA");
            for _ in 0..2 {
                out.push(b"ACGT"[(xorshift(&mut s) % 4) as usize] as char);
            }
        }
        out.truncate(n);
        out
    }

    fn panel() -> Panel {
        let mut t = String::new();
        for (class, name, seed) in [
            ("mito", "cox1", 1),
            ("mito", "atp1", 2),
            ("mito", "nad1", 3),
            ("plastid", "rbcl", 4),
            ("plastid", "psba", 5),
        ] {
            t += &format!(
                ">{class}|{name}|Sp_one\n{}\n",
                String::from_utf8(protein(200, seed)).unwrap()
            );
        }
        Panel::parse(&t, 6, &[]).unwrap()
    }

    #[test]
    fn plastid_genes_on_mostly_mitochondrial_sequence_are_no_plastid_copy() {
        let q = ComponentParams { gene_free_safety_net: true, ..ComponentParams::default() };
        let main = stat(2_500_000, 144.0, 34, 21);
        let mtpt_rich = |share| Stat { other_kmer_share: share, ..stat(178_002, 145.8, 0, 13) };
        // unknown plastid sequence: the gene rule as before
        assert_eq!(decide(&[main.clone(), mtpt_rich(None)], &q).1[1], (false, "other_organelle_copy"));
        assert_eq!(decide(&[main.clone(), mtpt_rich(Some(0.067))], &q).1[1], (true, "gene_free"));
        assert_eq!(decide(&[main.clone(), mtpt_rich(Some(0.95))], &q).1[1], (false, "other_organelle_copy"));
        let plain = ComponentParams::default();
        assert_eq!(decide(&[main.clone(), mtpt_rich(Some(0.067))], &plain).1[1], (true, "depth_like_reference"));
        assert_eq!(decide(&[main, mtpt_rich(Some(0.95))], &plain).1[1], (false, "other_organelle"));
    }

    fn stat(length: usize, depth: f64, target_genes: usize, other_genes: usize) -> Stat {
        Stat {
            length,
            depth: Some(depth),
            target_genes,
            other_genes,
            closed: false,
            target_names: (0..target_genes).map(|i| format!("g{i}")).collect(),
            nuclear_rdna_bp: 0,
            other_kmer_share: None,
        }
    }

    #[test]
    fn the_safety_net_keeps_gene_free_components_at_the_organelle_depth_only() {
        let p = ComponentParams { gene_free_safety_net: true, ..ComponentParams::default() };
        // nuclear rDNA at the organelle's depth (Ulmus glabra), its ndhD-like stretch a gene
        let rdna = Stat { nuclear_rdna_bp: 11_348, ..stat(11_584, 101.0, 1, 0) };
        // a chromosome with a gene and a short rDNA-like stretch stays
        let insert = Stat { nuclear_rdna_bp: 1_500, ..stat(80_000, 100.0, 3, 0) };
        let (r, why) = reasons_with(
            &[
                stat(159_282, 120.0, 70, 2),
                // a gene-free chromosome at the organelle's depth (Silene, Larix)
                stat(40_000, 90.0, 0, 0),
                // the same with a plastid-derived insert of a few genes
                stat(60_000, 110.0, 0, 3),
                // a copy of the other organelle
                stat(30_000, 100.0, 0, 9),
                rdna,
                insert,
                // without genes, far from the organelle's depth either way
                stat(20_000, 30.0, 0, 0),
                stat(20_000, 400.0, 0, 0),
                // a target gene, however shallow: the net never removes it
                stat(9_000, 5.0, 1, 0),
            ],
            &p,
        );
        assert_eq!(r, Some(0));
        assert_eq!(
            why,
            [
                "reference",
                "gene_free",
                "gene_free",
                "other_organelle_copy",
                "nuclear_rrna",
                "target_genes",
                "gene_free_shallow",
                "depth_above_reference",
                "target_genes",
            ]
        );
        let kept: Vec<bool> = decide(&[stat(159_282, 120.0, 70, 2), stat(20_000, 30.0, 0, 0)], &p).1.into_iter().map(|c| c.0).collect();
        assert_eq!(kept, [true, true], "a shallow gene-free component stays");
        // depth not judged (shallow seeds): only the copy and the rRNA go
        let q = ComponentParams { judge_depth: false, ..p.clone() };
        let (_, why) = reasons_with(&[stat(150_000, 100.0, 60, 0), stat(20_000, 30.0, 0, 0), Stat { nuclear_rdna_bp: 1_000, ..stat(10_000, 100.0, 0, 0) }], &q);
        assert_eq!(why, ["reference", "gene_free", "nuclear_rrna"]);
    }

    #[test]
    fn the_nuclear_rdna_reference_matches_itself_and_not_random_sequence() {
        let unit: Vec<u8> = NUCLEAR_RDNA.lines().filter(|l| !l.starts_with('>')).flat_map(|l| l.trim().bytes()).collect();
        assert!(unit.len() > 10_000);
        assert_eq!(nuclear_rdna_bp(&unit), unit.len());
        let rc: Vec<u8> = unit.iter().rev().map(|&c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
        assert_eq!(nuclear_rdna_bp(&rc), unit.len());
        assert!(nuclear_rdna_bp(noncoding(50_000, 3).as_bytes()) < 100);
    }

    #[test]
    fn a_shallow_mixed_rdna_fragment_can_have_redundant_target_genes() {
        let p = ComponentParams { gene_free_safety_net: true, ..ComponentParams::default() };
        let closed = Stat { closed: true, ..stat(124_132, 88.2, 60, 1) };
        let spacer = Stat { nuclear_rdna_bp: 3_226, ..stat(41_112, 32.8, 2, 3) };
        let call = |reference: Stat, fragment: Stat| decide(&[reference, fragment], &p).1[1];
        assert_eq!(call(closed.clone(), spacer.clone()), (false, "nuclear_rrna_beside_closed_reference"));
        assert_eq!(call(Stat { closed: false, ..closed.clone() }, spacer.clone()), (true, "target_genes"));
        assert_eq!(call(closed, Stat { target_names: vec!["unique".into(), "g1".into()], ..spacer }), (true, "target_genes"));
    }

    /// `decide` with `p`: the reference and each component's reason.
    fn reasons_with(stats: &[Stat], p: &ComponentParams) -> (Option<usize>, Vec<&'static str>) {
        let (r, calls) = decide(stats, p);
        (r, calls.into_iter().map(|c| c.1).collect())
    }

    #[test]
    fn without_depth_judgement_only_the_gene_rules_remove() {
        let mut stats = vec![
            stat(16_785, 7.0, 12, 0),
            stat(20_000, 2.0, 0, 0),
            stat(3_000, 30.0, 0, 0),
            stat(3_600, 1.0, 1, 0),
        ];
        let p = ComponentParams {
            reject_beside_closed_reference: true,
            judge_depth: false,
            ..ComponentParams::default()
        };
        // an open reference: nothing goes on depth, shallow or deep
        let (_, open) = decide(&stats, &p);
        assert_eq!(open.iter().map(|x| x.0).collect::<Vec<_>>(), vec![true; 4]);
        assert_eq!(open[1].1, "depth_not_judged");
        // a closed reference (Acipenser ruthenus): its gene-free neighbours go on the gene rule
        stats[0].closed = true;
        let (_, closed) = decide(&stats, &p);
        assert_eq!(closed.iter().map(|x| x.0).collect::<Vec<_>>(), vec![true, false, false, false]);
        assert_eq!(closed[1].1, "no_genes_beside_closed_reference");
    }

    #[test]
    fn gene_free_components_go_beside_a_closed_reference_only() {
        let mut stats = vec![
            stat(15_000, 34.0, 12, 0),
            stat(84_000, 30.0, 0, 0),
            stat(10_000, 150.0, 0, 0),
            stat(3_000, 30.0, 1, 0),
        ];
        let p = ComponentParams {
            reject_beside_closed_reference: true,
            ..ComponentParams::default()
        };
        // an open reference: the old rule (the deep one goes on depth)
        let (_, open) = decide(&stats, &p);
        assert_eq!(open.iter().map(|x| x.0).collect::<Vec<_>>(), vec![true, true, false, true]);
        stats[0].closed = true;
        let (r, closed) = decide(&stats, &p);
        assert_eq!(r, Some(0));
        assert_eq!(closed.iter().map(|x| x.0).collect::<Vec<_>>(), vec![true, false, false, false]);
        assert_eq!(closed[1].1, "no_genes_beside_closed_reference");
        // the one gene of the small component is on the reference (g0): an insert; a gene the
        // reference lacks keeps it
        assert_eq!(closed[3].1, "genes_on_closed_reference");
        stats[3].target_names = vec!["other".into()];
        let (_, own) = decide(&stats, &p);
        assert_eq!(own[3], (true, "target_genes"));
        // off by default
        let (_, off) = decide(&stats, &ComponentParams::default());
        assert!(off[1].0);
    }

    fn reasons(stats: &[Stat]) -> (Option<usize>, Vec<&'static str>) {
        let (r, calls) = decide(stats, &ComponentParams::default());
        for (kept, reason) in &calls {
            let keeps = matches!(
                *reason,
                "reference" | "target_genes" | "depth_like_reference" | "no_reference" | "no_depth"
            );
            assert_eq!(*kept, keeps, "{reason}");
        }
        (r, calls.into_iter().map(|c| c.1).collect())
    }

    #[test]
    fn components_follow_the_links_in_segment_order() {
        let parts = components_of(6, &[(4, 1), (1, 2), (5, 5)]);
        assert_eq!(parts, vec![vec![0], vec![1, 2, 4], vec![3], vec![5]]);
        assert!(components_of(0, &[]).is_empty());
    }

    #[test]
    fn short_guard_honours_path_walk_and_graph_junction_records() {
        let names = ["host", "insert", "path_link", "walk_link", "free"].map(String::from);
        let text = "C\thost\t+\tinsert\t+\t0\t5M\nP\tp\tinsert+,path_link-\t*\nW\ts\t0\tchr\t0\t10\t>path_link<walk_link\n";
        let mut links = Vec::new();
        protect_physical_tracks(text, &names, &mut links);
        assert_eq!(components_of(names.len(), &links), [vec![0, 1, 2, 3], vec![4]]);
        let removed = FxHashSet::from_iter(["walk_link"]);
        let (kept, dropped) = filter_gfa_with_walks(text, &removed, true);
        assert_eq!(dropped, 1);
        assert!(!kept.contains("\nW\t"));
    }

    #[test]
    fn nuclear_repeats_at_another_depth_go_and_the_gene_rich_circle_stays() {
        // Climacium dendroides mitochondrion (v3 holdout, union arm): the genome and four of
        // its 27 other components
        let (r, why) = reasons(&[
            stat(119_515, 10.6, 1, 0),
            stat(719_779, 15.7, 1, 4),
            stat(104_863, 80.5, 38, 0),
            stat(14_521, 35.9, 0, 0),
            stat(14_696, 9.6, 0, 1),
        ]);
        assert_eq!(r, Some(2));
        assert_eq!(
            why,
            [
                "target_genes_but_depth_far_below_reference",
                "target_genes_but_depth_far_below_reference",
                "reference",
                "depth_below_reference",
                "depth_below_reference",
            ]
        );
        // Luzula sylvatica mitochondrion: 12 kb with one mitochondrial gene, not published
        let (r, why) = reasons(&[stat(642_734, 26.0, 37, 7), stat(12_309, 7.4, 1, 0)]);
        assert_eq!(r, Some(0));
        assert_eq!(why[1], "target_genes_but_depth_far_below_reference");
    }

    #[test]
    fn the_circles_of_a_multi_chromosome_mitochondrion_stay() {
        // Galeopsis tetrahit: gene-bearing circles down to half the reference's depth; the
        // last line is made up, a circle without panel genes at a comparable depth
        let (r, why) = reasons(&[
            stat(38_710, 27.5, 6, 0),
            stat(68_384, 28.8, 9, 0),
            stat(19_192, 14.7, 4, 1),
            stat(15_993, 18.8, 2, 1),
            stat(8_286, 11.1, 0, 0),
            stat(8_904, 20.0, 0, 0),
        ]);
        assert_eq!(r, Some(1));
        assert_eq!(
            why,
            [
                "target_genes",
                "reference",
                "target_genes",
                "target_genes",
                "depth_below_reference",
                "depth_like_reference",
            ]
        );
    }

    #[test]
    fn a_deeper_component_without_genes_and_the_other_organelle_go() {
        // Ulota crispa plastid: a 12 kb circle at 3.3 times the plastome's depth; the last
        // three lines are made up
        let (r, why) = reasons(&[
            stat(114_670, 93.4, 63, 0),
            stat(12_405, 304.9, 0, 0),
            stat(8_413, 36.2, 0, 0),
            // a mitochondrion beside the plastome, whatever its depth
            stat(100_000, 90.0, 2, 30),
            // an organelle-derived insert's few genes do not make a component the other's
            stat(30_000, 80.0, 1, 2),
            stat(30_000, 80.0, 0, 3),
        ]);
        assert_eq!(r, Some(0));
        assert_eq!(
            why,
            [
                "reference",
                "depth_above_reference",
                "depth_below_reference",
                "other_organelle",
                "target_genes",
                "depth_like_reference",
            ]
        );
    }

    #[test]
    fn the_factors_are_inclusive_and_ties_go_to_the_deeper_component() {
        let (r, why) = reasons(&[
            stat(500_000, 16.0, 3, 0),
            stat(50_000, 40.0, 3, 0),
            stat(1_000, 20.0, 0, 0),
            stat(1_000, 80.0, 0, 0),
            stat(1_000, 19.9, 0, 0),
            stat(1_000, 80.1, 0, 0),
            stat(1_000, 15.9, 1, 0),
            stat(1_000, 4_000.0, 1, 0),
        ]);
        assert_eq!(r, Some(1));
        assert_eq!(
            why,
            [
                "target_genes",
                "reference",
                "depth_like_reference",
                "depth_like_reference",
                "depth_below_reference",
                "depth_above_reference",
                "target_genes_but_depth_far_below_reference",
                "target_genes",
            ]
        );
    }

    #[test]
    fn nothing_is_removed_without_a_reference_or_without_depth() {
        // no target genes anywhere, or only beside more of the other organelle's
        let (r, why) = reasons(&[stat(9_000, 5.0, 0, 0), stat(9_000, 500.0, 1, 2)]);
        assert_eq!(r, None);
        assert_eq!(why, ["no_reference", "no_reference"]);
        let mut no_depth = stat(9_000, 0.0, 0, 0);
        no_depth.depth = None;
        let (r, why) = reasons(&[stat(9_000, 50.0, 4, 0), no_depth]);
        assert_eq!(r, Some(0));
        assert_eq!(why, ["reference", "no_depth"]);
    }

    #[test]
    fn filtering_keeps_the_other_lines_as_they_are() {
        let text = "H\tVN:Z:1.0\nS\ta\tACGT\tdp:f:9.0\nS\tb\tACGT\nS\tc\tGGCC\r\n\
                    L\ta\t+\tb\t-\t0M\nL\tc\t+\tc\t+\t0M\nP\tp1\ta+,b-\t*\nP\tp2\tc+\t*\n# note";
        let none = FxHashSet::default();
        assert_eq!(filter_gfa(text, &none), (text.to_string(), 0));
        let removed: FxHashSet<&str> = ["c"].into_iter().collect();
        let (out, dropped) = filter_gfa(text, &removed);
        assert_eq!(
            out,
            "H\tVN:Z:1.0\nS\ta\tACGT\tdp:f:9.0\nS\tb\tACGT\nL\ta\t+\tb\t-\t0M\nP\tp1\ta+,b-\t*\n# note"
        );
        assert_eq!(dropped, 2);
    }

    #[test]
    fn a_graph_is_filtered_by_genes_and_depth_and_everything_is_reported() {
        let dir = std::env::temp_dir().join(format!("ovasm-components-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        // "organelle": two linked segments holding two mitochondrial genes (one on the reverse
        // strand); "repeat": no genes, shallow; "circle": no genes, the organelle's depth;
        // "numt": a mitochondrial gene far below it; "plastid": plastid genes; "deep": no genes
        let organelle_a = noncoding(300, 1) + &gene(1) + &noncoding(200, 2);
        let organelle_b = String::from_utf8(crate::evidence::revcomp(gene(2).as_bytes())).unwrap()
            + &noncoding(900, 3);
        let segments = [
            ("organelle_a", organelle_a, 80.0),
            ("repeat", noncoding(2_000, 4), 12.0),
            ("organelle_b", organelle_b, 60.0),
            ("circle", noncoding(1_500, 5), 45.0),
            ("numt", noncoding(100, 6) + &gene(3), 9.0),
            ("plastid", gene(4) + &noncoding(50, 7) + &gene(5), 70.0),
            ("deep", noncoding(700, 8), 400.0),
        ];
        let mut gfa = String::from("H\tVN:Z:1.0\n");
        for (name, seq, depth) in &segments {
            gfa += &format!("S\t{name}\t{seq}\tLN:i:{}\tdp:f:{depth:.1}\n", seq.len());
        }
        gfa += "L\torganelle_a\t+\torganelle_b\t-\t0M\nL\tcircle\t+\tcircle\t+\t0M\n";
        gfa += "L\trepeat\t+\trepeat\t-\t0M\n";
        fs::write(dir.join("g.gfa"), &gfa).unwrap();
        let p = ComponentParams {
            min_other_genes: 2,
            ..ComponentParams::default()
        };
        let r = run(
            &dir.join("g.gfa"),
            "mitochondrion",
            &panel(),
            &p,
            &dir.join("out.gfa"),
            &dir.join("out.json"),
        )
        .unwrap();
        let by_first = |name: &str| r.components.iter().find(|c| c.segments[0] == name).unwrap();
        let organelle = by_first("organelle_a");
        assert_eq!(organelle.segments, ["organelle_a", "organelle_b"]);
        assert_eq!(r.reference_component, Some(organelle.id));
        let (la, lb) = (segments[0].1.len(), segments[2].1.len());
        let depth = (80.0 * la as f64 + 60.0 * lb as f64) / (la + lb) as f64;
        assert!((r.reference_depth.unwrap() - depth).abs() < 1e-9);
        assert_eq!(organelle.length, la + lb);
        let names = |v: &[(String, u64)]| v.iter().map(|x| x.0.clone()).collect::<Vec<_>>();
        assert_eq!(names(&organelle.target_genes), ["atp1", "cox1"]);
        assert!(organelle.other_genes.is_empty());
        let why: Vec<(&str, bool, &str)> = r
            .components
            .iter()
            .map(|c| (c.segments[0].as_str(), c.kept, c.reason))
            .collect();
        assert_eq!(
            why,
            [
                ("organelle_a", true, "reference"),
                ("repeat", false, "depth_below_reference"),
                ("circle", true, "depth_like_reference"),
                ("numt", false, "target_genes_but_depth_far_below_reference"),
                ("plastid", false, "other_organelle"),
                ("deep", false, "depth_above_reference"),
            ]
        );
        assert_eq!(names(&by_first("numt").target_genes), ["nad1"]);
        assert_eq!(names(&by_first("plastid").other_genes), ["psba", "rbcl"]);
        assert_eq!((r.kept_components, r.removed_components), (2, 4));
        assert_eq!((r.kept_segments, r.removed_segments), (3, 4));
        assert_eq!(r.kept_length, la + lb + 1_500);
        assert_eq!(
            r.kept_length + r.removed_length,
            segments.iter().map(|s| s.1.len()).sum::<usize>()
        );
        assert_eq!(r.removed_lines, 1);
        // the kept lines, unchanged and in order
        let expect: String = gfa
            .split_inclusive('\n')
            .filter(|l| l.starts_with('H') || l.contains("organelle_") || l.contains("\tcircle\t"))
            .collect();
        assert_eq!(fs::read_to_string(dir.join("out.gfa")).unwrap(), expect);
        let json: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(dir.join("out.json")).unwrap()).unwrap();
        assert_eq!(json["components"].as_array().unwrap().len(), 6);
        assert_eq!(json["components"][1]["reason"], "depth_below_reference");
        assert_eq!(json["components"][1]["length"], 2_000);
        assert_eq!(json["components"][1]["kept"], false);

        // the same graph for the plastid: the plastid component is the reference
        let r = run(
            &dir.join("g.gfa"),
            "plastid",
            &panel(),
            &p,
            &dir.join("out.gfa"),
            &dir.join("out.json"),
        )
        .unwrap();
        let reference = &r.components[r.reference_component.unwrap()];
        assert_eq!(reference.segments, ["plastid"]);
        let organelle = &r.components[0];
        assert_eq!(
            (organelle.kept, organelle.reason),
            (false, "other_organelle")
        );

        // a graph without target genes comes back byte for byte
        let plain = format!(
            "H\tVN:Z:1.0\nS\tx\t{}\tdp:f:5.0\nS\ty\t{}\tdp:f:900.0\n",
            noncoding(500, 9),
            noncoding(500, 10)
        );
        fs::write(dir.join("plain.gfa"), &plain).unwrap();
        let r = run(
            &dir.join("plain.gfa"),
            "mitochondrion",
            &panel(),
            &p,
            &dir.join("plain.out.gfa"),
            &dir.join("plain.json"),
        )
        .unwrap();
        assert_eq!((r.reference_component, r.removed_components), (None, 0));
        assert_eq!(
            fs::read_to_string(dir.join("plain.out.gfa")).unwrap(),
            plain
        );
        assert!(run(
            &dir.join("plain.gfa"),
            "nucleus",
            &panel(),
            &p,
            &dir.join("plain.out.gfa"),
            &dir.join("plain.json"),
        )
        .is_err());
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn pan_plastid_exclusion_keeps_shared_and_physically_linked_mtpt() {
        let dir = std::env::temp_dir().join(format!("ovasm-pan-plastid-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let sample = |mut seed: u64, n| -> String {
            (0..n).map(|_| b"ACGT"[(xorshift(&mut seed) & 3) as usize] as char).collect()
        };
        let mito = sample(120, 1200);
        let detached = sample(121, 530);
        let mate_linked = sample(122, 530);
        let graph_linked = sample(123, 530);
        let shared = sample(124, 530);
        let shallow = sample(125, 530);
        let spillover_branch = sample(126, 700);
        let read_linked = sample(127, 730);
        let pan = PanPlastid::new(
            [&mito, &shared].into_iter().map(|s| s.as_bytes()),
            [&detached, &mate_linked, &graph_linked, &shared, &shallow, &spillover_branch, &read_linked]
                .into_iter().map(|s| s.as_bytes()),
        );
        let gfa = dir.join("native.gfa");
        fs::write(&gfa, format!(
            "S\tmt\t{mito}\tdp:f:32\nS\tdetached\t{detached}\tdp:f:210\n\
             S\tmate\t{mate_linked}\tdp:f:210\nS\tgraph\t{graph_linked}\tdp:f:210\n\
             S\tshared\t{shared}\tdp:f:210\nS\tshallow\t{shallow}\tdp:f:40\n\
             S\tspill\t{spillover_branch}\tdp:f:210\nS\tjunction\t{read_linked}\tdp:f:210\n\
             L\tmt\t+\tgraph\t+\t0M\nL\tshared\t+\tspill\t+\t0M\nL\tshared\t+\tjunction\t+\t0M\n"
        )).unwrap();
        let reads = dir.join("reads.fastq");
        let qual = "I".repeat(150);
        fs::write(&reads, format!(
            "@bridge/1\n{}\n+\n{qual}\n@bridge/2\n{}\n+\n{qual}\n@junction\n{}{}\n+\n{qual}\n",
            &mito[..150], &mate_linked[..150], &mito[..75], &read_linked[..75],
        )).unwrap();
        let out = dir.join("kept.gfa");
        let report = run_with_short_guard(
            &gfa, "mitochondrion", &panel(), &ComponentParams::default(),
            &out, &dir.join("components.json"), None, None, Some(&pan), Some(&[reads]),
        ).unwrap();
        assert_eq!(report.removed_components, 2);
        assert_eq!(report.removed_length, detached.len() + spillover_branch.len());
        for (name, why) in [("detached", "pan_plastid_spillover"), ("spill", "pan_plastid_spillover_branch")] {
            let excluded = report.components.iter().find(|c| c.segments == [name]).unwrap();
            assert!(!excluded.kept);
            assert_eq!(excluded.reason, why);
        }
        let output = fs::read_to_string(out).unwrap();
        assert!(output.lines().any(|line| line == "L\tmt\t+\tgraph\t+\t0M"));
        for name in ["mt", "mate", "graph", "shared", "shallow", "junction"] {
            assert!(output.lines().any(|line| line.starts_with(&format!("S\t{name}\t"))));
        }
    }

    #[test]
    fn an_observed_plastid_copy_needs_a_local_mitochondrial_flank() {
        let dir = std::env::temp_dir().join(format!("ovasm-observed-pan-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        // Insert lengths are learned from uniquely placing these pairs. The
        // stop-rich repetitive fixture used by the gene tests cannot do that.
        let sequence = |n, mut state: u64| -> String {
            (0..n).map(|_| b"ACGT"[(xorshift(&mut state) & 3) as usize] as char).collect()
        };
        let mito = sequence(3_100, 328);
        let detached = sequence(1_000, 329);
        let integrated = sequence(800, 330);
        let pan = PanPlastid::new(
            [mito.as_bytes(), &detached.as_bytes()[..750], integrated.as_bytes()],
            [detached.as_bytes(), integrated.as_bytes()],
        ).with_observed_plastid([detached.as_bytes(), integrated.as_bytes()]);
        let gfa = dir.join("source.gfa");
        fs::write(&gfa, format!(
            "S\tmt\t{mito}\tdp:f:34\nS\tpt\t{detached}\tdp:f:199\nS\tmtpt\t{integrated}\tdp:f:155\nL\tmt\t+\tmtpt\t+\t0M\n"
        )).unwrap();
        let reads = dir.join("reads.fasta");
        let mut library = String::new();
        for start in (10..2_600).step_by(33) {
            let mate = crate::evidence::revcomp(&mito.as_bytes()[start + 205..start + 355]);
            library.push_str(&format!(">control{start}/1\n{}\n>control{start}/2\n{}\n",
                &mito[start..start + 150], String::from_utf8(mate).unwrap()));
        }
        for left in 65..85 {
            library.push_str(&format!(">junction{left}\n{}{}\n",
                &mito[mito.len() - left..], &integrated[..150 - left]));
        }
        fs::write(&reads, library).unwrap();
        let out = dir.join("kept.gfa");
        let report = run_with_short_guard(&gfa, "mitochondrion", &panel(), &ComponentParams::default(),
            &out, &dir.join("components.json"), None, None, Some(&pan), Some(&[reads])).unwrap();
        let pt = report.components.iter().find(|c| c.segments == ["pt"]).unwrap();
        assert!(!pt.kept);
        assert_eq!(pt.reason, "pan_observed_plastid_without_host_flank");
        assert!(fs::read_to_string(out).unwrap().contains("L\tmt\t+\tmtpt\t+\t0M"));
        fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn original_read_filter_removes_only_fully_explained_unmarked_components() {
        let dir = std::env::temp_dir().join(format!("ovasm-read-origin-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let sequences = [
            ("marker", gene(1)),
            ("nuclear", noncoding(500, 20)),
            ("gene_free_circle", noncoding(500, 21)),
            ("shared", noncoding(500, 22)),
            ("unresolved", noncoding(500, 23)),
            ("gap", noncoding(500, 24)),
            ("multi_a", noncoding(500, 25)),
            ("multi_b", noncoding(500, 26)),
        ];
        let mut graph: String = sequences
            .iter()
            .map(|(name, seq)| format!("S\t{name}\t{seq}\tdp:f:100\nL\t{name}\t+\t{name}\t+\t0M\n"))
            .collect();
        graph += "L\tmulti_a\t+\tmulti_b\t+\t0M\n";
        fs::write(dir.join("g.gfa"), graph).unwrap();
        let baseline = run(
            &dir.join("g.gfa"),
            "mitochondrion",
            &panel(),
            &ComponentParams::default(),
            &dir.join("before.gfa"),
            &dir.join("before.json"),
        )
        .unwrap();
        assert_eq!(baseline.kept_components, 7);
        let mut origins: Vec<SegmentOrigin> = sequences
            .iter()
            .map(|(name, seq)| SegmentOrigin {
                segment: name.to_string(),
                sequence: seq.clone(),
                associated_reads: 2,
                nuclear_context_reads: 2,
                periodic_compatible_reads: 0,
                unresolved_reads: 0,
                nuclear_covered_intervals: vec![(0, seq.len())],
            })
            .collect();
        origins[2].nuclear_context_reads = 0;
        origins[2].periodic_compatible_reads = 2;
        origins[3].nuclear_context_reads = 1;
        origins[3].periodic_compatible_reads = 1;
        origins[4].nuclear_context_reads = 1;
        origins[4].unresolved_reads = 1;
        origins[5].nuclear_covered_intervals = vec![(0, 200), (201, 500)];
        // Sequence is omitted from the output report, but is required in input evidence.
        let entries: Vec<serde_json::Value> = origins
            .iter()
            .map(|o| {
                let mut v = serde_json::to_value(o).unwrap();
                v["sequence"] = o.sequence.clone().into();
                v
            })
            .collect();
        let mut document = serde_json::json!({"schema":"ovasm.read-origins.v1",
            "original_reads":"fixture.fastq", "scanned_reads":16,
            "scope":"controlled complete read-context comparisons", "segments":entries});
        let origin_path = dir.join("origins.json");
        fs::write(&origin_path, document.to_string()).unwrap();
        let p = ComponentParams {
            read_origins: Some(origin_path.clone()),
            out_assigned_gfa: Some(dir.join("assigned.gfa")),
            out_unassigned_gfa: Some(dir.join("unassigned.gfa")),
            ..ComponentParams::default()
        };
        let after = run(
            &dir.join("g.gfa"),
            "mitochondrion",
            &panel(),
            &p,
            &dir.join("after.gfa"),
            &dir.join("after.json"),
        )
        .unwrap();
        assert_eq!((after.kept_components, after.removed_components), (6, 1));
        assert_eq!(after.components[2].target_assignment, "candidate_target");
        assert_eq!(after.components[3].target_assignment, "unassigned");
        assert_eq!(after.components[4].target_assignment, "unassigned");
        assert_eq!(after.components[5].target_assignment, "unassigned");
        assert_eq!(after.components[6].target_assignment, "candidate_target");
        let assigned = fs::read_to_string(dir.join("assigned.gfa")).unwrap();
        let unassigned = fs::read_to_string(dir.join("unassigned.gfa")).unwrap();
        assert!(assigned.contains("S\tgene_free_circle\t"));
        assert!(!assigned.contains("S\tshared\t"));
        assert!(unassigned.contains("S\tshared\t"));
        assert!(unassigned.contains("S\tunresolved\t"));
        assert_eq!(after.components[1].reason, "nuclear_read_context");
        assert!(after.components[0].kept);
        assert!(after.components[2..].iter().all(|c| c.kept));
        let output = fs::read_to_string(dir.join("after.gfa")).unwrap();
        assert!(!output.contains("\tnuclear\t"));
        assert!(output.contains("\tgene_free_circle\t"));
        assert_eq!(
            after.components[1].read_origin_evidence[0].associated_reads,
            2
        );
        document["segments"][1]["sequence"] = "wrong graph".into();
        fs::write(&origin_path, document.to_string()).unwrap();
        assert!(run(
            &dir.join("g.gfa"),
            "mitochondrion",
            &panel(),
            &p,
            &dir.join("stale.gfa"),
            &dir.join("stale.json")
        )
        .is_err());
        fs::remove_dir_all(dir).unwrap();
    }
}

#[cfg(test)]
mod origin_tests {
    use super::*;
    fn certificate() -> SegmentOrigin {
        SegmentOrigin {
            segment: "repeat".into(),
            sequence: "ACGTACGT".into(),
            associated_reads: 2,
            nuclear_context_reads: 2,
            periodic_compatible_reads: 0,
            unresolved_reads: 0,
            nuclear_covered_intervals: vec![(0, 4), (4, 8)],
        }
    }
    #[test]
    fn all_reads_and_full_sequence_needed() {
        let mut o = certificate();
        assert!(o.nuclear_only().unwrap());
        o.nuclear_covered_intervals = vec![(0, 3), (4, 8)];
        assert!(!o.nuclear_only().unwrap());
        o.nuclear_covered_intervals = vec![(0, 8)];
        o.nuclear_context_reads = 1;
        o.periodic_compatible_reads = 1;
        assert!(!o.nuclear_only().unwrap());
        o.periodic_compatible_reads = 0;
        o.unresolved_reads = 1;
        assert!(!o.nuclear_only().unwrap());
    }
    #[test]
    fn invalid_counts_and_coordinates_are_errors() {
        let mut o = certificate();
        o.associated_reads = 3;
        assert!(o.nuclear_only().is_err());
        o.associated_reads = 2;
        o.nuclear_covered_intervals = vec![(0, 9)];
        assert!(o.nuclear_only().is_err());
    }
}

#[cfg(test)]
mod short_guard_propagation_tests {
    use super::*;
    use crate::seed_detect_cli::first_round::{ComponentAnchor, ComponentSignal};

    #[test]
    fn confirmed_source_and_paired_mate_links_clean_foreign_without_touching_host() {
        let dir = std::env::temp_dir().join(format!("ovasm-ck-prop-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let host_seq = "ACGTACGTACTG".repeat(30);
        let foreign_confirmed_seq = "TTGCAATTGCAACGT".repeat(24);
        let foreign_insuff_seq = "GGATCCGGATCCAT".repeat(20);
        let foreign_mate_seq = "CCGGTTAACCAAGG".repeat(20);
        let bridged_seq = "GATTACAGATTACA".repeat(20);
        let gfa = dir.join("g.gfa");
        fs::write(&gfa, format!(
            "H\tVN:Z:1.0\nS\th\t{host_seq}\nS\tf1\t{foreign_confirmed_seq}\n\
             S\tf2\t{foreign_insuff_seq}\nS\tf3\t{foreign_mate_seq}\nS\tb\t{bridged_seq}\n"
        )).unwrap();
        let g = parse_gfa(&gfa).unwrap();
        let fq = dir.join("paired.fastq");
        let mut reads = String::new();
        for i in 0..4 {
            reads.push_str(&format!(
                "@r{i}/1\n{r1}\n+\n{q1}\n@r{i}/2\n{r2}\n+\n{q2}\n",
                r1 = &foreign_confirmed_seq[..60], q1 = "I".repeat(60),
                r2 = &foreign_mate_seq[..60], q2 = "I".repeat(60),
            ));
            reads.push_str(&format!(
                "@m{i}/1\n{r1}\n+\n{q1}\n@m{i}/2\n{r2}\n+\n{q2}\n",
                r1 = &foreign_confirmed_seq[..60], q1 = "I".repeat(60),
                r2 = &bridged_seq[..60], q2 = "I".repeat(60),
            ));
            reads.push_str(&format!(
                "@h{i}/1\n{r1}\n+\n{q1}\n@h{i}/2\n{r2}\n+\n{q2}\n",
                r1 = &host_seq[..60], q1 = "I".repeat(60),
                r2 = &bridged_seq[..60], q2 = "I".repeat(60),
            ));
        }
        fs::write(&fq, reads).unwrap();
        let mk_comp = |id: usize, name: &str, kept: bool, status: &'static str, src: Option<&str>, anchor_bp: usize| ComponentReport {
            id,
            segments: vec![name.into()],
            length: g.seqs[id].len(),
            depth: Some(10.0),
            depth_ratio: Some(1.0),
            target_genes: if name == "h" { vec![("cox1".into(), 1)] } else { Vec::new() },
            other_genes: Vec::new(),
            kept,
            reason: if kept { "reference" } else { "cross_kingdom_foreign_component" },
            nuclear_rdna_bp: 0,
            other_kmer_share: None,
            read_origin_evidence: Vec::new(),
            read_origin_status: None,
            target_assignment: if kept { "candidate_target" } else { "excluded" },
            cross_kingdom: Some(GuardEvidence {
                status,
                host_depth_ratio: Some(1.0),
                signal: ComponentSignal {
                    host_marker: name == "h",
                    host_target_marker: name == "h",
                    conflict: false,
                    foreign_source: src.map(str::to_owned),
                    independent_foreign_families: anchor_bp >= 600,
                    strongest_foreign_bp: if anchor_bp >= 150 { anchor_bp } else { 0 },
                    anchors: if anchor_bp > 0 {
                        vec![ComponentAnchor {
                            segment: name.into(),
                            source: src.unwrap().into(),
                            family: "atpa".into(),
                            interval: [0, anchor_bp],
                            covered_bp: anchor_bp,
                        }]
                    } else { Vec::new() },
                },
            }),
        };
        let mut comps = vec![
            mk_comp(0, "h", true, "host_evidence", None, 0),
            mk_comp(1, "f1", false, "foreign_component", Some("landplants.plastid"), 600),
            mk_comp(2, "f2", true, "insufficient_foreign_evidence_at_component_depth", Some("landplants.plastid"), 120),
            mk_comp(3, "f3", true, "no_foreign_evidence", None, 0),
            mk_comp(4, "b", true, "no_foreign_evidence", None, 0),
        ];
        let parts: Vec<Vec<usize>> = (0..5).map(|i| vec![i]).collect();
        let mut removed = FxHashSet::from_iter(["f1"]);
        apply_short_guard_propagation(&mut comps, &mut removed, &g, &parts, Some(&[fq])).unwrap();
        assert!(!comps[2].kept && comps[2].reason == "cross_kingdom_confirmed_foreign_source");
        assert!(!comps[3].kept && comps[3].reason == "cross_kingdom_foreign_mate_linked");
        assert!(comps[4].kept, "host-mate-linked component must stay protected");
        assert!(comps[0].kept);
        let _ = fs::remove_dir_all(dir);
    }
}
