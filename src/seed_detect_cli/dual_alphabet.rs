//! Explicit CLR motif and mixed-alphabet detection. The normal recruitment path is independent.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::time::Instant;

use anyhow::{bail, ensure, Context, Result};
use serde::{Deserialize, Serialize};

use super::protein::cross_frame::{Evidence, Hit, MotifPair, Scanner};
use super::{scan_with, DetectArgs, DetectorKind, LoadedLibrary};
use crate::seed_detect::{Detection, Detector, Method, Profile};
use crate::seeddb::Lineage;

#[derive(Deserialize)]
pub(super) struct ProfileMotif {
    lineages: Vec<String>,
    #[serde(flatten)]
    pair: MotifPair,
}

pub(super) fn validate_membership(motifs: &[ProfileMotif]) -> Result<()> {
    let mut seen = BTreeSet::new();
    for motif in motifs {
        let id = &motif.pair.id;
        ensure!(
            !id.trim().is_empty() && seen.insert(id),
            "empty or duplicate motif pair ID {id:?}"
        );
        let mut lineages = BTreeSet::new();
        ensure!(!motif.lineages.is_empty(), "motif pair {id:?} has no lineage");
        for lineage in &motif.lineages {
            ensure!(
                matches!(lineage.as_str(), "landplants" | "metazoa" | "fungi")
                    && lineages.insert(lineage),
                "invalid or duplicate lineage {lineage:?} in motif pair {id:?}"
            );
            ensure!(
                motif.pair.target != "plastid" || lineage == "landplants",
                "plastid motif pair {id:?} is incompatible with {lineage}"
            );
        }
    }
    Ok(())
}

#[derive(Default, Serialize)]
struct Votes {
    dna: bool,
    protein_families: BTreeSet<String>,
    cross_frame: bool,
    score: u8,
}

fn overlaps_at_locus(first: &Hit, second: &Hit) -> bool {
    let [left, right] = first.read_interval;
    let [other_left, other_right] = second.read_interval;
    let overlap = right.min(other_right).saturating_sub(left.max(other_left));
    let shorter = (right - left).min(other_right - other_left);
    overlap > 0 && overlap >= shorter.div_ceil(2)
}

fn collect_votes(dna: Option<&str>, hits: &[Hit]) -> BTreeMap<String, Votes> {
    let mut votes = BTreeMap::<String, Votes>::new();
    if let Some(target) = dna {
        votes.entry(target.to_owned()).or_default().dna = true;
    }
    for hit in hits {
        // Source labels that explain the same motif locus cannot independently support a read.
        if hits.iter().any(|other| other.target != hit.target && overlaps_at_locus(hit, other)) {
            continue;
        }
        let evidence = votes.entry(hit.target.clone()).or_default();
        evidence.protein_families.insert(hit.family.clone());
        evidence.cross_frame |= hit.cross_frame_links > 0;
    }
    for evidence in votes.values_mut() {
        let has_protein = !evidence.protein_families.is_empty();
        evidence.score = 2 * u8::from(evidence.dna)
            + 2 * u8::from(has_protein)
            + u8::from(evidence.protein_families.len() > 1)
            + 2 * u8::from(evidence.dna && has_protein);
    }
    votes
}

fn choose_target(
    votes: &BTreeMap<String, Votes>,
    score: impl Fn(&Votes) -> u8,
) -> Option<String> {
    let best_score = votes.values().map(&score).max()?;
    if best_score == 0 {
        return None;
    }
    let mut best = votes.iter().filter(|(_, evidence)| score(evidence) == best_score);
    best.next().and_then(|(target, _)| best.next().is_none().then(|| target.clone()))
}

#[derive(Default, Serialize)]
struct Counts {
    reads_scanned: usize,
    bases_scanned: usize,
    candidate_reads: usize,
    truncated_reads: usize,
    dna_assigned_reads: usize,
    protein_assigned_reads: usize,
    same_target_both_reads: usize,
    cross_frame_assigned_reads: usize,
    assigned: BTreeMap<String, usize>,
}

#[derive(Serialize)]
struct Candidate<'a> {
    file_index: usize,
    ordinal: usize,
    read_id: &'a str,
    target: Option<String>,
    dna_target: Option<String>,
    protein_target: Option<String>,
    same_target_both: bool,
    truncated: bool,
    votes: BTreeMap<String, Votes>,
    dna_hits: &'a [crate::seed_detect::Hit],
    protein_hits: &'a [Hit],
}

pub(super) fn run(
    args: DetectArgs,
    library: LoadedLibrary,
    kind: DetectorKind,
    started: Instant,
) -> Result<()> {
    let combined = matches!(kind, DetectorKind::Combined);
    ensure!(!matches!(args.profile, Profile::Short), "motif pair detection requires long reads");
    ensure!(!combined || matches!(args.profile, Profile::Clr), "combined detection is experimental on CLR only");
    ensure!(
        args.min_protein_orf.is_none() && args.bait_flank == 0 && args.max_seeds == 0,
        "cross-frame detection reports motif pairs without ORF filtering or bait export"
    );
    let lineage = args.lineage.context("cross-frame detection requires --lineage")?;
    let profiles = library.protein_profiles.context("cross-frame detection requires format 3 lineage profiles")?;
    let code = profiles.translation_code(lineage, args.genetic_code)?;
    let motifs = library.protein_motif_pairs.into_iter()
        .filter(|motif| motif.lineages.iter().any(|name| name == lineage.name()))
        .map(|motif| motif.pair)
        .collect::<Vec<_>>();
    ensure!(!motifs.is_empty(), "the library has no motif pairs for {}", lineage.name());
    let motif_count = motifs.len();
    let protein = Scanner::from_pairs(code, motifs)?;

    let dna_count = if combined { library.markers.len() } else { 0 };
    let k = args.k.unwrap_or(13);
    let dna = if combined {
        ensure!(dna_count > 0, "combined detection requires DNA windows");
        ensure!(matches!(args.method, Method::Linked | Method::Gapped), "combined detection uses gapped DNA matching");
        Some(Detector::new(library.markers, args.profile, Method::Gapped, k)?)
    } else {
        if args.k.is_some() || args.method != Method::Linked {
            bail!("--method and --k require DNA windows");
        }
        None
    };

    let pool = rayon::ThreadPoolBuilder::new().num_threads(args.threads).build()?;
    fs::create_dir(&args.out).with_context(|| format!("creating new directory {}", args.out.display()))?;
    let part = args.out.join("candidates.jsonl.part");
    let mut output = BufWriter::new(File::create(&part)?);
    let mut counts = Counts::default();
    let scan_started = Instant::now();
    pool.install(|| {
        scan_with(
            &args.reads,
            |bases| {
                let dna_hits = dna.as_ref().map_or_else(Detection::default, |index| index.detect(bases));
                (dna_hits, protein.detect(bases))
            },
            |record, (dna, protein): (Detection, Evidence)| {
                counts.reads_scanned += 1;
                counts.bases_scanned += record.bases.len();
                let truncated = dna.truncated || protein.truncated;
                if dna.hits.is_empty() && protein.hits.is_empty() && !truncated {
                    return Ok(());
                }
                counts.candidate_reads += 1;
                counts.truncated_reads += usize::from(truncated);
                let votes = collect_votes(dna.target.as_deref(), &protein.hits);
                let target = if truncated { None } else { choose_target(&votes, |vote| vote.score) };
                let protein_target = if protein.truncated {
                    None
                } else {
                    choose_target(&votes, |vote| vote.protein_families.len().min(2) as u8)
                };
                counts.dna_assigned_reads += usize::from(dna.target.is_some());
                counts.protein_assigned_reads += usize::from(protein_target.is_some());
                let same_target_both = target.as_ref().is_some_and(|target| {
                    votes.get(target).is_some_and(|vote| vote.dna && !vote.protein_families.is_empty())
                });
                counts.same_target_both_reads += usize::from(same_target_both);
                if let Some(target) = &target {
                    *counts.assigned.entry(target.clone()).or_default() += 1;
                    if votes.get(target).is_some_and(|vote| vote.cross_frame) {
                        counts.cross_frame_assigned_reads += 1;
                    }
                }
                serde_json::to_writer(&mut output, &Candidate {
                    file_index: record.file_index,
                    ordinal: record.ordinal,
                    read_id: &record.id,
                    target,
                    dna_target: dna.target,
                    protein_target,
                    same_target_both,
                    truncated,
                    votes,
                    dna_hits: &dna.hits,
                    protein_hits: &protein.hits,
                })?;
                writeln!(output)?;
                Ok(())
            },
        )
    })?;
    output.flush()?;
    drop(output);
    fs::rename(part, args.out.join("candidates.jsonl"))?;
    let report = serde_json::json!({
        "format_version": 1,
        "tool": "ovasm seedlib detect",
        "detector": if combined { "combined" } else { "cross-frame-protein" },
        "library": library.name,
        "library_path": args.library,
        "library_sha256": library.sha256,
        "reads": args.reads,
        "profile": args.profile,
        "lineage": lineage.name(),
        "genetic_code": code,
        "motif_pairs": motif_count,
        "dna_markers": dna_count,
        "dna_method": combined.then_some(Method::Gapped),
        "dna_k": combined.then_some(k),
        "threads": args.threads,
        "counts": counts,
        "scan_seconds": scan_started.elapsed().as_secs_f64(),
        "elapsed_seconds": started.elapsed().as_secs_f64(),
        "peak_rss_mb": crate::recruit::peak_rss_mb(),
    });
    let report_path = args.out.join("report.json");
    let mut out = BufWriter::new(File::create(&report_path)?);
    serde_json::to_writer_pretty(&mut out, &report)?;
    writeln!(out)?;
    out.flush()?;
    println!("{}", report_path.display());
    Ok(())
}
