//! Explicit motif and mixed-alphabet detection. The normal recruitment path is independent.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::time::Instant;

use anyhow::{bail, ensure, Context, Result};
use serde::{Deserialize, Serialize};
use serde_json::value::RawValue;

use super::protein::cross_frame::{ClrIndelEvidence, Evidence, Hit, MotifPair, Scanner};
use super::{scan_with, DetectArgs, DetectorKind, LoadedLibrary};
use crate::seed_detect::{is_unvetoed_seed, Detection, Detector, Method, Profile};
use crate::seeddb::Lineage;

#[derive(Deserialize)]
pub(super) struct ProfileMotif {
    pub(super) lineages: Vec<String>,
    #[serde(default)]
    pub(super) genetic_codes: Vec<u8>,
    #[serde(flatten)]
    pub(super) pair: MotifPair,
}

#[derive(Deserialize)]
struct MotifMembership {
    id: String,
    target: String,
    lineages: Vec<String>,
    #[serde(default)]
    genetic_codes: Vec<u8>,
}

pub(super) fn motif_pairs_for_lineage(
    motifs: &[ProfileMotif], lineage: Lineage, code: u8,
) -> Vec<MotifPair> {
    motifs.iter()
        .filter(|motif| (motif.genetic_codes.is_empty() || motif.genetic_codes.contains(&code))
            && motif.lineages.iter().any(|name| name == lineage.name()))
        .map(|motif| motif.pair.clone())
        .collect()
}

pub(super) fn decode_motif(raw: &RawValue, version: u32) -> Result<ProfileMotif> {
    let motif: ProfileMotif = serde_json::from_str(raw.get()).context("parsing a selected protein motif pair")?;
    ensure!(version >= 5 || (motif.pair.left_allowed.is_none() && motif.pair.right_allowed.is_none()),
        "motif {:?} needs format 5 to use allowed residue sets", motif.pair.id);
    Ok(motif)
}

pub(super) fn select_raw_motifs<'a>(
    motifs: &[&'a RawValue], active: Option<Lineage>, version: u32,
) -> Result<Vec<&'a RawValue>> {
    let mut seen = BTreeSet::new();
    let mut selected = Vec::new();
    for &raw in motifs {
        let motif: MotifMembership = serde_json::from_str(raw.get()).context("parsing motif lineage membership")?;
        let id = &motif.id;
        ensure!(
            !id.trim().is_empty() && seen.insert(id.clone()),
            "empty or duplicate motif pair ID {id:?}"
        );
        let mut lineages = BTreeSet::new();
        ensure!(!motif.lineages.is_empty(), "motif pair {id:?} has no lineage");
        for name in &motif.lineages {
            let lineage = Lineage::from_name(name)
                .with_context(|| format!("invalid lineage {name:?} in motif pair {id:?}"))?;
            ensure!(
                lineages.insert(name.as_str()),
                "duplicate lineage {name:?} in motif pair {id:?}"
            );
            ensure!(
                motif.target != "plastid" || lineage.has_plastid(),
                "plastid motif pair {id:?} is incompatible with {name}"
            );
        }
        ensure!(version >= 5 || motif.genetic_codes.is_empty(),
            "motif {id:?} needs format 5 for a genetic-code filter");
        let mut codes = BTreeSet::new();
        for code in motif.genetic_codes {
            ensure!(codes.insert(code), "motif {id:?} repeats genetic code {code}");
            crate::panel::genetic_code(code).with_context(|| format!("motif {id:?} genetic code"))?;
        }
        if active.map_or(true, |lineage| lineages.contains(lineage.name())) {
            selected.push(raw);
        }
    }
    Ok(selected)
}

const CONFLICT_MARGIN: u8 = 2;
const MAX_INDEPENDENT_SUPPORT: usize = 3;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Channel {
    Dna,
    Protein,
}

#[derive(Clone, Copy)]
struct Observation<'a> {
    target: &'a str,
    marker: &'a str,
    interval: [usize; 2],
    channel: Channel,
    quality: u8,
    cross_frame: bool,
}

#[derive(Default, Serialize)]
struct Votes {
    dna: bool,
    dna_windows: BTreeSet<String>,
    protein_families: BTreeSet<String>,
    cross_frame: bool,
    dna_score: u8,
    protein_score: u8,
    score: u8,
    #[serde(skip)]
    dna_intervals: Vec<[usize; 2]>,
    #[serde(skip)]
    protein_intervals: Vec<[usize; 2]>,
}

fn observations<'a>(dna: &'a Detection, proteins: &'a [Hit]) -> Vec<Observation<'a>> {
    let mut evidence = Vec::with_capacity(dna.hits.len() + proteins.len());
    for hit in dna.hits.iter().filter(|hit| is_unvetoed_seed(hit, &dna.hits)) {
        let span = hit.end - hit.start;
        let quality = if hit.edits == 0 { 5 } else if hit.edits * 20 <= span { 4 } else { 3 };
        evidence.push(Observation {
            target: &hit.target,
            marker: &hit.marker_id,
            interval: [hit.start, hit.end],
            channel: Channel::Dna,
            quality,
            cross_frame: false,
        });
    }
    for hit in proteins {
        let edited = hit.pair.left.indel_bases != 0 || hit.pair.right.indel_bases != 0;
        let quality = if edited { 3 } else if hit.confidence >= 90 { 5 }
            else if hit.confidence >= 75 { 4 } else { 3 };
        evidence.push(Observation {
            target: &hit.target,
            marker: &hit.family,
            interval: hit.read_interval,
            channel: Channel::Protein,
            quality,
            cross_frame: hit.cross_frame_links > 0,
        });
    }
    evidence
}

fn overlap(first: [usize; 2], second: [usize; 2]) -> usize {
    first[1].min(second[1]).saturating_sub(first[0].max(second[0]))
}

fn overlaps_at_locus(first: [usize; 2], second: [usize; 2]) -> bool {
    let shorter = (first[1] - first[0]).min(second[1] - second[0]);
    shorter > 0 && overlap(first, second) >= shorter.div_ceil(2)
}

fn collect_votes(evidence: &[Observation<'_>]) -> BTreeMap<String, Votes> {
    let mut qualified: Vec<_> = evidence.iter().filter(|hit| {
        !evidence.iter().any(|other| {
            other.target != hit.target && other.quality + CONFLICT_MARGIN > hit.quality
                && overlaps_at_locus(hit.interval, other.interval)
        })
    }).collect();
    qualified.sort_unstable_by_key(|hit| (
        Reverse(hit.quality), hit.target, hit.channel, hit.marker, hit.interval,
    ));
    let mut votes = BTreeMap::<String, Votes>::new();
    for hit in qualified {
        let vote = votes.entry(hit.target.to_owned()).or_default();
        let (markers, intervals, score) = match hit.channel {
            Channel::Dna => (&mut vote.dna_windows, &mut vote.dna_intervals, &mut vote.dna_score),
            Channel::Protein => (&mut vote.protein_families, &mut vote.protein_intervals, &mut vote.protein_score),
        };
        if markers.len() >= MAX_INDEPENDENT_SUPPORT || markers.contains(hit.marker)
            || intervals.iter().any(|&other| overlap(other, hit.interval) != 0)
        {
            continue;
        }
        *score = if markers.is_empty() { hit.quality } else { *score + CONFLICT_MARGIN };
        markers.insert(hit.marker.to_owned());
        intervals.push(hit.interval);
        vote.cross_frame |= hit.cross_frame;
    }
    for vote in votes.values_mut() {
        vote.dna = vote.dna_score > 0;
        let corroborated = vote.dna && vote.protein_score > 0;
        vote.score = vote.dna_score + vote.protein_score + u8::from(corroborated);
    }
    votes
}

fn choose_target(votes: &BTreeMap<String, Votes>, score: impl Fn(&Votes) -> u8) -> Option<String> {
    let (best_target, best) = votes.iter().max_by_key(|(_, vote)| score(vote))?;
    let high = score(best);
    let runner_up = votes.iter().filter(|(target, _)| *target != best_target)
        .map(|(_, vote)| score(vote)).max().unwrap_or(0);
    (high > 0 && (runner_up == 0 || high >= runner_up + CONFLICT_MARGIN)).then(|| best_target.clone())
}

/// Use both validated evidence streams independently. The installed read-recruitment
/// defaults are outside this explicit detector.
pub(super) fn combined_target(dna: &Detection, protein: &Evidence) -> Option<String> {
    if dna.truncated || protein.truncated {
        return None;
    }
    choose_target(&collect_votes(&observations(dna, &protein.hits)), |vote| vote.score)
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
    #[serde(skip_serializing_if = "is_empty")]
    clr_indel: RescueCounts,
    assigned: BTreeMap<String, usize>,
}

#[derive(Default, Serialize)]
struct RescueCounts {
    attempted_reads: usize,
    saturated_reads: usize,
    recovered_reads: usize,
    repaired_anchors: usize,
}

fn is_empty(counts: &RescueCounts) -> bool {
    counts.attempted_reads == 0
}

#[derive(Serialize)]
struct RescueReceipt<'a> {
    file_index: usize,
    ordinal: usize,
    read_id: &'a str,
    strict_hit: bool,
    strict_truncated: bool,
    repair: Option<&'a ClrIndelEvidence>,
    repaired_motif_hits: usize,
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
    ensure!(!combined || matches!(args.profile, Profile::Clr | Profile::Short),
        "combined detection is experimental on CLR and short reads only");
    ensure!(
        args.min_protein_orf.is_none() && args.bait_flank == 0 && args.max_seeds == 0,
        "cross-frame detection reports motif pairs without ORF filtering or bait export"
    );
    let lineage = args.lineage.context("cross-frame detection requires --lineage")?;
    ensure!(!args.clr_indel || (matches!(args.profile, Profile::Clr) && lineage == Lineage::Landplants),
        "--clr-indel requires --profile clr --lineage landplants");
    let profiles = library.protein_profiles.context("cross-frame detection requires lineage profiles")?;
    let code = profiles.translation_code(lineage, args.genetic_code)?;
    let motifs = motif_pairs_for_lineage(&library.protein_motif_pairs, lineage, code);
    ensure!(!motifs.is_empty(), "the library has no motif pairs for {}", lineage.name());
    let motif_count = motifs.len();
    let protein = if args.clr_indel {
        Scanner::from_pairs_clr(code, motifs)?
    } else {
        Scanner::from_pairs(code, motifs)?
    };

    let dna_count = if combined { library.markers.len() } else { 0 };
    let k = args.k.unwrap_or(if matches!(args.profile, Profile::Short) { 17 } else { 13 });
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
    let repair_part = args.out.join("clr-indel.jsonl.part");
    let mut repair_output = args.clr_indel.then(|| File::create(&repair_part).map(BufWriter::new)).transpose()?;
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
                if let Some(out) = repair_output.as_mut() {
                    let repair = protein.clr_indel.as_ref();
                    let repaired_motif_hits = if repair.is_some() { protein.hits.len() } else { 0 };
                    if let Some(repair) = repair {
                        counts.clr_indel.attempted_reads += 1;
                        counts.clr_indel.saturated_reads += usize::from(repair.saturated);
                        counts.clr_indel.recovered_reads += usize::from(repaired_motif_hits != 0);
                        counts.clr_indel.repaired_anchors += repair.repaired_anchors;
                    }
                    serde_json::to_writer(&mut *out, &RescueReceipt {
                        file_index: record.file_index,
                        ordinal: record.ordinal,
                        read_id: &record.id,
                        strict_hit: repair.is_none() && !protein.hits.is_empty(),
                        strict_truncated: protein.truncated,
                        repair,
                        repaired_motif_hits,
                    })?;
                    writeln!(out)?;
                }
                if dna.hits.is_empty() && protein.hits.is_empty() && !truncated {
                    return Ok(());
                }
                counts.candidate_reads += 1;
                counts.truncated_reads += usize::from(truncated);
                let observed = observations(&dna, &protein.hits);
                let votes = collect_votes(&observed);
                let target = if truncated { None } else { choose_target(&votes, |vote| vote.score) };
                let protein_target = if protein.truncated {
                    None
                } else if dna.hits.is_empty() {
                    choose_target(&votes, |vote| vote.protein_score)
                } else {
                    let protein_only: Vec<_> = observed.iter().filter(|obs| obs.channel == Channel::Protein)
                        .copied().collect();
                    choose_target(&collect_votes(&protein_only), |vote| vote.protein_score)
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
    if let Some(mut out) = repair_output {
        out.flush()?;
        drop(out);
        fs::rename(repair_part, args.out.join("clr-indel.jsonl"))?;
    }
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
        "clr_indel": args.clr_indel,
        "conflict_margin": CONFLICT_MARGIN,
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


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn v5_masks_and_genetic_code_scope_keep_v4_semantics() {
        let mut value = serde_json::json!({
            "id": "demo", "target": "mitochondrion", "family": "cox1", "layer": "core",
            "left": "DEFGIK", "right": "LNPQRY", "gap_min_aa": 6, "gap_max_aa": 10,
            "lineages": ["metazoa"], "left_fixed": [1]
        });
        let old = serde_json::value::to_raw_value(&value).unwrap();
        assert_eq!(select_raw_motifs(&[&old], Some(Lineage::Metazoa), 4).unwrap().len(), 1);
        assert!(select_raw_motifs(&[&old], Some(Lineage::Fungi), 4).unwrap().is_empty());
        let decoded = decode_motif(&old, 4).unwrap();
        assert_eq!(decoded.pair.left_fixed, [1]);
        assert!(decoded.pair.left_allowed.is_none());
        assert_eq!(motif_pairs_for_lineage(&[decoded], Lineage::Metazoa, 4).len(), 1);
        value["left_allowed"] = serde_json::json!(["DE", "EK", "F", "G", "I", "K"]);
        value["genetic_codes"] = serde_json::json!([13]);
        let raw = serde_json::value::to_raw_value(&value).unwrap();
        assert!(select_raw_motifs(&[&raw], Some(Lineage::Metazoa), 4).is_err());
        assert!(decode_motif(&raw, 4).is_err());
        let motif = [decode_motif(&raw, 5).unwrap()];
        assert!(motif_pairs_for_lineage(&motif, Lineage::Metazoa, 4).is_empty());
        assert_eq!(motif_pairs_for_lineage(&motif, Lineage::Metazoa, 13).len(), 1);
    }

    fn evidence(
        target: &'static str,
        marker: &'static str,
        channel: Channel,
        interval: [usize; 2],
        quality: u8,
    ) -> Observation<'static> {
        Observation { target, marker, channel, interval, quality, cross_frame: false }
    }

    fn call(observed: &[Observation<'_>]) -> Option<String> {
        choose_target(&collect_votes(observed), |vote| vote.score)
    }

    #[test]
    fn each_alphabet_can_support_an_assignment_by_itself() {
        for channel in [Channel::Dna, Channel::Protein] {
            let hit = evidence("mitochondrion", "one", channel, [0, 100], 5);
            assert_eq!(call(&[hit]).as_deref(), Some("mitochondrion"));
        }
    }

    #[test]
    fn local_conflicts_keep_only_a_clear_winner() {
        let exact = evidence("plastid", "dna", Channel::Dna, [10, 110], 5);
        let mut protein = evidence("mitochondrion", "cox1", Channel::Protein, [0, 100], 4);
        assert!(call(&[exact, protein]).is_none());
        protein.quality = 3;
        assert_eq!(call(&[exact, protein]).as_deref(), Some("plastid"));
    }

    #[test]
    fn only_independent_intervals_and_markers_raise_confidence() {
        let first = evidence("mitochondrion", "cox1", Channel::Protein, [0, 100], 5);
        let rival = evidence("plastid", "window", Channel::Dna, [500, 600], 5);
        let overlapping = evidence("mitochondrion", "cob", Channel::Protein, [10, 120], 5);
        let single_gene = evidence("mitochondrion", "cox1", Channel::Protein, [200, 300], 5);
        assert!(call(&[rival, first, overlapping]).is_none());
        assert!(call(&[rival, first, single_gene]).is_none());
        let independent = evidence("mitochondrion", "cob", Channel::Protein, [200, 300], 5);
        assert_eq!(call(&[rival, first, independent]).as_deref(), Some("mitochondrion"));

        let first = evidence("mitochondrion", "window-1", Channel::Dna, [0, 100], 5);
        let second = evidence("mitochondrion", "window-2", Channel::Dna, [200, 300], 5);
        let rival = evidence("plastid", "ycf3", Channel::Protein, [500, 600], 5);
        assert_eq!(call(&[rival, first, second]).as_deref(), Some("mitochondrion"));
    }

    #[test]
    fn concordant_alphabets_combine_without_requiring_a_dna_hit_for_protein() {
        let dna = evidence("mitochondrion", "window", Channel::Dna, [0, 100], 4);
        let protein = evidence("mitochondrion", "cox1", Channel::Protein, [0, 100], 4);
        let rival = evidence("plastid", "matk", Channel::Protein, [200, 300], 5);
        let votes = collect_votes(&[dna, protein, rival]);
        assert_eq!(votes["mitochondrion"].score, 9);
        assert_eq!(choose_target(&votes, |vote| vote.score).as_deref(), Some("mitochondrion"));
    }
}
