//! Experimental sample-read bait for the first long-read recruitment round.

pub(crate) use super::protein::first_round::{
    prepare as prepare_protein, prepare_paired as prepare_paired_protein, GUARD_EXCLUSIONS,
    run as inspect_protein, ComponentSignal, Options as ProteinOptions, PrepareArgs, ShortGuard,
};
#[cfg(test)]
pub(crate) use super::protein::first_round::ComponentAnchor;

use std::cmp::Reverse;
use std::collections::{BTreeMap, HashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{ensure, Context, Result};
use serde::Serialize;
use serde_json::json;

use super::{load_library, scan_records, Record, RecruitSupport};
use crate::bait::{solid_kmers, SEED_PEAK_FRACTION};
use crate::seed_detect::{is_unvetoed_seed, Detection, Detector, Hit, Method, Profile, Role};

const METHOD: Method = Method::Gapped;
const FLANK: usize = 2_000;
const MAX_FAMILY_RECORDS: usize = 96;
// Keep this in step with find recruit and longread's split_partial.
const MIN_SUPPORT: u32 = 3;

pub(crate) fn long_profile(reads: &[PathBuf], hybrid: bool, explicit: Option<Profile>) -> Result<Profile> {
    if let Some(profile) = explicit {
        return Ok(profile);
    }
    if hybrid {
        return Ok(Profile::Clr);
    }
    let Some(path) = reads.first() else {
        return Ok(Profile::Ont);
    };
    let mut reader = needletail::parse_fastx_file(path)
        .with_context(|| format!("reading {} for .ovseed chemistry", path.display()))?;
    let (mut sampled, mut clr) = (0, 0);
    while sampled < 32 {
        let Some(record) = reader.next() else { break; };
        let record = record?;
        let id = record.id().split(|byte| byte.is_ascii_whitespace()).next().unwrap_or_default();
        let pacbio_subread = || {
            let mut fields = id.split(|&byte| byte == b'/');
            let movie = fields.next().unwrap_or_default();
            let zmw = fields.next().unwrap_or_default();
            let span = fields.next().unwrap_or_default();
            let mut ends = span.split(|&byte| byte == b'_');
            let is_decimal = |part: &[u8]| !part.is_empty() && part.iter().all(u8::is_ascii_digit);
            movie.starts_with(b"m") && is_decimal(zmw) && fields.next().is_none()
                && ends.next().is_some_and(is_decimal) && ends.next().is_some_and(is_decimal)
                && ends.next().is_none()
        };
        let missing_qualities = record.qual().is_some_and(|q| {
            !q.is_empty() && q.iter().all(|&value| value == b'!')
        });
        sampled += 1;
        clr += usize::from(pacbio_subread() || missing_qualities);
    }
    Ok(if sampled > 0 && 2 * clr >= sampled { Profile::Clr } else { Profile::Ont })
}

type WindowRank = (usize, Reverse<usize>, usize, usize, usize);

struct Window {
    rank: WindowRank,
    read_id: String,
    marker_id: String,
    strand: char,
    start: usize,
    end: usize,
    hit_start: usize,
    hit_end: usize,
    masked_bases: usize,
    bases: Vec<u8>,
}

#[derive(Default)]
struct Family {
    gene_family: Option<String>,
    observed_records: usize,
    windows: Vec<Window>,
}

fn window_bounds(hit: &Hit, read_len: usize) -> (usize, usize) {
    (
        hit.start.saturating_sub(FLANK),
        hit.end.saturating_add(FLANK).min(read_len),
    )
}

impl Family {
    fn retain(&mut self, record: Record, hit: &Hit, hits: &[Hit]) {
        self.observed_records += 1;
        let (start, end) = window_bounds(hit, record.bases.len());
        let rank = (
            hit.edits,
            Reverse(end - start),
            record.file_index,
            record.ordinal,
            start,
        );
        let index = self.windows.partition_point(|window| window.rank <= rank);
        if index == MAX_FAMILY_RECORDS {
            return;
        }

        // Unknown bases break native k-mers across a measured shared or conflicting hit.
        let mut bases = record.bases[start..end].to_vec();
        let mut masked_bases = 0;
        for other in hits
            .iter()
            .filter(|other| other.role != Role::Seed || other.target != hit.target)
        {
            let a = other.start.max(start);
            let b = other.end.min(end);
            if a < b {
                for base in &mut bases[a - start..b - start] {
                    if *base != b'N' && *base != b'n' {
                        *base = b'N';
                        masked_bases += 1;
                    }
                }
            }
        }

        self.windows.insert(
            index,
            Window {
                rank,
                read_id: record.id,
                marker_id: hit.marker_id.clone(),
                strand: hit.strand,
                start,
                end,
                hit_start: hit.start,
                hit_end: hit.end,
                masked_bases,
                bases,
            },
        );
        self.windows.truncate(MAX_FAMILY_RECORDS);
    }

    fn support_count(&self, gene_counts: &BTreeMap<&str, usize>) -> usize {
        self.gene_family
            .as_deref()
            .and_then(|gene| gene_counts.get(gene).copied())
            .unwrap_or(self.windows.len())
    }
}

#[derive(Default)]
struct TargetSelection {
    assigned_reads: u64,
    duplicate_read_ids: u64,
    families: BTreeMap<String, Family>,
}

impl TargetSelection {
    fn gene_counts(&self, support: RecruitSupport) -> BTreeMap<&str, usize> {
        let mut counts = BTreeMap::new();
        if support == RecruitSupport::GeneFamily {
            for family in self.families.values() {
                if let Some(gene) = family.gene_family.as_deref() {
                    *counts.entry(gene).or_default() += family.observed_records;
                }
            }
        }
        counts
    }
}

#[derive(Default, Serialize)]
struct ScanCounts {
    reads_scanned: u64,
    bases_scanned: u64,
    candidate_reads: u64,
    truncated_reads: u64,
    other_target_reads: u64,
}

struct Selection {
    counts: ScanCounts,
    read_ids: HashSet<String>,
    targets: BTreeMap<String, TargetSelection>,
    deduplicate_mates: bool,
    gene_families: BTreeMap<String, String>,
}

impl Selection {
    fn new(allowed: &[&str], profile: Profile, gene_families: BTreeMap<String, String>) -> Self {
        Self {
            counts: ScanCounts::default(),
            read_ids: HashSet::new(),
            targets: allowed
                .iter()
                .map(|&target| (target.to_owned(), TargetSelection::default()))
                .collect(),
            deduplicate_mates: matches!(profile, Profile::Short),
            gene_families,
        }
    }

    fn observe(&mut self, record: Record, detection: Detection) {
        self.counts.reads_scanned += 1;
        self.counts.bases_scanned += record.bases.len() as u64;
        self.counts.candidate_reads += u64::from(!detection.hits.is_empty() || detection.truncated);
        if detection.truncated {
            self.counts.truncated_reads += 1;
            return;
        }
        let Some(target) = detection.target.as_deref() else {
            return;
        };
        let Some(selection) = self.targets.get_mut(target) else {
            self.counts.other_target_reads += 1;
            return;
        };
        selection.assigned_reads += 1;
        let Some(hit) = detection
            .hits
            .iter()
            .filter(|hit| hit.target == target && is_unvetoed_seed(hit, &detection.hits))
            .min_by_key(|hit| {
                let (start, end) = window_bounds(hit, record.bases.len());
                (hit.edits, Reverse(end - start), hit.start, hit.end)
            })
        else {
            return;
        };
        // Each FASTA record supplies one vote for a word. For short reads, mates
        // with a common first word up to the /1 or /2 suffix are one observation.
        let read_id = if self.deduplicate_mates {
            record.id.strip_suffix("/1")
                .or_else(|| record.id.strip_suffix("/2"))
                .unwrap_or(&record.id)
        } else {
            &record.id
        };
        if !self.read_ids.insert(read_id.to_owned()) {
            selection.duplicate_read_ids += 1;
            return;
        }
        selection
            .families
            .entry(hit.family.clone())
            .or_insert_with(|| Family {
                gene_family: self.gene_families.get(&hit.marker_id).cloned(),
                ..Family::default()
            })
            .retain(record, hit, &detection.hits);
    }
}

pub(crate) fn prepare(
    library: &Path,
    reads: &[PathBuf],
    allowed: &[&str],
    out: &Path,
    recruit_k: usize,
    profile: Profile,
) -> Result<Vec<(String, PathBuf)>> {
    let started = Instant::now();
    ensure!(
        allowed.iter().all(|name| matches!(*name, "mitochondrion" | "plastid")),
        "invalid organelle target for first-round seed reads"
    );
    ensure!(
        (1..=crate::kmer::MAX_K).contains(&recruit_k),
        "invalid recruitment k for first-round seed reads"
    );
    let loaded = load_library(library, None)?;
    let anchor_k = match profile {
        Profile::Clr => 11,
        Profile::Ont => 15,
        Profile::Hifi | Profile::Short => 17,
    };
    let detector = Detector::new(loaded.markers, profile, METHOD, anchor_k)?;
    let mut selection = Selection::new(allowed, profile, loaded.gene_families);
    scan_records(reads, &detector, |record, detection| {
        selection.observe(record, detection);
        Ok(())
    })?;

    fs::create_dir(out).with_context(|| format!("creating {}", out.display()))?;
    let mut audit = BufWriter::new(File::create(out.join("bait-sources.jsonl"))?);
    let mut baits = Vec::new();
    let mut targets = BTreeMap::new();
    for (target, selection) in &selection.targets {
        let gene_counts = selection.gene_counts(loaded.recruit_support);
        let families: BTreeMap<_, _> = selection
            .families
            .iter()
            .map(|(name, family)| {
                let support_count = family.support_count(&gene_counts);
                let mut info = json!({
                    "observed_records": family.observed_records,
                    "retained_records": family.windows.len(),
                    "passes_family_support": support_count >= MIN_SUPPORT as usize,
                });
                if let Some(gene) = &family.gene_family {
                    info["gene_family"] = json!(gene);
                    info["supporting_observations"] = json!(support_count);
                }
                (name, info)
            })
            .collect();
        let supported_families: Vec<_> = selection
            .families
            .iter()
            .filter(|(_, family)| family.support_count(&gene_counts) >= MIN_SUPPORT as usize)
            .collect();
        let windows = supported_families
            .iter()
            .flat_map(|(_, family)| family.windows.iter().map(|window| window.bases.as_slice()));
        let solid_count = solid_kmers(recruit_k, windows, MIN_SUPPORT, SEED_PEAK_FRACTION).len();
        let retained_records: usize = supported_families
            .iter()
            .map(|(_, family)| family.windows.len())
            .sum();
        let mut bait_path = None;
        if solid_count > 0 {
            let path = out.join(format!("bait.{target}.fasta"));
            let mut fasta = BufWriter::new(File::create(&path)?);
            for (family, selected) in &supported_families {
                for window in &selected.windows {
                    let (edits, _, file_index, ordinal, _) = window.rank;
                    let id = format!("source{file_index}-read{ordinal}");
                    writeln!(fasta, ">{id}")?;
                    fasta.write_all(&window.bases)?;
                    writeln!(fasta)?;
                    let mut source = json!({
                        "seed_id": id,
                        "target": target,
                        "family": family,
                        "marker_id": window.marker_id,
                        "read_id": window.read_id,
                        "file_index": file_index,
                        "ordinal": ordinal,
                        "start": window.start,
                        "end": window.end,
                        "hit_start": window.hit_start,
                        "hit_end": window.hit_end,
                        "strand": window.strand,
                        "edits": edits,
                        "masked_bases": window.masked_bases,
                    });
                    if let Some(gene) = &selected.gene_family {
                        source["gene_family"] = json!(gene);
                    }
                    serde_json::to_writer(&mut audit, &source)?;
                    writeln!(audit)?;
                }
            }
            fasta.flush()?;
            bait_path = Some(path.display().to_string());
            baits.push((target.clone(), path));
        }
        let status = if bait_path.is_some() {
            "sample_bait"
        } else if supported_families.is_empty() {
            "stock_no_supported_families"
        } else {
            "stock_no_solid_kmers"
        };
        targets.insert(
            target,
            json!({
                "status": status,
                "assigned_reads": selection.assigned_reads,
                "duplicate_read_ids": selection.duplicate_read_ids,
                "families": families,
                "supported_families": supported_families.len(),
                "retained_records_after_family_support": retained_records,
                "exported_records": if solid_count > 0 { retained_records } else { 0 },
                "solid_kmers_before_union_with_stock": solid_count,
                "bait_path": bait_path,
            }),
        );
    }
    audit.flush()?;
    let mut report = BufWriter::new(File::create(out.join("report.json"))?);
    let mut payload = json!({
            "library": library,
            "library_name": loaded.name,
            "library_sha256": loaded.sha256,
            "inputs": reads,
            "profile": profile,
            "method": METHOD,
            "anchor_k": anchor_k,
            "recruit_k": recruit_k,
            "flank": FLANK,
            "max_records_per_family": MAX_FAMILY_RECORDS,
            "min_record_support": MIN_SUPPORT,
            "seed_peak_fraction": SEED_PEAK_FRACTION,
            "counts": selection.counts,
            "targets": targets,
            "elapsed_seconds": started.elapsed().as_secs_f64(),
        });
    if !selection.gene_families.is_empty() {
        payload["recruit_support"] = json!(loaded.recruit_support);
    }
    serde_json::to_writer_pretty(&mut report, &payload)?;
    writeln!(report)?;
    report.flush()?;
    Ok(baits)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn observe(selection: &mut Selection, read_id: &str, ordinal: usize) {
        observe_at(selection, read_id, ordinal, true);
    }

    fn observe_at(selection: &mut Selection, read_id: &str, ordinal: usize, prefer_first: bool) {
        let hit = Hit {
            marker_id: "marker-a".into(),
            family: "family-a".into(),
            target: "plastid".into(),
            role: Role::Seed,
            start: 2,
            end: 28,
            strand: '+',
            edits: usize::from(!prefer_first),
        };
        let second = Hit {
            marker_id: "marker-b".into(),
            family: "family-b".into(),
            edits: usize::from(prefer_first),
            ..hit.clone()
        };
        selection.observe(
            Record {
                file_index: 0,
                ordinal,
                id: read_id.to_owned(),
                raw_id: Vec::new(),
                quality: None,
                bases: b"AGTCACTTAGAGGCTTACCTTGATTGACAGTCAT".to_vec(),
            },
            Detection {
                hits: vec![hit, second],
                target: Some("plastid".into()),
                ..Detection::default()
            },
        );
    }

    #[test]
    fn solid_bait_needs_distinct_read_ids_and_each_read_votes_in_one_family() {
        let mut selection = Selection::new(&["plastid"], Profile::Clr, BTreeMap::new());
        observe(&mut selection, "spot.1", 0);
        observe(&mut selection, "spot.1", 1);
        observe(&mut selection, "spot.2", 2);
        assert_eq!(selection.targets["plastid"].families["family-a"].support_count(&BTreeMap::new()), 2);

        observe(&mut selection, "spot.3", 3);
        let target = &selection.targets["plastid"];
        assert_eq!(target.duplicate_read_ids, 1);
        assert_eq!(target.families.len(), 1);
        let family = &target.families["family-a"];
        assert_eq!(family.support_count(&BTreeMap::new()), MIN_SUPPORT as usize);
        let words = solid_kmers(
            21,
            family.windows.iter().map(|window| window.bases.as_slice()),
            MIN_SUPPORT,
            SEED_PEAK_FRACTION,
        );
        assert!(!words.is_empty());
    }

    #[test]
    fn paired_short_reads_do_not_supply_two_votes() {
        let mut selection = Selection::new(&["plastid"], Profile::Short, BTreeMap::new());
        observe(&mut selection, "fragment.1/1", 0);
        observe(&mut selection, "fragment.1/2", 1);
        observe(&mut selection, "fragment.2/1", 2);
        assert_eq!(selection.targets["plastid"].families["family-a"].support_count(&BTreeMap::new()), 2);
        observe(&mut selection, "fragment.3/2", 3);
        assert_eq!(selection.targets["plastid"].families["family-a"].support_count(&BTreeMap::new()), MIN_SUPPORT as usize);
    }

    #[test]
    fn gene_support_combines_windows_without_counting_a_read_twice() {
        let genes = [("marker-a".into(), "rbcl".into()), ("marker-b".into(), "rbcl".into())].into();
        let mut selection = Selection::new(&["plastid"], Profile::Short, genes);
        observe_at(&mut selection, "fragment.1/1", 0, true);
        observe_at(&mut selection, "fragment.1/2", 1, false);
        observe_at(&mut selection, "fragment.2/2", 2, false);
        let target = &selection.targets["plastid"];
        assert_eq!(target.gene_counts(RecruitSupport::GeneFamily)["rbcl"], 2);

        observe_at(&mut selection, "fragment.3/1", 3, true);
        let target = &selection.targets["plastid"];
        let window_counts = target.gene_counts(RecruitSupport::Window);
        let gene_counts = target.gene_counts(RecruitSupport::GeneFamily);
        assert_eq!(target.families["family-a"].support_count(&window_counts), 2);
        assert_eq!(target.families["family-b"].support_count(&window_counts), 1);
        for family in target.families.values() {
            assert_eq!(family.support_count(&gene_counts), MIN_SUPPORT as usize);
        }
    }
}
