//! Streaming protein-anchor bait for precise long reads.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{ensure, Context, Result};
use clap::Args;
use serde::Serialize;
use serde_json::json;

use crate::bait::{solid_kmers, SEED_PEAK_FRACTION};
use crate::pipeline::OrganelleChoice;
use crate::seed_detect::Profile;
use crate::seeddb::Lineage;

use super::super::{load_library, scan_until, Record};
use super::{Detection, Detector, Hit, MIN_ORF};

const MIN_READS: usize = 3;
const MAX_RECORDS_PER_FAMILY: usize = 32;

#[derive(Args, Clone, Copy, Default)]
pub(crate) struct Options {
    /// NCBI genetic code permitted by this .ovseed protein profile (otherwise use its default).
    #[arg(long, requires = "ovseed")]
    pub(crate) ovseed_genetic_code: Option<u8>,
    /// Inspect all reads even if the .ovseed protein core already has sufficient support.
    #[arg(long, requires = "ovseed")]
    pub(crate) ovseed_no_early_stop: bool,
}

#[derive(Args)]
pub(crate) struct PrepareArgs {
    /// Protein marker package for the first-round bait.
    #[arg(long)]
    ovseed: PathBuf,
    /// Raw reads of one chemistry.
    #[arg(long, required = true, num_args = 1..)]
    reads: Vec<PathBuf>,
    #[arg(long, value_enum)]
    profile: Profile,
    #[arg(long, value_enum, default_value_t = Lineage::Landplants)]
    lineage: Lineage,
    #[arg(long, value_enum, default_value_t = OrganelleChoice::Mitochondrion)]
    organelle: OrganelleChoice,
    /// Override the native recruitment word length used to verify usable bait.
    #[arg(long)]
    recruit_k: Option<usize>,
    #[arg(short, long, default_value_t = 4)]
    threads: usize,
    /// New directory for whole-read bait and source and stopping evidence.
    #[arg(short, long)]
    out: PathBuf,
    #[command(flatten)]
    options: Options,
}

pub(crate) fn run(args: PrepareArgs) -> Result<()> {
    let targets: &[&str] = match args.organelle {
        OrganelleChoice::Mitochondrion => &["mitochondrion"],
        OrganelleChoice::Plastid => &["plastid"],
        OrganelleChoice::Both if args.lineage.has_plastid() => &["mitochondrion", "plastid"],
        OrganelleChoice::Both => &["mitochondrion"],
    };
    ensure!(
        args.organelle != OrganelleChoice::Plastid || args.lineage.has_plastid(),
        "the selected lineage does not have a plastid profile"
    );
    ensure!(args.threads > 0, "--threads must be at least one");
    let k = args.recruit_k.unwrap_or_else(|| match args.profile {
        Profile::Hifi => crate::Preset::Hifi.defaults().0,
        _ => crate::Preset::Ont.defaults().0,
    });
    rayon::ThreadPoolBuilder::new().num_threads(args.threads).build()?.install(|| {
        prepare(&args.ovseed, &args.reads, targets, &args.out, k, args.profile, args.lineage, args.options)
    })?;
    Ok(())
}

fn at_same_locus(anchor: &Hit, rival: &Hit) -> bool {
    let [a, b] = anchor.read_interval;
    let [c, d] = rival.read_interval;
    let overlap = b.min(d).saturating_sub(a.max(c));
    anchor.strand == rival.strand
        && anchor.frame == rival.frame
        && 2 * overlap >= (b - a).min(d - c)
        && overlap > 0
}

fn wins_locally(hit: &Hit, hits: &[Hit]) -> bool {
    hit.qualifies
        && !hits.iter().any(|other| {
            other.target != hit.target
                && other.anchor_blocks >= 2
                && other.paired_residues > 0
                && 4 * other.identical_residues >= other.paired_residues
                && at_same_locus(hit, other)
                && hit.score - other.score < (hit.score / 10).max(12)
        })
}

struct Seed {
    source: Record,
    anchors: Vec<Hit>,
}

#[derive(Default)]
struct Target {
    core: BTreeSet<String>,
    families: BTreeMap<String, usize>,
    seeds: Vec<Seed>,
}

impl Target {
    fn retain(&mut self, source: Record, anchors: Vec<Hit>) {
        for family in anchors.iter().map(|hit| &hit.family).collect::<BTreeSet<_>>() {
            let count = self.families.entry(family.clone()).or_default();
            *count = (*count + 1).min(MAX_RECORDS_PER_FAMILY);
        }
        self.seeds.push(Seed { source, anchors });
    }

    fn has_space(&self, hit: &Hit) -> bool {
        self.families.get(&hit.family).copied().unwrap_or_default() < MAX_RECORDS_PER_FAMILY
    }

    fn exportable(&self) -> impl Iterator<Item = &Seed> {
        self.seeds.iter().filter(|seed| {
            seed.anchors.iter().any(|hit| self.families[&hit.family] >= MIN_READS)
        })
    }

    fn core_supported(&self) -> bool {
        !self.core.is_empty()
            && self.core.iter().all(|family| self.families.get(family).copied().unwrap_or(0) >= MIN_READS)
    }

    fn solid_count(&self, k: usize) -> usize {
        solid_kmers(
            k,
            self.exportable().map(|seed| seed.source.bases.as_slice()),
            MIN_READS as u32,
            SEED_PEAK_FRACTION,
        )
        .len()
    }
}

#[derive(Default, Serialize)]
struct ScanCounts {
    reads_scanned: usize,
    bases_scanned: u64,
    candidate_reads: usize,
    truncated_reads: usize,
    no_winning_locus: usize,
    multiple_winning_targets: usize,
    other_target_reads: usize,
    duplicate_read_ids: usize,
}

struct Selection {
    targets: BTreeMap<String, Target>,
    retained_ids: BTreeSet<String>,
    counts: ScanCounts,
}

impl Selection {
    fn observe(&mut self, source: Record, detection: Detection) {
        self.counts.reads_scanned += 1;
        self.counts.bases_scanned += source.bases.len() as u64;
        self.counts.candidate_reads += usize::from(!detection.hits.is_empty() || detection.truncated);
        if detection.truncated {
            self.counts.truncated_reads += 1;
            return;
        }

        let winners: Vec<_> = detection.hits.iter().enumerate()
            .filter(|(_, hit)| wins_locally(hit, &detection.hits))
            .map(|(index, _)| index)
            .collect();
        let Some(&index) = winners.first() else {
            self.counts.no_winning_locus += usize::from(!detection.hits.is_empty());
            return;
        };
        let name = &detection.hits[index].target;
        // Independent competing-source loci cannot assign a full read to two baits.
        if winners.iter().any(|&index| detection.hits[index].target != *name) {
            self.counts.multiple_winning_targets += 1;
            return;
        }
        let Some(target) = self.targets.get_mut(name) else {
            self.counts.other_target_reads += 1;
            return;
        };
        let winners: BTreeSet<_> = winners.into_iter()
            .filter(|&index| target.has_space(&detection.hits[index]))
            .collect();
        if winners.is_empty() {
            return;
        }
        if !self.retained_ids.insert(source.id.clone()) {
            self.counts.duplicate_read_ids += 1;
            return;
        }
        let anchors = detection.hits.into_iter().enumerate()
            .filter_map(|(index, hit)| winners.contains(&index).then_some(hit))
            .collect();
        target.retain(source, anchors);
    }
}

pub(crate) fn prepare(
    library: &Path,
    reads: &[PathBuf],
    allowed: &[&str],
    out: &Path,
    recruit_k: usize,
    profile: Profile,
    lineage: Lineage,
    options: Options,
) -> Result<Vec<(String, PathBuf)>> {
    let started = Instant::now();
    ensure!(!out.exists(), "output directory already exists: {}", out.display());
    ensure!(
        matches!(profile, Profile::Hifi | Profile::Ont),
        ".ovseed protein bait expects HiFi or ONT"
    );
    ensure!(
        allowed.iter().all(|name| matches!(*name, "mitochondrion" | "plastid")),
        "invalid organelle target for .ovseed protein bait"
    );
    ensure!((1..=crate::kmer::MAX_K).contains(&recruit_k), "invalid .ovseed recruitment k");
    let library_contents = load_library(library)?;
    let library_name = library_contents.name.clone();
    let library_sha = library_contents.sha256.clone();
    let (pack, mut core_by_target) = library_contents.into_protein(lineage, options.ovseed_genetic_code)?;
    let code = pack.genetic_code;
    let detector = Detector::new(pack)?;
    let indexed_targets: BTreeSet<_> = detector.families.iter().map(|(_, target)| target.clone()).collect();

    let mut selection = Selection {
        targets: allowed.iter().map(|&target| {
            (target.to_owned(), Target {
                core: core_by_target.remove(target).unwrap_or_default(),
                ..Default::default()
            })
        }).collect(),
        retained_ids: BTreeSet::new(),
        counts: ScanCounts::default(),
    };
    let can_stop = !options.ovseed_no_early_stop
        && !selection.targets.is_empty()
        && selection.targets.values().all(|target| !target.core.is_empty());
    let early = scan_until(reads, |bases| detector.detect_loci(bases, MIN_ORF, true), |records, detections| {
        for (source, detection) in records.drain(..).zip(detections) {
            selection.observe(source, detection);
        }
        Ok(can_stop
            && selection.targets.values().all(Target::core_supported)
            && selection.targets.values().all(|target| target.solid_count(recruit_k) > 0))
    })?;

    fs::create_dir(out).with_context(|| format!("creating {}", out.display()))?;
    let mut sources = BufWriter::new(File::create(out.join("bait-sources.jsonl"))?);
    let mut baits = Vec::new();
    let mut targets = BTreeMap::new();
    for (target, selected) in &selection.targets {
        let solid = selected.solid_count(recruit_k);
        let mut exported = 0;
        let mut export_path = None;
        if solid > 0 {
            let path = out.join(format!("bait.{target}.fasta"));
            let mut fasta = BufWriter::new(File::create(&path)?);
            for seed in selected.exportable() {
                let record = &seed.source;
                writeln!(fasta, ">{}", record.id)?;
                fasta.write_all(&record.bases)?;
                writeln!(fasta)?;
                serde_json::to_writer(&mut sources, &json!({
                    "target": target, "read_id": record.id,
                    "file_index": record.file_index, "ordinal": record.ordinal,
                    "bases": record.bases.len(), "whole_read": true, "anchors": seed.anchors,
                }))?;
                writeln!(sources)?;
                exported += 1;
            }
            fasta.flush()?;
            export_path = Some(path.clone());
            baits.push((target.clone(), path));
        }
        targets.insert(target, json!({
            "status": if solid > 0 { "sample_bait" } else { "stock_no_solid_kmers" },
            "core_families": selected.core, "distinct_retained_reads_by_family": selected.families,
            "core_supported": selected.core_supported(), "exported_records": exported,
            "solid_kmers_before_union_with_stock": solid, "bait_path": export_path,
        }));
    }
    sources.flush()?;
    let mut report = BufWriter::new(File::create(out.join("report.json"))?);
    serde_json::to_writer_pretty(&mut report, &json!({
        "library": library, "library_name": library_name, "library_sha256": library_sha,
        "inputs": reads, "profile": profile, "lineage": lineage.name(), "genetic_code": code,
        "detector": "protein", "bait": "whole_original_read", "indexed_targets": indexed_targets,
        "recruit_k": recruit_k, "minimum_distinct_reads_per_core_family": MIN_READS,
        "max_retained_reads_per_family": MAX_RECORDS_PER_FAMILY,
        "early_stop_enabled": can_stop, "stopped_early": early,
        "stop_reason": if early { "core_threshold_reached" } else { "input_exhausted" },
        "counts": selection.counts, "targets": targets, "elapsed_seconds": started.elapsed().as_secs_f64(),
    }))?;
    writeln!(report)?;
    report.flush()?;
    Ok(baits)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn anchor(target: &str, score: i32, interval: [usize; 2]) -> Hit {
        Hit {
            family: "test".into(),
            target: target.into(),
            representative: "donor".into(),
            strand: '+',
            frame: 0,
            read_interval: interval,
            family_interval_aa: [0, 100],
            family_length: 100,
            paired_residues: 100,
            identical_residues: 92,
            family_coverage: 1.,
            anchor_span_aa: 85,
            anchor_blocks: 4,
            score,
            qualifies: true,
        }
    }

    #[test]
    fn protein_bait_competes_against_each_source_at_the_same_locus() {
        let mt = anchor("mitochondrion", 300, [300, 600]);
        for source in ["nucleus", "plastid"] {
            let stronger_away = anchor(source, 350, [800, 1100]);
            let near_tie = anchor(source, 290, [330, 630]);
            let weaker = anchor(source, 250, [330, 630]);
            assert!(wins_locally(&mt, &[stronger_away]));
            assert!(!wins_locally(&mt, &[near_tie]));
            assert!(wins_locally(&mt, &[weaker]));
        }
    }

    #[test]
    fn whole_read_bait_needs_distinct_core_families_and_retains_complete_sequence() {
        let mut selected = Target {
            core: ["a".into(), "b".into()].into_iter().collect(),
            ..Target::default()
        };
        for (index, family) in ["a", "a", "a", "b", "b", "b"].into_iter().enumerate() {
            let mut hit = anchor("mitochondrion", 300, [10, 60]);
            hit.family = family.into();
            let sequence = vec![b'A'; 120];
            selected.retain(Record {
                file_index: 0, ordinal: index, id: format!("read{index}"), bases: sequence,
            }, vec![hit]);
            assert_eq!(selected.core_supported(), index == 5);
        }
        assert_eq!(selected.exportable().count(), 6);
        assert!(selected.exportable().all(|seed| seed.source.bases.len() == 120));
    }
}
