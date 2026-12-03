//! Streaming whole-read or paired-fragment bait from sample protein evidence.

mod competition;
mod evidence;

pub(crate) use competition::{ComponentSignal, ShortGuard, EXCLUSIONS as GUARD_EXCLUSIONS};
#[cfg(test)]
pub(crate) use competition::ComponentAnchor;

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{ensure, Context, Result};
use clap::Args;
use serde::Serialize;
use serde_json::json;

use crate::bait::solid_kmers_for_initial_bait;
use crate::pipeline::OrganelleChoice;
use crate::seed_detect::Profile;
use crate::seeddb::Lineage;

use super::super::{dual_alphabet, load_library_with_decoys, scan_inputs_until, Record, ScanInputs};
use super::{cross_frame, staged, Detector};
use evidence::{Call, Evidence, Scanner, SupportedRead};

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
    /// Read two short FASTQ inputs as synchronized original mate files.
    #[arg(long, requires = "ovseed")]
    pub(crate) ovseed_paired: bool,
    /// Compare original HiFi, ONT or short reads across kingdoms and the bacterial decoy panel.
    #[arg(long, requires = "ovseed")]
    pub(crate) ovseed_compete_kingdoms: bool,
    /// Save the winning lineage/target bait pools from the same competition scan.
    #[arg(long, requires_all = ["ovseed", "ovseed_compete_kingdoms"])]
    pub(crate) ovseed_bins: bool,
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
    /// Treat the two short-read inputs as matching mate files.
    #[arg(long)]
    paired: bool,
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
        Profile::Short => crate::Preset::Sr.defaults().0,
        _ => crate::Preset::Ont.defaults().0,
    });
    let mut options = args.options;
    options.ovseed_paired |= args.paired;
    rayon::ThreadPoolBuilder::new().num_threads(args.threads).build()?.install(|| {
        prepare(&args.ovseed, &args.reads, targets, &args.out, k, args.profile, args.lineage, options)
    })?;
    Ok(())
}

struct Seed {
    fragment: String,
    reads: Vec<SupportedRead>,
}

struct Bait<'a> {
    fragment: &'a str,
    reads: Vec<&'a SupportedRead>,
    sequence: Cow<'a, [u8]>,
}

impl Bait<'_> {
    fn id(&self) -> &str {
        if self.reads.len() == 1 { &self.reads[0].source.id } else { self.fragment }
    }
}

#[derive(Default)]
struct Target {
    core: BTreeSet<String>,
    families: BTreeMap<String, usize>,
    reliable: BTreeMap<String, usize>,
    seeds: Vec<Seed>,
}

impl Target {
    fn retain(&mut self, fragment: String, reads: Vec<SupportedRead>) {
        for family in reads.iter().flat_map(|r| r.anchors.iter().map(|hit| hit.family())).collect::<BTreeSet<_>>() {
            *self.families.entry(family.to_owned()).or_default() += 1;
        }
        for family in reads.iter().flat_map(|r| &r.reliable_families).collect::<BTreeSet<_>>() {
            *self.reliable.entry(family.clone()).or_default() += 1;
        }
        self.seeds.push(Seed { fragment, reads });
    }

    fn has_space(&self, family: &str) -> bool {
        self.families.get(family).copied().unwrap_or_default() < MAX_RECORDS_PER_FAMILY
    }

    fn exportable(&self, families: &BTreeSet<&str>, reliable: bool) -> Vec<Bait<'_>> {
        self.seeds.iter().filter_map(|seed| {
            let reads: Vec<_> = seed.reads.iter().filter(|read| {
                read.anchors.iter().any(|hit| families.contains(hit.family())
                    && (!reliable || read.reliable_families.contains(hit.family())))
            }).collect();
            let sequence = match reads.as_slice() {
                [] => return None,
                [single] => Cow::Borrowed(single.source.bases.as_slice()),
                [first, second] => {
                    // Count two positive mates as one molecule, while preventing
                    // the creation of k-mers across their artificial boundary.
                    let mut bases = first.source.bases.clone();
                    bases.push(b'N');
                    bases.extend_from_slice(&second.source.bases);
                    Cow::Owned(bases)
                }
                _ => unreachable!("a bait observation has at most two reads"),
            };
            Some(Bait { fragment: &seed.fragment, reads, sequence })
        }).collect()
    }

    fn core_supported(&self) -> bool {
        !self.core.is_empty()
            && self.core.iter().all(|family| self.reliable.get(family).copied().unwrap_or(0) >= MIN_READS)
    }

    fn families_with_support(&self, min: usize, reliable: bool) -> BTreeSet<&str> {
        let counts = if reliable { &self.reliable } else { &self.families };
        counts.iter().filter_map(|(name, &count)| (count >= min).then_some(name.as_str())).collect()
    }

    fn ready_to_stop(&self, k: usize) -> bool {
        self.core_supported() && solid_count(
            &self.exportable(&self.families_with_support(MIN_READS, true), true),
            k, MIN_READS,
        ) > 0
    }

    fn bait(&self, k: usize, allow_two: bool, require_reliability: bool) -> (usize, usize, Vec<Bait<'_>>) {
        let strict = self.exportable(&self.families_with_support(MIN_READS, require_reliability), require_reliability);
        let count = solid_count(&strict, k, MIN_READS);
        if count > 0 || !allow_two {
            return (MIN_READS, count, strict);
        }
        let mut low_support = self.families_with_support(2, true);
        low_support.retain(|family| solid_count(
            &self.exportable(&BTreeSet::from([*family]), true), k, 2,
        ) > 0);
        let recovered = self.exportable(&low_support, true);
        let count = solid_count(&recovered, k, 2);
        if count > 0 { (2, count, recovered) } else { (MIN_READS, 0, strict) }
    }
}

fn solid_count(baits: &[Bait<'_>], k: usize, min: usize) -> usize {
    solid_kmers_for_initial_bait(k, baits.iter().map(|bait| bait.sequence.as_ref()), min as u32).len()
}

#[derive(Default, Serialize)]
struct ScanCounts {
    reads_scanned: usize,
    bases_scanned: u64,
    candidate_reads: usize,
    full_protein_candidate_reads: usize,
    cross_frame_candidate_reads: usize,
    composition_rejected_reads: usize,
    truncated_reads: usize,
    no_winning_locus: usize,
    multiple_winning_targets: usize,
    other_target_reads: usize,
    duplicate_read_ids: usize,
    fragments_scanned: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    two_stage: Option<staged::Counts>,
}

struct Selection {
    targets: BTreeMap<String, Target>,
    retained_ids: BTreeSet<String>,
    counts: ScanCounts,
    require_corroboration: bool,
    short: bool,
}

impl Selection {
    fn observe(&mut self, records: impl IntoIterator<Item = (Record, Evidence)>) {
        self.counts.fragments_scanned += 1;
        let mut supported = Vec::new();
        let mut unusable = false;
        for (source, mut detection) in records {
            self.counts.reads_scanned += 1;
            self.counts.bases_scanned += source.bases.len() as u64;
            let full = detection.has_full_candidates();
            let motif = detection.has_motif_candidates();
            self.counts.full_protein_candidate_reads += usize::from(full);
            self.counts.cross_frame_candidate_reads += usize::from(motif);
            self.counts.candidate_reads += usize::from(full || motif);
            self.counts.composition_rejected_reads += usize::from(detection.composition_rejected());
            if let (Some(counts), Some(work)) = (&mut self.counts.two_stage, detection.staged_work.take()) {
                counts.observe(work);
            }
            if detection.truncated() {
                self.counts.truncated_reads += 1;
                unusable = true;
                continue;
            }
            match detection.into_call(source, self.require_corroboration) {
                Call::Support(read) => supported.push(read),
                Call::Ambiguous => {
                    self.counts.multiple_winning_targets += 1;
                    unusable = true;
                }
                Call::NoSupport => self.counts.no_winning_locus += usize::from(full || motif),
            }
        }
        let Some(first) = supported.first() else { return };
        if unusable { return; }
        let name = first.anchors[0].target();
        if supported.iter().any(|r| r.anchors[0].target() != name) {
            self.counts.multiple_winning_targets += 1;
            return;
        }
        let Some(target) = self.targets.get_mut(name) else {
            self.counts.other_target_reads += 1;
            return;
        };
        let fragment = if self.short {
            let key = crate::recruit::sample_name(first.source.id.as_bytes(), true);
            std::str::from_utf8(key).expect("a mate name is a substring of a UTF-8 ID").to_owned()
        } else {
            first.source.id.clone()
        };
        for read in &mut supported {
            read.anchors.retain(|hit| target.has_space(hit.family()));
            read.reliable_families.retain(|name| target.has_space(name));
        }
        supported.retain(|read| !read.anchors.is_empty());
        if supported.is_empty() { return; }
        if !self.retained_ids.insert(fragment.clone()) {
            self.counts.duplicate_read_ids += 1;
            return;
        }
        target.retain(fragment, supported);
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
    if options.ovseed_paired {
        ensure!(matches!(profile, Profile::Short) && reads.len() == 2,
            "paired .ovseed protein preparation requires --profile short and two mate inputs");
        return prepare_paired(library, [&reads[0], &reads[1]], allowed, out, recruit_k, lineage, options);
    }
    prepare_inputs(library, ScanInputs::Separate(reads), allowed, out, recruit_k, profile, lineage, options)
}

pub(crate) fn prepare_paired(
    library: &Path,
    mates: [&Path; 2],
    allowed: &[&str],
    out: &Path,
    recruit_k: usize,
    lineage: Lineage,
    options: Options,
) -> Result<Vec<(String, PathBuf)>> {
    prepare_inputs(library, ScanInputs::Paired(mates), allowed, out, recruit_k, Profile::Short, lineage, options)
}

#[allow(clippy::too_many_arguments)]
fn prepare_inputs(
    library: &Path,
    input: ScanInputs<'_>,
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
        allowed.iter().all(|name| matches!(*name, "mitochondrion" | "plastid")),
        "invalid organelle target for .ovseed protein bait"
    );
    ensure!((1..=crate::kmer::MAX_K).contains(&recruit_k), "invalid .ovseed recruitment k");
    let compete = options.ovseed_compete_kingdoms;
    ensure!(!compete || !matches!(profile, Profile::Clr),
        "cross-kingdom competition uses HiFi, ONT or short FASTA or FASTQ reads");
    let scope = (!compete).then_some(lineage);
    let library_contents = load_library_with_decoys(library, scope, compete)?;
    let library_timing = library_contents.timing;
    let mut phase = Instant::now();
    let library_name = library_contents.name.clone();
    let library_sha = library_contents.sha256.clone();
    let v4 = library_contents.has_motif_pairs;
    let code = library_contents.protein_profiles.as_ref()
        .map(|profiles| profiles.translation_code(lineage, options.ovseed_genetic_code)).transpose()?;
    let pairs = code.map_or_else(Vec::new, |code| {
        dual_alphabet::motif_pairs_for_lineage(&library_contents.protein_motif_pairs, lineage, code)
    });
    let short = matches!(profile, Profile::Short);
    ensure!(matches!(profile, Profile::Hifi | Profile::Ont) || v4,
        ".ovseed protein bait for short or CLR reads needs a format 4 or 5 profile with motif pairs");
    ensure!(!short || !pairs.is_empty(), "the selected .ovseed lineage has no short motif pairs");
    let mut indexed_targets: BTreeSet<_> = pairs.iter().map(|pair| pair.target.clone()).collect();
    let competition = if compete {
        Some(competition::Index::new(
            library_contents.protein_profiles.as_ref().context("cross-kingdom competition needs lineage profiles")?,
            library_contents.bacterial_decoys.as_ref().context("missing bacterial decoys")?,
            lineage, code.context("missing genetic code for the main lineage")?, matches!(profile, Profile::Ont),
        )?)
    } else { None };
    let (pack, mut core_by_target) = library_contents.into_protein(lineage, options.ovseed_genetic_code)?;
    let code = pack.genetic_code;
    let lineage_seconds = phase.elapsed().as_secs_f64();
    phase = Instant::now();
    let full = if short { None } else { Some(Detector::new(pack)?.with_lineage(Some(lineage))) };
    if let Some(detector) = &full {
        indexed_targets.extend(detector.families.iter().map(|(_, target)| target.clone()));
    }
    let protein_index_seconds = phase.elapsed().as_secs_f64();
    phase = Instant::now();
    let motifs = if pairs.is_empty() { None } else { Some(cross_frame::Scanner::from_pairs(code, pairs)?) };
    let mut methods = Vec::new();
    if full.is_some() { methods.push("full_protein"); }
    if motifs.is_some() { methods.push("cross_frame"); }
    let significance_evalue = full.as_ref()
        .filter(|detector| detector.require_significance)
        .map(|_| crate::panel::LINEAGE_MAX_EVALUE);
    let staged = v4 && lineage == Lineage::Landplants && matches!(profile, Profile::Hifi | Profile::Ont);
    let scanner = Scanner::new(full, motifs, staged).with_targets(allowed);
    let motif_index_seconds = phase.elapsed().as_secs_f64();
    let (reads, paired): (Vec<&Path>, _) = match input {
        ScanInputs::Separate(reads) => (reads.iter().map(PathBuf::as_path).collect(), false),
        ScanInputs::Paired(mates) => (mates.into_iter().collect(), true),
    };

    let mut selection = Selection {
        targets: allowed.iter().map(|&target| {
            (target.to_owned(), Target {
                core: core_by_target.remove(target).unwrap_or_default(),
                ..Default::default()
            })
        }).collect(),
        retained_ids: BTreeSet::new(),
        counts: ScanCounts {
            two_stage: scanner.staged().then(staged::Counts::default),
            ..ScanCounts::default()
        },
        require_corroboration: v4,
        short,
    };
    // Core genes can be concentrated on a small part of a plant or fungal
    // mitochondrial genome. Scan all long reads for those v4 targets.
    let mitochondrial_long_reads = v4 && !short && allowed.contains(&"mitochondrion");
    let scan_plant_mitochondria = mitochondrial_long_reads && lineage == Lineage::Landplants;
    let scan_fungal_mitochondria = mitochondrial_long_reads && lineage == Lineage::Fungi;
    let can_stop = !options.ovseed_no_early_stop
        && !(scan_plant_mitochondria || scan_fungal_mitochondria)
        && !selection.targets.is_empty()
        && selection.targets.values().all(|target| !target.core.is_empty());
    phase = Instant::now();
    let early = if let Some(index) = &competition {
        let mut output = competition::Output::new(out, options.ovseed_bins)?;
        if short {
            scan_inputs_until(input, false, |bases| (index.scan_short(bases), scanner.detect(bases)),
                |records, decisions| {
                    let mut observations = records.drain(..).zip(decisions);
                    while let Some((first, (first_call, first_evidence))) = observations.next() {
                        let second = paired.then(|| observations.next().expect("paired batch"));
                        let veto = output.observe_short(out, index, (&first, &first_call),
                            second.as_ref().map(|(record, (call, _))| (record, call)))?;
                        if veto {
                            selection.counts.fragments_scanned += 1;
                            selection.counts.reads_scanned += 1 + usize::from(second.is_some());
                            selection.counts.bases_scanned += first.bases.len() as u64
                                + second.as_ref().map_or(0, |(mate, _)| mate.bases.len() as u64);
                        } else {
                            let mate = second.map(|(record, (_, evidence))| (record, evidence));
                            selection.observe([Some((first, first_evidence)), mate].into_iter().flatten());
                        }
                    }
                    Ok(false)
                })?;
        } else {
            scan_inputs_until(input, true, |bases| {
                let call = if matches!(profile, Profile::Ont) { index.scan_ont(bases) } else { index.scan(bases) };
                let primary = (!call.excludes(lineage)).then(|| scanner.detect(bases));
                (call, primary)
            }, |records, decisions| {
                for (record, (call, primary)) in records.drain(..).zip(decisions) {
                    output.observe(out, index, &record, &call)?;
                    if let Some(evidence) = primary {
                        selection.observe([(record, evidence)]);
                    } else {
                        selection.counts.reads_scanned += 1;
                        selection.counts.bases_scanned += record.bases.len() as u64;
                        selection.counts.fragments_scanned += 1;
                    }
                }
                Ok(false)
            })?;
        }
        output.finish(out, allowed, profile)?;
        false
    } else {
        scan_inputs_until(input, false, |bases| scanner.detect(bases), |records, detections| {
            let mut observations = records.drain(..).zip(detections);
            while let Some(first) = observations.next() {
                let second = if paired { Some(observations.next().expect("paired batch")) } else { None };
                selection.observe([Some(first), second].into_iter().flatten());
            }
            Ok(can_stop && selection.targets.values().all(|target| target.ready_to_stop(recruit_k)))
        })?
    };

    let scan_seconds = phase.elapsed().as_secs_f64();
    phase = Instant::now();
    if !compete {
        fs::create_dir(out).with_context(|| format!("creating {}", out.display()))?;
    }
    let mut sources = BufWriter::new(File::create(out.join("bait-sources.jsonl"))?);
    let mut baits = Vec::new();
    let mut targets = BTreeMap::new();
    for (target, selected) in &selection.targets {
        let allow_two = v4 && !early && matches!(profile, Profile::Hifi) && target == "mitochondrion";
        let (min_support, solid, bait) = selected.bait(recruit_k, allow_two, early);
        let mut exported_records = 0;
        let mut exported_reads = 0;
        let mut full_reads = 0;
        let mut motif_reads = 0;
        let mut export_path = None;
        if solid > 0 {
            let path = out.join(format!("bait.{target}.fasta"));
            let mut fasta = BufWriter::new(File::create(&path)?);
            for seed in &bait {
                writeln!(fasta, ">{}", seed.id())?;
                fasta.write_all(&seed.sequence)?;
                writeln!(fasta)?;
                for read in &seed.reads {
                    let record = &read.source;
                    serde_json::to_writer(&mut sources, &json!({
                        "target": target, "read_id": record.id, "seed_id": seed.id(),
                        "read_header_sha256": crate::ovseed_recruit::fingerprint(&record.raw_id),
                        "read_sequence_sha256": crate::ovseed_recruit::fingerprint(&record.bases),
                        "fragment_id": seed.fragment, "mate": paired.then_some(record.file_index + 1),
                        "file_index": record.file_index, "ordinal": record.ordinal,
                        "bases": record.bases.len(), "whole_read": true, "anchors": read.anchors,
                        "distributed_support": read.distributed_support,
                        "high_confidence_families": read.reliable_families,
                        "solid_min_support": min_support,
                    }))?;
                    writeln!(sources)?;
                    exported_reads += 1;
                    full_reads += usize::from(read.anchors.iter().any(|hit| !hit.is_motif()));
                    motif_reads += usize::from(read.anchors.iter().any(|hit| hit.is_motif()));
                }
                exported_records += 1;
            }
            fasta.flush()?;
            export_path = Some(path.clone());
            baits.push((target.clone(), path));
        }
        targets.insert(target, json!({
            "status": if solid > 0 { "sample_bait" } else { "stock_no_solid_kmers" },
            "core_families": selected.core, "distinct_retained_reads_by_family": selected.families,
            "distinct_reliable_observations_by_family": selected.reliable,
            "core_supported": selected.core_supported(), "exported_records": exported_records,
            "exported_original_reads": exported_reads, "exported_full_protein_reads": full_reads,
            "exported_cross_frame_reads": motif_reads, "solid_min_support": min_support,
            "solid_kmers_before_union_with_stock": solid, "bait_path": export_path,
        }));
    }
    sources.flush()?;
    #[derive(Serialize)]
    struct PrescanReport {
        #[serde(flatten)]
        fields: serde_json::Value,
        #[serde(skip_serializing_if = "Option::is_none")]
        cross_kingdom_competition: Option<PathBuf>,
    }

    let mut report = BufWriter::new(File::create(out.join("report.json"))?);
    let fields = json!({
        "library": library, "library_name": library_name, "library_sha256": library_sha,
        "inputs": reads, "profile": profile, "lineage": lineage.name(), "genetic_code": code,
        "detector": "protein", "methods": methods, "indexed_targets": indexed_targets,
        "scan_algorithm": scanner.algorithm(),
        "composition_significance_max_evalue": significance_evalue,
        "bait": if paired { "paired_fragment" } else { "whole_original_read" },
        "support_unit": if short { "fragment_name" } else { "read_id" },
        "paired": paired, "requires_corroborated_core": v4,
        "recruit_k": recruit_k, "minimum_distinct_reads_per_core_family": MIN_READS,
        "max_retained_reads_per_family": MAX_RECORDS_PER_FAMILY,
        "early_stop_enabled": can_stop && !compete, "stopped_early": early,
        "plant_mitochondrial_full_scan": scan_plant_mitochondria,
        "fungal_mitochondrial_full_scan": scan_fungal_mitochondria,
        "stop_reason": if early { "core_threshold_reached" } else { "input_exhausted" },
        "counts": selection.counts, "targets": targets, "elapsed_seconds": started.elapsed().as_secs_f64(),
        "stage_seconds": {
            "read_seconds": library_timing.read_seconds,
            "json_seconds": library_timing.json_seconds,
            "validation_seconds": library_timing.validation_seconds,
            "sha256_seconds": library_timing.sha256_seconds,
            "lineage_seconds": library_timing.scope_seconds + lineage_seconds,
            "protein_index_seconds": protein_index_seconds,
            "motif_index_seconds": motif_index_seconds, "scan_seconds": scan_seconds,
            "bait_export_seconds": phase.elapsed().as_secs_f64(),
        },
    });
    serde_json::to_writer_pretty(
        &mut report,
        &PrescanReport {
            fields,
            cross_kingdom_competition: compete.then(|| out.join("guard-report.json")),
        },
    )?;
    writeln!(report)?;
    report.flush()?;
    Ok(baits)
}

#[cfg(test)]
mod tests {
    use super::*;
    use super::super::Hit;
    use super::evidence::Anchor;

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
            composition_control: None,
            qualifies: true,
        }
    }

    #[test]
    fn protein_bait_competes_against_each_source_at_the_same_locus() {
        let mt = anchor("mitochondrion", 300, [300, 600]);
        for source in ["nucleus", "plastid"] {
            let stronger_away = anchor(source, 350, [800, 1100]);
            let mut near_tie = anchor(source, 290, [330, 630]);
            near_tie.strand = '-';
            near_tie.frame = 1;
            let weaker = anchor(source, 250, [330, 630]);
            assert!(mt.wins_locally(&[stronger_away]));
            assert!(!mt.wins_locally(&[near_tie]));
            assert!(mt.wins_locally(&[weaker]));
        }
    }

    #[test]
    fn whole_read_bait_needs_distinct_core_families_and_retains_complete_sequence() {
        let mut selected = Target {
            core: ["a".into(), "b".into()].into_iter().collect(),
            ..Target::default()
        };
        for (index, family) in ["a", "a", "a", "b", "b", "b"].into_iter().enumerate() {
            selected.retain(format!("read{index}"), vec![support(index, family, true)]);
            assert_eq!(selected.core_supported(), index == 5);
        }
        let export = selected.exportable(&selected.families_with_support(MIN_READS, true), true);
        assert_eq!(export.len(), 6);
        assert!(export.iter().all(|seed| seed.sequence.len() == 120));
    }

    fn support(index: usize, family: &str, reliable: bool) -> SupportedRead {
        let mut hit = anchor("mitochondrion", 300, [10, 60]);
        hit.family = family.into();
        SupportedRead {
            source: Record { file_index: 0, ordinal: index, id: format!("read{index}"), raw_id: Vec::new(), bases: vec![b'A'; 120], quality: None },
            anchors: vec![Anchor::Full(hit)],
            reliable_families: reliable.then(|| family.to_owned()).into_iter().collect(),
            distributed_support: false,
        }
    }

    #[test]
    fn two_read_recovery_requires_the_same_reliable_family_and_cannot_stop_early() {
        let mut selected = Target { core: BTreeSet::from(["a".to_owned()]), ..Target::default() };
        selected.retain("one".into(), vec![support(0, "a", true)]);
        selected.retain("uncorroborated".into(), vec![support(1, "a", false)]);
        selected.retain("other-family".into(), vec![support(2, "b", true)]);
        assert_eq!(selected.bait(21, true, false).1, 0);
        selected.retain("two".into(), vec![support(3, "a", true)]);
        assert!(!selected.ready_to_stop(21));
        assert_eq!(selected.bait(21, false, false).1, 1); // three total observations in family a

        let mut low = Target { core: BTreeSet::from(["a".to_owned()]), ..Target::default() };
        low.retain("one".into(), vec![support(0, "a", true)]);
        low.retain("two".into(), vec![support(1, "a", true)]);
        let (minimum, words, bait) = low.bait(21, true, false);
        assert_eq!((minimum, words, bait.len()), (2, 1, 2));
        assert!(!low.ready_to_stop(21));
    }

    #[test]
    fn two_positive_mates_are_one_word_and_family_observation() {
        let mut selected = Target::default();
        selected.retain("one".into(), vec![support(0, "a", true), support(1, "a", true)]);
        assert_eq!(selected.families["a"], 1);
        assert_eq!(selected.reliable["a"], 1);
        assert_eq!(selected.bait(21, true, false).1, 0);
        let export = selected.exportable(&BTreeSet::from(["a"]), true);
        assert_eq!((export.len(), export[0].sequence.len()), (1, 241));
        assert_eq!(export[0].sequence[120], b'N');
    }
}
