//! Marker pack loading and explicit marker detection.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use clap::{Args, ValueEnum};
use rayon::prelude::*;
use serde::{de::IgnoredAny, Deserialize, Serialize};
use serde_json::value::RawValue;
use sha2::{Digest, Sha256};

use crate::recruit::Rec;
use crate::seed_detect::{is_unvetoed_seed, Detection, Detector, Hit, Marker, Method, Profile, Role};
use crate::seeddb::Lineage;

pub(crate) mod auto_lineage;
mod dual_alphabet;
pub(crate) mod first_round;
mod protein;

const BATCH_BASES: usize = 4 * 1024 * 1024;
const BATCH_RECORDS: usize = 4096;

#[derive(Clone, Copy, ValueEnum)]
enum DetectorKind {
    Dna,
    Protein,
    /// Pair short protein motifs in DNA coordinates across translation frames.
    CrossFrameProtein,
    /// Scan DNA windows and cross-frame motif pairs independently in one pass.
    Combined,
}

#[derive(Args)]
pub(crate) struct DetectArgs {
    /// Prototype .ovseed JSON marker pack.
    #[arg(long)]
    library: PathBuf,
    /// FASTQ, FASTA, BAM or uBAM from one chemistry. FASTQ and FASTA may be gzipped.
    #[arg(long, required = true, num_args = 1..)]
    reads: Vec<PathBuf>,
    /// Read type for this scan. Scan each input library of a hybrid independently.
    #[arg(long, value_enum)]
    profile: Profile,
    /// Marker detector. Specify explicitly for mixed packs.
    #[arg(long, value_enum)]
    detector: Option<DetectorKind>,
    /// Protein profile for a multi-lineage pack.
    #[arg(long, value_enum)]
    lineage: Option<Lineage>,
    /// NCBI translation table from the selected protein profile's allowed tables.
    #[arg(long)]
    genetic_code: Option<u8>,
    /// Rescue internal one-base indels in plant mitochondrial CLR motif anchors.
    #[arg(long)]
    clr_indel: bool,
    /// Minimum length of a stop-free translation for protein-family detection (default 80 aa).
    #[arg(long)]
    min_protein_orf: Option<usize>,
    /// Marker matching strategy.
    #[arg(long, value_enum, default_value_t = Method::Linked)]
    method: Method,
    /// Bases per exact anchor. The profile chooses the default.
    #[arg(long)]
    k: Option<usize>,
    /// Maximum exported sample seeds per target, from distinct marker families.
    #[arg(long, default_value_t = 0)]
    max_seeds: usize,
    /// Sample bases to keep on either side of a marker hit in an exported seed.
    #[arg(long, default_value_t = 0)]
    bait_flank: usize,
    /// Number of search threads.
    #[arg(short, long, default_value_t = 4)]
    threads: usize,
    /// New output directory for candidates.jsonl, report.json and optional bait FASTA.
    #[arg(short, long)]
    out: PathBuf,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MarkerPack<'a> {
    format_version: u32,
    name: String,
    #[serde(default)]
    #[serde(rename = "metadata")]
    _metadata: IgnoredAny,
    #[serde(default)]
    markers: Vec<MarkerEntry>,
    #[serde(default)]
    protein: Option<protein::Pack>,
    #[serde(default, borrow)]
    protein_profiles: Option<BTreeMap<String, &'a RawValue>>,
    #[serde(default, borrow)]
    protein_motif_pairs: Vec<&'a RawValue>,
    #[serde(default, borrow)]
    bacterial_decoys: Option<&'a RawValue>,
    #[serde(default)]
    recruit_support: RecruitSupport,
}

#[derive(Clone, Copy, Default, Deserialize, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
enum RecruitSupport {
    #[default]
    Window,
    GeneFamily,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MarkerEntry {
    id: String,
    target: String,
    family: String,
    #[serde(default)]
    gene_family: Option<String>,
    role: Role,
    template: String,
    #[serde(default)]
    alleles: Vec<Allele>,
    #[serde(default)]
    #[serde(rename = "provenance")]
    _provenance: serde_json::Value,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Allele {
    id: String,
    edits: Vec<Edit>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Edit {
    start: usize,
    end: usize,
    sequence: String,
}

fn concrete_bases(text: &str) -> Result<Vec<u8>> {
    let mut bases = text.as_bytes().to_vec();
    bases.make_ascii_uppercase();
    if bases.iter().any(|base| !b"ACGT".contains(base)) {
        bail!("expected DNA with A, C, G and T");
    }
    Ok(bases)
}

fn apply_edits(template: &[u8], edits: Vec<Edit>) -> Result<Vec<u8>> {
    let mut allele = Vec::new();
    let mut cursor = 0;
    let mut previous_start = None;
    for edit in edits {
        if edit.start < cursor
            || edit.end < edit.start
            || edit.end > template.len()
            || previous_start == Some(edit.start)
        {
            bail!("edits must be sorted, non-overlapping, and within the template");
        }
        allele.extend_from_slice(&template[cursor..edit.start]);
        allele.extend(concrete_bases(&edit.sequence)?);
        cursor = edit.end;
        previous_start = Some(edit.start);
    }
    allele.extend_from_slice(&template[cursor..]);
    Ok(allele)
}

impl MarkerEntry {
    fn into_marker(self) -> Result<Marker> {
        if self.id.trim().is_empty() || self.family.trim().is_empty() {
            bail!("marker and family IDs must have a value");
        }
        if !matches!(self.target.as_str(), "mitochondrion" | "plastid" | "nucleus")
            || matches!(self.role, Role::Seed) && self.target == "nucleus"
        {
            bail!("invalid target {:?} for marker {:?}", self.target, self.id);
        }
        let template = concrete_bases(&self.template)?;
        if template.is_empty() {
            bail!("empty template");
        }
        let mut allele_ids = BTreeSet::new();
        let mut variants = vec![template.clone()];
        for allele in self.alleles {
            if allele.id.trim().is_empty() || !allele_ids.insert(allele.id.clone()) {
                bail!("missing or duplicate allele ID {:?}", allele.id);
            }
            let variant = apply_edits(&template, allele.edits)
                .with_context(|| format!("allele {:?}", allele.id))?;
            if !variants.contains(&variant) {
                variants.push(variant);
            }
        }
        Ok(Marker {
            id: self.id,
            family: self.family,
            target: self.target,
            role: self.role,
            variants,
        })
    }
}

#[derive(Clone, Copy, Default, Serialize)]
struct LibraryTiming {
    read_seconds: f64,
    json_seconds: f64,
    validation_seconds: f64,
    scope_seconds: f64,
    sha256_seconds: f64,
}

struct LoadedLibrary {
    name: String,
    timing: LibraryTiming,
    sha256: String,
    markers: Vec<Marker>,
    protein: Option<protein::Pack>,
    protein_profiles: Option<protein::Profiles>,
    protein_motif_pairs: Vec<dual_alphabet::ProfileMotif>,
    has_motif_pairs: bool,
    bacterial_decoys: Option<protein::Pack>,
    gene_families: BTreeMap<String, String>,
    recruit_support: RecruitSupport,
}

impl LoadedLibrary {
    fn has_protein(&self) -> bool {
        self.protein.is_some() || self.protein_profiles.is_some()
    }

    fn into_protein(
        self,
        lineage: Lineage,
        genetic_code: Option<u8>,
    ) -> Result<(protein::Pack, BTreeMap<String, BTreeSet<String>>)> {
        if let Some(profiles) = self.protein_profiles {
            return profiles.select(lineage, genetic_code);
        }
        let pack = self.protein.context("the library has no protein section")?;
        pack.check_fixed_code(genetic_code)?;
        Ok((pack, BTreeMap::new()))
    }
}

fn load_library(path: &Path, lineage: Option<Lineage>) -> Result<LoadedLibrary> {
    load_library_with_decoys(path, lineage, false)
}

fn load_library_with_decoys(path: &Path, lineage: Option<Lineage>, decode_decoys: bool) -> Result<LoadedLibrary> {
    let phase = Instant::now();
    let bytes = fs::read(path).with_context(|| format!("reading {}", path.display()))?;
    parse_library(&bytes, path, lineage, decode_decoys, phase.elapsed().as_secs_f64())
}

fn parse_library(bytes: &[u8], path: &Path, lineage: Option<Lineage>, decode_decoys: bool, read_seconds: f64) -> Result<LoadedLibrary> {
    let mut phase = Instant::now();
    let pack: MarkerPack<'_> =
        serde_json::from_slice(bytes).with_context(|| format!("parsing {}", path.display()))?;
    let mut json_seconds = phase.elapsed().as_secs_f64();
    phase = Instant::now();
    let usable = match pack.format_version {
        1 => {
            pack.protein.is_none()
                && pack.protein_profiles.is_none()
                && pack.protein_motif_pairs.is_empty()
                && !pack.markers.is_empty()
                && pack.markers.iter().all(|marker| marker.gene_family.is_none())
                && pack.recruit_support == RecruitSupport::Window
        }
        2 => {
            pack.protein_profiles.is_none()
                && pack.protein_motif_pairs.is_empty()
                && (pack.protein.is_some() || !pack.markers.is_empty())
        }
        3 => pack.protein.is_none() && pack.protein_profiles.is_some() && pack.protein_motif_pairs.is_empty(),
        4 | 5 => pack.protein.is_none() && pack.protein_profiles.is_some() && !pack.protein_motif_pairs.is_empty(),
        _ => false,
    };
    if pack.name.trim().is_empty() || !usable || (pack.bacterial_decoys.is_some() && pack.format_version != 5) {
        bail!("expected format 1 DNA, format 2 single-profile markers, format 3 lineage profiles, or format 4/5 lineage profiles and motif pairs");
    }
    let mut validation_seconds = phase.elapsed().as_secs_f64();
    phase = Instant::now();
    let protein_profiles = pack.protein_profiles.map(|mut profiles| -> Result<_> {
        for key in profiles.keys() {
            Lineage::from_name(key).with_context(|| format!("unknown protein lineage {key:?}"))?;
        }
        if let Some(lineage) = lineage {
            profiles.retain(|name, _| name == lineage.name());
        }
        Ok(profiles)
    }).transpose()?;
    let selected_motifs = dual_alphabet::select_raw_motifs(&pack.protein_motif_pairs, lineage, pack.format_version)?;
    let scope_seconds = phase.elapsed().as_secs_f64();
    phase = Instant::now();
    let protein_profiles = protein_profiles
        .map(protein::Profiles::decode).transpose()?;
    let protein_motif_pairs = selected_motifs.into_iter().map(|raw| {
        dual_alphabet::decode_motif(raw, pack.format_version)
    }).collect::<Result<Vec<_>>>()?;
    let bacterial_decoys = if decode_decoys {
        let raw = pack.bacterial_decoys.context("cross-kingdom competition needs a format 5 pack with bacterial_decoys")?;
        Some(serde_json::from_str(raw.get()).context("parsing the bacterial competition panel")?)
    } else { None };
    json_seconds += phase.elapsed().as_secs_f64();
    phase = Instant::now();
    if let Some(profiles) = &protein_profiles {
        if let Some(lineage) = lineage {
            if profiles.is_empty() {
                bail!("no protein profile for {}", lineage.name());
            }
        }
        profiles.validate()?;
    }
    let mut ids = BTreeSet::new();
    let mut markers = Vec::with_capacity(pack.markers.len());
    let mut gene_families = BTreeMap::new();
    let mut windows = BTreeMap::new();
    let mut annotated_seeds = 0;
    for entry in pack.markers {
        let id = entry.id.clone();
        if !ids.insert(id.clone()) {
            bail!("duplicate marker ID {id:?}");
        }
        if let Some(gene) = &entry.gene_family {
            if gene.is_empty()
                || !gene
                    .bytes()
                    .all(|symbol| {
                        symbol.is_ascii_lowercase()
                            || symbol.is_ascii_digit()
                            || b"._-".contains(&symbol)
                    })
            {
                bail!("invalid gene_family {gene:?} for marker {id:?}");
            }
            gene_families.insert(id.clone(), gene.clone());
            annotated_seeds += usize::from(entry.role == Role::Seed);
        }
        if pack.recruit_support == RecruitSupport::GeneFamily && entry.role == Role::Seed {
            let key = (entry.target.clone(), entry.family.clone());
            let existing = windows.entry(key).or_insert_with(|| entry.gene_family.clone());
            if *existing != entry.gene_family {
                bail!(
                    "seed window family {:?} in target {:?} has inconsistent gene annotations",
                    entry.family,
                    entry.target
                );
            }
        }
        markers.push(entry.into_marker().with_context(|| format!("marker {id:?}"))?);
    }
    if pack.recruit_support == RecruitSupport::GeneFamily && annotated_seeds == 0 {
        bail!("gene_family recruitment support requires annotated DNA seed markers");
    }
    validation_seconds += phase.elapsed().as_secs_f64();
    phase = Instant::now();
    let sha256 = format!("{:x}", Sha256::digest(bytes));
    let timing = LibraryTiming { read_seconds, json_seconds, validation_seconds, scope_seconds,
                                 sha256_seconds: phase.elapsed().as_secs_f64() };
    Ok(LoadedLibrary {
        name: pack.name,
        timing,
        sha256,
        markers,
        protein: pack.protein,
        protein_profiles,
        protein_motif_pairs,
        has_motif_pairs: !pack.protein_motif_pairs.is_empty(),
        bacterial_decoys,
        gene_families,
        recruit_support: pack.recruit_support,
    })
}

/// Materialize compact nucleotide seeds only for missing targets of an
/// explicitly selected profile that has no built-in FASTA library.
pub(crate) fn fill_ovseed_bootstraps(
    pack: &Path,
    seeds: &mut BTreeMap<String, Vec<PathBuf>>,
    dir: &Path,
    single: Option<&str>,
    single_seed: bool,
    lineage: Lineage,
) -> Result<()> {
    if lineage.has_builtin() {
        return Ok(());
    }
    let library = load_library(pack, Some(lineage))?;
    let profiles = library.protein_profiles.as_ref().context("expanded lineages need lineage profiles")?;
    let bootstrap = profiles.bootstrap_seeds(lineage)?;
    for (target, records) in bootstrap {
        if seeds.contains_key(target) || (single_seed && single.is_some_and(|wanted| wanted != target.as_str())) {
            continue;
        }
        fs::create_dir_all(dir)?;
        let path = dir.join(format!("ovseed.{target}.fasta"));
        let mut out = BufWriter::new(fs::File::create(&path)?);
        for record in records {
            writeln!(out, ">{}", record.accession)?;
            writeln!(out, "{}", record.sequence)?;
        }
        out.flush()?;
        seeds.insert(target.clone(), vec![path]);
    }
    Ok(())
}

#[derive(Serialize)]
struct Candidate<'a> {
    file_index: usize,
    ordinal: usize,
    read_id: &'a str,
    target: &'a Option<String>,
    truncated: bool,
    anchor_hits: usize,
    verifications: usize,
    pair_checks: usize,
    hits: &'a [Hit],
}

struct Record {
    file_index: usize,
    ordinal: usize,
    id: String,
    raw_id: Vec<u8>,
    bases: Vec<u8>,
    quality: Option<Vec<u8>>,
}

fn scan_records(
    reads: &[PathBuf],
    detector: &Detector,
    visit: impl FnMut(Record, Detection) -> Result<()>,
) -> Result<()> {
    scan_with(reads, |bases| detector.detect(bases), visit)
}

fn scan_with<T: Send>(
    reads: &[PathBuf],
    detect: impl Fn(&[u8]) -> T + Sync,
    mut visit: impl FnMut(Record, T) -> Result<()>,
) -> Result<()> {
    scan_until(reads, detect, |records, detections| {
        for (record, detection) in records.drain(..).zip(detections) {
            visit(record, detection)?;
        }
        Ok(false)
    })?;
    Ok(())
}

fn scan_until<T: Send>(
    reads: &[PathBuf],
    detect: impl Fn(&[u8]) -> T + Sync,
    visit: impl FnMut(&mut Vec<Record>, Vec<T>) -> Result<bool>,
) -> Result<bool> {
    scan_inputs_until(ScanInputs::Separate(reads), false, detect, visit)
}

#[derive(Clone, Copy)]
enum ScanInputs<'a> {
    Separate(&'a [PathBuf]),
    Paired([&'a Path; 2]),
}

fn next_record(
    reader: &mut dyn needletail::FastxReader,
    path: &Path,
    file_index: usize,
    ordinal: usize,
    with_quality: bool,
) -> Result<Option<Record>> {
    let Some(record) = reader.next() else { return Ok(None) };
    let record = record.with_context(|| format!("reading {} record {}", path.display(), ordinal + 1))?;
    let record = Rec {
        id: record.id().to_vec(),
        seq: record.seq().into_owned(),
        qual: if with_quality { record.qual().map(<[u8]>::to_vec) } else { None },
    };
    scanned_record(record, path, file_index, ordinal).map(Some)
}

fn scanned_record(read: Rec, path: &Path, file_index: usize, ordinal: usize) -> Result<Record> {
    let id = read.id.split(|byte| byte.is_ascii_whitespace()).next().unwrap_or_default();
    if id.is_empty() {
        bail!("empty read ID at {} record {}", path.display(), ordinal + 1);
    }
    let id = std::str::from_utf8(id)
        .with_context(|| format!("non-UTF-8 read ID in {} record {}", path.display(), ordinal + 1))?;
    Ok(Record {
        file_index,
        ordinal,
        id: id.to_owned(),
        raw_id: read.id,
        bases: read.seq,
        quality: read.qual,
    })
}

/// Commit ordered batches. A paired batch never splits a pair at the stopping boundary.
fn scan_inputs_until<T: Send>(
    input: ScanInputs<'_>,
    with_quality: bool,
    detect: impl Fn(&[u8]) -> T + Sync,
    mut visit: impl FnMut(&mut Vec<Record>, Vec<T>) -> Result<bool>,
) -> Result<bool> {
    let mut emit = |records: &mut Vec<Record>| -> Result<bool> {
        let detections: Vec<_> = records
            .par_iter()
            .map(|record| detect(&record.bases))
            .collect();
        let stop = visit(records, detections)?;
        records.clear();
        Ok(stop)
    };
    let mut batch = Vec::with_capacity(BATCH_RECORDS);
    let mut bases_in_batch = 0;
    let mut push = |first: Record, mate: Option<Record>| -> Result<bool> {
        bases_in_batch += first.bases.len() + mate.as_ref().map_or(0, |record| record.bases.len());
        batch.push(first);
        batch.extend(mate);
        if bases_in_batch < BATCH_BASES && batch.len() < BATCH_RECORDS {
            return Ok(false);
        }
        bases_in_batch = 0;
        emit(&mut batch)
    };
    match input {
        ScanInputs::Separate(reads) => {
            for (file_index, path) in reads.iter().enumerate() {
                if crate::methylation::is_bam_path(path) {
                    let input = std::slice::from_ref(path);
                    let (records, reader) = if with_quality {
                        crate::recruit::read_batches(input)
                    } else {
                        crate::recruit::read_batches_bam_sequences(input)
                    };
                    let stopped: Result<bool> = (|| {
                        for (ordinal, read) in records.iter().flatten().enumerate() {
                            if push(scanned_record(read, path, file_index, ordinal)?, None)? {
                                return Ok(true);
                            }
                        }
                        Ok(false)
                    })();
                    drop(records);
                    reader.join().expect("BAM marker reader panicked")
                        .with_context(|| format!("reading BAM {}", path.display()))?;
                    if stopped? {
                        return Ok(true);
                    }
                    continue;
                }
                let mut reader = needletail::parse_fastx_file(path)
                    .with_context(|| format!("opening FASTX {}", path.display()))?;
                let mut ordinal = 0;
                while let Some(record) = next_record(reader.as_mut(), path, file_index, ordinal, with_quality)? {
                    if push(record, None)? { return Ok(true); }
                    ordinal += 1;
                }
            }
        }
        ScanInputs::Paired([left, right]) => {
            let mut r1 = needletail::parse_fastx_file(left)
                .with_context(|| format!("opening FASTX {}", left.display()))?;
            let mut r2 = needletail::parse_fastx_file(right)
                .with_context(|| format!("opening FASTX {}", right.display()))?;
            for ordinal in 0.. {
                let left_record = next_record(r1.as_mut(), left, 0, ordinal, with_quality)?;
                let right_record = next_record(r2.as_mut(), right, 1, ordinal, with_quality)?;
                match (left_record, right_record) {
                    (Some(a), Some(b)) => {
                        if crate::recruit::sample_name(a.id.as_bytes(), true)
                            != crate::recruit::sample_name(b.id.as_bytes(), true)
                        {
                            bail!("paired FASTX names differ at record {}: {:?} and {:?}", ordinal + 1, a.id, b.id);
                        }
                        if push(a, Some(b))? { return Ok(true); }
                    }
                    (None, None) => break,
                    _ => bail!("paired FASTX lengths differ at record {}", ordinal + 1),
                }
            }
        }
    }
    emit(&mut batch)?;
    Ok(false)
}

struct SampleSeed {
    file_index: usize,
    ordinal: usize,
    read_id: String,
    marker_id: String,
    family: String,
    start: usize,
    end: usize,
    edits: usize,
    bases: Vec<u8>,
}

impl SampleSeed {
    fn rank(&self) -> (usize, std::cmp::Reverse<usize>, usize, usize, usize) {
        (self.edits, std::cmp::Reverse(self.bases.len()), self.file_index, self.ordinal, self.start)
    }
}

#[derive(Default, Serialize)]
struct Counts {
    reads_scanned: u64,
    bases_scanned: u64,
    candidate_reads: u64,
    unassigned_candidate_reads: u64,
    truncated_reads: u64,
    anchor_hits: u64,
    verifications: u64,
    pair_checks: u64,
    assigned: BTreeMap<String, u64>,
}

#[derive(Default)]
struct Scan {
    counts: Counts,
    seeds: BTreeMap<(String, String), SampleSeed>,
    gene_family_reads: BTreeMap<String, BTreeMap<String, u64>>,
}

impl Scan {
    fn consume(
        &mut self,
        record: Record,
        detection: Detection,
        gene_families: &BTreeMap<String, String>,
        args: &DetectArgs,
        out: &mut impl Write,
    ) -> Result<()> {
        self.counts.reads_scanned += 1;
        self.counts.bases_scanned += record.bases.len() as u64;
        self.counts.anchor_hits += detection.anchor_hits as u64;
        self.counts.verifications += detection.verifications as u64;
        self.counts.pair_checks += detection.pair_checks as u64;
        self.counts.truncated_reads += u64::from(detection.truncated);
        if detection.hits.is_empty() && !detection.truncated {
            return Ok(());
        }
        self.counts.candidate_reads += 1;
        let target = if detection.truncated { None } else { detection.target };
        if let Some(organelle) = &target {
            *self.counts.assigned.entry(organelle.clone()).or_default() += 1;
            if !gene_families.is_empty() {
                let genes: BTreeSet<_> = detection
                    .hits
                    .iter()
                    .filter(|hit| hit.target == *organelle && is_unvetoed_seed(hit, &detection.hits))
                    .filter_map(|hit| gene_families.get(&hit.marker_id))
                    .collect();
                for gene in genes {
                    *self
                        .gene_family_reads
                        .entry(organelle.clone())
                        .or_default()
                        .entry(gene.clone())
                        .or_default() += 1;
                }
            }
            if args.max_seeds != 0 {
                self.retain_sample_seeds(organelle, &record, &detection.hits, args.bait_flank);
            }
        } else {
            self.counts.unassigned_candidate_reads += 1;
        }
        serde_json::to_writer(&mut *out, &Candidate {
            file_index: record.file_index,
            ordinal: record.ordinal,
            read_id: &record.id,
            target: &target,
            truncated: detection.truncated,
            anchor_hits: detection.anchor_hits,
            verifications: detection.verifications,
            pair_checks: detection.pair_checks,
            hits: &detection.hits,
        })?;
        writeln!(out)?;
        Ok(())
    }

    fn retain_sample_seeds(&mut self, target: &str, record: &Record, hits: &[Hit], flank: usize) {
        for hit in hits.iter().filter(|hit| hit.target == target && is_unvetoed_seed(hit, hits)) {
            let start = hit.start.saturating_sub(flank);
            let end = hit.end.saturating_add(flank).min(record.bases.len());
            let Some(bases) = record.bases.get(start..end) else { continue };
            if bases.is_empty() {
                continue;
            }
            let seed = SampleSeed {
                file_index: record.file_index,
                ordinal: record.ordinal,
                read_id: record.id.clone(),
                marker_id: hit.marker_id.clone(),
                family: hit.family.clone(),
                start,
                end,
                edits: hit.edits,
                bases: bases.to_vec(),
            };
            let key = (target.to_string(), hit.family.clone());
            if self.seeds.get(&key).map_or(true, |old| seed.rank() < old.rank()) {
                self.seeds.insert(key, seed);
            }
        }
    }

    fn write_sample_seeds(&self, path: &Path, cap: usize) -> Result<BTreeMap<String, usize>> {
        let mut targets: BTreeMap<String, Vec<&SampleSeed>> = BTreeMap::new();
        for ((target, _), seed) in &self.seeds {
            targets.entry(target.clone()).or_default().push(seed);
        }
        let mut counts = BTreeMap::new();
        let mut audit = BufWriter::new(File::create(path.join("bait-sources.jsonl"))?);
        for (target, seeds) in &mut targets {
            seeds.sort_by_key(|seed| seed.rank());
            let mut unique = BTreeSet::new();
            let mut fasta = BufWriter::new(File::create(path.join(format!("bait.{target}.fasta")))?);
            for seed in seeds.iter().filter(|seed| unique.insert(&seed.bases)).take(cap) {
                let id = format!("source{}-read{}-{}-{}", seed.file_index, seed.ordinal, seed.start, seed.end);
                writeln!(fasta, ">{id}")?;
                fasta.write_all(&seed.bases)?;
                writeln!(fasta)?;
                serde_json::to_writer(&mut audit, &serde_json::json!({
                    "seed_id": id, "target": target, "file_index": seed.file_index,
                    "ordinal": seed.ordinal, "read_id": seed.read_id, "marker_id": seed.marker_id,
                    "family": seed.family, "start": seed.start, "end": seed.end, "edits": seed.edits,
                }))?;
                writeln!(audit)?;
                *counts.entry(target.clone()).or_default() += 1;
            }
            fasta.flush()?;
        }
        audit.flush()?;
        Ok(counts)
    }
}

pub(crate) fn run(args: DetectArgs) -> Result<()> {
    let started = Instant::now();
    if args.threads == 0 {
        bail!("--threads must be positive");
    }
    let library = load_library(&args.library, args.lineage)?;
    let kind = match args.detector {
        Some(kind) => kind,
        None if library.markers.is_empty() => DetectorKind::Protein,
        None if !library.has_protein() => DetectorKind::Dna,
        None => bail!("mixed marker packs require an explicit --detector"),
    };
    if matches!(kind, DetectorKind::CrossFrameProtein | DetectorKind::Combined) {
        return dual_alphabet::run(args, library, kind, started);
    }
    if args.clr_indel {
        bail!("--clr-indel requires --detector cross-frame-protein or combined");
    }
    if matches!(kind, DetectorKind::Protein) {
        if args.method != Method::Linked || args.k.is_some() || args.bait_flank != 0 || args.max_seeds != 0 {
            bail!("DNA matching and bait export options require --detector dna");
        }
        if library.protein_profiles.is_some() && args.lineage.is_none() {
            bail!("a multi-lineage pack requires --lineage for protein detection");
        }
        let name = library.name.clone();
        let sha256 = library.sha256.clone();
        let (pack, _) = library.into_protein(args.lineage.unwrap_or_default(), args.genetic_code)?;
        return protein::run(args, name, sha256, pack, started);
    }
    if args.min_protein_orf.is_some() || args.lineage.is_some() || args.genetic_code.is_some() {
        bail!("--min-protein-orf, --lineage and --genetic-code require the protein detector");
    }
    let LoadedLibrary { name, sha256, markers, gene_families, .. } = library;
    if markers.is_empty() { bail!("the library has no DNA markers"); }
    let markers_loaded = markers.len();
    let k = args.k.unwrap_or(match args.profile {
        Profile::Hifi | Profile::Short => 17,
        Profile::Ont => 15,
        Profile::Clr => 13,
    });
    let detector = Detector::new(markers, args.profile, args.method, k)?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(args.threads).build()?;
    fs::create_dir(&args.out).with_context(|| format!("creating new directory {}", args.out.display()))?;
    let part = args.out.join("candidates.jsonl.part");
    let mut output = BufWriter::new(File::create(&part)?);
    let mut scan = Scan::default();
    pool.install(|| {
        scan_records(&args.reads, &detector, |record, detection| {
            scan.consume(record, detection, &gene_families, &args, &mut output)
        })
    })?;
    output.flush()?;
    drop(output);
    fs::rename(part, args.out.join("candidates.jsonl"))?;
    let seeds_written = if args.max_seeds == 0 {
        BTreeMap::new()
    } else {
        scan.write_sample_seeds(&args.out, args.max_seeds)?
    };
    let mut report = serde_json::json!({
        "format_version": 1,
        "tool": "ovasm seedlib detect",
        "library": name,
        "library_path": args.library,
        "library_sha256": sha256,
        "markers": markers_loaded,
        "index_keys": detector.key_count(),
        "dropped_keys": detector.dropped_keys(),
        "reads": args.reads,
        "profile": args.profile,
        "method": args.method,
        "k": k,
        "threads": args.threads,
        "bait_flank": args.bait_flank,
        "max_seeds_per_target": args.max_seeds,
        "seeds_written": seeds_written,
        "counts": scan.counts,
        "elapsed_seconds": started.elapsed().as_secs_f64(),
        "peak_rss_mb": crate::recruit::peak_rss_mb(),
    });
    if !gene_families.is_empty() {
        report["gene_family_by_marker"] = serde_json::json!(gene_families);
        report["assigned_reads_by_gene_family"] = serde_json::json!(scan.gene_family_reads);
    }
    let report_path = args.out.join("report.json");
    let mut out = BufWriter::new(File::create(&report_path)?);
    serde_json::to_writer_pretty(&mut out, &report)?;
    writeln!(out)?;
    out.flush()?;
    println!("{}", report_path.display());
    Ok(())
}

#[cfg(test)]
mod input_tests {
    use super::*;

    #[test]
    fn marker_scan_reads_unmapped_bam_in_file_order() -> Result<()> {
        let path = std::env::temp_dir().join(format!(
            "ovasm-marker-scan-{}.bam", std::process::id(),
        ));
        let mut writer = flate2::write::GzEncoder::new(
            File::create(&path)?, flate2::Compression::fast(),
        );
        writer.write_all(b"BAM\x01\0\0\0\0\0\0\0\0")?;
        for (name, bases) in [(b"read1\0", [0x12, 0x48]), (b"read2\0", [0x84, 0x21])] {
            let mut record = vec![0; 32];
            record[8] = name.len() as u8;
            record[14] = 4;
            record[16..20].copy_from_slice(&4_u32.to_le_bytes());
            record.extend_from_slice(name);
            record.extend_from_slice(&bases);
            record.extend_from_slice(&[30; 4]);
            writer.write_all(&(record.len() as u32).to_le_bytes())?;
            writer.write_all(&record)?;
        }
        writer.finish()?;
        let mut seen = Vec::new();
        let result = scan_with(std::slice::from_ref(&path), <[u8]>::to_vec, |read, bases| {
            seen.push((read.ordinal, read.id, bases));
            Ok(())
        });
        fs::remove_file(&path)?;
        result?;
        assert_eq!(seen, [
            (0, "read1".to_owned(), b"ACGT".to_vec()),
            (1, "read2".to_owned(), b"TGCA".to_vec()),
        ]);
        Ok(())
    }
}
