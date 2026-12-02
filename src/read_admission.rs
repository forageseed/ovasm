//! Exact record admission after ordinary bait recruitment.
use std::collections::BTreeMap;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{ensure, Context, Result};
use rustc_hash::FxHashMap;
use serde::{Deserialize, Deserializer, Serialize};
use sha2::{Digest, Sha256};

use crate::bait::BaitSet;
use crate::recruit::{write_rec, Call, Rec, TargetCounts};

#[path = "guard_flanks.rs"]
mod guard_flanks;

const SCHEMA: &str = "ovasm.read-admission.v1";

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Manifest {
    schema: String,
    scope: String,
    records: Vec<Declaration>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Declaration {
    target: String,
    read_id_hex: String,
    sequence_sha256: String,
    #[serde(deserialize_with = "nullable_hash")]
    quality_sha256: Option<String>,
    provenance: Provenance,
}

fn nullable_hash<'de, D: Deserializer<'de>>(de: D) -> Result<Option<String>, D::Error> {
    Option::<String>::deserialize(de)
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Provenance {
    path: PathBuf,
    sha256: String,
}

#[derive(Clone, Copy, Debug, Serialize)]
#[serde(rename_all = "snake_case")]
enum Status {
    Admitted,
    AlreadyRecruited,
    CompetingTarget,
    Downsampled,
    BaseCap,
}

#[derive(Clone, Debug, Serialize)]
struct RecordReport {
    #[serde(flatten)]
    declaration: Declaration,
    baseline: &'static str,
    status: Status,
}

#[derive(Clone, Debug, Serialize)]
pub(crate) struct Report {
    schema: &'static str,
    manifest: Provenance,
    scope: String,
    policy: &'static str,
    records: Vec<RecordReport>,
}

struct Entry {
    declaration: Declaration,
    target: usize,
    seen: bool,
    baseline: Call,
    original: Option<Rec>,
    status: Option<Status>,
}

pub(crate) struct Admission {
    manifest: Provenance,
    scope: String,
    index: FxHashMap<Vec<u8>, usize>,
    records: Vec<Entry>,
    scan_error: Option<anyhow::Error>,
}

fn hex_digit(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        _ => None,
    }
}

fn decode_id(s: &str) -> Option<Vec<u8>> {
    if s.is_empty() || s.len() % 2 != 0 {
        return None;
    }
    s.as_bytes().chunks_exact(2).map(|b| {
        Some(hex_digit(b[0])? << 4 | hex_digit(b[1])?)
    }).collect()
}

fn valid_hash(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| hex_digit(b).is_some())
}

fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

struct BoundManifest {
    provenance: Provenance,
    scope: String,
    records: Vec<(Vec<u8>, usize, Declaration)>,
    guard: Option<guard_flanks::Mode>,
}

fn bind_manifest(path: &Path, bait: &BaitSet, schema: &str, label: &str) -> Result<BoundManifest> {
    let path = path.canonicalize()
        .with_context(|| format!("{label} manifest {}", path.display()))?;
    let bytes = std::fs::read(&path)?;
    let manifest: Manifest = serde_json::from_slice(&bytes)
        .with_context(|| format!("invalid {label} manifest {}", path.display()))?;
    let guard = match (schema, manifest.schema.as_str()) {
        (EXCLUSION_SCHEMA, GUARD_EXCLUSION_SCHEMA) => Some(guard_flanks::Mode::Hifi),
        (EXCLUSION_SCHEMA, GUARD_EXCLUSION_ONT_SCHEMA) => Some(guard_flanks::Mode::Ont),
        _ => None,
    };
    ensure!(manifest.schema == schema || guard.is_some(), "unsupported {label} schema {:?}", manifest.schema);
    ensure!(!manifest.scope.trim().is_empty(), "{label} requires a scope");
    ensure!(!manifest.records.is_empty(), "{label} manifest has no records");

    let mut records = Vec::new();
    let mut proofs = BTreeMap::new();
    for mut decl in manifest.records {
        let id = decode_id(&decl.read_id_hex)
            .with_context(|| format!("{label} read_id_hex must encode a nonempty full header in lowercase hex"))?;
        let target = bait.targets.iter().position(|t| t.name == decl.target)
            .with_context(|| format!("unknown {label} target {:?}", decl.target))?;
        ensure!(valid_hash(&decl.sequence_sha256)
            && decl.quality_sha256.as_deref().map_or(true, valid_hash)
            && valid_hash(&decl.provenance.sha256),
            "invalid SHA-256 in {label} record {}", decl.read_id_hex);
        let proof = path.parent().expect("canonical manifest has a parent").join(&decl.provenance.path);
        let proof = proof.canonicalize()
            .with_context(|| format!("{label} provenance {}", proof.display()))?;
        let actual = match proofs.entry(proof.clone()) {
            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
            std::collections::btree_map::Entry::Vacant(e) => {
                let mut hash = Sha256::new();
                std::io::copy(&mut File::open(&proof)?, &mut hash)?;
                e.insert(format!("{:x}", hash.finalize()))
            }
        };
        ensure!(*actual == decl.provenance.sha256, "{label} provenance SHA-256 mismatch for {}", proof.display());
        decl.provenance.path = proof;
        records.push((id, target, decl));
    }
    Ok(BoundManifest { provenance: Provenance { path, sha256: digest(&bytes) },
        scope: manifest.scope, records, guard })
}

impl Admission {
    pub(crate) fn load(path: &Path, bait: &BaitSet) -> Result<Self> {
        let bound = bind_manifest(path, bait, SCHEMA, "read admission")?;
        let mut index = FxHashMap::default();
        let mut records = Vec::new();
        for (id, target, declaration) in bound.records {
            ensure!(index.insert(id, records.len()).is_none(),
                "duplicate read admission manifest read ID {}", declaration.read_id_hex);
            records.push(Entry { declaration, target, seen: false, baseline: Call::Other,
                original: None, status: None });
        }
        Ok(Self { manifest: bound.provenance, scope: bound.scope, index, records, scan_error: None })
    }

    pub(crate) fn check_exclusions(&self, exclusions: &Exclusions) -> Result<()> {
        for (id, &i) in &self.index {
            let entry = &self.records[i];
            ensure!(exclusions.mask(id) & (1 << entry.target) == 0,
                "conflicting admission and source exclusion for read {} and target {:?}",
                entry.declaration.read_id_hex, entry.declaration.target);
        }
        Ok(())
    }

    pub(crate) fn begin_scan(&mut self) {
        for entry in &mut self.records {
            entry.seen = false;
        }
    }

    pub(crate) fn observe(&mut self, rec: &Rec, call: Call, original_input: bool) {
        let Some(&i) = self.index.get(rec.id.as_slice()) else {
            return;
        };
        let entry = &mut self.records[i];
        if self.scan_error.is_some() {
            return;
        }
        let id = &entry.declaration.read_id_hex;
        if entry.seen {
            self.scan_error = Some(anyhow::anyhow!("duplicate read admission ID in original input {id}"));
            return;
        }
        entry.seen = true;
        entry.baseline = call;
        if original_input {
            let decl = &entry.declaration;
            if digest(&rec.seq) != decl.sequence_sha256
                || rec.qual.as_deref().map(digest) != decl.quality_sha256
            {
                self.scan_error = Some(anyhow::anyhow!("read admission sequence or quality SHA-256 mismatch for {id}"));
                return;
            }
            entry.original = Some(rec.clone());
        }
    }

    pub(crate) fn finish_scan(&mut self) -> Result<()> {
        if let Some(error) = self.scan_error.take() {
            return Err(error);
        }
        for entry in &self.records {
            ensure!(entry.seen && entry.original.is_some(),
                "read admission ID missing from input {}", entry.declaration.read_id_hex);
        }
        Ok(())
    }

    pub(crate) fn append(
        &mut self,
        target: usize,
        writer: &mut impl Write,
        eligible: impl Fn(&Rec) -> bool,
        available_bases: u64,
    ) -> Result<TargetCounts> {
        let mut added = TargetCounts::default();
        for entry in self.records.iter_mut().filter(|entry| entry.target == target) {
            let rec = entry.original.as_ref().expect("validated original record");
            let bases = rec.seq.len() as u64;
            let status = match entry.baseline {
                // a tandem array its target admits is recruited like an organelle read
                Call::Organelle(mask) | Call::TandemArray(mask) if mask & (1 << target) != 0 => Status::AlreadyRecruited,
                Call::Organelle(_) | Call::TandemArray(_) => Status::CompetingTarget,
                _ if !eligible(rec) => Status::Downsampled,
                _ if bases > available_bases - added.bases => Status::BaseCap,
                _ => {
                    write_rec(writer, rec)?;
                    added.reads += 1;
                    added.bases += bases;
                    Status::Admitted
                }
            };
            entry.status = Some(status);
        }
        Ok(added)
    }

    pub(crate) fn report(self) -> Report {
        Report {
            schema: SCHEMA,
            manifest: self.manifest,
            scope: self.scope,
            policy: "externally supplied source evidence; only explicitly bound original records can enter final reads; no bait feedback",
            records: self.records.into_iter().map(|entry| RecordReport {
                declaration: entry.declaration,
                baseline: match entry.baseline {
                    Call::Other => "other",
                    Call::Organelle(_) => "organelle",
                    Call::NumtCandidate(_) => "partial",
                    Call::Tandem => "tandem",
                    Call::TandemArray(_) => "tandem_array",
                },
                status: entry.status.expect("all targets were written"),
            }).collect(),
        }
    }
}


const EXCLUSION_SCHEMA: &str = "ovasm.read-source-exclusions.v1";
pub(crate) const GUARD_EXCLUSION_SCHEMA: &str = "ovasm.read-source-exclusions.guard.v1";
pub(crate) const GUARD_EXCLUSION_ONT_SCHEMA: &str = "ovasm.read-source-exclusions.guard-ont.v1";

struct GuardPlan {
    mitochondrial_target: usize,
    roots: FxHashMap<Vec<u8>, String>,
    mode: guard_flanks::Mode,
}

#[derive(Debug, Clone, Serialize)]
struct GuardSummary {
    mitochondrial_backbone_root_reads: usize,
    mitochondrial_backbone_linked_reads: usize,
    admitted_reads_before_output_caps: u64,
}

#[derive(Debug, Clone, Serialize)]
struct ExcludedRecord {
    #[serde(flatten)]
    declaration: Declaration,
    #[serde(skip)]
    target: usize,
    organelle_match_passes: Vec<usize>,
    partial_match_passes: Vec<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    flank_review: Option<guard_flanks::Assessment>,
    #[serde(skip)]
    foreign_intervals: Vec<[usize; 2]>,
}

#[derive(Default)]
struct ExcludedOriginal {
    mask: u8,
    rows: Vec<usize>,
    seen: bool,
}

#[derive(Debug, Clone, Serialize)]
pub(crate) struct ExclusionReport {
    schema: &'static str,
    manifest: Provenance,
    scope: String,
    policy: &'static str,
    library_walk_skipped_targets: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    guard_flanks: Option<GuardSummary>,
    records: Vec<ExcludedRecord>,
}

pub(crate) struct Exclusions {
    manifest: Provenance,
    scope: String,
    originals: FxHashMap<Vec<u8>, ExcludedOriginal>,
    records: Vec<ExcludedRecord>,
    targets: u8,
    guard: Option<GuardPlan>,
    guard_summary: Option<GuardSummary>,
}

impl Exclusions {
    pub(crate) fn load(path: &Path, bait: &BaitSet) -> Result<Self> {
        let bound = bind_manifest(path, bait, EXCLUSION_SCHEMA, "read source exclusion")?;
        let mut originals = FxHashMap::<Vec<u8>, ExcludedOriginal>::default();
        let mut records: Vec<ExcludedRecord> = Vec::new();
        let mut targets = 0;
        for (id, target, declaration) in bound.records {
            let entry = originals.entry(id).or_default();
            let bit = 1 << target;
            ensure!(entry.mask & bit == 0, "duplicate source exclusion for read {} and target {:?}",
                declaration.read_id_hex, declaration.target);
            if let Some(&i) = entry.rows.first() {
                let original = &records[i].declaration;
                ensure!(original.sequence_sha256 == declaration.sequence_sha256
                    && original.quality_sha256 == declaration.quality_sha256,
                    "conflicting original hashes for read source exclusion {}", declaration.read_id_hex);
            }
            entry.rows.push(records.len());
            entry.mask |= bit;
            targets |= bit;
            records.push(ExcludedRecord {
                declaration, target, organelle_match_passes: Vec::new(), partial_match_passes: Vec::new(),
                flank_review: None, foreign_intervals: Vec::new(),
            });
        }
        let guard = if let Some(mode) = bound.guard {
            let mitochondrial_target = bait.targets.iter().position(|target| target.name == "mitochondrion");
            mitochondrial_target.filter(|&t| targets & (1 << t) != 0)
                .map(|t| Self::bind_guard(t, &originals, &mut records, mode)).transpose()?
        } else {
            None
        };
        Ok(Self { manifest: bound.provenance, scope: bound.scope, originals, records, targets,
            guard, guard_summary: None })
    }

    fn bind_guard(
        target: usize, originals: &FxHashMap<Vec<u8>, ExcludedOriginal>, records: &mut [ExcludedRecord],
        mode: guard_flanks::Mode,
    ) -> Result<GuardPlan> {
        let first = &records[0].declaration.provenance;
        let file = first.path.clone();
        let proof_sha = first.sha256.clone();
        ensure!(records.iter().all(|row| row.declaration.provenance.path == file),
            "guard records must refer to one competition audit");
        let mut roots = FxHashMap::default();
        let mut input = BufReader::new(File::open(&file)?);
        let mut audited_sha = Sha256::new();
        let mut line = Vec::new();
        while input.read_until(b'\n', &mut line)? != 0 {
            audited_sha.update(&line);
            let decision: guard_flanks::Decision = serde_json::from_slice(&line)
                .with_context(|| format!("reading guarded source evidence {}", file.display()))?;
            line.clear();
            if !decision.host_mitochondrial_backbone && !decision.excluded_from_primary {
                continue;
            }
            let id = decode_id(&decision.original.read_id_hex).context("invalid guarded original header")?;
            if decision.host_mitochondrial_backbone {
                ensure!(!decision.excluded_from_primary && !originals.contains_key(id.as_slice())
                    && valid_hash(&decision.original.sequence_sha256),
                    "invalid mitochondrial backbone root");
                ensure!(roots.insert(id, decision.original.sequence_sha256).is_none(),
                    "duplicate mitochondrial backbone root");
                continue;
            }
            let Some(entry) = originals.get(id.as_slice()) else { continue };
            for &i in &entry.rows {
                let row = &mut records[i];
                if row.target != target {
                    continue;
                }
                ensure!(row.foreign_intervals.is_empty() && !decision.loci.is_empty()
                    && row.declaration.sequence_sha256 == decision.original.sequence_sha256
                    && row.declaration.quality_sha256 == decision.original.quality_sha256,
                    "guard exclusion lacks matching original locus evidence");
                row.foreign_intervals = decision.loci.iter().map(|locus| locus.read_interval).collect();
                ensure!(row.foreign_intervals.iter().all(|[start, end]| start < end),
                    "invalid guard foreign interval");
            }
        }
        ensure!(format!("{:x}", audited_sha.finalize()) == proof_sha,
            "competition audit changed after guard manifest validation");
        ensure!(records.iter().filter(|row| row.target == target).all(|row| !row.foreign_intervals.is_empty()),
            "a mitochondrial guard exclusion is missing its original foreign intervals");
        Ok(GuardPlan { mitochondrial_target: target, roots, mode })
    }

    pub(crate) fn guard_target(&self) -> Option<usize> {
        // ONT outer rounds can still use this round's corrected reads as bait.
        // Their rescue runs only on the last actually used pool.
        self.guard.as_ref().filter(|guard| guard.mode == guard_flanks::Mode::Hifi)
            .map(|guard| guard.mitochondrial_target)
    }

    /// Apply after the last ordinary recruitment pass, before output caps. The
    /// source mask remains in effect for bait growth and all other rescue paths.
    pub(crate) fn admit_guard_flanks(
        &mut self, inputs: &[PathBuf], pool: &Path, partial: &Path,
    ) -> Result<TargetCounts> {
        self.review_flanks(inputs, pool, partial, None, None)
    }

    pub(crate) fn admit_selected_ont_flanks(
        &mut self, inputs: &[PathBuf], pool: &Path, partial: &Path, guarded_pool: &Path,
        extra_bases: Option<u64>,
    ) -> Result<TargetCounts> {
        ensure!(self.guard.as_ref().is_none_or(|guard| guard.mode == guard_flanks::Mode::Ont),
            "the final ONT flank review requires ONT exclusion evidence");
        self.review_flanks(inputs, pool, partial, Some(guarded_pool), extra_bases)
    }

    fn review_flanks(
        &mut self, inputs: &[PathBuf], pool: &Path, partial: &Path, guarded_pool: Option<&Path>,
        extra_bases: Option<u64>,
    ) -> Result<TargetCounts> {
        let Some(guard) = &self.guard else { return Ok(TargetCounts::default()) };
        let target = guard.mitochondrial_target;
        let mut review = FxHashMap::default();
        for (id, entry) in &self.originals {
            for &i in &entry.rows {
                let row = &mut self.records[i];
                if row.target != target { continue; }
                if guard.mode == guard_flanks::Mode::Hifi
                    && row.organelle_match_passes.is_empty() && row.partial_match_passes.is_empty()
                {
                    row.flank_review = Some(guard_flanks::Assessment {
                        decision: "no_ordinary_mitochondrial_match", strongest: None,
                    });
                } else {
                    review.insert(id.as_slice(), i);
                }
            }
        }
        let mut counts = TargetCounts::default();
        let mut summary = GuardSummary { mitochondrial_backbone_root_reads: 0,
            mitochondrial_backbone_linked_reads: 0, admitted_reads_before_output_caps: 0 };
        if !review.is_empty() {
            let backbone = guard_flanks::Backbone::from_pools(&guard.roots, pool, partial, guard.mode,
                |id| self.originals.get(id).is_some_and(|entry| entry.mask & (1 << target) != 0))?;
            summary.mitochondrial_backbone_root_reads = backbone.root_reads;
            summary.mitochondrial_backbone_linked_reads = backbone.linked_reads;
            if backbone.root_reads < 2 {
                for i in review.into_values() {
                    self.records[i].flank_review = Some(guard_flanks::Assessment {
                        decision: "no_independent_host_backbone_roots", strongest: None,
                    });
                }
            } else {
                let mut writer = if guarded_pool.is_none() {
                    Some(BufWriter::new(OpenOptions::new().append(true).open(pool)?))
                } else {
                    None
                };
                let (batches, reader) = crate::replay::source_batches(inputs);
                let reviewed = (|| -> Result<()> {
                    for batch in &batches {
                        for mut entry in batch {
                            let Some(i) = review.remove(entry.rec.id.as_slice()) else { continue };
                            entry.ensure_seq();
                            let read = &entry.rec;
                            let row = &mut self.records[i];
                            ensure!(digest(&read.seq) == row.declaration.sequence_sha256
                                && read.qual.as_deref().map(digest) == row.declaration.quality_sha256,
                                "guard flank review original bytes or qualities changed");
                            let mut assessment = backbone.evaluate(&read.seq, &row.foreign_intervals);
                            let bases = read.seq.len() as u64;
                            if assessment.admitted() && extra_bases.is_some_and(|limit| bases > limit.saturating_sub(counts.bases)) {
                                assessment.decision = "linked_host_flank_but_base_cap";
                            }
                            if assessment.admitted() {
                                if let Some(output) = guarded_pool.filter(|_| writer.is_none()) {
                                    // Keep the selected round's FASTQ as evidence of the
                                    // veto. Open a separate assembly pool on first rescue.
                                    let mut file = OpenOptions::new().append(true).create_new(true).open(output)?;
                                    std::io::copy(&mut BufReader::new(File::open(pool)?), &mut file)?;
                                    writer = Some(BufWriter::new(file));
                                }
                                write_rec(writer.as_mut().expect("open guarded pool"), read)?;
                                counts.reads += 1;
                                counts.bases += bases;
                            }
                            row.flank_review = Some(assessment);
                        }
                    }
                    ensure!(review.is_empty(), "a guarded original is missing from the flank review input");
                    if let Some(writer) = &mut writer { writer.flush()?; }
                    Ok(())
                })();
                drop(batches);
                let read_result = reader.join().map_err(|_| anyhow::anyhow!("guard flank input reader panicked"))?;
                reviewed?;
                read_result?;
            }
        }
        summary.admitted_reads_before_output_caps = counts.reads;
        self.guard_summary = Some(summary);
        Ok(counts)
    }

    pub(crate) fn mask(&self, id: &[u8]) -> u8 {
        self.originals.get(id).map_or(0, |entry| entry.mask)
    }

    pub(crate) fn protects(&self, target: usize) -> bool {
        self.targets & (1 << target) != 0
    }

    pub(crate) fn begin_scan(&mut self) {
        for entry in self.originals.values_mut() {
            entry.seen = false;
        }
    }

    /// Replay omits quality bytes. The original-input scan before replay and
    /// the final original-output scan both verify the exact quality digest.
    pub(crate) fn observe(&mut self, rec: &Rec, call: Call, original_input: bool, pass: Option<usize>) -> Result<u8> {
        let Some(entry) = self.originals.get_mut(rec.id.as_slice()) else { return Ok(0); };
        let decl = &self.records[entry.rows[0]].declaration;
        ensure!(!entry.seen, "duplicate read source exclusion ID in input {}", decl.read_id_hex);
        ensure!(digest(&rec.seq) == decl.sequence_sha256
            && (!original_input || rec.qual.as_deref().map(digest) == decl.quality_sha256),
            "read source exclusion sequence or quality SHA-256 mismatch for {}", decl.read_id_hex);
        entry.seen = true;
        if let Some(pass) = pass {
            for &i in &entry.rows {
                let row = &mut self.records[i];
                match call {
                    Call::Organelle(mask) | Call::TandemArray(mask) if mask & (1 << row.target) != 0 => row.organelle_match_passes.push(pass),
                    Call::NumtCandidate(target) if target == row.target => row.partial_match_passes.push(pass),
                    _ => {}
                }
            }
        }
        Ok(entry.mask)
    }

    pub(crate) fn finish_scan(&self) -> Result<()> {
        for entry in self.originals.values() {
            ensure!(entry.seen, "read source exclusion ID missing from input {}",
                self.records[entry.rows[0]].declaration.read_id_hex);
        }
        Ok(())
    }

    pub(crate) fn discard_pass(&mut self, pass: usize) {
        for row in &mut self.records {
            row.organelle_match_passes.retain(|&p| p != pass);
            row.partial_match_passes.retain(|&p| p != pass);
        }
    }

    pub(crate) fn report(self, bait: &BaitSet, kmer_gate: bool) -> ExclusionReport {
        let library_walk_skipped_targets = bait.targets.iter().enumerate()
            .filter(|(i, _)| kmer_gate && self.protects(*i))
            .map(|(_, t)| t.name.clone()).collect();
        let policy = if self.guard.is_some() {
            "guarded originals are prohibited from bait growth; only mitochondrial originals backed by host flanks may join the final target pool"
        } else {
            "prohibited target membership and read-derived bait after initial seed loading; original diagnostics remain available"
        };
        ExclusionReport { schema: EXCLUSION_SCHEMA, manifest: self.manifest, scope: self.scope,
            policy, library_walk_skipped_targets, guard_flanks: self.guard_summary, records: self.records }
    }
}
