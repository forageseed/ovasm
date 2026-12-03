//! Optional cross-lineage competition on original reads and assembled components.
mod collinear;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{ensure, Context, Result};
use rustc_hash::FxHashMap;
use serde::Serialize;
use serde_json::json;

use crate::panel::{genetic_code, residue_code, Panel, STOP};
use crate::seed_detect::Profile;
use crate::seeddb::Lineage;

use super::super::{translate::Codons, Pack, Profiles, ProteinRole};
use super::Record;

pub(crate) const EXCLUSIONS: &str = "guard-exclusions.json";

const WORD: usize = 8;
const WORD_BP: usize = 3 * WORD;
const WORD_MASK: u64 = (1 << (5 * WORD)) - 1;
const MAX_UNSUPPORTED_BP: usize = 66;
const MIN_COVERED_BP: usize = 99;
const STRONG_SINGLE_BP: usize = 300;
const STRONG_ONT_SINGLE_BP: usize = 150;
const MIN_SHORT_LOCUS_BP: usize = 63;
const STRONG_SHORT_LOCUS_BP: usize = 105;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Source {
    Organelle { lineage: Lineage, plastid: bool },
    Bacteria,
}

impl Source {
    fn from_target(lineage: Lineage, target: &str) -> Option<Self> {
        let plastid = match target {
            "mitochondrion" => false,
            "plastid" => true,
            _ => return None,
        };
        Some(Self::Organelle { lineage, plastid })
    }

    fn is_host(self, host: Lineage) -> bool {
        matches!(self, Self::Organelle { lineage, .. } if lineage == host)
    }

    fn label(self) -> String {
        match self {
            Self::Organelle { lineage, plastid } => format!("{}.{}", lineage.name(),
                if plastid { "plastid" } else { "mitochondrion" }),
            Self::Bacteria => "bacteria.decoy".into(),
        }
    }
}

struct Marker {
    source: Source,
    family: String,
    codes: u32,
}

struct Translation {
    codons: Codons,
    mask: u32,
}

#[derive(Clone, Copy)]
struct Locus {
    marker: usize,
    start: usize,
    end: usize,
    covered: usize,
}

impl Locus {
    fn overlaps(self, other: Self) -> bool {
        let shared = self.end.min(other.end).saturating_sub(self.start.max(other.start));
        shared >= 36 && shared * 3 >= (self.end - self.start).min(other.end - other.start)
    }

    fn disjoint(self, other: Self) -> bool {
        self.end <= other.start || other.end <= self.start
    }

    fn beats(self, other: Self) -> bool {
        self.covered >= other.covered + 24 && self.covered * 5 >= other.covered * 6
    }
}

#[derive(Default)]
pub(super) struct Decision {
    winner: Option<Source>,
    protected_host: bool,
    host_mitochondrial_backbone: bool,
    conflicts: bool,
    loci: Vec<Locus>,
}

impl Decision {
    pub(super) fn excludes(&self, host: Lineage) -> bool {
        self.winner.is_some_and(|source| !source.is_host(host))
    }
}

pub(super) struct Index {
    markers: Vec<Marker>,
    words: FxHashMap<u64, Vec<usize>>,
    collinear: Option<collinear::WordIndex>,
    translations: Vec<Translation>,
    host: Lineage,
}

impl Index {
    pub(super) fn new(profiles: &Profiles, decoys: &Pack, host: Lineage, primary_code: u8, noisy: bool) -> Result<Self> {
        ensure!(decoys.genetic_code == 11 && !decoys.families.is_empty(),
            "the bacterial competition layer needs table 11 and at least one decoy family");
        let mut codes = BTreeSet::from([1u8, 2, 3, 4, 5, 11, primary_code]);
        codes.extend(profiles.0.values().map(|p| p.default_genetic_code));
        let code_bits: BTreeMap<_, _> = codes.iter().enumerate().map(|(i, &code)| (code, 1u32 << i)).collect();
        let mut by_table = BTreeMap::<[u8; 64], u32>::new();
        for (&code, &bit) in &code_bits {
            *by_table.entry(genetic_code(code)?).or_default() |= bit;
        }
        let translations = by_table.into_iter().map(|(table, mask)| Translation { codons: Codons::new(table), mask }).collect();
        let mut index = Self { markers: Vec::new(), words: FxHashMap::default(), translations, host,
            collinear: noisy.then(collinear::WordIndex::default) };
        for (name, profile) in &profiles.0 {
            let lineage = Lineage::from_name(name).context("unknown competition profile")?;
            let mask = profile.genetic_codes.iter().filter_map(|c| code_bits.get(c)).fold(0, |a, b| a | b);
            for family in &profile.families {
                let Some(source) = Source::from_target(lineage, &family.target) else { continue };
                ensure!(family._role == ProteinRole::Seed, "decoy in an ordinary organelle profile");
                index.add_marker(source, &family.id, mask, family.representatives.iter().map(|r| r.sequence.as_str()))?;
            }
        }
        for family in &decoys.families {
            ensure!(family._role == ProteinRole::Decoy && family.target == "bacteria",
                "bacterial competition families must have target bacteria and role decoy");
            index.add_marker(Source::Bacteria, &family.id, code_bits[&11],
                family.representatives.iter().map(|r| r.sequence.as_str()))?;
        }
        index.words.retain(|_, payload| payload.len() <= 24);
        if let Some(words) = &mut index.collinear { words.finish(); }
        ensure!(!index.words.is_empty(), "cross-kingdom competition has no informative protein words");
        Ok(index)
    }

    fn add_marker<'a>(&mut self, source: Source, family: &str, codes: u32, reps: impl Iterator<Item = &'a str>) -> Result<()> {
        let marker = self.markers.len();
        let mut keys = BTreeSet::new();
        for sequence in reps {
            let aa = sequence.bytes().map(residue_code).collect::<Option<Vec<_>>>()
                .with_context(|| format!("nonstandard residue in competition family {family}"))?;
            if codes != 0 {
                if let Some(index) = &mut self.collinear { index.add(marker, &aa); }
            }
            for word in aa.windows(WORD) {
                let diversity = word.iter().fold(0u32, |mask, aa| mask | (1 << aa)).count_ones();
                if diversity >= 4 {
                    keys.insert(word.iter().fold(0, |w, &a| (w << 5) | u64::from(a)));
                }
            }
        }
        if codes != 0 && (!keys.is_empty() || self.collinear.is_some()) {
            self.markers.push(Marker { source, family: family.into(), codes });
            for key in keys {
                self.words.entry(key).or_default().push(marker);
            }
        }
        Ok(())
    }

    pub(super) fn scan(&self, read: &[u8]) -> Decision {
        self.decide(self.exact_loci(read, MIN_COVERED_BP))
    }

    pub(super) fn scan_ont(&self, read: &[u8]) -> Decision {
        match self.collinear.as_ref().and_then(|index| index.scan(read, &self.translations, &self.markers)) {
            Some(loci) => self.decide_with(loci, STRONG_ONT_SINGLE_BP, true),
            None => Decision { conflicts: true, ..Decision::default() },
        }
    }

    pub(super) fn scan_short(&self, read: &[u8]) -> Decision {
        // Keep one conservative mate-level call and unassigned winning loci for
        // the fragment vote. The mate coordinates are never concatenated.
        self.decide_with(self.exact_loci(read, MIN_SHORT_LOCUS_BP), STRONG_SHORT_LOCUS_BP, false)
    }

    fn exact_loci(&self, read: &[u8], min_covered_bp: usize) -> Vec<Locus> {
        let mut loci = Vec::new();
        let mut open = FxHashMap::<usize, Locus>::default();
        for table in &self.translations {
            for reverse in [false, true] {
                for frame in 0..3.min(read.len()) {
                    let mut word = 0;
                    let mut length = 0usize;
                    let mut add = |mut locus: Locus| {
                        let span = locus.end - locus.start;
                        if locus.covered < min_covered_bp || 2 * locus.covered < span {
                            return;
                        }
                        if reverse {
                            [locus.start, locus.end] = [read.len() - locus.end, read.len() - locus.start];
                        }
                        loci.push(locus);
                    };
                    for (i, aa) in table.codons.frame(read, frame, reverse).enumerate() {
                        if aa == STOP {
                            for (_, cluster) in open.drain() { add(cluster); }
                            word = 0;
                            length = 0;
                            continue;
                        }
                        word = ((word << 5) | u64::from(aa)) & WORD_MASK;
                        length += 1;
                        if length < WORD { continue; }
                        let Some(hits) = self.words.get(&word) else { continue };
                        let start = frame + 3 * (i + 1 - WORD);
                        for &marker in hits {
                            if self.markers[marker].codes & table.mask == 0 { continue; }
                            let end = start + WORD_BP;
                            let cluster = open.entry(marker).or_insert(Locus { marker, start, end, covered: WORD_BP });
                            if start > cluster.end + MAX_UNSUPPORTED_BP {
                                add(*cluster);
                                *cluster = Locus { marker, start, end, covered: WORD_BP };
                            } else if end > cluster.end {
                                cluster.covered += end - start.max(cluster.end);
                                cluster.end = end;
                            }
                        }
                    }
                    for (_, cluster) in open.drain() { add(cluster); }
                }
            }
        }
        loci
    }

    fn decide(&self, loci: Vec<Locus>) -> Decision {
        self.decide_with(loci, STRONG_SINGLE_BP, false)
    }

    fn decide_with(&self, mut loci: Vec<Locus>, strong_single_bp: usize, ont: bool) -> Decision {
        loci.sort_unstable_by_key(|hit| (Reverse(hit.covered), hit.start, hit.end, hit.marker));
        let mut winners: Vec<Locus> = Vec::new();
        for &hit in &loci {
            let source = self.markers[hit.marker].source;
            let rival = loci.iter().any(|&other| self.markers[other.marker].source != source
                && hit.overlaps(other) && !hit.beats(other));
            if !rival && !winners.iter().any(|&earlier| earlier.overlaps(hit)
                && self.markers[earlier.marker].source == source)
            {
                winners.push(hit);
            }
        }
        let source = |h: Locus| self.markers[h.marker].source;
        let independent = |a: Locus, b: Locus| a.disjoint(b)
            && self.markers[a.marker].family != self.markers[b.marker].family;
        let host_backbone = winners.iter().copied().find(|&h| source(h).is_host(self.host) && winners.iter().copied()
            .any(|other| source(other) == source(h) && independent(h, other)));
        let foreign = |h: Locus| !source(h).is_host(self.host);
        if let Some(anchor) = host_backbone {
            let host = source(anchor);
            return Decision {
                winner: Some(host),
                protected_host: winners.iter().copied().any(foreign),
                host_mitochondrial_backbone: matches!(host, Source::Organelle { plastid: false, .. }),
                conflicts: false,
                loci: winners,
            };
        }
        let Some(&best) = winners.first() else {
            return Decision { conflicts: !loci.is_empty(), ..Decision::default() };
        };
        let candidate = source(best);
        let conflicts = winners.iter().copied().any(|h| source(h) != candidate);
        let two = winners.iter().copied().any(|other| source(other) == candidate && independent(best, other));
        let strong = if ont {
            best.covered >= strong_single_bp && 9 * best.covered >= 2 * (best.end - best.start)
        } else {
            best.covered >= strong_single_bp && 3 * best.covered >= 2 * (best.end - best.start)
        };
        let winner = (!conflicts && (candidate.is_host(self.host) || two || strong)).then_some(candidate);
        Decision { winner, conflicts, loci: winners, ..Decision::default() }
    }

    fn evidence(&self, decision: &Decision) -> Vec<serde_json::Value> {
        decision.loci.iter().map(|hit| {
            let marker = &self.markers[hit.marker];
            json!({"source": marker.source.label(), "family": marker.family,
                   "read_interval": [hit.start, hit.end], "covered_bp": hit.covered})
        }).collect()
    }

    fn short_fragment(&self, decisions: &[&Decision]) -> (Option<Source>, bool) {
        let Some(source) = decisions.iter().find_map(|call| call.loci.first()
            .map(|hit| self.markers[hit.marker].source)) else {
            return (None, decisions.iter().any(|call| call.conflicts));
        };
        let conflict = decisions.iter().any(|call| call.conflicts || call.loci.iter()
            .any(|hit| self.markers[hit.marker].source != source));
        if conflict {
            return (None, true);
        }
        let consistent_mates = decisions.len() == 2 && decisions.iter().all(|call| !call.loci.is_empty());
        let winner = (consistent_mates || decisions.iter().any(|call| call.winner == Some(source))).then_some(source);
        (winner, false)
    }

    fn short_bait_veto(&self, source: Source) -> bool {
        match source {
            Source::Bacteria => true,
            Source::Organelle { plastid: true, lineage } => !self.host.has_plastid() && lineage != self.host,
            Source::Organelle { plastid: false, .. } => false,
        }
    }
}

/// Exact assembled-sequence competition for the opt-in short-read graph pass.
pub(crate) struct ShortGuard {
    index: Index,
    pub(crate) export_bins: bool,
    pub(crate) guard_only: bool,
}

#[derive(Serialize)]
pub(crate) struct ComponentAnchor {
    pub(crate) segment: String,
    pub(crate) source: String,
    pub(crate) family: String,
    pub(crate) interval: [usize; 2],
    pub(crate) covered_bp: usize,
}

#[derive(Serialize)]
pub(crate) struct ComponentSignal {
    pub(crate) host_marker: bool,
    pub(crate) host_target_marker: bool,
    pub(crate) conflict: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) foreign_source: Option<String>,
    pub(crate) independent_foreign_families: bool,
    pub(crate) strongest_foreign_bp: usize,
    pub(crate) anchors: Vec<ComponentAnchor>,
}

impl ComponentSignal {
    pub(crate) fn strongest_anchor_bp(&self) -> usize {
        self.anchors.iter().map(|a| a.covered_bp).max().unwrap_or(0)
    }
}

impl ShortGuard {
    pub(crate) fn load(
        library: &Path, host: Lineage, code: Option<u8>, export_bins: bool, guard_only: bool,
    ) -> Result<(Self, Option<Panel>)> {
        let decoded = super::load_library_with_decoys(library, None, true)?;
        let profiles = decoded.protein_profiles.as_ref().context("cross-kingdom competition needs lineage profiles")?;
        let primary_code = profiles.translation_code(host, code)?;
        let index = Index::new(profiles, decoded.bacterial_decoys.as_ref().context("missing bacterial decoys")?,
            host, primary_code, false)?;
        // A lineage without an embedded panel still needs an ordinary graph
        // gene report. Its V5 host proteins supply the annotation only.
        let panel = if guard_only {
            use std::fmt::Write as _;
            let profile = profiles.0.get(host.name()).context("missing host protein profile")?;
            let mut fasta = String::new();
            for family in &profile.families {
                let class = match family.target.as_str() {
                    "mitochondrion" => "mito",
                    "plastid" => "plastid",
                    _ => continue,
                };
                for (i, rep) in family.representatives.iter().enumerate() {
                    writeln!(&mut fasta, ">{class}|{}|rep{i}\n{}", family.id, rep.sequence)?;
                }
            }
            Some(Panel::parse(&fasta, 6, &[])?.with_code(primary_code)?)
        } else {
            None
        };
        Ok((Self { index, export_bins, guard_only }, panel))
    }

    pub(crate) fn signal<'a>(
        &self, organelle: &str, segments: impl Iterator<Item = (&'a str, &'a [u8])>,
    ) -> ComponentSignal {
        let target = Source::from_target(self.index.host, organelle);
        let mut loci = Vec::<(&str, Locus)>::new();
        let mut raw_loci = Vec::<(&str, Locus)>::new();
        let mut raw_host = false;
        let mut conflict = false;
        for (segment, seq) in segments {
            let raw = self.index.exact_loci(seq, MIN_COVERED_BP);
            raw_host |= raw.iter().any(|&hit| self.index.markers[hit.marker].source.is_host(self.index.host));
            raw_loci.extend(raw.iter().copied().map(|hit| (segment, hit)));
            let call = self.index.decide(raw);
            conflict |= call.conflicts;
            loci.extend(call.loci.into_iter().map(|locus| (segment, locus)));
        }
        let source = |hit: Locus| self.index.markers[hit.marker].source;
        let host_marker = loci.iter().any(|&(_, hit)| source(hit).is_host(self.index.host));
        let host_target_marker = loci.iter().any(|&(_, hit)| Some(source(hit)) == target);
        if loci.is_empty() && !raw_loci.is_empty() && !raw_host {
            raw_loci.sort_unstable_by_key(|&(_, hit)| (Reverse(hit.covered), hit.start, hit.end, hit.marker));
            for (segment, hit) in raw_loci {
                if !loci.iter().any(|&(seg, prev)| seg == segment && prev.overlaps(hit)) {
                    loci.push((segment, hit));
                }
            }
        }
        let foreign: Vec<_> = loci.iter().copied().filter(|&(_, hit)| !source(hit).is_host(self.index.host)).collect();
        let mut by_source: BTreeMap<String, (Source, usize)> = BTreeMap::new();
        let mut total_foreign_bp = 0usize;
        for &(_, hit) in &foreign {
            let src = source(hit);
            let entry = by_source.entry(src.label()).or_insert((src, 0));
            entry.1 += hit.covered;
            total_foreign_bp += hit.covered;
        }
        let dominant = by_source.values().max_by_key(|(src, bp)| (*bp, Reverse(src.label()))).copied();
        let all_foreign_plastid_in_non_plastid_host = !self.index.host.has_plastid()
            && !foreign.is_empty()
            && foreign.iter().all(|&(_, hit)| matches!(source(hit), Source::Organelle { plastid: true, .. }));
        let foreign_type = dominant.and_then(|(src, bp)| {
            let clear = by_source.len() <= 1
                || all_foreign_plastid_in_non_plastid_host
                || bp * 10 >= total_foreign_bp * 7;
            clear.then_some(src)
        });
        if !host_marker && foreign_type.is_some() {
            conflict = false;
        } else {
            conflict |= foreign.iter().any(|&(_, hit)| Some(source(hit)) != foreign_type);
        }
        let foreign_source = (!conflict && !host_marker).then_some(foreign_type).flatten().map(Source::label);
        let independent_foreign_families = foreign_source.is_some() && foreign.iter().enumerate().any(|(i, &(seg, a))| {
            foreign[..i].iter().any(|&(other, b)| (seg != other || a.disjoint(b))
                && self.index.markers[a.marker].family != self.index.markers[b.marker].family)
        });
        let strongest_foreign_bp = foreign.iter().map(|&(_, hit)| hit)
            .filter(|hit| 3 * hit.covered >= 2 * (hit.end - hit.start)).map(|hit| hit.covered).max().unwrap_or(0);
        let anchors = loci.into_iter().map(|(segment, hit)| ComponentAnchor {
            segment: segment.to_owned(),
            source: source(hit).label(),
            family: self.index.markers[hit.marker].family.clone(),
            interval: [hit.start, hit.end],
            covered_bp: hit.covered,
        }).collect();
        ComponentSignal { host_marker, host_target_marker, conflict, foreign_source,
            independent_foreign_families, strongest_foreign_bp, anchors }
    }
}

#[derive(Serialize)]
struct Rejection {
    read_id_hex: String,
    sequence_sha256: String,
    quality_sha256: Option<String>,
}

pub(super) struct Output {
    decisions: BufWriter<File>,
    bins: BTreeMap<String, BufWriter<File>>,
    counts: BTreeMap<String, usize>,
    rejections: Vec<Rejection>,
    short_vetoes: usize,
    export_bins: bool,
}

impl Output {
    pub(super) fn new(out: &Path, export_bins: bool) -> Result<Self> {
        fs::create_dir(out)?;
        if export_bins { fs::create_dir(out.join("buckets"))?; }
        Ok(Self { decisions: BufWriter::new(File::create(out.join("guard-decisions.jsonl"))?),
            bins: BTreeMap::new(), counts: BTreeMap::new(), rejections: Vec::new(), short_vetoes: 0, export_bins })
    }

    pub(super) fn observe(&mut self, out: &Path, index: &Index, record: &Record, decision: &Decision) -> Result<()> {
        let label = decision.winner.map(Source::label).unwrap_or_else(||
            if decision.conflicts { "ambiguous".into() } else { "unassigned".into() });
        *self.counts.entry(label.clone()).or_default() += 1;
        if decision.protected_host { *self.counts.entry("retained_host_with_foreign_locus".into()).or_default() += 1; }
        if decision.winner.is_none() { return Ok(()); }
        let boundary = crate::recruit::adapter_start(&record.bases);
        let retained = boundary.unwrap_or(record.bases.len());
        let excluded = decision.excludes(index.host)
            && boundary.map_or(true, |n| n >= crate::recruit::ADAPTER_KEEP_MIN);
        let declaration = Rejection {
            read_id_hex: record.raw_id.iter().map(|byte| format!("{byte:02x}")).collect(),
            sequence_sha256: crate::ovseed_recruit::fingerprint(&record.bases[..retained]),
            quality_sha256: record.quality.as_deref().map(|quality| crate::ovseed_recruit::fingerprint(&quality[..retained])),
        };
        serde_json::to_writer(&mut self.decisions, &json!({
            "read_id": record.id, "winner": label, "excluded_from_primary": excluded,
            "host_mitochondrial_backbone": decision.host_mitochondrial_backbone,
            "retained_host_with_foreign_locus": decision.protected_host, "loci": index.evidence(decision),
            "original": declaration,
        }))?;
        writeln!(self.decisions)?;
        if excluded { self.rejections.push(declaration); }
        self.bin(out, &label, record)
    }

    fn bin(&mut self, out: &Path, label: &str, record: &Record) -> Result<()> {
        if self.export_bins {
            if !self.bins.contains_key(label) {
                let file = out.join("buckets").join(format!("{label}.fasta"));
                self.bins.insert(label.to_owned(), BufWriter::new(File::create(file)?));
            }
            let file = self.bins.get_mut(label).expect("opened above");
            file.write_all(b">")?;
            file.write_all(&record.raw_id)?;
            file.write_all(b"\n")?;
            file.write_all(&record.bases)?;
            file.write_all(b"\n")?;
        }
        Ok(())
    }

    pub(super) fn observe_short(
        &mut self, out: &Path, index: &Index, first: (&Record, &Decision), second: Option<(&Record, &Decision)>,
    ) -> Result<bool> {
        let records = [Some(first), second];
        let calls: Vec<_> = records.iter().flatten().map(|(_, call)| *call).collect();
        let (winner, conflicts) = index.short_fragment(&calls);
        let label = winner.map(Source::label).unwrap_or_else(||
            if conflicts { "ambiguous".into() } else { "unassigned".into() });
        *self.counts.entry(label.clone()).or_default() += 1;
        let Some(source) = winner else { return Ok(false); };
        let excluded_from_primary = !source.is_host(index.host) && index.short_bait_veto(source);
        self.short_vetoes += usize::from(excluded_from_primary);
        let mates: Vec<_> = records.iter().flatten().map(|(record, call)| json!({
            "read_id": record.id, "file_index": record.file_index, "ordinal": record.ordinal,
            "loci": index.evidence(call),
        })).collect();
        serde_json::to_writer(&mut self.decisions, &json!({
            "fragment_id": first.0.id, "winner": label, "excluded_from_primary": excluded_from_primary,
            "mates": mates,
        }))?;
        writeln!(self.decisions)?;
        for (record, _) in records.into_iter().flatten() { self.bin(out, &label, record)?; }
        Ok(excluded_from_primary)
    }

    pub(super) fn finish(mut self, out: &Path, targets: &[&str], profile: Profile) -> Result<()> {
        self.decisions.flush()?;
        for file in self.bins.values_mut() { file.flush()?; }
        if matches!(profile, Profile::Short) {
            serde_json::to_writer_pretty(BufWriter::new(File::create(out.join("guard-report.json"))?), &json!({
                "counts": self.counts, "bait_vetoed_fragments": self.short_vetoes, "excluded_reads": 0,
                "bins_exported": self.bins.keys().collect::<Vec<_>>(),
                "comparison": "mate-aware exact protein evidence; foreign fragments vetoed only as initial bait",
            }))?;
            return Ok(());
        }
        let ont = matches!(profile, Profile::Ont);
        if !self.rejections.is_empty() {
            let mut audit = std::io::BufReader::new(File::open(out.join("guard-decisions.jsonl"))?);
            use sha2::{Digest, Sha256};
            let mut sha = Sha256::new();
            std::io::copy(&mut audit, &mut sha)?;
            let proof = json!({"path": "guard-decisions.jsonl", "sha256": format!("{:x}", sha.finalize())});
            let manifest: Vec<_> = self.rejections.iter().flat_map(|record| targets.iter().map(|target| json!({
                "target": target, "read_id_hex": record.read_id_hex, "sequence_sha256": record.sequence_sha256,
                "quality_sha256": record.quality_sha256, "provenance": proof,
            }))).collect();
            serde_json::to_writer(BufWriter::new(File::create(out.join(EXCLUSIONS))?), &json!({
                "schema": if ont { crate::read_admission::GUARD_EXCLUSION_ONT_SCHEMA } else { crate::read_admission::GUARD_EXCLUSION_SCHEMA },
                "scope": "cross-kingdom first-round veto with mitochondrial flank review", "records": manifest,
            }))?;
        }
        let mut report = json!({
            "counts": self.counts, "excluded_reads": self.rejections.len(), "bins_exported": self.bins.keys().collect::<Vec<_>>(),
            "protected_host_rule": "two independent host protein loci preserve the original read",
            "excluded_reads_scope": "prescan and bait expansion; mitochondrial recruitment may admit rooted flanks",
            "comparison": "locally competing exact protein words across lineage profiles and bacterial decoys",
        });
        if ont {
            report["comparison"] = json!("collinear six-residue anchors across frames on the same strand and representative");
            report["validated_use"] = json!("intended for R10 simplex; unresolved noisy loci create no veto");
        }
        serde_json::to_writer_pretty(BufWriter::new(File::create(out.join("guard-report.json"))?), &report)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn index() -> Index {
        let plants = Source::Organelle { lineage: Lineage::Landplants, plastid: false };
        let fungi = Source::Organelle { lineage: Lineage::Fungi, plastid: false };
        Index { host: Lineage::Landplants, translations: Vec::new(), words: FxHashMap::default(), collinear: None,
            markers: [(plants, "cox1"), (plants, "cob"), (Source::Bacteria, "cox1"),
                (fungi, "cox1"), (fungi, "atp6"), (Source::Bacteria, "nuo")]
                .into_iter().map(|(source, family)| Marker { source, family: family.into(), codes: 1 }).collect() }
    }

    fn hit(marker: usize, start: usize, width: usize) -> Locus {
        Locus { marker, start, end: start + width, covered: width }
    }

    fn to_dna(protein: &str) -> Vec<u8> {
        let acids = genetic_code(11).unwrap();
        let bases = b"ACGT";
        protein.bytes().flat_map(|a| {
            let i = acids.iter().position(|&aa| aa == a).unwrap();
            [bases[i / 16], bases[i / 4 % 4], bases[i % 4]]
        }).collect()
    }

    #[test]
    fn decoy_wins_same_locus_and_confidence_tie_stays_unassigned() {
        let idx = index();
        let bacterial = idx.decide(vec![hit(0, 100, 195), hit(2, 100, 330)]);
        assert_eq!(bacterial.winner, Some(Source::Bacteria));
        assert!(bacterial.excludes(idx.host));
        let equal = idx.decide(vec![hit(0, 100, 330), hit(2, 100, 330)]);
        assert!(equal.winner.is_none() && !equal.excludes(idx.host));
    }

    #[test]
    fn independent_host_loci_preserve_a_local_foreign_segment() {
        let idx = index();
        let integrated = idx.decide(vec![hit(0, 100, 160), hit(2, 600, 440), hit(1, 1300, 220)]);
        assert!(integrated.protected_host && !integrated.excludes(idx.host));
        let free = idx.decide(vec![hit(2, 600, 440)]);
        assert!(free.excludes(idx.host));
    }

    #[test]
    fn disjoint_foreign_families_assign_one_bucket_but_mixed_sources_do_not() {
        let idx = index();
        let fungus = idx.decide(vec![hit(3, 200, 170), hit(4, 600, 160)]);
        assert_eq!(fungus.winner.map(Source::label).as_deref(), Some("fungi.mitochondrion"));
        let ambiguous = idx.decide(vec![hit(4, 200, 310), hit(5, 800, 415)]);
        assert!(ambiguous.winner.is_none());
    }

    #[test]
    fn translation_keeps_original_coordinates_and_separates_foreign_bins() {
        let plant = Source::Organelle { lineage: Lineage::Landplants, plastid: false };
        let fungus = Source::Organelle { lineage: Lineage::Fungi, plastid: false };
        let mut idx = Index {
            host: Lineage::Landplants,
            markers: Vec::new(),
            words: FxHashMap::default(),
            collinear: None,
            translations: vec![Translation { codons: Codons::new(genetic_code(11).unwrap()), mask: 1 }],
        };
        let pattern = "ARNDCEQGHILKMFPSTWYV".repeat(6);
        let second = "VYWTSPFMKLIHGQECDNRA".repeat(6);
        let outside = "MCTRVHSQKFDILNGEYWPA".repeat(6);
        idx.add_marker(plant, "cox1", 1, [&pattern[..]].into_iter()).unwrap();
        idx.add_marker(plant, "nad1", 1, [&second[..]].into_iter()).unwrap();
        idx.add_marker(fungus, "cox1", 1, [&outside[..]].into_iter()).unwrap();
        let foreign_bases = to_dna(&outside);
        let foreign = idx.scan(&foreign_bases);
        assert_eq!(foreign.winner.map(Source::label).as_deref(), Some("fungi.mitochondrion"));
        assert!(foreign.excludes(Lineage::Landplants));
        let first = to_dna(&pattern);
        let second = to_dna(&second);
        let combined = [first.as_slice(), b"NNNN", &foreign_bases, b"NNN", &second].concat();
        for read in [combined.clone(), crate::evidence::revcomp(&combined)] {
            let mixed = idx.scan(&read);
            assert_eq!(mixed.winner, Some(plant));
            assert!(mixed.protected_host && !mixed.excludes(Lineage::Landplants));
            let counterpart = mixed.loci.iter().find(|l| idx.markers[l.marker].source == fungus).unwrap();
            let start = if read == combined { first.len() + 4 } else { second.len() + 3 };
            assert_eq!((counterpart.start, counterpart.end), (start, start + foreign_bases.len()));
        }
    }

    #[test]
    fn ordered_short_anchors_bridge_ont_frameshifts_on_either_strand() {
        let mut idx = Index { host: Lineage::Landplants, markers: Vec::new(), words: FxHashMap::default(),
            collinear: Some(collinear::WordIndex::default()),
            translations: vec![Translation { codons: Codons::new(genetic_code(11).unwrap()), mask: 1 }] };
        let mut state = 13u64;
        let protein: String = (0..186).map(|_| {
            state ^= state << 13; state ^= state >> 7; state ^= state << 17;
            char::from(b"ARNDCEQGHILKMFPSTWYV"[(state % 19) as usize])
        }).collect();
        idx.add_marker(Source::Bacteria, "cox1", 1, [protein.as_str()].into_iter()).unwrap();
        idx.collinear.as_mut().unwrap().finish();
        let coding = to_dna(&protein);
        let mut query = Vec::new();
        for (i, chunk) in coding.chunks(30).enumerate() {
            if i > 0 { query.push(b'A'); }
            query.extend_from_slice(chunk);
        }
        assert!(!idx.scan(&query).excludes(idx.host));
        for read in [query.clone(), crate::evidence::revcomp(&query)] {
            let call = idx.scan_ont(&read);
            assert!(call.excludes(idx.host));
            assert_eq!(call.loci.len(), 1);
            assert!(call.loci[0].covered > 420 && call.loci[0].end <= read.len());
        }
    }

    #[test]
    fn both_mates_vote_and_any_host_or_unresolved_conflict_protects_the_fragment() {
        let idx = index();
        let weak_fungus = idx.decide_with(vec![hit(3, 0, 87)], STRONG_SHORT_LOCUS_BP, false);
        let second_fungus = idx.decide_with(vec![hit(4, 0, 87)], STRONG_SHORT_LOCUS_BP, false);
        let host = idx.decide_with(vec![hit(1, 0, 90)], STRONG_SHORT_LOCUS_BP, false);
        let tie = idx.decide_with(vec![hit(1, 0, 90), hit(5, 0, 90)], STRONG_SHORT_LOCUS_BP, false);
        assert_eq!(idx.short_fragment(&[&weak_fungus]), (None, false));
        assert_eq!(idx.short_fragment(&[&weak_fungus, &second_fungus]).0.map(Source::label).as_deref(), Some("fungi.mitochondrion"));
        assert_eq!(idx.short_fragment(&[&weak_fungus, &host]), (None, true));
        assert_eq!(idx.short_fragment(&[&weak_fungus, &tie]), (None, true));
        assert!(idx.short_bait_veto(Source::Bacteria));
        assert!(!idx.short_bait_veto(Source::Organelle { lineage: Lineage::Fungi, plastid: false }));
        assert!(!idx.short_bait_veto(Source::Organelle { lineage: Lineage::Chlorophyta, plastid: true }));
    }

    #[test]
    fn divergent_ont_fungi_table3_read_is_excluded_and_host_is_protected() {
        let fungus = Source::Organelle { lineage: Lineage::Fungi, plastid: false };
        let plant = Source::Organelle { lineage: Lineage::Landplants, plastid: false };
        let mut codes = BTreeSet::from([1u8, 3, 4, 11]);
        codes.clear();
        codes.extend([1u8, 3, 4, 11]);
        let mut by_table = BTreeMap::<[u8; 64], u32>::new();
        let bits: BTreeMap<_, _> = codes.iter().enumerate().map(|(i, &c)| (c, 1u32 << i)).collect();
        for (&code, &bit) in &bits {
            *by_table.entry(genetic_code(code).unwrap()).or_default() |= bit;
        }
        let translations = by_table.into_iter().map(|(t, mask)| Translation { codons: Codons::new(t), mask }).collect();
        let mut idx = Index { host: Lineage::Landplants, markers: Vec::new(), words: FxHashMap::default(),
            collinear: Some(collinear::WordIndex::default()), translations };
        let mut state = 99u64;
        let protein: String = (0..220).map(|_| {
            state ^= state << 13; state ^= state >> 7; state ^= state << 17;
            char::from(b"ARNDCEQGHILKMFPSYTV"[(state % 18) as usize])
        }).collect();
        let host_prot: String = (0..180).map(|_| {
            state ^= state << 13; state ^= state >> 7; state ^= state << 17;
            char::from(b"ACDEFGHIKLMNPQRSTVWY"[(state % 20) as usize])
        }).collect();
        idx.add_marker(fungus, "cox2", bits[&3], [protein.as_str()].into_iter()).unwrap();
        idx.add_marker(plant, "cox1", bits[&1], [host_prot.as_str()].into_iter()).unwrap();
        idx.collinear.as_mut().unwrap().finish();
        // Keep ~10 exact 6-aa blocks separated by mutated codons (~27% aa identity over 640 bp) using Table 3 codons.
        let acids3 = genetic_code(3).unwrap();
        let bases = b"ACGT";
        let mut mutated = protein.as_bytes().to_vec();
        for (i, b) in mutated.iter_mut().enumerate() {
            let block_pos = i % 20;
            if block_pos >= 7 {
                *b = if *b == b'A' { b'G' } else { b'A' };
            }
        }
        let dna: Vec<u8> = mutated.iter().flat_map(|&a| {
            let p = acids3.iter().position(|&aa| aa == a).unwrap();
            [bases[p / 16], bases[p / 4 % 4], bases[p % 4]]
        }).collect();
        let call = idx.scan_ont(&dna);
        assert!(call.excludes(Lineage::Landplants), "expected divergent table-3 fungal read excluded");
        // Adding a host locus must protect the read cleanly.
        let combined = [dna.as_slice(), &to_dna(&host_prot)].concat();
        assert!(!idx.scan_ont(&combined).excludes(Lineage::Landplants));
    }

    #[test]
    fn short_guard_signal_resolves_dominant_non_host_plastid_tie() {
        let mut idx = Index { host: Lineage::Fungi, markers: Vec::new(), words: FxHashMap::default(),
            collinear: None,
            translations: vec![Translation { codons: Codons::new(genetic_code(11).unwrap()), mask: 1 }] };
        let dom = "ARNDCEQGHILKMFPSTWYV".repeat(5);
        let sub = "VYWTSPFMKLIHGQECDNRA".repeat(3);
        let plant_pt = Source::Organelle { lineage: Lineage::Landplants, plastid: true };
        let algae_pt = Source::Organelle { lineage: Lineage::Chlorophyta, plastid: true };
        idx.add_marker(plant_pt, "atpa", 1, [dom.as_str()].into_iter()).unwrap();
        idx.add_marker(algae_pt, "psba", 1, [sub.as_str()].into_iter()).unwrap();
        let guard = ShortGuard { index: idx, export_bins: false, guard_only: false };
        let seq = [to_dna(&dom), b"NNNN".to_vec(), to_dna(&sub)].concat();
        let sig = guard.signal("mitochondrion", [("u1", seq.as_slice())].into_iter());
        assert!(!sig.conflict);
        assert_eq!(sig.foreign_source.as_deref(), Some("landplants.plastid"));
        assert!(sig.independent_foreign_families);
    }

}
