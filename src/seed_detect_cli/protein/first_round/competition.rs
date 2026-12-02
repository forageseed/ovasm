//! Optional cross-lineage competition on original long reads.
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{ensure, Context, Result};
use rustc_hash::FxHashMap;
use serde::Serialize;
use serde_json::json;

use crate::panel::{genetic_code, residue_code, STOP};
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
    translations: Vec<Translation>,
    host: Lineage,
}

impl Index {
    pub(super) fn new(profiles: &Profiles, decoys: &Pack, host: Lineage, primary_code: u8) -> Result<Self> {
        ensure!(decoys.genetic_code == 11 && !decoys.families.is_empty(),
            "the bacterial competition layer needs table 11 and at least one decoy family");
        let mut codes = BTreeSet::from([1u8, 2, 4, 5, 11, primary_code]);
        codes.extend(profiles.0.values().map(|p| p.default_genetic_code));
        let code_bits: BTreeMap<_, _> = codes.iter().enumerate().map(|(i, &code)| (code, 1u32 << i)).collect();
        let mut by_table = BTreeMap::<[u8; 64], u32>::new();
        for (&code, &bit) in &code_bits {
            *by_table.entry(genetic_code(code)?).or_default() |= bit;
        }
        let translations = by_table.into_iter().map(|(table, mask)| Translation { codons: Codons::new(table), mask }).collect();
        let mut index = Self { markers: Vec::new(), words: FxHashMap::default(), translations, host };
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
        ensure!(!index.words.is_empty(), "cross-kingdom competition has no informative protein words");
        Ok(index)
    }

    fn add_marker<'a>(&mut self, source: Source, family: &str, codes: u32, reps: impl Iterator<Item = &'a str>) -> Result<()> {
        let marker = self.markers.len();
        let mut keys = BTreeSet::new();
        for sequence in reps {
            let aa = sequence.bytes().map(residue_code).collect::<Option<Vec<_>>>()
                .with_context(|| format!("nonstandard residue in competition family {family}"))?;
            for word in aa.windows(WORD) {
                let diversity = word.iter().fold(0u32, |mask, aa| mask | (1 << aa)).count_ones();
                if diversity >= 4 {
                    keys.insert(word.iter().fold(0, |w, &a| (w << 5) | u64::from(a)));
                }
            }
        }
        if !keys.is_empty() && codes != 0 {
            self.markers.push(Marker { source, family: family.into(), codes });
            for key in keys {
                self.words.entry(key).or_default().push(marker);
            }
        }
        Ok(())
    }

    pub(super) fn scan(&self, read: &[u8]) -> Decision {
        let mut loci = Vec::new();
        let mut open = FxHashMap::<usize, Locus>::default();
        for table in &self.translations {
            for reverse in [false, true] {
                for frame in 0..3.min(read.len()) {
                    let mut word = 0;
                    let mut length = 0usize;
                    let mut add = |mut locus: Locus| {
                        let span = locus.end - locus.start;
                        if locus.covered < MIN_COVERED_BP || 2 * locus.covered < span {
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
        self.decide(loci)
    }

    fn decide(&self, mut loci: Vec<Locus>) -> Decision {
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
        let strong = best.covered >= STRONG_SINGLE_BP && 3 * best.covered >= 2 * (best.end - best.start);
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
    export_bins: bool,
}

impl Output {
    pub(super) fn new(out: &Path, export_bins: bool) -> Result<Self> {
        fs::create_dir(out)?;
        if export_bins { fs::create_dir(out.join("buckets"))?; }
        Ok(Self { decisions: BufWriter::new(File::create(out.join("guard-decisions.jsonl"))?),
            bins: BTreeMap::new(), counts: BTreeMap::new(), rejections: Vec::new(), export_bins })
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
        if self.export_bins {
            if !self.bins.contains_key(&label) {
                let file = out.join("buckets").join(format!("{label}.fasta"));
                self.bins.insert(label.clone(), BufWriter::new(File::create(file)?));
            }
            let file = self.bins.get_mut(&label).expect("opened above");
            file.write_all(b">")?;
            file.write_all(&record.raw_id)?;
            file.write_all(b"\n")?;
            file.write_all(&record.bases)?;
            file.write_all(b"\n")?;
        }
        Ok(())
    }

    pub(super) fn finish(mut self, out: &Path, targets: &[&str]) -> Result<()> {
        self.decisions.flush()?;
        for file in self.bins.values_mut() { file.flush()?; }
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
                "schema": crate::read_admission::GUARD_EXCLUSION_SCHEMA,
                "scope": "cross-kingdom first-round veto with mitochondrial flank review", "records": manifest,
            }))?;
        }
        serde_json::to_writer_pretty(BufWriter::new(File::create(out.join("guard-report.json"))?), &json!({
            "counts": self.counts, "excluded_reads": self.rejections.len(), "bins_exported": self.bins.keys().collect::<Vec<_>>(),
            "protected_host_rule": "two independent host protein loci preserve the original read",
            "excluded_reads_scope": "prescan and bait expansion; mitochondrial recruitment may admit rooted flanks",
            "comparison": "locally competing exact protein words across lineage profiles and bacterial decoys",
        }))?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn index() -> Index {
        let plants = Source::Organelle { lineage: Lineage::Landplants, plastid: false };
        let fungi = Source::Organelle { lineage: Lineage::Fungi, plastid: false };
        Index { host: Lineage::Landplants, translations: Vec::new(), words: FxHashMap::default(),
            markers: [(plants, "cox1"), (plants, "cob"), (Source::Bacteria, "cox1"),
                (fungi, "cox1"), (fungi, "atp6"), (Source::Bacteria, "nuo")]
                .into_iter().map(|(source, family)| Marker { source, family: family.into(), codes: 1 }).collect() }
    }

    fn hit(marker: usize, start: usize, width: usize) -> Locus {
        Locus { marker, start, end: start + width, covered: width }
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
            translations: vec![Translation { codons: Codons::new(genetic_code(11).unwrap()), mask: 1 }],
        };
        let pattern = "ARNDCEQGHILKMFPSTWYV".repeat(6);
        let second = "VYWTSPFMKLIHGQECDNRA".repeat(6);
        let outside = "MCTRVHSQKFDILNGEYWPA".repeat(6);
        let to_dna = |protein: &str| -> Vec<u8> {
            let acids = genetic_code(11).unwrap();
            let bases = b"ACGT";
            protein.bytes().flat_map(|a| {
                let i = acids.iter().position(|&aa| aa == a).unwrap();
                [bases[i / 16], bases[i / 4 % 4], bases[i % 4]]
            }).collect()
        };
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

}
