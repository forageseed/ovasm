//! Connect explicit .ovseed scans to the ordinary bait recruitment entry point.

use std::fs;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Deserialize;
use sha2::{Digest, Sha256};

use crate::bait::BaitSet;
use crate::read_admission::Exclusions;
use crate::recruit::{self, Call, ClassifyParams, InitialSeedReads, Rec, TargetCounts};
use crate::seedfree::DepthGate;

use crate::seed_detect::Profile;
use crate::seed_detect_cli::first_round::{self, ProteinOptions};
use crate::Preset;

pub(crate) struct InitialBait {
    pub target: String,
    pub path: PathBuf,
    pub sparse_minimum: bool,
    pub shallow_evidence: Option<PathBuf>,
}

impl InitialBait {
    pub(crate) fn add_solid_kmers(
        &self, bait: &mut crate::bait::BaitSet, target: usize, usual_minimum: u32,
    ) -> Result<(u32, usize)> {
        if !self.sparse_minimum || usual_minimum != 3 {
            return Ok((usual_minimum, bait.add_seed_reads(target, &self.path, usual_minimum)?));
        }
        let mut reader = needletail::parse_fastx_file(&self.path)
            .with_context(|| format!("reading sparse .ovseed bait {}", self.path.display()))?;
        let mut reads = Vec::new();
        while let Some(record) = reader.next() {
            reads.push(record?.seq().into_owned());
        }
        let words = crate::bait::solid_kmers_for_initial_bait(
            bait.k, reads.iter().map(Vec::as_slice), 2,
        );
        bait.add_kmers(target, &words);
        bait.targets[target].seed_files.push(format!("{} (two-record .ovseed bait)", self.path.display()));
        Ok((2, words.len()))
    }
}

pub(crate) fn prepare(
    pack: &Path,
    reads: &[PathBuf],
    targets: &[&str],
    out: &Path,
    preset: Preset,
    lineage: crate::seeddb::Lineage,
    options: ProteinOptions,
) -> Result<Vec<InitialBait>> {
    let profile = match preset {
        Preset::Hifi => Profile::Hifi,
        Preset::Ont => Profile::Ont,
        Preset::Sr => Profile::Short,
    };
    let k = preset.defaults().0;
    let baits = if options.ovseed_paired {
        if !matches!(profile, Profile::Short) {
            bail!(".ovseed paired preparation is for short reads");
        }
        let [left, right] = reads else { bail!(".ovseed paired preparation requires two mate files") };
        first_round::prepare_paired_protein(pack, [left, right], targets, out, k, lineage, options)?
    } else {
        first_round::prepare_protein(pack, reads, targets, out, k, profile, lineage, options)?
    };
    let receipt = out.join("report.json");
    let report: serde_json::Value = serde_json::from_slice(&fs::read(&receipt)?)
        .with_context(|| format!("reading .ovseed preparation report {}", receipt.display()))?;
    baits
        .into_iter()
        .map(|(target, path)| {
            let support = &report["targets"][&target]["solid_min_support"];
            let sparse_minimum = match support.as_u64() {
                Some(2) if matches!(profile, Profile::Hifi) && target == "mitochondrion" => true,
                Some(3) | None => false,
                Some(other) => bail!("unexpected .ovseed record support {other} for {target}"),
            };
            let shallow_evidence = (matches!(profile, Profile::Hifi)
                && matches!(lineage, crate::seeddb::Lineage::Landplants)
                && target == "mitochondrion"
                && report["requires_corroborated_core"].as_bool() == Some(true)
                && report["stopped_early"].as_bool() == Some(false))
                .then(|| out.join("bait-sources.jsonl"));
            Ok(InitialBait { target, path, sparse_minimum, shallow_evidence })
        })
        .collect()
}


pub(crate) fn fingerprint(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

#[derive(Deserialize)]
struct BaitLocus {
    target: String,
    family: String,
    read_interval: [usize; 2],
}

#[derive(Deserialize)]
struct BaitEvidence {
    #[serde(default)]
    seed_id: String,
    target: String,
    whole_read: bool,
    distributed_support: bool,
    high_confidence_families: FxHashSet<String>,
    read_header_sha256: String,
    read_sequence_sha256: String,
    anchors: Vec<BaitLocus>,
}

/// A second emergency seed can retain the reliable marker interval and local
/// flanks without copying the rest of a read's potentially nuclear sequence.
pub(crate) fn write_locus_bait(bait: &Path, evidence: &Path, out: &Path) -> Result<bool> {
    const FLANK: usize = 1_500;
    let mut ranges = FxHashMap::default();
    for line in BufReader::new(fs::File::open(evidence)?).lines() {
        let record: BaitEvidence = serde_json::from_str(&line?)?;
        if !record.whole_read {
            continue;
        }
        let reliable = record.anchors.iter().filter(|a| a.target == record.target
            && a.read_interval[0] < a.read_interval[1]
            && record.high_confidence_families.contains(&a.family));
        if let (Some(first), Some(last)) = (reliable.clone().map(|a| a.read_interval[0]).min(),
            reliable.map(|a| a.read_interval[1]).max())
        {
            ranges.insert(record.seed_id.into_bytes(), (first.saturating_sub(FLANK), last.saturating_add(FLANK)));
        }
    }
    if ranges.is_empty() {
        return Ok(false);
    }
    let mut reader = needletail::parse_fastx_file(bait)?;
    let mut writer = BufWriter::new(fs::File::create(out)?);
    let mut written = false;
    while let Some(record) = reader.next() {
        let record = record?;
        let seq = record.seq();
        if let Some(&(start, end)) = ranges.get(record.id()) {
            if let Some(clipped) = seq.get(start..end.min(seq.len())).filter(|s| !s.is_empty()) {
                writeln!(writer, ">{}", String::from_utf8_lossy(record.id()))?;
                writer.write_all(clipped)?;
                writer.write_all(b"\n")?;
                written = true;
            }
        }
    }
    writer.flush()?;
    Ok(written)
}

impl BaitEvidence {
    fn spans_independent_loci(&self, blocks: &[(usize, usize)]) -> bool {
        let supported = self.anchors.iter().filter(|anchor| {
            let [start, end] = anchor.read_interval;
            let middle = start + end.saturating_sub(start) / 2;
            start < end && anchor.target == self.target
                && self.high_confidence_families.contains(&anchor.family)
                && blocks.iter().any(|&(a, b)| a <= middle && middle < b)
        });
        supported.clone().any(|left| supported.clone().any(|right| {
            left.family != right.family && left.read_interval[1] <= right.read_interval[0]
        }))
    }
}

const SHALLOW_MIN_BAIT_COVER: f64 = 0.60;

struct Partial {
    record: Rec,
    score: recruit::ReadScore,
    header_hash: String,
    sequence_hash: String,
}

pub(crate) struct ShallowPartials {
    target: usize,
    pool: PathBuf,
    records: Vec<Partial>,
}

impl ShallowPartials {
    pub(crate) fn append(
        &self, target: usize, writer: &mut impl Write, eligible: impl Fn(&Rec) -> bool,
        available: u64,
    ) -> Result<TargetCounts> {
        let mut counts = TargetCounts::default();
        if target != self.target {
            return Ok(counts);
        }
        let mut retained = Vec::new();
        for partial in &self.records {
            let record = &partial.record;
            let bases = record.seq.len() as u64;
            if eligible(record) && bases <= available.saturating_sub(counts.bases) {
                recruit::write_rec(writer, record)?;
                counts.reads += 1;
                counts.bases += bases;
                retained.push(partial);
            }
        }
        if !retained.is_empty() {
            self.remove_from_pool(&retained)?;
        }
        eprintln!("[ovasm] .ovseed shallow mitochondrial bait: admitted {} of {} partial reads ({} bp) after the last recruitment pass",
            counts.reads, self.records.len(), counts.bases);
        Ok(counts)
    }

    // The assembler must not see these originals again through the tip-rescue pool.
    fn remove_from_pool(&self, retained: &[&Partial]) -> Result<()> {
        let ids: FxHashSet<_> = retained.iter().map(|part| part.record.id.as_slice()).collect();
        let remaining = self.pool.with_file_name(".numt-without-ovseed-partials.fastq");
        let mut writer = BufWriter::new(fs::File::create(&remaining)?);
        let mut result = Ok(());
        recruit::for_each_rec(&self.pool, |record| {
            if result.is_ok() && !ids.contains(record.id.as_slice()) {
                result = recruit::write_rec(&mut writer, &record);
            }
        })?;
        result?;
        writer.flush()?;
        drop(writer);
        let path = self.pool.with_file_name("ovseed-shallow-mitochondrion.jsonl");
        let mut report = BufWriter::new(fs::File::create(path)?);
        for partial in retained {
            serde_json::to_writer(&mut report, &serde_json::json!({
                "read_id": String::from_utf8_lossy(&partial.record.id),
                "read_header_sha256": partial.header_hash,
                "read_sequence_sha256": partial.sequence_hash,
                "bases": partial.record.seq.len(), "bait_cover": partial.score.cover_frac,
                "hit_fraction": partial.score.hit_frac, "longest_block": partial.score.longest_block,
                "nuclear_origin_certified": false,
            }))?;
            writeln!(report)?;
        }
        report.flush()?;
        fs::rename(remaining, &self.pool)?;
        Ok(())
    }
}

/// In shallow plant HiFi, an exact .ovseed source record can retain independent
/// mitochondrial loci while its sample's solid words cover only part of it.
/// Evaluate these partials after bait extension has finished.
pub(crate) fn retain_shallow_partials(
    initial: &[InitialSeedReads], pool: &Path, bait: &BaitSet, params: &ClassifyParams,
    depth: Option<&DepthGate>, exclusions: Option<&Exclusions>, manual_admission: bool,
) -> Result<Option<ShallowPartials>> {
    let Some(source) = initial.iter().find_map(|r| r.shallow_evidence.as_deref()) else {
        return Ok(None);
    };
    let shallow = depth.is_some_and(|depth| {
        let report = &depth.report;
        let estimate = match report.nuclear_source {
            "given" | "genome size" => report.nuclear_peak_depth,
            _ => report.kmer_peak_depth,
        };
        report.sampled_kmers > 0 && (1..=2).contains(&estimate)
    });
    if !shallow || manual_admission {
        return Ok(None);
    }
    let Some(target) = bait.targets.iter().position(|t| t.name == "mitochondrion") else {
        return Ok(None);
    };

    let mut evidence = FxHashMap::default();
    for line in BufReader::new(fs::File::open(source)?).lines() {
        let row: BaitEvidence = serde_json::from_str(&line?)?;
        if row.target == "mitochondrion" && row.whole_read && row.distributed_support
            && row.high_confidence_families.len() >= 2
        {
            evidence.insert(row.read_header_sha256.clone(), row);
        }
    }
    if evidence.is_empty() {
        return Ok(None);
    }

    let mut matches = Vec::new();
    let mut seen = FxHashSet::default();
    let mut duplicate = FxHashSet::default();
    recruit::for_each_rec(pool, |record| {
        let key = fingerprint(&record.id);
        let Some(proof) = evidence.get(&key) else { return };
        if !seen.insert(key.clone()) {
            duplicate.insert(key);
            return;
        }
        if proof.read_sequence_sha256 != fingerprint(&record.seq)
            || exclusions.is_some_and(|plan| plan.mask(&record.id) & (1 << target) != 0)
        {
            return;
        }
        let ((call, score), blocks) = recruit::classify_with_blocks(&record.seq, bait, params);
        if call == Call::NumtCandidate(target)
            && score.cover_frac >= SHALLOW_MIN_BAIT_COVER && score.cover_frac < params.min_cover
            && score.hit_frac >= params.min_hit_frac
            && blocks.iter().enumerate().all(|(i, intervals)| {
                i == target || intervals.iter().all(|&(a, b)| b - a < params.numt_min_block)
            })
            && proof.spans_independent_loci(&blocks[target])
            && (params.min_distinct == 0.0 || recruit::distinct_share(&record.seq, bait.k) >= params.min_distinct)
        {
            matches.push(Partial {
                record, score, header_hash: key, sequence_hash: proof.read_sequence_sha256.clone(),
            });
        }
    })?;
    matches.retain(|partial| !duplicate.contains(&partial.header_hash));
    Ok((!matches.is_empty()).then(|| ShallowPartials {
        target, pool: pool.to_path_buf(), records: matches,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shallow_protein_partial_requires_two_bait_supported_families() {
        let anchor = |target: &str, family: &str, read_interval: [usize; 2]| BaitLocus {
            target: target.into(), family: family.into(), read_interval,
        };
        let mut proof = BaitEvidence {
            seed_id: String::new(),
            target: "mitochondrion".into(),
            whole_read: true,
            distributed_support: true,
            high_confidence_families: ["cox1".to_owned(), "nad1".to_owned()].into_iter().collect(),
            read_header_sha256: String::new(),
            read_sequence_sha256: String::new(),
            anchors: vec![
                anchor("mitochondrion", "cox1", [100, 450]),
                anchor("mitochondrion", "nad1", [300, 850]),
                anchor("plastid", "nad1", [900, 1400]),
            ],
        };
        assert!(!proof.spans_independent_loci(&[(0, 1500)]));
        proof.anchors.push(anchor("mitochondrion", "nad1", [900, 1400]));
        assert!(!proof.spans_independent_loci(&[(0, 750)]));
        assert!(proof.spans_independent_loci(&[(0, 750), (1000, 1500)]));
    }
}
