//! Connect explicit .ovseed scans to the ordinary bait recruitment entry point.

use std::fs;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Deserialize;
use sha2::{Digest, Sha256};

use crate::bait::BaitSet;
use crate::kmer::CanonicalKmers;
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

/// Reads that share only chimeric segments fail whole-read `min_cover` filters.
/// When rescue recruitment overgrows, walk collinear overlaps outward from
/// zero-flank high-confidence marker intervals, admitting only intervals
/// independently bridged by another read.
pub(crate) fn bridge_walk_local_mitochondrion(
    bait: &Path,
    evidence: &Path,
    reads: &[PathBuf],
    out_dir: &Path,
    max_bases: u64,
) -> Result<Option<serde_json::Value>> {
    const K: usize = 21;
    const SAMPLE_MASK: u64 = 15;
    const MAX_POSTINGS: usize = 64;
    const MAX_DIAG_DIFF: i64 = 120;
    const MAX_CHAIN_GAP: usize = 250;
    const MIN_CHAIN_BP: usize = 400;
    const MIN_CHAIN_HITS: usize = 8;
    const OV_REQ_FIRST: usize = 80;
    const OV_REQ_LATER: usize = 200;
    const MERGE_GAP: usize = 150;
    const MAX_ITERS: usize = 15;
    const MAX_TRUSTED_READS: usize = 2_000;
    const MIN_OUTPUT_SEG_BP: usize = 500;

    #[derive(Clone, Copy)]
    struct Posting {
        read_idx: u32,
        pos: u32,
        fwd: bool,
    }

    #[derive(Clone, Copy)]
    struct ChainHit {
        diag: i64,
        t_pos: usize,
        q_pos: usize,
    }

    struct TrustedRead {
        id: Vec<u8>,
        seq: Vec<u8>,
        intervals: Vec<(usize, usize)>,
    }

    #[inline]
    fn sample_word(word: u64) -> bool {
        let h = (word ^ (word >> 33)).wrapping_mul(0xFF51_AFD7_ED55_8CCD);
        ((h ^ (h >> 33)) & SAMPLE_MASK) == 0
    }

    #[inline]
    fn read_token(id: &[u8]) -> Vec<u8> {
        id.split(|&b| b.is_ascii_whitespace()).next().unwrap_or(id).to_vec()
    }

    fn merge_intervals(ivs: &mut Vec<(usize, usize)>, gap: usize) {
        if ivs.is_empty() {
            return;
        }
        ivs.sort_unstable();
        let mut out: Vec<(usize, usize)> = Vec::with_capacity(ivs.len());
        for &(s, e) in ivs.iter() {
            if s >= e {
                continue;
            }
            if let Some(last) = out.last_mut() {
                if s <= last.1.saturating_add(gap) {
                    last.1 = last.1.max(e);
                    continue;
                }
            }
            out.push((s, e));
        }
        *ivs = out;
    }

    fn overlap_len(a: (usize, usize), intervals: &[(usize, usize)]) -> usize {
        intervals
            .iter()
            .map(|&(cs, ce)| ce.min(a.1).saturating_sub(cs.max(a.0)))
            .sum()
    }

    let mut seed_ranges: FxHashMap<Vec<u8>, (usize, usize)> = FxHashMap::default();
    for line in BufReader::new(fs::File::open(evidence)?).lines() {
        let record: BaitEvidence = serde_json::from_str(&line?)?;
        if !record.whole_read {
            continue;
        }
        let reliable = record.anchors.iter().filter(|a| {
            a.target == record.target
                && a.read_interval[0] < a.read_interval[1]
                && record.high_confidence_families.contains(&a.family)
        });
        if let (Some(first), Some(last)) = (
            reliable.clone().map(|a| a.read_interval[0]).min(),
            reliable.map(|a| a.read_interval[1]).max(),
        ) {
            let tok = read_token(record.seed_id.as_bytes());
            seed_ranges.entry(tok).and_modify(|r| {
                r.0 = r.0.min(first);
                r.1 = r.1.max(last);
            }).or_insert((first, last));
        }
    }
    if seed_ranges.is_empty() {
        return Ok(None);
    }

    let mut trusted: Vec<TrustedRead> = Vec::new();
    let mut id_to_idx: FxHashMap<Vec<u8>, usize> = FxHashMap::default();
    let mut reader = needletail::parse_fastx_file(bait)?;
    while let Some(record) = reader.next() {
        let record = record?;
        let tok = read_token(record.id());
        if let Some(&(first, last)) = seed_ranges.get(&tok) {
            let seq = record.seq().to_ascii_uppercase();
            let s = first.min(seq.len());
            let e = last.min(seq.len());
            if e > s && !id_to_idx.contains_key(&tok) {
                id_to_idx.insert(tok.clone(), trusted.len());
                trusted.push(TrustedRead { id: tok, seq, intervals: vec![(s, e)] });
            }
        }
    }
    if trusted.is_empty() {
        return Ok(None);
    }
    let init_hc_reads = trusted.len();
    let init_seed_bp: u64 = trusted
        .iter()
        .flat_map(|r| r.intervals.iter())
        .map(|&(s, e)| (e - s) as u64)
        .sum();

    let mut iter_history: Vec<serde_json::Value> = Vec::new();
    for iter in 0..MAX_ITERS {
        let prev_bp: u64 = trusted
            .iter()
            .flat_map(|r| r.intervals.iter())
            .map(|&(s, e)| (e - s) as u64)
            .sum();

        let mut index: FxHashMap<u64, Option<Vec<Posting>>> = FxHashMap::default();
        for (t_idx, tr) in trusted.iter().enumerate() {
            let mut kmers = CanonicalKmers::new(&tr.seq, K);
            while let Some((pos, word, fwd)) = kmers.next_oriented() {
                if !sample_word(word) {
                    continue;
                }
                match index.entry(word) {
                    std::collections::hash_map::Entry::Vacant(v) => {
                        v.insert(Some(vec![Posting {
                            read_idx: t_idx as u32,
                            pos: pos as u32,
                            fwd,
                        }]));
                    }
                    std::collections::hash_map::Entry::Occupied(mut o) => {
                        if let Some(list) = o.get_mut() {
                            if list.len() >= MAX_POSTINGS {
                                *o.get_mut() = None;
                            } else {
                                list.push(Posting {
                                    read_idx: t_idx as u32,
                                    pos: pos as u32,
                                    fwd,
                                });
                            }
                        }
                    }
                }
            }
        }

        let ov_req = if iter == 0 { OV_REQ_FIRST } else { OV_REQ_LATER };
        let mut all_target_exts: Vec<(usize, (usize, usize))> = Vec::new();
        let mut query_exts: FxHashMap<Vec<u8>, (Vec<u8>, Vec<(usize, usize)>)> = FxHashMap::default();

        let (rx, handle) = recruit::read_batches_bam_sequences(reads);
        for batch in rx {
            let batch_hits: Vec<_> = batch
                .into_par_iter()
                .filter_map(|rec| {
                    if rec.seq.len() < MIN_CHAIN_BP {
                        return None;
                    }
                    let q_tok = read_token(&rec.id);
                    let mut grouped: FxHashMap<(u32, bool), Vec<ChainHit>> = FxHashMap::default();
                    let mut kmers = CanonicalKmers::new(&rec.seq, K);
                    while let Some((q_pos, word, q_fwd)) = kmers.next_oriented() {
                        if !sample_word(word) {
                            continue;
                        }
                        let Some(Some(postings)) = index.get(&word) else {
                            continue;
                        };
                        for &p in postings {
                            let t_idx = p.read_idx as usize;
                            if trusted[t_idx].id == q_tok {
                                continue;
                            }
                            let same = q_fwd == p.fwd;
                            let diag = if same {
                                p.pos as i64 - q_pos as i64
                            } else {
                                p.pos as i64 + q_pos as i64
                            };
                            grouped.entry((p.read_idx, same)).or_default().push(ChainHit {
                                diag,
                                t_pos: p.pos as usize,
                                q_pos,
                            });
                        }
                    }

                    let mut t_exts: Vec<(usize, (usize, usize))> = Vec::new();
                    let mut q_ivs: Vec<(usize, usize)> = Vec::new();
                    let q_len = rec.seq.len();

                    for ((t_idx_u32, same), mut hits) in grouped {
                        if hits.len() < MIN_CHAIN_HITS {
                            continue;
                        }
                        let t_idx = t_idx_u32 as usize;
                        let t_len = trusted[t_idx].seq.len();
                        let t_intervals = &trusted[t_idx].intervals;
                        hits.sort_unstable_by_key(|h| (h.diag, h.t_pos));

                        let mut l = 0usize;
                        let mut r = 0usize;
                        while l < hits.len() {
                            while r < hits.len() && hits[r].diag - hits[l].diag <= MAX_DIAG_DIFF {
                                r += 1;
                            }
                            if r - l >= MIN_CHAIN_HITS {
                                let mut band = hits[l..r].to_vec();
                                band.sort_unstable_by_key(|h| (h.t_pos, h.q_pos));
                                let mut cs = 0usize;
                                while cs < band.len() {
                                    let mut ce = cs + 1;
                                    while ce < band.len() {
                                        let prev = band[ce - 1];
                                        let cur = band[ce];
                                        let dt = cur.t_pos - prev.t_pos;
                                        let q_ok = if same {
                                            cur.q_pos + 20 >= prev.q_pos
                                                && cur.q_pos <= prev.q_pos + MAX_CHAIN_GAP + MAX_DIAG_DIFF as usize
                                        } else {
                                            prev.q_pos + 20 >= cur.q_pos
                                                && prev.q_pos <= cur.q_pos + MAX_CHAIN_GAP + MAX_DIAG_DIFF as usize
                                        };
                                        if dt <= MAX_CHAIN_GAP && q_ok {
                                            ce += 1;
                                        } else {
                                            break;
                                        }
                                    }
                                    let ch_hits = ce - cs;
                                    if ch_hits >= MIN_CHAIN_HITS {
                                        let t_s = band[cs].t_pos;
                                        let t_e = (band[ce - 1].t_pos + K).min(t_len);
                                        let (q_min, q_max) = band[cs..ce].iter().fold(
                                            (usize::MAX, 0usize),
                                            |(mn, mx), h| (mn.min(h.q_pos), mx.max(h.q_pos)),
                                        );
                                        let q_s = q_min;
                                        let q_e = (q_max + K).min(q_len);
                                        let t_span = t_e.saturating_sub(t_s);
                                        let q_span = q_e.saturating_sub(q_s);
                                        let req = if iter == 0 {
                                            let max_iv = t_intervals.iter().map(|&(s, e)| e - s).max().unwrap_or(OV_REQ_FIRST);
                                            OV_REQ_FIRST.min(max_iv.max(40))
                                        } else {
                                            ov_req
                                        };
                                        if t_span >= MIN_CHAIN_BP
                                            && q_span >= MIN_CHAIN_BP
                                            && ch_hits * 80 >= t_span.max(q_span)
                                            && overlap_len((t_s, t_e), t_intervals) >= req
                                        {
                                            t_exts.push((t_idx, (t_s, t_e)));
                                            q_ivs.push((q_s, q_e));
                                        }
                                    }
                                    cs = ce;
                                }
                            }
                            if r == hits.len() {
                                break;
                            }
                            let cur_diag = hits[l].diag;
                            while l < r && hits[l].diag == cur_diag {
                                l += 1;
                            }
                        }
                    }

                    if q_ivs.is_empty() {
                        None
                    } else {
                        merge_intervals(&mut q_ivs, MERGE_GAP);
                        Some((t_exts, q_tok, rec.seq.to_ascii_uppercase(), q_ivs))
                    }
                })
                .collect();

            for (t_exts, q_tok, q_seq, q_ivs) in batch_hits {
                all_target_exts.extend(t_exts);
                match query_exts.entry(q_tok) {
                    std::collections::hash_map::Entry::Vacant(v) => {
                        v.insert((q_seq, q_ivs));
                    }
                    std::collections::hash_map::Entry::Occupied(mut o) => {
                        o.get_mut().1.extend(q_ivs);
                    }
                }
            }
        }
        handle.join().expect("reader thread panicked")?;

        for (t_idx, iv) in all_target_exts {
            trusted[t_idx].intervals.push(iv);
        }
        let mut new_queries: Vec<_> = query_exts.into_iter().collect();
        new_queries.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        for (q_tok, (q_seq, q_ivs)) in new_queries {
            if let Some(&idx) = id_to_idx.get(&q_tok) {
                trusted[idx].intervals.extend(q_ivs);
            } else if trusted.len() < MAX_TRUSTED_READS {
                id_to_idx.insert(q_tok.clone(), trusted.len());
                trusted.push(TrustedRead { id: q_tok, seq: q_seq, intervals: q_ivs });
            }
        }
        for tr in &mut trusted {
            merge_intervals(&mut tr.intervals, MERGE_GAP);
        }

        let cur_bp: u64 = trusted
            .iter()
            .flat_map(|r| r.intervals.iter())
            .map(|&(s, e)| (e - s) as u64)
            .sum();
        let gained = cur_bp.saturating_sub(prev_bp);
        iter_history.push(serde_json::json!({
            "iteration": iter + 1,
            "trusted_reads": trusted.len(),
            "trusted_bases": cur_bp,
            "gained_bases": gained,
        }));
        if cur_bp > max_bases || trusted.len() >= MAX_TRUSTED_READS {
            return Ok(None);
        }
        if gained == 0 {
            break;
        }
    }

    let mut order: Vec<usize> = (0..trusted.len()).collect();
    order.sort_unstable_by(|&a, &b| trusted[a].id.cmp(&trusted[b].id));

    let mut segments: Vec<(String, &[u8])> = Vec::new();
    let mut kept_bases = 0u64;
    for idx in order {
        let tr = &trusted[idx];
        let id_str = String::from_utf8_lossy(&tr.id);
        for (seg_idx, &(s, e)) in tr.intervals.iter().enumerate() {
            let len = e.saturating_sub(s);
            if len < MIN_OUTPUT_SEG_BP {
                continue;
            }
            segments.push((format!("{id_str}_seg{seg_idx}_{s}_{e}"), &tr.seq[s..e]));
            kept_bases += len as u64;
        }
    }
    let kept_reads = segments.len() as u64;
    if kept_reads < 2 || kept_bases == 0 {
        return Ok(None);
    }

    fs::create_dir_all(out_dir)?;
    let fastq_path = out_dir.join("mitochondrion.fastq");
    let mut writer = BufWriter::new(fs::File::create(&fastq_path)?);
    for (seg_id, seq) in segments {
        recruit::write_rec(&mut writer, &Rec {
            id: seg_id.into_bytes(),
            seq: seq.to_vec(),
            qual: None,
        })?;
    }
    writer.flush()?;

    let walk_report = serde_json::json!({
        "init_hc_reads": init_hc_reads,
        "init_seed_bp": init_seed_bp,
        "iterations": iter_history,
        "final_reads": trusted.len(),
        "kept_segments": kept_reads,
        "kept_bases": kept_bases,
    });
    fs::write(out_dir.join("bridge-walk.json"), serde_json::to_vec_pretty(&walk_report)?)?;

    let recruit_report = serde_json::json!({
        "tool": "ovasm find recruit",
        "version": env!("CARGO_PKG_VERSION"),
        "k": K,
        "extend_gate": false,
        "bootstrap": false,
        "iterations_run": iter_history.len(),
        "core_depth": [null],
        "extension_deep_depth": [null],
        "numt_output": null,
        "depth_gate": null,
        "warnings": [],
        "targets": [{
            "name": "mitochondrion",
            "seed_length": init_seed_bp,
            "seed_files": [evidence.to_string_lossy()],
            "from_reads": false,
        }],
        "outputs": [{
            "name": "mitochondrion",
            "recruited_reads": kept_reads,
            "recruited_bases": kept_bases,
            "kept_reads": kept_reads,
            "kept_bases": kept_bases,
            "seed_length": init_seed_bp,
            "estimated_depth": kept_bases as f64 / (init_seed_bp.max(1) as f64),
            "read_depth": null,
            "status": "converged",
            "output": fastq_path.to_string_lossy(),
        }],
    });
    fs::write(out_dir.join("recruit.json"), serde_json::to_vec_pretty(&recruit_report)?)?;
    Ok(Some(recruit_report))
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

    fn synth_seq(len: usize, mut seed: u64) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        (0..len)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                BASES[((seed >> 62) & 3) as usize]
            })
            .collect()
    }

    fn temp_test_dir(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("ovasm-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn bridge_walk_clips_chimeric_nuclear_tails() {
        let dir = temp_test_dir("bridge-walk-chimera");
        let mt = synth_seq(3_600, 0x1234_5678_9abc_def0);
        let tail1 = synth_seq(4_500, 0xaaaa_1111_2222_3333);
        let tail2 = synth_seq(4_500, 0xbbbb_4444_5555_6666);

        let r1 = [mt[0..1_000].to_vec(), tail1.clone()].concat();
        let r2 = [mt[300..2_200].to_vec(), synth_seq(3_500, 0xcccc_7777)].concat();
        let r2b = [mt[750..2_000].to_vec(), synth_seq(3_500, 0xffff_1234)].concat();
        let r3 = [mt[1_600..3_200].to_vec(), tail2.clone()].concat();
        let r_nuc = [synth_seq(1_500, 0xdddd_8888), tail1, synth_seq(1_500, 0xeeee_9999)].concat();

        let bait_fa = dir.join("bait.fasta");
        fs::write(&bait_fa, format!(">r1\n{}\n", String::from_utf8_lossy(&r1))).unwrap();

        let ev_path = dir.join("bait-sources.jsonl");
        let row = serde_json::json!({
            "seed_id": "r1",
            "target": "mitochondrion",
            "whole_read": true,
            "distributed_support": false,
            "high_confidence_families": ["cox1"],
            "read_header_sha256": "",
            "read_sequence_sha256": "",
            "anchors": [{"target": "mitochondrion", "family": "cox1", "read_interval": [100, 500]}]
        });
        fs::write(&ev_path, format!("{row}\n")).unwrap();

        let reads_fa = dir.join("reads.fasta");
        fs::write(
            &reads_fa,
            format!(
                ">r1\n{}\n>r2\n{}\n>r2b\n{}\n>r3\n{}\n>r_nuc\n{}\n",
                String::from_utf8_lossy(&r1),
                String::from_utf8_lossy(&r2),
                String::from_utf8_lossy(&r2b),
                String::from_utf8_lossy(&r3),
                String::from_utf8_lossy(&r_nuc),
            ),
        )
        .unwrap();

        let out_dir = dir.join("local-loci");
        let report = bridge_walk_local_mitochondrion(&bait_fa, &ev_path, &[reads_fa], &out_dir, 1_000_000)
            .unwrap()
            .expect("bridge walk should recover chimeric mitochondrial intervals");

        assert_eq!(report["outputs"][0]["kept_reads"], 4);
        let kept_bases = report["outputs"][0]["kept_bases"].as_u64().unwrap();
        assert!((4_500..=5_000).contains(&kept_bases), "unexpected kept_bases {kept_bases}");

        let fq = fs::read_to_string(out_dir.join("mitochondrion.fastq")).unwrap();
        assert!(!fq.contains("r_nuc"));
        assert!(fq.contains("r1_seg0"));
        assert!(fq.contains("r2_seg0"));
        assert!(fq.contains("r2b_seg0"));
        assert!(fq.contains("r3_seg0"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn bridge_walk_respects_max_bases_growth_guard() {
        let dir = temp_test_dir("bridge-walk-guard");
        let mt = synth_seq(2_400, 0x9999_8888_7777_6666);
        let r1 = [mt[0..1_200].to_vec(), synth_seq(2_000, 0x1111)].concat();
        let r2 = [mt[600..2_000].to_vec(), synth_seq(2_000, 0x2222)].concat();

        let bait_fa = dir.join("bait.fasta");
        fs::write(&bait_fa, format!(">r1\n{}\n", String::from_utf8_lossy(&r1))).unwrap();

        let ev_path = dir.join("bait-sources.jsonl");
        let row = serde_json::json!({
            "seed_id": "r1",
            "target": "mitochondrion",
            "whole_read": true,
            "distributed_support": false,
            "high_confidence_families": ["cox1"],
            "read_header_sha256": "",
            "read_sequence_sha256": "",
            "anchors": [{"target": "mitochondrion", "family": "cox1", "read_interval": [100, 400]}]
        });
        fs::write(&ev_path, format!("{row}\n")).unwrap();

        let reads_fa = dir.join("reads.fasta");
        fs::write(
            &reads_fa,
            format!(">r1\n{}\n>r2\n{}\n", String::from_utf8_lossy(&r1), String::from_utf8_lossy(&r2)),
        )
        .unwrap();

        let out_dir = dir.join("local-loci");
        let aborted = bridge_walk_local_mitochondrion(&bait_fa, &ev_path, &[reads_fa], &out_dir, 1_500)
            .unwrap();
        assert!(aborted.is_none());
        assert!(!out_dir.exists());
        let _ = fs::remove_dir_all(&dir);
    }
}
