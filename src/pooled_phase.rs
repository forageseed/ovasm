//! Consensus-backbone read-backed haplotype phasing for pooled or heteroplasmic long-read assemblies.
use std::collections::VecDeque;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use serde_json::{json, Value};

use crate::evidence::revcomp;
use crate::kmer::CanonicalKmers;
use crate::recruit::read_batches;

#[derive(Clone)]
struct MoleculeRecord {
    header: String,
    name: String,
    circular: bool,
    seq: Vec<u8>,
}

#[derive(Clone, Copy)]
struct Anchor {
    read_pos: usize,
    mol_pos: usize,
}

#[derive(Clone)]
struct AlignedRead {
    forward: bool,
    seq: Vec<u8>,
    anchors: Vec<Anchor>,
}

#[derive(Clone)]
struct HetSite {
    pos: usize,
    alleles: [u8; 2], // [major_base, minor_base] encoded ACGT -> 0..3
    counts: [u32; 2],
    fwd_counts: [u32; 2],
    rev_counts: [u32; 2],
}

#[derive(Clone, Copy)]
struct PhaseConfig {
    r10: bool,
    k: usize,
    max_drift: f64,
    slack_bp: usize,
    max_hp_run: usize,
    max_flank_mm: usize,
}

impl PhaseConfig {
    fn for_mode(r10: bool) -> Self {
        if r10 {
            Self { r10: true, k: 15, max_drift: 0.14, slack_bp: 250, max_hp_run: 6, max_flank_mm: 1 }
        } else {
            Self { r10: false, k: 19, max_drift: 0.06, slack_bp: 400, max_hp_run: 10, max_flank_mm: 0 }
        }
    }
}

#[inline]
fn encode_base(b: u8) -> Option<u8> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[inline]
fn decode_base(code: u8) -> u8 {
    b"ACGT"[code as usize]
}

fn read_fasta(path: &Path) -> Result<Vec<MoleculeRecord>> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut records = Vec::new();
    let mut header: Option<String> = None;
    let mut seq = Vec::new();
    let flush = |hdr: Option<String>, s: &mut Vec<u8>, out: &mut Vec<MoleculeRecord>| {
        if let Some(h) = hdr {
            let name = h.split_whitespace().next().unwrap_or("molecule").to_string();
            let circular = h.split_whitespace().any(|t| t == "circular=true");
            out.push(MoleculeRecord { header: h, name, circular, seq: std::mem::take(s) });
        }
    };
    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(h) = trimmed.strip_prefix('>') {
            flush(header.take(), &mut seq, &mut records);
            header = Some(h.to_string());
        } else {
            seq.extend_from_slice(trimmed.as_bytes());
        }
    }
    flush(header, &mut seq, &mut records);
    Ok(records)
}

fn write_fasta_records<'a>(
    path: &Path,
    records: impl Iterator<Item = (&'a str, &'a [u8])>,
) -> Result<()> {
    let pending = path.with_extension("fasta.phased.tmp");
    {
        let mut w = BufWriter::new(File::create(&pending)?);
        for (hdr, seq) in records {
            writeln!(w, ">{hdr}")?;
            for chunk in seq.chunks(80) {
                w.write_all(chunk)?;
                w.write_all(b"\n")?;
            }
        }
        w.flush()?;
    }
    fs::rename(pending, path)?;
    Ok(())
}

fn build_single_molecule_index(mol: &MoleculeRecord, k: usize) -> FxHashMap<u64, (usize, bool)> {
    const DUP: usize = usize::MAX;
    let mut index: FxHashMap<u64, (usize, bool)> = FxHashMap::default();
    if mol.seq.len() < k {
        return index;
    }
    let mut kmers = CanonicalKmers::new(&mol.seq, k);
    while let Some((pos, word, strand)) = kmers.next_oriented() {
        index.entry(word)
            .and_modify(|e| e.0 = DUP)
            .or_insert((pos, strand));
    }
    index.retain(|_, v| v.0 != DUP);
    index
}

fn chain_anchors(mut raw: Vec<Anchor>, cfg: PhaseConfig) -> Option<Vec<Anchor>> {
    if raw.len() < 8 {
        return None;
    }
    raw.sort_unstable_by_key(|a| (a.read_pos, a.mol_pos));
    raw.dedup_by_key(|a| (a.read_pos, a.mol_pos));
    let n = raw.len();
    let mut best_len = vec![1usize; n];
    let mut prev = vec![usize::MAX; n];
    let mut global_best = 0usize;
    for i in 0..n {
        let cur = raw[i];
        let limit = i.saturating_sub(48);
        for j in (limit..i).rev() {
            let p = raw[j];
            if cur.read_pos <= p.read_pos || cur.mol_pos <= p.mol_pos {
                continue;
            }
            let dr = cur.read_pos - p.read_pos;
            let dm = cur.mol_pos - p.mol_pos;
            if dr > 4_000 || dm > 4_000 {
                continue;
            }
            let tol = cfg.slack_bp + ((dr.max(dm) as f64) * cfg.max_drift) as usize;
            if dr.abs_diff(dm) > tol {
                continue;
            }
            if best_len[j] + 1 > best_len[i] {
                best_len[i] = best_len[j] + 1;
                prev[i] = j;
            }
        }
        if best_len[i] > best_len[global_best] {
            global_best = i;
        }
    }
    if best_len[global_best] < 8 {
        return None;
    }
    let mut chain = Vec::with_capacity(best_len[global_best]);
    let mut idx = global_best;
    while idx != usize::MAX {
        chain.push(raw[idx]);
        idx = prev[idx];
    }
    chain.reverse();
    let mol_span = chain.last()?.mol_pos - chain.first()?.mol_pos + cfg.k;
    if mol_span < 500 {
        return None;
    }
    Some(chain)
}

fn anchor_read_to_mol(
    raw_seq: &[u8],
    mol: &MoleculeRecord,
    index: &FxHashMap<u64, (usize, bool)>,
    cfg: PhaseConfig,
) -> Option<AlignedRead> {
    if raw_seq.len() < 500 || index.is_empty() {
        return None;
    }
    let mut by_strand: [Vec<Anchor>; 2] = [Vec::new(), Vec::new()];
    let mut kmers = CanonicalKmers::new(raw_seq, cfg.k);
    while let Some((rpos, word, rstrand)) = kmers.next_oriented() {
        let Some(&(mpos, mstrand)) = index.get(&word) else { continue; };
        let same = rstrand == mstrand;
        let read_pos = if same { rpos } else { raw_seq.len() - rpos - cfg.k };
        by_strand[usize::from(!same)].push(Anchor { read_pos, mol_pos: mpos });
    }
    let forward = by_strand[0].len() >= by_strand[1].len();
    let mut hits = std::mem::take(&mut by_strand[usize::from(!forward)]);
    if hits.len() < 8 {
        return None;
    }
    let seq = if forward { raw_seq.to_vec() } else { revcomp(raw_seq) };
    let mol_len = mol.seq.len();
    if mol.circular && mol_len > 0 {
        let wrap = seq.len().min(mol_len);
        let extra: Vec<_> = hits.iter()
            .filter(|a| a.mol_pos < wrap)
            .map(|a| Anchor { read_pos: a.read_pos, mol_pos: a.mol_pos + mol_len })
            .collect();
        hits.extend(extra);
    }
    let anchors = chain_anchors(hits, cfg)?;
    Some(AlignedRead { forward, seq, anchors })
}

fn alignment_identity(aligned: &AlignedRead, mol: &MoleculeRecord, k: usize) -> (usize, usize, usize) {
    let mol_len = mol.seq.len();
    if mol_len == 0 {
        return (0, 0, 0);
    }
    let span = match (aligned.anchors.first(), aligned.anchors.last()) {
        (Some(first), Some(last)) => (last.mol_pos + k).saturating_sub(first.mol_pos),
        _ => 0,
    };
    let mut last_m = 0usize;
    let mut mm = 0usize;
    let mut cmp = 0usize;
    for win in aligned.anchors.windows(2) {
        let (a, b) = (win[0], win[1]);
        let start_m = a.mol_pos.max(last_m);
        let shift = start_m - a.mol_pos;
        let start_r = a.read_pos + shift;
        let end_m = b.mol_pos + k;
        let end_r = b.read_pos + k;
        if start_m >= end_m || start_r >= end_r || end_r > aligned.seq.len() {
            continue;
        }
        let dr = end_r - start_r;
        let dm = end_m - start_m;
        if dr == dm && dr <= 450 {
            for off in 0..dr {
                cmp += 1;
                if !aligned.seq[start_r + off].eq_ignore_ascii_case(&mol.seq[(start_m + off) % mol_len]) {
                    mm += 1;
                }
            }
            last_m = end_m;
        }
    }
    (mm, cmp, span)
}

fn build_mol_kmer_sets(mols: &[MoleculeRecord], k: usize) -> Vec<FxHashSet<u64>> {
    if mols.len() <= 1 {
        return Vec::new();
    }
    mols.iter()
        .map(|mol| {
            let mut set = FxHashSet::default();
            if mol.seq.len() >= k {
                let mut kmers = CanonicalKmers::new(&mol.seq, k);
                while let Some((_, word, _)) = kmers.next_oriented() {
                    set.insert(word);
                }
            }
            set
        })
        .collect()
}

fn select_read_alignments(
    raw_seq: &[u8],
    mols: &[MoleculeRecord],
    indices: &[FxHashMap<u64, (usize, bool)>],
    mol_kmer_sets: &[FxHashSet<u64>],
    cfg: PhaseConfig,
) -> Vec<(usize, AlignedRead)> {
    let mut allowed = vec![true; mols.len()];
    if mols.len() > 1 && mol_kmer_sets.len() == mols.len() && raw_seq.len() >= cfg.k {
        let mut hits = vec![0usize; mols.len()];
        let mut kmers = CanonicalKmers::new(raw_seq, cfg.k);
        while let Some((_, word, _)) = kmers.next_oriented() {
            for (j, set) in mol_kmer_sets.iter().enumerate() {
                if set.contains(&word) {
                    hits[j] += 1;
                }
            }
        }
        let max_hits = hits.iter().copied().max().unwrap_or(0);
        if max_hits > 0 {
            for (j, &h) in hits.iter().enumerate() {
                if h * 100 < max_hits * 75 {
                    allowed[j] = false;
                }
            }
        }
    }
    let max_mm_permille = if cfg.r10 { 45 } else { 25 };
    let min_cmp_tenths = if cfg.r10 { 4 } else { 6 };
    let mut candidates: Vec<(usize, AlignedRead, usize, usize)> = Vec::new();
    for (mol_idx, (mol, idx)) in mols.iter().zip(indices).enumerate() {
        if !allowed[mol_idx] {
            continue;
        }
        let Some(aligned) = anchor_read_to_mol(raw_seq, mol, idx, cfg) else {
            continue;
        };
        let (mm, cmp, span) = alignment_identity(&aligned, mol, cfg.k);
        if cmp < 200 || mm * 1000 > cmp * max_mm_permille || cmp * 10 < span * min_cmp_tenths {
            continue;
        }
        candidates.push((mol_idx, aligned, mm, cmp));
    }
    if candidates.len() <= 1 {
        return candidates.into_iter().map(|(i, a, _, _)| (i, a)).collect();
    }
    let best_rate = candidates
        .iter()
        .map(|(_, _, mm, cmp)| *mm as f64 / *cmp as f64)
        .fold(f64::INFINITY, f64::min);
    let best_matches = candidates
        .iter()
        .map(|(_, _, mm, cmp)| cmp.saturating_sub(*mm))
        .max()
        .unwrap_or(0);
    candidates
        .into_iter()
        .filter(|(_, _, mm, cmp)| {
            let rate = *mm as f64 / *cmp as f64;
            let matches = cmp.saturating_sub(*mm);
            rate <= best_rate + 0.012 && matches * 3 >= best_matches
        })
        .map(|(i, a, _, _)| (i, a))
        .collect()
}

/// Small banded global alignment across a short indel interval (returns read->ref pairs for matched bases).
fn align_gap_bases(read_sub: &[u8], ref_sub: &[u8]) -> Option<Vec<(usize, usize)>> {
    let n = read_sub.len();
    let m = ref_sub.len();
    if n == 0 || m == 0 || n > 200 || m > 200 || n.abs_diff(m) > 12 {
        return None;
    }
    let w = m + 1;
    let mut dp = vec![i32::MIN / 4; (n + 1) * w];
    dp[0] = 0;
    for i in 1..=n { dp[i * w] = -(i as i32) * 4; }
    for j in 1..=m { dp[j] = -(j as i32) * 4; }
    for i in 1..=n {
        let ri = read_sub[i - 1].to_ascii_uppercase();
        for j in 1..=m {
            let sub = if ri == ref_sub[j - 1].to_ascii_uppercase() { 2 } else { -3 };
            let diag = dp[(i - 1) * w + (j - 1)] + sub;
            let up = dp[(i - 1) * w + j] - 4;
            let left = dp[i * w + (j - 1)] - 4;
            dp[i * w + j] = diag.max(up).max(left);
        }
    }
    if dp[n * w + m] < (n.min(m) as i32) / 2 {
        return None;
    }
    let mut pairs = Vec::new();
    let (mut i, mut j) = (n, m);
    while i > 0 || j > 0 {
        let cur = dp[i * w + j];
        if i > 0 && j > 0 {
            let sub = if read_sub[i - 1].eq_ignore_ascii_case(&ref_sub[j - 1]) { 2 } else { -3 };
            if cur == dp[(i - 1) * w + (j - 1)] + sub {
                pairs.push((i - 1, j - 1));
                i -= 1;
                j -= 1;
                continue;
            }
        }
        if i > 0 && cur == dp[(i - 1) * w + j] - 4 {
            i -= 1;
        } else {
            j -= 1;
        }
    }
    pairs.reverse();
    Some(pairs)
}

fn tally_read_pileup(
    aligned: &AlignedRead,
    mol_seq: &[u8],
    pileup: &mut [[[u32; 4]; 2]],
    k: usize,
) {
    let mol_len = mol_seq.len();
    let strand = usize::from(!aligned.forward);
    let mut last_m = 0usize;
    for win in aligned.anchors.windows(2) {
        let (a, b) = (win[0], win[1]);
        let start_m = a.mol_pos.max(last_m);
        let shift = start_m - a.mol_pos;
        let start_r = a.read_pos + shift;
        let end_m = b.mol_pos + k;
        let end_r = b.read_pos + k;
        if start_m >= end_m || start_r >= end_r || end_r > aligned.seq.len() {
            continue;
        }
        let dr = end_r - start_r;
        let dm = end_m - start_m;
        if dr == dm && dr <= 450 {
            let mut mm = 0usize;
            for off in 0..dr {
                if !aligned.seq[start_r + off].eq_ignore_ascii_case(&mol_seq[(start_m + off) % mol_len]) {
                    mm += 1;
                }
            }
            if mm <= 2 || mm * 8 <= dr {
                for off in 0..dr {
                    if let Some(code) = encode_base(aligned.seq[start_r + off]) {
                        pileup[(start_m + off) % mol_len][strand][code as usize] += 1;
                    }
                }
                last_m = end_m;
            }
        } else if dr.abs_diff(dm) <= 12 && dm <= 200 && dr <= 200 {
            let ref_slice: Vec<u8> = (start_m..end_m).map(|p| mol_seq[p % mol_len]).collect();
            if let Some(pairs) = align_gap_bases(&aligned.seq[start_r..end_r], &ref_slice) {
                for (ri, rj) in pairs {
                    if let Some(code) = encode_base(aligned.seq[start_r + ri]) {
                        pileup[(start_m + rj) % mol_len][strand][code as usize] += 1;
                    }
                }
                last_m = end_m;
            }
        }
    }
}

fn near_homopolymer(seq: &[u8], pos: usize, circular: bool, max_hp_run: usize) -> bool {
    let n = seq.len();
    if n == 0 || max_hp_run <= 1 {
        return false;
    }
    let at = |offset: isize| -> Option<u8> {
        let p = pos as isize + offset;
        if circular {
            let idx = p.rem_euclid(n as isize) as usize;
            Some(seq[idx].to_ascii_uppercase())
        } else if p >= 0 && (p as usize) < n {
            Some(seq[p as usize].to_ascii_uppercase())
        } else {
            None
        }
    };
    // Reject if the site lies inside or immediately adjacent to a homopolymer run >= max_hp_run.
    for center in [-1isize, 0, 1] {
        let Some(base) = at(center) else { continue; };
        let mut run = 1usize;
        for step in 1..max_hp_run as isize {
            if at(center - step) == Some(base) { run += 1; } else { break; }
        }
        for step in 1..max_hp_run as isize {
            if at(center + step) == Some(base) { run += 1; } else { break; }
        }
        if run >= max_hp_run {
            return true;
        }
    }
    false
}

fn call_het_sites(mol: &MoleculeRecord, pileup: &[[[u32; 4]; 2]], cfg: PhaseConfig) -> Vec<HetSite> {
    let mut covs: Vec<u32> = pileup.iter()
        .map(|s| s[0].iter().sum::<u32>() + s[1].iter().sum::<u32>())
        .filter(|&c| c > 0)
        .collect();
    if covs.is_empty() {
        return Vec::new();
    }
    covs.sort_unstable();
    let med_cov = covs[covs.len() / 2];
    let max_cov = ((med_cov as f64) * 1.85).round().max(45.0) as u32;
    let mut sites = Vec::new();
    for (pos, counts_pair) in pileup.iter().enumerate() {
        let fwd = counts_pair[0];
        let rev = counts_pair[1];
        let f_tot: u32 = fwd.iter().sum();
        let r_tot: u32 = rev.iter().sum();
        let total = f_tot + r_tot;
        if total < 14 || total > max_cov {
            continue;
        }
        let mut ranked = [(0u8, 0u32); 4];
        for b in 0..4 {
            ranked[b] = (b as u8, fwd[b] + rev[b]);
        }
        ranked.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        let (b0, c0) = ranked[0];
        let (b1, c1) = ranked[1];
        let biallelic = c0 + c1;
        let min_c1 = if cfg.r10 {
            4
        } else if biallelic <= 45 {
            3
        } else {
            4
        };
        let min_pct = if cfg.r10 { 13 } else { 10 };
        if c1 < min_c1 || c1 * 100 < biallelic * min_pct || biallelic * 10 < total * 9 {
            continue;
        }
        let f1 = fwd[b1 as usize];
        let r1 = rev[b1 as usize];
        let f0 = fwd[b0 as usize];
        let r0 = rev[b0 as usize];
        // Require double-strand confirmation and bounded strand skew on both alleles.
        let strand_ok = if f_tot >= 4 && r_tot >= 4 {
            let min_strand_minor = if !cfg.r10 {
                1
            } else if f_tot >= 6 && r_tot >= 6 {
                3
            } else {
                2
            };
            let min_strand_major = if cfg.r10 { 2 } else { 1 };
            let f_bi = (f0 + f1) as u64;
            let r_bi = (r0 + r1) as u64;
            let max_skew: u64 = if cfg.r10 { 4 } else { 5 };
            let skew_ok = f_bi > 0
                && r_bi > 0
                && (f1 as u64) * r_bi <= max_skew * (r1 as u64) * f_bi
                && (r1 as u64) * f_bi <= max_skew * (f1 as u64) * r_bi;
            f1 >= min_strand_minor
                && r1 >= min_strand_minor
                && f0 >= min_strand_major
                && r0 >= min_strand_major
                && skew_ok
        } else {
            (f_tot < 4 || (f1 >= 2 && f0 >= 2)) && (r_tot < 4 || (r1 >= 2 && r0 >= 2))
        };
        if !strand_ok {
            continue;
        }
        if cfg.r10 && near_homopolymer(&mol.seq, pos, mol.circular, cfg.max_hp_run)
            && c1 * 4 < biallelic
        {
            continue;
        }
        sites.push(HetSite {
            pos,
            alleles: [b0, b1],
            counts: [c0, c1],
            fwd_counts: [f0, f1],
            rev_counts: [r0, r1],
        });
    }
    sites
}

fn call_read_sites(
    aligned: &AlignedRead,
    mol: &MoleculeRecord,
    sites: &[HetSite],
    cfg: PhaseConfig,
) -> Vec<(usize, u8)> {
    let mol_len = mol.seq.len();
    if sites.is_empty() || aligned.anchors.len() < 2 {
        return Vec::new();
    }
    let m_lo = aligned.anchors.first().unwrap().mol_pos;
    let m_hi = aligned.anchors.last().unwrap().mol_pos + cfg.k;
    let mut raw_calls = Vec::new();
    for (s_idx, site) in sites.iter().enumerate() {
        let target_m = if site.pos >= m_lo && site.pos < m_hi {
            site.pos
        } else if mol.circular && site.pos + mol_len >= m_lo && site.pos + mol_len < m_hi {
            site.pos + mol_len
        } else {
            continue;
        };
        let Some(win) = aligned.anchors.windows(2).find(|w| w[0].mol_pos <= target_m && target_m < w[1].mol_pos + cfg.k) else {
            continue;
        };
        let (a, b) = (win[0], win[1]);
        let dr = (b.read_pos + cfg.k).saturating_sub(a.read_pos);
        let dm = (b.mol_pos + cfg.k).saturating_sub(a.mol_pos);
        let end_r = a.read_pos + dr;
        if end_r > aligned.seq.len() {
            continue;
        }
        let base_opt = if dr == dm && dr <= 450 {
            let offset = target_m - a.mol_pos;
            let r_pos = a.read_pos + offset;
            // Require clean local flank except at site position.
            let mut flank_mm = 0usize;
            for delta in [-2isize, -1, 1, 2] {
                let rp = r_pos as isize + delta;
                let mp = target_m as isize + delta;
                if rp >= 0 && (rp as usize) < aligned.seq.len() && mp >= 0 {
                    let rb = aligned.seq[rp as usize];
                    let mb = mol.seq[(mp as usize) % mol_len];
                    if !rb.eq_ignore_ascii_case(&mb) {
                        flank_mm += 1;
                    }
                }
            }
            (flank_mm <= cfg.max_flank_mm).then(|| aligned.seq[r_pos]).and_then(encode_base)
        } else if dr.abs_diff(dm) <= 12 && dm <= 200 && dr <= 200 {
            let ref_slice: Vec<u8> = (a.mol_pos..a.mol_pos + dm).map(|p| mol.seq[p % mol_len]).collect();
            let rel_j = target_m - a.mol_pos;
            align_gap_bases(&aligned.seq[a.read_pos..end_r], &ref_slice).and_then(|pairs| {
                pairs.iter().find(|&&(_, rj)| rj == rel_j).and_then(|&(ri, _)| {
                    encode_base(aligned.seq[a.read_pos + ri])
                })
            })
        } else {
            None
        };
        let Some(code) = base_opt else { continue; };
        if code == site.alleles[0] {
            raw_calls.push((s_idx, 0));
        } else if code == site.alleles[1] {
            raw_calls.push((s_idx, 1));
        }
    }
    raw_calls
}

struct PhaseResult {
    phase1: Vec<u8>,
    phase2: Vec<u8>,
    closed_graph: bool,
    sites: Vec<usize>,
    phase1_alleles: Vec<u8>, // 0 or 1 index into HetSite::alleles
    phase1_reads: usize,
    phase2_reads: usize,
    primary_edits: usize,
}

fn supported_link(g: [[u32; 2]; 2]) -> Option<(bool, u32)> {
    let cis = g[0][0] + g[1][1];
    let trans = g[0][1] + g[1][0];
    let (dominant, minor, d_a, d_b, same) = if cis >= trans {
        (cis, trans, g[0][0], g[1][1], true)
    } else {
        (trans, cis, g[0][1], g[1][0], false)
    };
    let both_haplotypes = d_a.min(d_b) >= 3 || (d_a.min(d_b) >= 2 && dominant >= 10);
    let pure = dominant * 20 >= (dominant + minor) * 17;
    (both_haplotypes && pure).then_some((same, dominant))
}

fn phase_molecule(
    mol: &MoleculeRecord,
    sites: &[HetSite],
    read_obs: &[Vec<(usize, u8)>],
) -> Vec<PhaseResult> {
    let n = sites.len();
    if n < 2 {
        return Vec::new();
    }
    let mut adj: Vec<Vec<(usize, bool, u32, bool)>> = vec![Vec::new(); n];
    let mut pair_gametes: FxHashMap<(usize, usize), [[u32; 2]; 2]> = FxHashMap::default();
    for calls in read_obs {
        if calls.len() < 2 {
            continue;
        }
        for i in 0..calls.len() {
            for j in (i + 1)..calls.len() {
                let (s1, a1) = calls[i];
                let (s2, a2) = calls[j];
                if s1 == s2 { continue; }
                let (lo, al, hi, ah) = if s1 < s2 { (s1, a1, s2, a2) } else { (s2, a2, s1, a1) };
                pair_gametes.entry((lo, hi)).or_default()[al as usize][ah as usize] += 1;
            }
        }
    }
    let mol_len = mol.seq.len();
    for ((lo, hi), g) in pair_gametes {
        let forward_dist = sites[hi].pos - sites[lo].pos;
        let wrap_dist = if mol.circular {
            sites[lo].pos + mol_len - sites[hi].pos
        } else {
            usize::MAX
        };
        let dist = forward_dist.min(wrap_dist);
        let step = (hi - lo).min(if mol.circular { lo + n - hi } else { usize::MAX });
        if dist > 25_000 || step > 10 {
            continue;
        }
        if let Some((same, w)) = supported_link(g) {
            let is_wrap = mol.circular && wrap_dist < forward_dist;
            adj[lo].push((hi, same, w, is_wrap));
            adj[hi].push((lo, same, w, is_wrap));
        }
    }

    let mut visited = vec![false; n];
    let mut blocks = Vec::new();
    for start in 0..n {
        if visited[start] || adj[start].is_empty() {
            continue;
        }
        let mut comp = Vec::new();
        let mut q = VecDeque::new();
        visited[start] = true;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            comp.push(u);
            for &(v, _, _, _) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    q.push_back(v);
                }
            }
        }
        if comp.len() < 2 {
            continue;
        }
        comp.sort_unstable();
        let comp_set: FxHashSet<usize> = comp.iter().copied().collect();

        // MST-like greedy propagation from highest-weight edges.
        let mut assign: FxHashMap<usize, u8> = FxHashMap::default();
        assign.insert(comp[0], 0);
        let mut tree_edges: Vec<(u32, usize, usize, bool)> = Vec::new();
        for &u in &comp {
            for &(v, same, w, _) in &adj[u] {
                if u < v {
                    tree_edges.push((w, u, v, same));
                }
            }
        }
        tree_edges.sort_unstable_by(|a, b| b.0.cmp(&a.0));
        while assign.len() < comp.len() {
            let mut progress = false;
            for &(_, u, v, same) in &tree_edges {
                match (assign.get(&u).copied(), assign.get(&v).copied()) {
                    (Some(pu), None) => { assign.insert(v, if same { pu } else { 1 - pu }); progress = true; }
                    (None, Some(pv)) => { assign.insert(u, if same { pv } else { 1 - pv }); progress = true; }
                    _ => {}
                }
            }
            if !progress { break; }
        }

        // 5 rounds of MEC refinement using all reads covering >= 2 sites in this block.
        let relevant_reads: Vec<Vec<(usize, u8)>> = read_obs.iter()
            .map(|calls| calls.iter().copied().filter(|(s, _)| comp_set.contains(s)).collect::<Vec<_>>())
            .filter(|calls| calls.len() >= 2)
            .collect();
        for _ in 0..5 {
            let mut vote0 = FxHashMap::<usize, [i32; 2]>::default();
            for calls in &relevant_reads {
                let mut match_h0 = 0i32;
                let mut match_h1 = 0i32;
                for &(s, a) in calls {
                    let h0_allele = assign[&s];
                    if a == h0_allele { match_h0 += 1; } else { match_h1 += 1; }
                }
                if match_h0 == match_h1 {
                    continue;
                }
                let is_h0 = match_h0 > match_h1;
                for &(s, a) in calls {
                    let entry = vote0.entry(s).or_insert([0, 0]);
                    if is_h0 {
                        entry[a as usize] += 1;
                    } else {
                        entry[(1 - a) as usize] += 1;
                    }
                }
            }
            for &s in &comp {
                if let Some([c0, c1]) = vote0.get(&s) {
                    if c0 != c1 {
                        assign.insert(s, u8::from(*c1 > *c0));
                    }
                }
            }
        }

        // Count reads supporting H0 vs H1 so Phase 1 is consistently the major haplotype.
        let (mut h0_reads, mut h1_reads) = (0usize, 0usize);
        for calls in &relevant_reads {
            let (mut m0, mut m1) = (0usize, 0usize);
            for &(s, a) in calls {
                if a == assign[&s] { m0 += 1; } else { m1 += 1; }
            }
            if m0 > m1 { h0_reads += 1; } else if m1 > m0 { h1_reads += 1; }
        }
        let h0_total_allele_votes: u32 = comp.iter().map(|s| sites[*s].counts[assign[s] as usize]).sum();
        let h1_total_allele_votes: u32 = comp.iter().map(|s| sites[*s].counts[(1 - assign[s]) as usize]).sum();
        let flip_global = h1_reads > h0_reads || (h1_reads == h0_reads && h1_total_allele_votes > h0_total_allele_votes);
        let (phase1_reads, phase2_reads) = if flip_global { (h1_reads, h0_reads) } else { (h0_reads, h1_reads) };
        let phase1_alleles: Vec<u8> = comp.iter().map(|s| {
            let a = assign[s];
            if flip_global { 1 - a } else { a }
        }).collect();

        let has_consistent_wrap = mol.circular && comp.len() == n && comp.iter().any(|&u| {
            adj[u].iter().any(|&(v, same, _, is_wrap)| {
                is_wrap && ((assign[&u] == assign[&v]) == same)
            })
        });

        let mut p1_full = mol.seq.clone();
        let mut p2_full = mol.seq.clone();
        let mut primary_edits = 0usize;
        for (&s_idx, &p1_choice) in comp.iter().zip(&phase1_alleles) {
            let site = &sites[s_idx];
            let b1 = decode_base(site.alleles[p1_choice as usize]);
            let b2 = decode_base(site.alleles[1 - p1_choice as usize]);
            if !p1_full[site.pos].eq_ignore_ascii_case(&b1) {
                primary_edits += 1;
            }
            p1_full[site.pos] = b1;
            p2_full[site.pos] = b2;
        }
        let (phase1, phase2) = if has_consistent_wrap {
            (p1_full, p2_full)
        } else if mol.circular && comp.len() >= 2 {
            let positions: Vec<usize> = comp.iter().map(|&s| sites[s].pos).collect();
            let wrap_gap = positions[0] + mol_len - positions[positions.len() - 1];
            let mut max_gap = wrap_gap;
            let mut split_after = None;
            for i in 0..(positions.len() - 1) {
                let gap = positions[i + 1] - positions[i];
                if gap > max_gap {
                    max_gap = gap;
                    split_after = Some(i);
                }
            }
            if let Some(g) = split_after {
                let start = positions[g + 1];
                let end = positions[g];
                (
                    [&p1_full[start..], &p1_full[..=end]].concat(),
                    [&p2_full[start..], &p2_full[..=end]].concat(),
                )
            } else {
                let lo = positions[0];
                let hi = positions[positions.len() - 1];
                (p1_full[lo..=hi].to_vec(), p2_full[lo..=hi].to_vec())
            }
        } else {
            let lo = sites[*comp.first().unwrap()].pos;
            let hi = sites[*comp.last().unwrap()].pos;
            (p1_full[lo..=hi].to_vec(), p2_full[lo..=hi].to_vec())
        };
        blocks.push(PhaseResult {
            phase1,
            phase2,
            closed_graph: has_consistent_wrap,
            sites: comp,
            phase1_alleles,
            phase1_reads,
            phase2_reads,
            primary_edits,
        });
    }
    blocks
}

pub(crate) fn resolve_molecules(
    dir: &Path,
    fasta_path: &Path,
    reads: &[PathBuf],
    r10: bool,
    report: &mut Value,
) -> Result<()> {
    if !fasta_path.is_file() || reads.is_empty() {
        return Ok(());
    }
    let existing: Vec<PathBuf> = reads.iter().filter(|p| p.is_file()).cloned().collect();
    if existing.is_empty() {
        return Ok(());
    }
    let mut mols = read_fasta(fasta_path)?;
    if mols.is_empty() {
        return Ok(());
    }
    let cfg = PhaseConfig::for_mode(r10);
    let indices: Vec<_> = mols.iter()
        .map(|m| build_single_molecule_index(m, cfg.k))
        .collect();
    let mol_kmer_sets = build_mol_kmer_sets(&mols, cfg.k);
    if indices.iter().all(FxHashMap::is_empty) && mol_kmer_sets.is_empty() {
        return Ok(());
    }

    // Pass 1: anchor reads and build strand-separated pileup per molecule.
    let mut pileups: Vec<Vec<[[u32; 4]; 2]>> = mols.iter()
        .map(|m| vec![[[0u32; 4]; 2]; m.seq.len()])
        .collect();
    let mut reads_scanned = 0usize;
    let mut reads_aligned = 0usize;
    let mut seen_ids = FxHashSet::default();
    let (rx, worker) = read_batches(&existing);
    for batch in rx {
        for read in batch {
            if !seen_ids.insert(read.id.clone()) {
                continue;
            }
            reads_scanned += 1;
            let mut any_aligned = false;
            for (mol_idx, aligned) in select_read_alignments(&read.seq, &mols, &indices, &mol_kmer_sets, cfg) {
                any_aligned = true;
                tally_read_pileup(&aligned, &mols[mol_idx].seq, &mut pileups[mol_idx], cfg.k);
            }
            if any_aligned {
                reads_aligned += 1;
            }
        }
    }
    worker.join().map_err(|_| anyhow::anyhow!("pooled phasing read pass 1 panicked"))??;

    let sites_by_mol: Vec<Vec<HetSite>> = mols.iter().zip(&pileups)
        .map(|(m, p)| call_het_sites(m, p, cfg))
        .collect();
    let total_het_sites: usize = sites_by_mol.iter().map(Vec::len).sum();

    if total_het_sites == 0 {
        let diag = json!({
            "mode": if r10 { "r10_consensus_phasing" } else { "hifi_consensus_phasing" },
            "reads_scanned": reads_scanned,
            "reads_aligned": reads_aligned,
            "het_sites": 0,
            "phase_blocks": [],
            "phased_sites": 0,
            "circular_phased": false,
            "primary_edits": 0,
        });
        crate::pipeline::write_json(&dir.join("pooled_phasing.json"), &diag)?;
        if report["pooled_or_heteroplasmic"].is_null() {
            report["pooled_or_heteroplasmic"] = diag;
        }
        return Ok(());
    }

    // Pass 2: call read alleles at candidate heterozygous sites cleanly.
    let mut read_obs: Vec<Vec<Vec<(usize, u8)>>> = vec![Vec::new(); mols.len()];
    let mut seen2 = FxHashSet::default();
    let (rx2, worker2) = read_batches(&existing);
    for batch in rx2 {
        for read in batch {
            if !seen2.insert(read.id.clone()) {
                continue;
            }
            for (mol_idx, aligned) in select_read_alignments(&read.seq, &mols, &indices, &mol_kmer_sets, cfg) {
                let sites = &sites_by_mol[mol_idx];
                if sites.len() < 2 {
                    continue;
                }
                let calls = call_read_sites(&aligned, &mols[mol_idx], sites, cfg);
                if calls.len() >= 2 {
                    read_obs[mol_idx].push(calls);
                }
            }
        }
    }
    worker2.join().map_err(|_| anyhow::anyhow!("pooled phasing read pass 2 panicked"))??;

    let mut all_blocks_json = Vec::new();
    let mut phased_fasta_records: Vec<(String, Vec<u8>)> = Vec::new();
    let mut total_primary_edits = 0usize;
    let mut total_phased_sites = 0usize;
    let mut total_p1_reads = 0usize;
    let mut total_p2_reads = 0usize;
    let mut any_circular_phased = false;

    for (mol_idx, mol) in mols.iter_mut().enumerate() {
        let sites = &sites_by_mol[mol_idx];
        let blocks = phase_molecule(mol, sites, &read_obs[mol_idx]);
        for (b_idx, block) in blocks.iter().enumerate() {
            any_circular_phased |= block.closed_graph;
            total_primary_edits += block.primary_edits;
            total_phased_sites += block.sites.len();
            total_p1_reads += block.phase1_reads;
            total_p2_reads += block.phase2_reads;
            for (&s_idx, &p1_choice) in block.sites.iter().zip(&block.phase1_alleles) {
                mol.seq[sites[s_idx].pos] = decode_base(sites[s_idx].alleles[p1_choice as usize]);
            }
            let p1_str = String::from_utf8(block.phase1.clone())?;
            let p2_str = String::from_utf8(block.phase2.clone())?;
            let h1 = format!(
                "{}.block{}.phase1 circular={} length={} phased_sites={}",
                mol.name, b_idx + 1, block.closed_graph, block.phase1.len(), block.sites.len(),
            );
            let h2 = format!(
                "{}.block{}.phase2 circular={} length={} phased_sites={}",
                mol.name, b_idx + 1, block.closed_graph, block.phase2.len(), block.sites.len(),
            );
            phased_fasta_records.push((h1, block.phase1.clone()));
            phased_fasta_records.push((h2, block.phase2.clone()));
            all_blocks_json.push(json!({
                "molecule": mol.name,
                "block": b_idx + 1,
                "closed_graph": block.closed_graph,
                "phased_sites": block.sites.len(),
                "site_positions": block.sites.iter().map(|&s| sites[s].pos).collect::<Vec<_>>(),
                "primary_edits": block.primary_edits,
                "phase1_reads": block.phase1_reads,
                "phase2_reads": block.phase2_reads,
                "primary": {"sequence": p1_str, "length": block.phase1.len(), "reads": block.phase1_reads},
                "secondary": {"sequence": p2_str, "length": block.phase2.len(), "reads": block.phase2_reads},
            }));
        }
    }

    if total_primary_edits > 0 {
        write_fasta_records(fasta_path, mols.iter().map(|m| (m.header.as_str(), m.seq.as_slice())))?;
    }
    if !phased_fasta_records.is_empty() {
        let phased_path = dir.join("molecules.phased.fasta");
        write_fasta_records(&phased_path, phased_fasta_records.iter().map(|(h, s)| (h.as_str(), s.as_slice())))?;
        let hap_path = dir.join("pooled-haplotypes.fasta");
        write_fasta_records(&hap_path, phased_fasta_records.iter().map(|(h, s)| (h.as_str(), s.as_slice())))?;
        if let Some(files) = report.get_mut("files").and_then(Value::as_object_mut) {
            files.insert("phased_molecules_fasta".into(), crate::pipeline::path_str(&phased_path).into());
            files.insert("pooled_haplotypes_fasta".into(), crate::pipeline::path_str(&hap_path).into());
        }
    }

    let site_summary: Vec<Value> = sites_by_mol.iter().enumerate().flat_map(|(mi, sites)| {
        let mname = &mols[mi].name;
        sites.iter().map(move |s| json!({
            "molecule": mname,
            "pos": s.pos,
            "alleles": [decode_base(s.alleles[0]) as char, decode_base(s.alleles[1]) as char],
            "counts": s.counts,
            "fwd": s.fwd_counts,
            "rev": s.rev_counts,
        }))
    }).collect();

    let diag = json!({
        "mode": if r10 { "r10_consensus_phasing" } else { "hifi_consensus_phasing" },
        "reads_scanned": reads_scanned,
        "reads_aligned": reads_aligned,
        "het_sites": total_het_sites,
        "sites": site_summary,
        "phased_sites": total_phased_sites,
        "circular_phased": any_circular_phased,
        "primary_edits": total_primary_edits,
        "phase1_reads": total_p1_reads,
        "phase2_reads": total_p2_reads,
        "phase_blocks": all_blocks_json,
    });
    crate::pipeline::write_json(&dir.join("pooled_phasing.json"), &diag)?;
    if let Some(obj) = report.get_mut("pooled_or_heteroplasmic").and_then(Value::as_object_mut) {
        obj.insert("consensus_phasing".into(), diag.clone());
        if !all_blocks_json.is_empty() {
            obj.insert("phase_blocks".into(), json!(all_blocks_json));
            obj.insert("het_sites".into(), json!(total_het_sites));
            obj.insert("phased_sites".into(), json!(total_phased_sites));
            obj.insert("circular_phased".into(), json!(any_circular_phased));
            obj.insert("primary_edits".into(), json!(total_primary_edits));
        }
    } else {
        report["pooled_or_heteroplasmic"] = diag;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synthetic_parents(len: usize, seed: u64, snp_positions: &[usize]) -> (Vec<u8>, Vec<u8>) {
        let mut s = seed;
        let mut p1 = Vec::with_capacity(len);
        for _ in 0..len {
            s ^= s << 13; s ^= s >> 7; s ^= s << 17;
            p1.push(b"ACGT"[(s % 4) as usize]);
        }
        // Break any >= 4 homopolymers cleanly so test SNPs sit in non-HP positions.
        for i in 2..len {
            if p1[i] == p1[i - 1] && p1[i - 1] == p1[i - 2] {
                p1[i] = match p1[i] { b'A' => b'C', b'C' => b'G', b'G' => b'T', _ => b'A' };
            }
        }
        let mut p2 = p1.clone();
        for &pos in snp_positions {
            p2[pos] = match p1[pos] { b'A' => b'G', b'G' => b'A', b'C' => b'T', _ => b'C' };
        }
        (p1, p2)
    }

    fn circular_slice(seq: &[u8], start: usize, len: usize) -> Vec<u8> {
        (0..len).map(|i| seq[(start + i) % seq.len()]).collect()
    }

    fn write_fq(path: &Path, reads: &[(String, Vec<u8>)]) {
        let mut w = BufWriter::new(File::create(path).unwrap());
        for (id, seq) in reads {
            writeln!(w, "@{id}").unwrap();
            w.write_all(seq).unwrap();
            writeln!(w, "\n+\n{}", "I".repeat(seq.len())).unwrap();
        }
    }

    #[test]
    fn hifi_circular_chimera_eliminates_switches_and_phases_both_circles() {
        let dir = std::env::temp_dir().join(format!("ovasm-pooled-hifi-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let snps: Vec<usize> = (0..20).map(|i| 400 + i * 950).collect();
        let (p1, p2) = synthetic_parents(20_000, 12345, &snps);
        // Chimeric primary molecule with 7 parent switches across the 20 SNPs.
        let mut chimeric = p1.clone();
        for (idx, &pos) in snps.iter().enumerate() {
            if (idx / 2) % 2 == 1 { chimeric[pos] = p2[pos]; }
        }
        let mol_fa = dir.join("molecules.fasta");
        write_fasta_records(&mol_fa, [(&b"m1 circular=true length=20000"[..], &chimeric[..])].into_iter()
            .map(|(h, s)| (std::str::from_utf8(h).unwrap(), s))).unwrap();
        let mut reads = Vec::new();
        for i in 0..240 {
            let start = (i * 250) % 20_000;
            let src = if i % 2 == 0 { &p1 } else { &p2 };
            let mut r = circular_slice(src, start, 3_000);
            if (i / 2) % 2 == 1 { r = revcomp(&r); }
            reads.push((format!("r{i}"), r));
        }
        let fq = dir.join("reads.fastq");
        write_fq(&fq, &reads);
        let mut report = json!({});
        resolve_molecules(&dir, &mol_fa, &[fq], false, &mut report).unwrap();
        let out_mols = read_fasta(&mol_fa).unwrap();
        let primary = &out_mols[0].seq;
        let matches_p1 = primary == &p1;
        let matches_p2 = primary == &p2;
        assert!(matches_p1 || matches_p2, "primary must match one true parent with 0 switches");
        let phased = read_fasta(&dir.join("molecules.phased.fasta")).unwrap();
        assert_eq!(phased.len(), 2);
        assert!(phased.iter().any(|r| r.seq == p1) && phased.iter().any(|r| r.seq == p2));
        assert_eq!(report["pooled_or_heteroplasmic"]["circular_phased"], json!(true));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn r10_noisy_reads_filter_strand_error_and_phase_with_zero_switches() {
        let dir = std::env::temp_dir().join(format!("ovasm-pooled-r10-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let snps: Vec<usize> = (0..8).map(|i| 500 + i * 1_100).collect();
        let (p1, p2) = synthetic_parents(10_000, 777, &snps);
        let mut chimeric = p1.clone();
        for &pos in &snps[4..] { chimeric[pos] = p2[pos]; }
        let mol_fa = dir.join("molecules.fasta");
        write_fasta_records(&mol_fa, [("m1 circular=true length=10000", chimeric.as_slice())].into_iter()).unwrap();
        let mut reads = Vec::new();
        let strand_bias_pos = 4000;
        let bias_base = match p1[strand_bias_pos] { b'C' => b'T', b'T' => b'C', _ => b'G' };
        for i in 0..160 {
            let start = (i * 125) % 10_000;
            let src = if i % 2 == 0 { &p1 } else { &p2 };
            let mut r = circular_slice(src, start, 2_800);
            let fwd = (i / 2) % 2 == 0;
            // Inject 30% single-strand error on forward strand reads ONLY!
            if fwd {
                for off in 0..r.len() {
                    if (start + off) % 10_000 == strand_bias_pos && i % 3 == 0 {
                        r[off] = bias_base;
                    }
                }
            }
            // Inject small 1-bp indel away from SNP positions to test R10 indel tolerance.
            let mut noisy = Vec::with_capacity(r.len());
            for (k, &b) in r.iter().enumerate() {
                let gpos = (start + k) % 10_000;
                if k > 0 && k % 170 == 0 && snps.iter().all(|&s| s.abs_diff(gpos) > 15) {
                    continue; // 1-bp deletion
                }
                noisy.push(b);
            }
            if !fwd { noisy = revcomp(&noisy); }
            reads.push((format!("ont{i}"), noisy));
        }
        let fq = dir.join("ont.fastq");
        write_fq(&fq, &reads);
        let mut report = json!({});
        resolve_molecules(&dir, &mol_fa, &[fq], true, &mut report).unwrap();
        assert_eq!(report["pooled_or_heteroplasmic"]["het_sites"], json!(8), "strand-biased error must be rejected");
        let out_mols = read_fasta(&mol_fa).unwrap();
        assert!(out_mols[0].seq == p1 || out_mols[0].seq == p2);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn single_parent_control_produces_zero_het_sites_and_byte_identical_fasta() {
        let dir = std::env::temp_dir().join(format!("ovasm-pooled-single-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let (p1, _) = synthetic_parents(8_000, 999, &[]);
        let mol_fa = dir.join("molecules.fasta");
        write_fasta_records(&mol_fa, [("m1 circular=true length=8000", p1.as_slice())].into_iter()).unwrap();
        let before = fs::read(&mol_fa).unwrap();
        let mut reads = Vec::new();
        for i in 0..40 {
            let mut r = circular_slice(&p1, (i * 200) % 8_000, 2_500);
            // Random 1% isolated read errors (no consistent site >= 5 both strands)
            let err_pos = (i * 37) % r.len();
            r[err_pos] = match r[err_pos] { b'A' => b'C', _ => b'A' };
            if i % 2 == 1 { r = revcomp(&r); }
            reads.push((format!("s{i}"), r));
        }
        let fq = dir.join("single.fastq");
        write_fq(&fq, &reads);
        let mut report = json!({});
        resolve_molecules(&dir, &mol_fa, &[fq], false, &mut report).unwrap();
        assert_eq!(report["pooled_or_heteroplasmic"]["het_sites"], json!(0));
        assert_eq!(fs::read(&mol_fa).unwrap(), before);
        assert!(!dir.join("molecules.phased.fasta").exists());
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn open_linear_block_clips_haplotypes_without_unphased_flank_leakage() {
        let dir = std::env::temp_dir().join(format!("ovasm-pooled-clip-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let snps = [1_000usize, 1_500, 2_000];
        let (p1, p2) = synthetic_parents(12_000, 54321, &snps);
        let mol_fa = dir.join("molecules.fasta");
        write_fasta_records(&mol_fa, [("m1 circular=false length=12000", p1.as_slice())].into_iter()).unwrap();
        let mut reads = Vec::new();
        for i in 0..60 {
            let src = if i % 2 == 0 { &p1 } else { &p2 };
            let mut r = src[600..2_600].to_vec();
            if (i / 2) % 2 == 1 { r = revcomp(&r); }
            reads.push((format!("c{i}"), r));
        }
        let fq = dir.join("clip.fastq");
        write_fq(&fq, &reads);
        let mut report = json!({});
        resolve_molecules(&dir, &mol_fa, &[fq], false, &mut report).unwrap();
        let phased = read_fasta(&dir.join("molecules.phased.fasta")).unwrap();
        assert_eq!(phased.len(), 2);
        assert_eq!(phased[0].seq.len(), 1_001); // strictly [1000..=2000], zero unphased flanks!
        assert!(!phased[0].circular);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn homologous_two_molecule_fasta_phases_each_molecule_independently() {
        let dir = std::env::temp_dir().join(format!("ovasm-pooled-two-mol-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let snps: Vec<usize> = (0..10).map(|i| 800 + i * 1_000).collect();
        let (p1, p2) = synthetic_parents(12_000, 424242, &snps);
        let mut chim1 = p1.clone();
        let mut chim2 = p2.clone();
        for (idx, &pos) in snps.iter().enumerate() {
            if idx % 2 == 1 {
                chim1[pos] = p2[pos];
                chim2[pos] = p1[pos];
            }
        }
        let mol_fa = dir.join("molecules.fasta");
        write_fasta_records(
            &mol_fa,
            [
                ("linear.1 circular=false length=12000", chim1.as_slice()),
                ("linear.2 circular=false length=12000", chim2.as_slice()),
            ]
            .into_iter(),
        )
        .unwrap();
        let mut reads = Vec::new();
        for i in 0..160 {
            let start = (i * 55) % 9_000;
            let src = if i % 2 == 0 { &p1 } else { &p2 };
            let mut r = src[start..start + 3_000].to_vec();
            if (i / 2) % 2 == 1 {
                r = revcomp(&r);
            }
            reads.push((format!("tm{i}"), r));
        }
        let fq = dir.join("two_mol.fastq");
        write_fq(&fq, &reads);
        let mut report = json!({});
        resolve_molecules(&dir, &mol_fa, &[fq], false, &mut report).unwrap();
        let out_mols = read_fasta(&mol_fa).unwrap();
        assert_eq!(out_mols.len(), 2);
        assert!(out_mols[0].seq == p1 || out_mols[0].seq == p2, "linear.1 primary must have 0 switches");
        assert!(out_mols[1].seq == p1 || out_mols[1].seq == p2, "linear.2 primary must have 0 switches");
        let phased = read_fasta(&dir.join("molecules.phased.fasta")).unwrap();
        assert_eq!(phased.len(), 4);
        assert!(phased[0].seq == p1[800..=9_800] || phased[0].seq == p2[800..=9_800]);
        assert!(phased[1].seq == p1[800..=9_800] || phased[1].seq == p2[800..=9_800]);
        assert_ne!(phased[0].seq, phased[1].seq);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn r10_rejects_severe_strand_skew_even_with_low_opp_strand_bleed() {
        let mut pileup = vec![[[0u32; 4]; 2]; 200];
        for p in &mut pileup {
            p[0] = [40, 0, 0, 0];
            p[1] = [40, 0, 0, 0];
        }
        // Replicate real ont-parent-B pos=11418 pattern: fwd=[29 A, 10 G], rev=[50 A, 2 G] (6.7x skew).
        pileup[100][0] = [29, 0, 10, 0];
        pileup[100][1] = [50, 0, 2, 0];
        let mol = MoleculeRecord {
            name: "m1".to_string(),
            header: "m1 circular=false length=200".to_string(),
            circular: false,
            seq: vec![b'A'; 200],
        };
        let sites = call_het_sites(&mol, &pileup, PhaseConfig::for_mode(true));
        assert!(sites.is_empty(), "6.7x R10 strand skew must be rejected, got {} sites", sites.len());
    }

    #[test]
    fn divergent_numt_fragment_does_not_receive_cross_mapped_chrm_reads() {
        let dir = std::env::temp_dir().join(format!("ovasm-pooled-numt-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let (main_seq, _) = synthetic_parents(10_000, 112233, &[]);
        // Diverged ~10% NUMT-like fragment spanning 5 kb of main_seq.
        let mut numt = main_seq[1_000..6_000].to_vec();
        for i in (5..numt.len()).step_by(10) {
            numt[i] = match numt[i] { b'A' => b'C', b'C' => b'G', b'G' => b'T', _ => b'A' };
        }
        let mol_fa = dir.join("molecules.fasta");
        write_fasta_records(
            &mol_fa,
            [
                ("linear.1 circular=false length=10000", main_seq.as_slice()),
                ("linear.2 circular=false length=5000", numt.as_slice()),
            ]
            .into_iter(),
        )
        .unwrap();
        let before = fs::read(&mol_fa).unwrap();
        let mut reads = Vec::new();
        for i in 0..80 {
            let start = (i * 80) % 7_000;
            let mut r = main_seq[start..start + 3_000].to_vec();
            if i % 2 == 1 {
                r = revcomp(&r);
            }
            reads.push((format!("m{i}"), r));
        }
        // Small cohort of reads matching the NUMT itself (~15% abundance relative to main).
        for i in 0..12 {
            let start = (i * 150) % 2_500;
            let mut r = numt[start..start + 2_500].to_vec();
            if i % 2 == 1 {
                r = revcomp(&r);
            }
            reads.push((format!("n{i}"), r));
        }
        let fq = dir.join("numt.fastq");
        write_fq(&fq, &reads);
        let mut report = json!({});
        resolve_molecules(&dir, &mol_fa, &[fq], true, &mut report).unwrap();
        assert_eq!(report["pooled_or_heteroplasmic"]["het_sites"], json!(0));
        assert_eq!(fs::read(&mol_fa).unwrap(), before);
        assert!(!dir.join("molecules.phased.fasta").exists());
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn hifi_chaining_bridges_180bp_inter_haplotype_indel_into_single_block() {
        let dir = std::env::temp_dir().join(format!("ovasm-pooled-indel-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let snps: Vec<usize> = vec![
            1_000, 2_000, 3_500, 5_000, 6_500, 8_000, 9_500,
            11_000, 12_500, 14_000, 15_500, 17_000, 18_500,
        ];
        let (p1, p2) = synthetic_parents(20_000, 889900, &snps);
        let mut p2_del = Vec::with_capacity(p2.len() - 180);
        p2_del.extend_from_slice(&p2[..10_000]);
        p2_del.extend_from_slice(&p2[10_180..]);
        let mut chimeric = p1.clone();
        for (idx, &pos) in snps.iter().enumerate() {
            if idx % 2 == 1 {
                chimeric[pos] = p2[pos];
            }
        }
        let mol_fa = dir.join("molecules.fasta");
        write_fasta_records(
            &mol_fa,
            [("m1 circular=true length=20000", chimeric.as_slice())].into_iter(),
        )
        .unwrap();
        let mut reads = Vec::new();
        for i in 0..240 {
            let mut r = if i % 2 == 0 {
                circular_slice(&p1, (i * 190) % p1.len(), 3_500)
            } else {
                circular_slice(&p2_del, (i * 190) % p2_del.len(), 3_500)
            };
            if (i / 2) % 2 == 1 {
                r = revcomp(&r);
            }
            reads.push((format!("ind{i}"), r));
        }
        let fq = dir.join("indel.fastq");
        write_fq(&fq, &reads);
        let mut report = json!({});
        resolve_molecules(&dir, &mol_fa, &[fq], false, &mut report).unwrap();
        assert_eq!(report["pooled_or_heteroplasmic"]["circular_phased"], json!(true));
        assert_eq!(report["pooled_or_heteroplasmic"]["phase_blocks"].as_array().unwrap().len(), 1);
        let out_mols = read_fasta(&mol_fa).unwrap();
        assert_eq!(out_mols[0].seq, p1);
        let phased = read_fasta(&dir.join("molecules.phased.fasta")).unwrap();
        assert_eq!(phased.len(), 2);
        assert!(phased.iter().any(|r| r.seq == p1));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn tandem_duplicated_main_molecule_still_blocks_numt_cross_mapping() {
        let dir = std::env::temp_dir().join(format!("ovasm-pooled-tandem-numt-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let (unit, _) = synthetic_parents(8_000, 654321, &[]);
        // 2x tandem-duplicated main molecule (16 kb): single-molecule unique index is empty!
        let mut tandem_main = Vec::with_capacity(16_000);
        tandem_main.extend_from_slice(&unit);
        tandem_main.extend_from_slice(&unit);
        // 8 kb 90%-identical NUMT fragment matching unit.
        let mut numt = unit.clone();
        for i in (5..numt.len()).step_by(10) {
            numt[i] = match numt[i] { b'A' => b'C', b'C' => b'G', b'G' => b'T', _ => b'A' };
        }
        let mol_fa = dir.join("molecules.fasta");
        write_fasta_records(
            &mol_fa,
            [
                ("linear.1 circular=false length=16000", tandem_main.as_slice()),
                ("linear.2 circular=false length=8000", numt.as_slice()),
            ]
            .into_iter(),
        )
        .unwrap();
        let before = fs::read(&mol_fa).unwrap();
        let mut reads = Vec::new();
        for i in 0..80 {
            let start = (i * 120) % 13_000;
            let mut r = tandem_main[start..start + 3_000].to_vec();
            if i % 2 == 1 {
                r = revcomp(&r);
            }
            reads.push((format!("tm{i}"), r));
        }
        let fq = dir.join("tandem_numt.fastq");
        write_fq(&fq, &reads);
        let mut report = json!({});
        resolve_molecules(&dir, &mol_fa, &[fq], true, &mut report).unwrap();
        assert_eq!(report["pooled_or_heteroplasmic"]["het_sites"], json!(0));
        assert_eq!(fs::read(&mol_fa).unwrap(), before);
        assert!(!dir.join("molecules.phased.fasta").exists());
        let _ = fs::remove_dir_all(&dir);
    }
}
