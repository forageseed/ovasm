//! Stage 4 (S4.1): HiFi assembly on a closed-syncmer sparse de Bruijn graph (`ovasm assemble graph`).
//!
//! Only closed-syncmer k-mers are nodes: a k-mer is sampled when the smallest (hashed, canonical)
//! s-mer inside it sits at its first or its last position. Every window of `k - s + 1` k-mer
//! starts holds at least one, so consecutive sampled k-mers of a read are at most `k - s` apart
//! and overlap by at least `s` bases: the graph spells exact sequence without a consensus step,
//! at a density of about `2 / (k - s + 1)`. Nodes are identified by a hash of the whole k-mer, so
//! a sequencing error anywhere in it gives a different, rarely seen node that the count
//! threshold removes. Edges join consecutive sampled k-mers of a read (with their distance);
//! compacting non-branching runs gives unitigs, written as GFA with exact `(k - d)M` overlaps.
//!
//! With k shorter than the organelle's repeats, each repeat collapses into a branching unitig,
//! which is the graph shape `ovasm check evidence` and `ovasm solve linearize` resolve with reads.

use std::collections::{BTreeSet, VecDeque};
use std::fmt::Write as _;
use std::fs;
use std::hash::{Hash, Hasher};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet, FxHasher};
use serde::Serialize;

use crate::evidence::revcomp;
use crate::graph_end_addback::{diagnostic_markers, mostly_plastid, MtptReadSupport};
use crate::kmer::CanonicalKmers;
use crate::recruit::{peak_rss_mb, read_batches};

mod pooled;
pub(crate) use pooled::PhaseInput as PooledPhaseInput;

/// Oriented node: (node index, forward?).
type ONode = (usize, bool);
/// Canonical edge between two oriented k-mer hashes, with the distance between their starts.
type EdgeKey = ((u64, bool), (u64, bool), u32);
/// A sampled k-mer in a read: hash, forward (canonical) strand?, start in the read.
type Sample = (u64, bool, u32);

#[derive(Clone, Copy)]
pub struct AssembleParams {
    /// Record cleaning proposals on a scratch alive mask; retain the actual graph.
    pub cleaning_audit_only: bool,
    pub k: usize,
    pub s: usize,
    /// Minimum reads for a node or an edge; `None` picks it from the node-count distribution.
    pub min_count: Option<u32>,
    /// Fraction of the typical node depth used when `min_count` is `None` (default 0.1; floor 3, or 2 under
    /// `LOW_DEPTH_NODES` and 1 under `VERY_LOW_DEPTH_NODES`).
    /// Ignored when `min_count` is given. Must be in (0, 1].
    pub min_count_fraction: Option<f64>,
    /// Nuclear depth over the organelle's own depth in the whole library (recruitment's depth
    /// gate and core depth), when known: a dead-end branch no deeper than `NUMT_BRANCH_FOLD`
    /// times that share of the node depth is a NUMT's nuclear flank and is removed (`clean`).
    pub nuclear_share: Option<f64>,
    /// Sequences known to be the organelle's (FASTA), when given: the node depth is the median
    /// count of the graph's solid nodes (count >= 3, as for the count-weighted median) at their
    /// sampled k-mers instead of the count-weighted median of
    /// every node (threshold and cleaning follow it). `ovasm run --protein-seeds` gives the seeds
    /// of the protein-seed cluster with the most genes. The count-weighted median is where half of
    /// all k-mer occurrences lie, the depth of the read mass, so a deep repeat among the reads
    /// makes it the repeat's: Eilema depressum (PMAT2 benchmark, ps-3e55167), 3,861 for a repeat
    /// beside the mitochondrion at about 140x read depth, whose threshold of 386 left no unitig;
    /// Platycheirus albimanus, 375 for a 14 kb element at about 300x holding 4 gene fragments,
    /// threshold 37 against the 13-gene mitochondrion at about 35x, and only the element assembled.
    /// Bases coordinates only (homopolymer-run coordinates sample other k-mers).
    pub depth_reference: Option<&'static Path>,
    /// High-error long reads (PacBio CLR; `ovasm run ont` sets it when `high_error` detects
    /// them, `assemble graph --high-error`): the shallow-component cut uses
    /// `shallow_reference_depth` and read self-correction uses `CorrectParams::high_error`.
    /// Off for every other read type, which keep the behaviour from before the CLR changes.
    pub high_error: bool,
}

/// Fewest nodes of the reference sequences the graph must hold for their median to be the node
/// depth: fewer say nothing about the depth (seeds of another species' genes, say), and the
/// count-weighted median stays.
pub const DEPTH_REFERENCE_MIN_NODES: usize = 50;

#[inline]
fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn hash_bytes(b: &[u8]) -> u64 {
    let mut h = FxHasher::default();
    h.write(b);
    mix64(h.finish())
}

/// Starts of closed-syncmer k-mers in `seq` (uppercase ACGT runs only).
///
/// Closed: the minimum hashed canonical s-mer of the k-mer equals the value at its first or its
/// last s-mer position. Comparing values (not positions) keeps the rule strand-symmetric.
fn closed_syncmers(seq: &[u8], k: usize, s: usize) -> Vec<usize> {
    let w = k - s + 1;
    let mut out = Vec::new();
    let mut run: Vec<u64> = Vec::new();
    let mut run_start = 0usize;
    let flush = |run: &mut Vec<u64>, start: usize, out: &mut Vec<usize>| {
        if run.len() >= w {
            let mut dq: VecDeque<usize> = VecDeque::new();
            for i in 0..run.len() {
                while dq.back().is_some_and(|&j| run[j] >= run[i]) {
                    dq.pop_back();
                }
                dq.push_back(i);
                if i + 1 >= w {
                    let first = i + 1 - w;
                    while dq.front().is_some_and(|&j| j < first) {
                        dq.pop_front();
                    }
                    let min = run[*dq.front().unwrap()];
                    if run[first] == min || run[i] == min {
                        out.push(start + first);
                    }
                }
            }
        }
        run.clear();
    };
    let mut last: Option<usize> = None;
    for (pos, smer) in CanonicalKmers::new(seq, s) {
        if last.is_some_and(|l| pos != l + 1) {
            flush(&mut run, run_start, &mut out);
        }
        if run.is_empty() {
            run_start = pos;
        }
        run.push(mix64(smer));
        last = Some(pos);
    }
    flush(&mut run, run_start, &mut out);
    out
}

/// (canonical k-mer hash, read shows the canonical strand?, start) for each sampled k-mer.
pub(crate) fn sample_read(seq: &[u8], p: &AssembleParams) -> Vec<Sample> {
    if p.s == 0 {
        return sample_dense(seq, p.k);
    }
    closed_syncmers(seq, p.k, p.s)
        .into_iter()
        .map(|pos| {
            let km = &seq[pos..pos + p.k];
            let (hf, hr) = (hash_bytes(km), hash_bytes(&revcomp(km)));
            (hf.min(hr), hf <= hr, pos as u32)
        })
        .collect()
}

/// Default k in dense mode: the median read length (first 10,000 reads of the first input)
/// minus 23, odd, at least 21. Each read then gives 24 k-mers: Nipponbare 150 bp reads at
/// ~1,150x gave k 127 (one molecule); Salvia 100 bp reads at ~150x gave k 77 (every junction),
/// where k 99 and 127 left no graph at all.
pub fn dense_k(inputs: &[PathBuf]) -> Result<(usize, usize)> {
    let median = median_read_length(inputs)?;
    let k = median.saturating_sub(23).max(21);
    Ok((if k % 2 == 0 { k - 1 } else { k }.max(21), median))
}

/// Median length of the first 10,000 reads of the first input (`dense_k`, and `run hifi`'s
/// check that its reads are long ones).
pub fn median_read_length(inputs: &[PathBuf]) -> Result<usize> {
    let first = inputs.first().context("no read file")?;
    let mut lens = if crate::methylation::is_bam_path(first) {
        crate::methylation::first_bam_read_lengths(first, 10_000)?
    } else {
        let mut parser = needletail::parse_fastx_file(first)
            .with_context(|| format!("cannot read {}", first.display()))?;
        let mut v = Vec::new();
        while let Some(r) = parser.next() {
            v.push(r?.num_bases());
            if v.len() == 10_000 {
                break;
            }
        }
        v
    };
    if lens.is_empty() {
        bail!("{} holds no reads", first.display());
    }
    lens.sort_unstable();
    Ok(lens[lens.len() / 2])
}

/// Every k-mer of a read (dense mode, `s` = 0), skipping those with a non-ACGT base. Short
/// reads need it: sampled k-mers become nodes and neighbours in one read become edges, and
/// syncmers leave up to k - s between samples (s <= 31), so a 150 bp read would join samples
/// only for k below about 90.
fn sample_dense(seq: &[u8], k: usize) -> Vec<Sample> {
    let mut out = Vec::with_capacity(seq.len().saturating_sub(k) + 1);
    let mut rc = Vec::with_capacity(k);
    let mut run = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        run = if matches!(b, b'A' | b'C' | b'G' | b'T') {
            run + 1
        } else {
            0
        };
        if run >= k {
            let pos = i + 1 - k;
            let km = &seq[pos..=i];
            rc.clear();
            rc.extend(km.iter().rev().map(|&c| match c {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            }));
            let (hf, hr) = (hash_bytes(km), hash_bytes(&rc));
            out.push((hf.min(hr), hf <= hr, pos as u32));
        }
    }
    out
}

#[derive(Default, Serialize)]
pub struct AssembleReport {
    pub cleaning_audit_only: bool,
    /// Conditional pre-clean allele diagnosis, and original-read phases for opt-in runs.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pooled_or_heteroplasmic: Option<serde_json::Value>,
    /// Experimental dense-read bubble protection; threshold relative to graph node depth.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub experimental_deep_bubble_fraction: Option<f64>,
    /// Original-read support for structural junctions hidden by the long-k backbone.
    /// Absent for the dense short-read graph, whose reads cannot span these contexts.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub junction_rescue: Option<crate::junctions::JunctionReport>,
    pub k: usize,
    /// Automatic k attempts in order, with their occurrence-based node depths.
    pub k_tried: Vec<(usize, f64)>,
    /// Read-record filter depth for each matching attempt in k_tried. Null uses its occurrence depth.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub k_filter_depths: Vec<Option<f64>>,
    /// Automatic k found no k deep enough on the reads given, so it self-corrected them and
    /// assembled these (see `run_auto_k`); `k_tried` then lists both ladders.
    pub corrected_reads: Option<String>,
    /// Automatic k was too shallow and self-correction kept too little: the graph is of the reads
    /// as they are, so a homopolymer run's length is whichever call its few reads' k-mers kept
    /// (`run` polishes such molecules' runs, `hp_polish`).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub uncorrected_shallow: bool,
    pub s: usize,
    pub reads: u64,
    pub bases: u64,
    pub sampled_kmers: u64,
    pub distinct_nodes: usize,
    pub min_count: u32,
    pub min_count_auto: bool,
    /// Typical node depth in k-mer occurrences, used by graph cleaning.
    pub node_depth: f64,
    /// Read-record support depth used by automatic k and automatic min_count when applicable
    /// in the sparse base-coordinate graph. This is capped at occurrence depth. Each record counts
    /// separately, including records with the same molecule identifier.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub filter_depth: Option<f64>,
    pub nodes_kept: usize,
    pub edges_kept: usize,
    pub cleaning: CleanStats,
    /// FASTA of every unitig `clean` removed, with its rule, round, length and depth.
    pub cleaning_audit: String,
    /// Dead ends reconnected through k-mers the reads agree on (see `rescue_gaps`).
    pub rescue: RescueStats,
    /// Dead ends joined by an exact overlap shorter than k - 1 (dense mode), or one found
    /// nowhere else in the graph (long reads; see `join_dead_ends`).
    pub overlap_joins: usize,
    /// Dense mode: gaps between dead ends filled by a local k = 31 assembly (see `fill_gaps`).
    pub gaps_filled: usize,
    /// Bases moved into branching unitigs by repeat-boundary normalization.
    pub boundary_bp_moved: usize,
    /// Links whose overlap was trimmed from the side that has no other link (now 0M).
    pub links_blunted: usize,
    /// Links still written with an overlap (both ends branch).
    pub links_with_overlap: usize,
    pub unitigs: usize,
    /// Unitigs whose last node continues into their first (a closed circle).
    pub circular_unitigs: usize,
    pub links: usize,
    pub total_length: usize,
    pub n50: usize,
    pub longest: usize,
    pub elapsed_seconds: f64,
    pub peak_rss_mb: Option<f64>,
}

impl AssembleReport {
    fn auto_k_depth(&self) -> f64 {
        self.filter_depth.unwrap_or(self.node_depth)
    }
}

struct Unitig {
    nodes: Vec<(ONode, u32)>, // oriented node and the distance from the previous one
    circular: bool,
    /// For a circle, the distance from the last node back to the first (else 0).
    close: u32,
}

fn flip(o: ONode) -> ONode {
    (o.0, !o.1)
}

type Adj = [Vec<(ONode, u32)>];
type AdjList = Vec<Vec<(ONode, u32)>>;
/// Canonical link between unitig ends ((from, forward?), (to, forward?)) and its overlap in bp.
type ULink = (((usize, bool), (usize, bool)), usize);
/// Unitig end walked forward (true) or reverse (false).
type OEnd = (usize, bool);
/// Link seen from one end: (oriented unitig at the other end, overlap).
type OLink = ((usize, bool), usize);

fn live_succ(adj: &Adj, alive: &[bool], o: ONode) -> Vec<(ONode, u32)> {
    adj[2 * o.0 + o.1 as usize]
        .iter()
        .copied()
        .filter(|(n, _)| alive[n.0])
        .collect()
}

/// Maximal non-branching runs of live nodes.
fn compact(adj: &Adj, alive: &[bool]) -> Vec<Unitig> {
    let n = alive.len();
    // The unique successor of `o` when it also has `o` as its unique predecessor.
    let extend = |o: ONode| -> Option<(ONode, u32)> {
        match live_succ(adj, alive, o).as_slice() {
            [(m, d)] if m.0 != o.0 && live_succ(adj, alive, flip(*m)).len() == 1 => Some((*m, *d)),
            _ => None,
        }
    };
    let mut visited = vec![false; n];
    let mut unitigs = Vec::new();
    for i in (0..n).filter(|&i| alive[i]) {
        if visited[i] {
            continue;
        }
        let mut start: ONode = (i, true);
        let mut circular = false;
        let mut guard = 0;
        while let Some((pn, _)) = extend(flip(start)) {
            let prev = flip(pn);
            if prev.0 == i {
                circular = true;
                break;
            }
            start = prev;
            guard += 1;
            if guard > n {
                break;
            }
        }
        let mut path = vec![(start, 0u32)];
        visited[start.0] = true;
        let mut cur = start;
        let mut close = 0;
        while let Some((m, d)) = extend(cur) {
            if m == start {
                circular = true;
                close = d;
                break;
            }
            if visited[m.0] {
                break;
            }
            visited[m.0] = true;
            path.push((m, d));
            cur = m;
        }
        unitigs.push(Unitig {
            nodes: path,
            circular,
            close,
        });
    }
    unitigs
}

/// Links between unitig ends, one per adjacency.
fn unitig_links(adj: &Adj, alive: &[bool], unitigs: &[Unitig], k: usize) -> Vec<ULink> {
    // oriented node -> (unitig, unitig orientation) when leaving / entering the unitig there
    let mut leave: FxHashMap<ONode, (usize, bool)> = FxHashMap::default();
    let mut enter: FxHashMap<ONode, (usize, bool)> = FxHashMap::default();
    for (u, t) in unitigs.iter().enumerate() {
        let (head, tail) = (t.nodes[0].0, t.nodes[t.nodes.len() - 1].0);
        leave.insert(tail, (u, true));
        leave.insert(flip(head), (u, false));
        enter.insert(head, (u, true));
        enter.insert(flip(tail), (u, false));
    }
    let mut links = std::collections::BTreeSet::new();
    for (sl, succs) in adj.iter().enumerate() {
        let a: ONode = (sl / 2, sl % 2 == 1);
        if !alive[a.0] {
            continue;
        }
        for &(b, d) in succs.iter().filter(|(b, _)| alive[b.0]) {
            if let (Some(&from), Some(&to)) = (leave.get(&a), enter.get(&b)) {
                let rc = ((to.0, !to.1), (from.0, !from.1));
                let key = if (from, to) <= rc { (from, to) } else { rc };
                links.insert((key, k - d as usize));
            }
        }
    }
    links.into_iter().collect()
}

/// Whether the unitigs leading into `u` rejoin what lies beyond it by another route of at most
/// `budget` bp that avoids `u`: then `u` is a detour (a bubble arm, simple or nested). "Beyond"
/// is everything reachable from `u`'s exits within `budget`, not just the exits: an error arm is
/// often several unitigs (it branches again, e.g. into a second copy of a nearby repeat), and its
/// first unitig's exits are themselves error pieces that rejoin the true path a step later.
fn has_detour(
    u: usize,
    out: &FxHashMap<(usize, bool), Vec<(usize, bool)>>,
    len: &[usize],
    budget: usize,
) -> bool {
    let next = |o: (usize, bool)| out.get(&o).map(Vec::as_slice).unwrap_or(&[]);
    // Oriented unitigs reachable from `from` avoiding u, each with the cheapest cost of getting
    // there: the length of the unitigs passed on the way (not its own, so a long unitig where
    // the arms rejoin is still reached), at most `budget`.
    let reach = |from: &[(usize, bool)]| {
        let mut seen: FxHashMap<(usize, bool), usize> = FxHashMap::default();
        let mut stack: Vec<(usize, bool)> = Vec::new();
        for &o in from.iter().filter(|o| o.0 != u) {
            seen.insert(o, 0);
            stack.push(o);
        }
        while let Some(cur) = stack.pop() {
            let cost = seen[&cur] + len[cur.0];
            if cost > budget {
                continue;
            }
            for &nx in next(cur) {
                if nx.0 != u && seen.get(&nx).map_or(true, |&c| cost < c) {
                    seen.insert(nx, cost);
                    stack.push(nx);
                }
            }
        }
        seen
    };
    let beyond = reach(next((u, true)));
    if beyond.is_empty() {
        return false;
    }
    // entering u forward means leaving a predecessor p with p -> u+, i.e. flip of out[(u, -)]
    let entries: Vec<(usize, bool)> = next((u, false)).iter().map(|&(v, f)| (v, !f)).collect();
    // the entries themselves are where the arms split, not part of the other route
    let around: Vec<(usize, bool)> = entries
        .iter()
        .flat_map(|&e| next(e).iter().copied())
        .filter(|o| o.0 != u)
        .collect();
    reach(&around).keys().any(|o| beyond.contains_key(o))
}

/// Move sequence that every unitig entering a node carries into that node.
///
/// In a sparse graph a repeat's node holds only the sampled k-mers wholly inside the repeat; the
/// unitigs entering it end with up to ~k bases of the repeat each, joined by short overlaps. So
/// the branch point sits inside the repeat and the repeat's start is duplicated in every entry.
/// When all entries of a node end continue only into it, the bases they share just before the
/// node (aligned at the node's start, i.e. leaving out each entry's own overlap) move from each
/// entry into the node: every overlap stays valid, every walk spells the same sequence, and the
/// branch point moves to where the entries really diverge. Both
/// orientations of every unitig are visited, so exits are handled as the entries of the flip.
fn normalize_boundaries(seqs: &mut [Vec<u8>], links: &[ULink]) -> usize {
    let oriented = |s: &[u8], f: bool| if f { s.to_vec() } else { revcomp(s) };
    let mut out: FxHashMap<(usize, bool), Vec<OLink>> = FxHashMap::default();
    // largest overlap of any link touching each unitig: it must stay longer than that
    let mut max_ov = vec![0usize; seqs.len()];
    for &((a, b), ov) in links {
        out.entry(a).or_default().push((b, ov));
        out.entry((b.0, !b.1)).or_default().push(((a.0, !a.1), ov));
        max_ov[a.0] = max_ov[a.0].max(ov);
        max_ov[b.0] = max_ov[b.0].max(ov);
    }
    let mut moved = 0;
    for _ in 0..10 {
        let mut changed = false;
        for v in 0..seqs.len() {
            for vf in [true, false] {
                // entries of (v, vf): p with p -> (v, vf), i.e. flips of the exits of (v, !vf)
                let preds: Vec<OLink> = out
                    .get(&(v, !vf))
                    .map(|x| x.iter().map(|&(q, ov)| ((q.0, !q.1), ov)).collect())
                    .unwrap_or_default();
                if preds.len() < 2 {
                    continue;
                }
                let mut ids: Vec<usize> = preds.iter().map(|(q, _)| q.0).collect();
                ids.sort_unstable();
                ids.dedup();
                if ids.len() != preds.len()
                    || ids.contains(&v)
                    || preds
                        .iter()
                        .any(|(q, _)| out.get(q).map_or(0, Vec::len) != 1)
                {
                    continue;
                }
                // Each entry reaches `ov` bases into the node; align the entries at the node's
                // start by leaving those bases out, then take the suffix they all share.
                let qs: Vec<Vec<u8>> = preds
                    .iter()
                    .map(|&(q, ov)| {
                        let x = oriented(&seqs[q.0], q.1);
                        x[..x.len().saturating_sub(ov)].to_vec()
                    })
                    .collect();
                // keep at least half of every entry, and every entry longer than the overlaps
                // at its other end (an entry may lose bases at both ends)
                let cap = qs
                    .iter()
                    .zip(&preds)
                    .map(|(x, &(q, _))| {
                        (x.len() / 2).min(seqs[q.0].len().saturating_sub(max_ov[q.0] + 1))
                    })
                    .min()
                    .unwrap_or(0);
                let mut shift = 0;
                while shift < cap
                    && qs
                        .iter()
                        .all(|x| x[x.len() - 1 - shift] == qs[0][qs[0].len() - 1 - shift])
                {
                    shift += 1;
                }
                if shift == 0 {
                    continue;
                }
                // Moving the shared bases keeps every overlap valid: an entry that loses them
                // still ends with the node's (new) first `ov` bases.
                let head = qs[0][qs[0].len() - shift..].to_vec();
                for &((q, qf), _) in &preds {
                    let seq = &mut seqs[q];
                    if qf {
                        seq.truncate(seq.len() - shift);
                    } else {
                        seq.drain(..shift);
                    }
                }
                if vf {
                    let mut new = head;
                    new.extend_from_slice(&seqs[v]);
                    seqs[v] = new;
                } else {
                    seqs[v].extend_from_slice(&revcomp(&head));
                }
                moved += shift;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    moved
}

/// Rewrite overlapping links as 0M where one side has no other link.
///
/// The overlap of a link a -> b is sequence both a's end and b's start carry. When a's end has
/// no other link, those bases leave a (else, when b's start has no other link, they leave b):
/// every walk spells the same sequence and the break falls where the sequences diverge, which
/// after boundary normalization is the repeat's edge. Links whose two ends both branch keep
/// their overlap (trimming either side would break its other links).
fn blunt_links(seqs: &mut [Vec<u8>], links: &[ULink]) -> (Vec<ULink>, usize) {
    let mut degree: FxHashMap<(usize, bool), usize> = FxHashMap::default();
    // largest overlap of any link touching each segment: a trimmed segment must stay longer
    // than the overlaps its other links still need
    let mut max_ov = vec![0usize; seqs.len()];
    for &((a, b), ov) in links {
        *degree.entry(a).or_default() += 1;
        *degree.entry((b.0, !b.1)).or_default() += 1;
        max_ov[a.0] = max_ov[a.0].max(ov);
        max_ov[b.0] = max_ov[b.0].max(ov);
    }
    let mut out = Vec::with_capacity(links.len());
    let mut blunted = 0;
    for &((a, b), ov) in links {
        if ov == 0 || (a.0 == b.0 && a != b) {
            // a hairpin (a segment joined to its own reverse complement) keeps its overlap
            out.push(((a, b), ov));
            continue;
        }
        if degree[&a] == 1 && seqs[a.0].len() > ov + max_ov[a.0] {
            // leaving a at its right end when a is forward: its last `ov` bases go
            let seq = &mut seqs[a.0];
            if a.1 {
                seq.truncate(seq.len() - ov);
            } else {
                seq.drain(..ov);
            }
        } else if degree[&(b.0, !b.1)] == 1 && seqs[b.0].len() > ov + max_ov[b.0] {
            // entering b at its left end when b is forward: its first `ov` bases go
            let seq = &mut seqs[b.0];
            if b.1 {
                seq.drain(..ov);
            } else {
                seq.truncate(seq.len() - ov);
            }
        } else {
            out.push(((a, b), ov));
            continue;
        }
        blunted += 1;
        out.push(((a, b), 0));
    }
    (out, blunted)
}

/// Links between dead ends that overlap exactly by `min_ov..=max_ov` bases, when each is the
/// other's only longest match. A de Bruijn graph joins unitigs only through k - 1 bases; where
/// the k-mers across a junction are missing (short reads thin out over a hard stretch:
/// Nipponbare 153.9 kb, two unitigs sharing 84 bp at k 127) the two ends still share a shorter
/// stretch. The two ends of one unitig may join (a circle); one end to itself may not.
///
/// With `unique`, the shared stretch must occur nowhere else in the graph (either strand) than
/// at the two ends it joins: a stretch found elsewhere too is a repeat, and an overlap within a
/// repeat does not say which copy continues. That, not the overlap's length, keeps a short
/// overlap from being a false join, so long-read (sparse) mode joins from `GAP_K` bases on.
fn join_dead_ends(
    seqs: &[Vec<u8>],
    links: &[ULink],
    circular: &[bool],
    min_ov: usize,
    max_ov: usize,
    unique: bool,
) -> Vec<ULink> {
    let mut used: FxHashSet<(usize, bool)> = FxHashSet::default();
    for &((a, b), _) in links {
        used.insert(a); // right end of a.0 when a.1
        used.insert((b.0, !b.1)); // left end of b.0 when b.1
    }
    let oriented = |o: (usize, bool)| -> Vec<u8> {
        if o.1 {
            seqs[o.0].clone()
        } else {
            revcomp(&seqs[o.0])
        }
    };
    // leaving (u, f) uses u's right end when f; entering (v, f) uses v's left end when f
    let exits: Vec<(usize, bool)> = (0..seqs.len())
        .filter(|&u| !circular[u] && seqs[u].len() > min_ov)
        .flat_map(|u| [(u, true), (u, false)])
        .filter(|&e| !used.contains(&e))
        .collect();
    // every overlap of at least min_ov bases starts with the entry's first min_ov bases
    let entries: Vec<((usize, bool), Vec<u8>)> = exits
        .iter()
        .map(|&e| {
            let y = (e.0, !e.1); // the entry through the same dead end
            (y, oriented(y))
        })
        .collect();
    let mut by_head: FxHashMap<&[u8], Vec<usize>> = FxHashMap::default();
    for (i, (_, sy)) in entries.iter().enumerate() {
        by_head.entry(&sy[..min_ov]).or_default().push(i);
    }
    // best entry of every dead exit: (overlap, entry), None when tied
    type BestEntry = Option<(usize, (usize, bool))>;
    let mut best: FxHashMap<(usize, bool), BestEntry> = FxHashMap::default();
    for &x in &exits {
        let sx = oriented(x);
        let mut top: Option<(usize, (usize, bool))> = None;
        let mut tied = false;
        // longest first: an overlap of l bases starts at sx.len() - l
        let longest = max_ov.min(sx.len() - 1);
        for l in (min_ov..=longest).rev() {
            let st = sx.len() - l;
            let Some(cands) = by_head.get(&sx[st..st + min_ov]) else {
                continue;
            };
            for &i in cands {
                let (y, sy) = &entries[i];
                if y.0 == x.0 && y.1 != x.1 {
                    continue; // back into the end it leaves by
                }
                if l >= sy.len() || sx[st..] != sy[..l] {
                    continue;
                }
                match top {
                    None => top = Some((l, *y)),
                    Some((_, z)) if z != *y => tied = true,
                    Some(_) => {}
                }
            }
            if top.is_some() {
                break; // every shorter overlap loses to this one
            }
        }
        best.insert(x, if tied { None } else { top });
    }
    let mut out: BTreeSet<ULink> = BTreeSet::new();
    for (&x, &b) in &best {
        let Some((l, y)) = b else { continue };
        // mutual: the reverse walk from y's end comes back to x's end
        let back = best.get(&(y.0, !y.1)).copied().flatten();
        if back.map(|(_, z)| (z.0, !z.1)) != Some(x) {
            continue;
        }
        if unique && occurrences(seqs, &oriented(y)[..l], 2) > 2 {
            continue; // a repeat: found at more places than the two ends it would join
        }
        let rc = ((y.0, !y.1), (x.0, !x.1));
        let key = if (x, y) <= rc { (x, y) } else { rc };
        out.insert((key, l));
    }
    out.into_iter().collect()
}

/// Places where `pat` or its reverse complement occurs in `seqs`, counted up to `cap + 1`.
/// Matches starting within `SLIP` bases of the previous one in the same sequence are one place:
/// a stretch that begins or ends in a homopolymer also matches a base or two to the side
/// (Pseudognaphalium luteoalbum, half of the HiFi run: the 51 bp two dead ends shared matched
/// the exit at three offsets in a row, counted as three places, so the join of a circle that
/// 274 independent reads cross was refused as a repeat).
fn occurrences(seqs: &[Vec<u8>], pat: &[u8], cap: usize) -> usize {
    const SLIP: usize = 4;
    let rc = revcomp(pat);
    let mut n = 0;
    for s in seqs {
        let mut last: Option<usize> = None;
        for (i, w) in s.windows(pat.len()).enumerate() {
            if w != pat && w != rc.as_slice() {
                continue;
            }
            if last.map_or(true, |j| i - j > SLIP) {
                n += 1;
                if n > cap {
                    return n;
                }
            }
            last = Some(i);
        }
    }
    n
}

/// Small k of the local assembly across a gap.
const GAP_K: usize = 31;
/// Bases at each dead end whose k-mers select the reads of the local assembly.
const GAP_WINDOW: usize = 150;
/// Longest stretch a gap fill may add (dense mode).
const GAP_MAX: usize = 600;
/// Longest stretch a gap fill may add between long-read dead ends: within one read's span.
const LONG_GAP_MAX: usize = 10_000;

fn canonical_small(kmer: &[u8]) -> Option<u64> {
    CanonicalKmers::new(kmer, kmer.len()).next().map(|(_, h)| h)
}

/// Dense mode: fill the gaps left between dead ends where no k-mer of the graph's k reached
/// the count threshold (short reads thin out over a hard stretch: Salvia at ~150x, k 77, lost
/// two ~50 bp stretches whose ends do not overlap). The reads touching a dead end's last
/// `GAP_WINDOW` bases are read again and assembled locally at k = 31: from each dead exit the
/// walk takes the one solid next base (or one at least 3x as common as the next best) until it
/// runs into the start of another dead end, whose first bases it must then spell. A gap found
/// from both of its ends is filled once, and an end claimed by two gaps by neither. The fill
/// extends the exit's unitig; the link to the entry overlaps by what the walk shares with it.
///
/// Long reads (sparse mode) leave such gaps too, at low depth: where every read differs from the
/// others somewhere in a stretch (HiFi homopolymer lengths), no k-mer of the graph's k = 1001
/// reaches the count threshold although the stretch is spanned. The Triglochin mitochondrion
/// (~20x) stayed a linear 219.9 kb unitig, its 810 bp closing stretch spanned by 21 reads whose
/// copies differ by a few bases (809-816 bp); Thuidium (~14x) likewise across 2,375 bp. There
/// the walk takes the most common next base (`dominance` 1: strictly more reads than the next
/// best), the reads' consensus, over up to `max_fill` bases.
fn fill_gaps(
    seqs: &mut [Vec<u8>],
    links: &mut Vec<ULink>,
    circular: &[bool],
    inputs: &[PathBuf],
    max_fill: usize,
    dominance: u32,
) -> Result<usize> {
    let mut used: FxHashSet<(usize, bool)> = FxHashSet::default();
    for &((a, b), _) in links.iter() {
        used.insert(a);
        used.insert((b.0, !b.1));
    }
    let exits: Vec<(usize, bool)> = (0..seqs.len())
        .filter(|&u| !circular[u] && seqs[u].len() >= GAP_K)
        .flat_map(|u| [(u, true), (u, false)])
        .filter(|&e| !used.contains(&e))
        .collect();
    if exits.len() < 2 {
        return Ok(0);
    }
    let oriented = |seqs: &[Vec<u8>], o: (usize, bool)| -> Vec<u8> {
        if o.1 {
            seqs[o.0].clone()
        } else {
            revcomp(&seqs[o.0])
        }
    };
    // tails of the dead exits select the reads; heads of the dead entries are the targets
    let mut anchors: FxHashSet<u64> = FxHashSet::default();
    type End = (usize, bool);
    let mut targets: FxHashMap<Vec<u8>, Option<(End, usize)>> = FxHashMap::default();
    for &x in &exits {
        let sx = oriented(seqs, x);
        let tail = &sx[sx.len().saturating_sub(GAP_WINDOW)..];
        anchors.extend(CanonicalKmers::new(tail, GAP_K).map(|(_, h)| h));
        let y = (x.0, !x.1); // the entry through the same dead end
        let sy = oriented(seqs, y);
        let head = &sy[..GAP_WINDOW.min(sy.len())];
        for p in 0..=head.len() - GAP_K {
            let e = targets
                .entry(head[p..p + GAP_K].to_vec())
                .or_insert(Some((y, p)));
            if *e != Some((y, p)) {
                *e = None; // the same 31-mer at two entries: not a target
            }
        }
    }
    // reads touching a dead end, and their k-mer counts
    let (rx, reader) = read_batches(inputs);
    let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
    for batch in rx {
        let hits: Vec<Vec<u64>> = batch
            .par_iter()
            .filter_map(|r| {
                let seq = r.seq.to_ascii_uppercase();
                let km: Vec<u64> = CanonicalKmers::new(&seq, GAP_K).map(|(_, h)| h).collect();
                km.iter().any(|h| anchors.contains(h)).then_some(km)
            })
            .collect();
        for km in hits {
            for h in km {
                *counts.entry(h).or_default() += 1;
            }
        }
    }
    reader.join().expect("reader thread panicked")?;
    let count = |kmer: &[u8]| {
        canonical_small(kmer)
            .and_then(|h| counts.get(&h).copied())
            .unwrap_or(0)
    };

    // (exit, entry, bases added, overlap with the entry)
    let mut fills: Vec<(End, End, Vec<u8>, usize)> = Vec::new();
    for &x in &exits {
        let sx = oriented(seqs, x);
        let tail = &sx[sx.len().saturating_sub(GAP_WINDOW)..];
        let mut tc: Vec<u32> = tail.windows(GAP_K).map(&count).collect();
        tc.sort_unstable();
        let solid = (tc.get(tc.len() / 2).copied().unwrap_or(0) / 5).max(2);
        let mut ext: Vec<u8> = sx[sx.len() - GAP_K..].to_vec();
        let mut added = Vec::new();
        let found = loop {
            if added.len() >= max_fill {
                break None;
            }
            let cur = &ext[ext.len() - (GAP_K - 1)..];
            let mut cands: Vec<(u32, u8)> = b"ACGT"
                .iter()
                .map(|&b| {
                    let mut km = cur.to_vec();
                    km.push(b);
                    (count(&km), b)
                })
                .filter(|&(c, _)| c >= solid)
                .collect();
            cands.sort_unstable_by(|a, b| b.cmp(a));
            let next = match cands.as_slice() {
                [] => break None,
                [only] => only.1,
                [first, second, ..] if first.0 >= dominance * second.0 && first.0 > second.0 => {
                    first.1
                }
                _ => break None,
            };
            ext.push(next);
            added.push(next);
            let last = &ext[ext.len() - GAP_K..];
            if let Some(&Some((y, p))) = targets.get(last) {
                if y == (x.0, !x.1) {
                    break None; // back into its own end
                }
                // the walk must spell the entry's first p + 31 bases
                let sy = oriented(seqs, y);
                let joined = [sx.as_slice(), added.as_slice()].concat();
                let ov = p + GAP_K;
                if joined.len() > ov && joined[joined.len() - ov..] == sy[..ov] {
                    break Some((y, ov));
                }
                break None;
            }
        };
        if let Some((y, ov)) = found {
            fills.push((x, y, added, ov));
        }
    }
    // one fill per gap (it is found from both ends) and per dead end
    let mut per_end: FxHashMap<(usize, bool), usize> = FxHashMap::default();
    for &(x, y, _, _) in &fills {
        *per_end.entry(x).or_default() += 1;
        *per_end.entry((y.0, !y.1)).or_default() += 1;
    }
    let mut done: FxHashSet<((usize, bool), (usize, bool))> = FxHashSet::default();
    let mut filled = 0;
    for (x, y, added, ov) in fills {
        let rc = ((y.0, !y.1), (x.0, !x.1));
        if done.contains(&rc) {
            continue;
        }
        // each end at most twice: once from its own walk, once from its partner's
        if per_end[&x] > 2 || per_end[&(y.0, !y.1)] > 2 {
            continue;
        }
        done.insert((x, y));
        if x.1 {
            seqs[x.0].extend_from_slice(&added);
        } else {
            let mut v = revcomp(&added);
            v.extend_from_slice(&seqs[x.0]);
            seqs[x.0] = v;
        }
        let key = if (x, y) <= rc { (x, y) } else { rc };
        links.push((key, ov));
        filled += 1;
    }
    Ok(filled)
}

#[derive(Default, Serialize)]
pub struct RescueStats {
    pub rounds: usize,
    /// Dead-end pairs reconnected.
    pub gaps: usize,
    /// Below-threshold k-mers taken back to do so.
    pub nodes: usize,
}

/// An edge between two kept nodes is kept when its reads reach `min_count` or this fraction of
/// the shallower node's count. A node count is the number of error-free observations of one
/// long word, the edge count those of two consecutive words, so a real junction can fall under
/// an absolute node cutoff chosen to exclude low-depth background (Schoenoplectus WGS at
/// min_count 80: repeat exits with 61-76 reads between nodes of ~130 were lost). The same
/// relative rule, 0.35 of the smaller node coverage, is the arc filter of Syncasm (Oatk 1.0,
/// `make_syncmer_graph`, `min_a_cov_f`). It only adds edges between nodes already kept.
pub const ARC_FRACTION: f64 = 0.35;
/// The relative rule never keeps an edge fewer reads show than the automatic min_count's floor.
pub const ARC_MIN_READS: u32 = 3;

// Node occurrence count, canonical sequence, and supporting read-record count.
type GraphNode = (u32, Vec<u8>, u32);

/// Graph over the kept k-mers: edges between kept nodes seen `min_count` times or
/// `ARC_FRACTION` of the shallower node's count, plus `extra`.
/// Returns the node hashes (index = node id), adjacency and the number of edges kept.
fn build_graph(
    keep: &FxHashSet<u64>,
    nodes: &FxHashMap<u64, GraphNode>,
    edges: &FxHashMap<EdgeKey, u32>,
    extra: &[EdgeKey],
    min_count: u32,
) -> (Vec<u64>, AdjList, usize) {
    let mut ids: Vec<u64> = keep.iter().copied().collect();
    ids.sort_unstable();
    let index: FxHashMap<u64, usize> = ids.iter().enumerate().map(|(i, &h)| (h, i)).collect();
    let mut adj: Vec<Vec<(ONode, u32)>> = vec![Vec::new(); 2 * ids.len()];
    let slot = |o: ONode| 2 * o.0 + o.1 as usize;
    let mut kept: Vec<(ONode, ONode, u32)> = edges
        .iter()
        .filter(|(&(a, b, _), &c)| {
            c >= min_count
                || (c >= ARC_MIN_READS
                    && keep.contains(&a.0)
                    && keep.contains(&b.0)
                    && c as f64 >= ARC_FRACTION * nodes[&a.0].0.min(nodes[&b.0].0) as f64)
        })
        .map(|(&e, _)| e)
        .chain(extra.iter().copied())
        .filter_map(|(a, b, d)| Some(((*index.get(&a.0)?, a.1), (*index.get(&b.0)?, b.1), d)))
        .collect();
    kept.sort_unstable();
    kept.dedup();
    let mut edges_kept = 0;
    for (a, b, d) in kept {
        adj[slot(a)].push((b, d));
        if (flip(b), flip(a)) != (a, b) {
            // not its own reverse complement (a hairpin), so the other strand is a second arc
            adj[slot(flip(b))].push((flip(a), d));
        }
        edges_kept += 1;
    }
    for v in &mut adj {
        v.sort_unstable();
        v.dedup();
    }
    (ids, adj, edges_kept)
}

/// Reconnect dead ends: for each unitig end with no link that some read leaves by, and a dead
/// entry that the read later reaches, take the run of sampled k-mers the read shows between
/// them. The most frequent run per dead exit, if at least two reads show it exactly, is
/// returned as (hash, canonical strand?, read position) steps from exit to entry. These are the
/// places where no k-mer reached the count threshold (e.g. a long homopolymer called
/// differently by most reads) but a group of reads still agrees.
type RunCounts = FxHashMap<Vec<Sample>, usize>;

fn rescue_gaps(
    ids: &[u64],
    unitigs: &[Unitig],
    links: &[ULink],
    read_samples: &[Vec<Sample>],
    k: usize,
) -> Vec<Vec<Sample>> {
    const MAX_SPAN: u32 = 30_000;
    let mut linked: FxHashSet<(usize, bool)> = FxHashSet::default();
    for &((a, b), _) in links {
        linked.insert(a); // leaves unitig a.0 at its right end when a.1
        linked.insert((b.0, !b.1)); // enters b.0 at its left end when b.1
    }
    // dead exits and entries as oriented k-mers (hash, strand) in walk direction
    let mut exits: FxHashSet<(u64, bool)> = FxHashSet::default();
    let mut entries: FxHashSet<(u64, bool)> = FxHashSet::default();
    for (u, t) in unitigs.iter().enumerate() {
        if t.circular {
            continue;
        }
        let (head, tail) = (t.nodes[0].0, t.nodes[t.nodes.len() - 1].0);
        if !linked.contains(&(u, true)) {
            exits.insert((ids[tail.0], tail.1));
            entries.insert((ids[tail.0], !tail.1));
        }
        if !linked.contains(&(u, false)) {
            exits.insert((ids[head.0], !head.1));
            entries.insert((ids[head.0], head.1));
        }
    }
    if exits.is_empty() {
        return Vec::new();
    }
    let live: FxHashSet<u64> = unitigs
        .iter()
        .flat_map(|t| t.nodes.iter().map(|&((i, _), _)| ids[i]))
        .collect();
    // dead exit -> k-mer run to a dead entry -> reads showing it
    let mut runs: FxHashMap<(u64, bool), RunCounts> = FxHashMap::default();
    for samples in read_samples {
        let len = samples.last().map_or(0, |s| s.2) + k as u32;
        let backward: Vec<Sample> = samples
            .iter()
            .rev()
            .map(|&(h, f, pos)| (h, !f, len - k as u32 - pos))
            .collect();
        for walk in [samples.as_slice(), backward.as_slice()] {
            for (i, &(h, f, pos)) in walk.iter().enumerate() {
                if !exits.contains(&(h, f)) {
                    continue;
                }
                for (j, &(h2, f2, pos2)) in walk.iter().enumerate().skip(i + 1) {
                    if pos2 - pos > MAX_SPAN {
                        break;
                    }
                    if entries.contains(&(h2, f2)) {
                        // the two ends may be one unitig's: closing it into a circle
                        let chain = &walk[i..=j];
                        if chain.windows(2).all(|w| ((w[1].2 - w[0].2) as usize) < k) {
                            // positions relative to the exit so identical runs compare equal
                            let rel: Vec<Sample> =
                                chain.iter().map(|&(a, b, q)| (a, b, q - pos)).collect();
                            *runs.entry((h, f)).or_default().entry(rel).or_default() += 1;
                        }
                        break;
                    }
                    if live.contains(&h2) {
                        // back in the graph somewhere other than a dead end: not a gap
                        break;
                    }
                }
            }
        }
    }
    let mut out = Vec::new();
    let mut used_entries: FxHashSet<(u64, bool)> = FxHashSet::default();
    let mut exit_keys: Vec<(u64, bool)> = runs.keys().copied().collect();
    exit_keys.sort_unstable();
    for key in exit_keys {
        let cands = &runs[&key];
        let (best, n) = cands
            .iter()
            .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
            .map(|(c, &n)| (c.clone(), n))
            .expect("non-empty");
        let last = best[best.len() - 1];
        // the reverse direction of the same gap is found from the other dead end: take it once
        let back = (last.0, !last.1);
        if n >= 2 && !used_entries.contains(&(last.0, last.1)) && !used_entries.contains(&back) {
            used_entries.insert((last.0, last.1));
            used_entries.insert((best[0].0, !best[0].1));
            out.push(best);
        }
    }
    out
}

#[derive(Default, Serialize)]
pub struct CleanStats {
    pub rounds: usize,
    pub tips_removed: usize,
    pub bubbles_popped: usize,
    /// Repeated cleaning-round proposals retained by the experimental depth guard.
    pub experimental_protected_bubble_proposals: usize,
    /// Low-depth proposals with an exact, mitochondrial-flanked MTPT thread.
    #[serde(skip_serializing_if = "is_zero_usize")]
    pub mtpt_protected_proposals: usize,
    /// Non-plastid tips retained by multiple original-read flank witnesses.
    #[serde(skip_serializing_if = "is_zero_usize")]
    pub read_backed_tips_retained: usize,
    pub isolated_removed: usize,
    /// Unitigs of components whose deepest unitig is below 30% of the genome's depth.
    pub shallow_component_removed: usize,
    /// Unitigs of components with no unitig reaching min(4k, 1 kb) and no circle (see
    /// `clean`).
    pub fragmented_component_removed: usize,
    /// Shallow arms spelling the same bases as the deeper way beside them (near copies: NUMTs,
    /// minor alleles), removed whatever their length (see `clean`).
    pub variant_arms_removed: usize,
    /// Bases of those arms beyond their shared overlap.
    pub variant_arm_bp: usize,
    /// Dead-end branches no deeper than a NUMT's reads (see `clean`), and their bases.
    pub numt_branches_removed: usize,
    pub numt_branch_bp: usize,
    /// Isolated circles shorter than k: tandem arrays whose length the graph cannot tell
    /// (e.g. a 62 bp nuclear satellite), removed (see `clean`).
    pub tandem_circles: Vec<TandemCircle>,
}

/// A removed tandem array: its repeat unit as the circle spells it.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct TandemCircle {
    pub period: usize,
    pub depth: f64,
    pub unit: String,
}

/// Word length and least share of an arm's words found in the deeper way beside it for the arm
/// to be a near copy of that way (see `clean`): one difference per 100 bp still leaves ~85%.
const VARIANT_W: usize = 15;
const VARIANT_SHARE: f64 = 0.8;
/// An arm at least this share of the node depth is the molecule's own sequence, not a near copy
/// (see `clean`): a NUMT's reads are the nucleus's, a minor allele is under half the molecule's.
/// Beside a tandem array the deeper way is the array, as deep as it has copies: Sarcophaga
/// caerulescens (PMAT2 benchmark) has a 455 bp unit 6.5 times in its control region, at 195
/// against a node depth of 61; the 1001-mer leading from the array into the rest of the
/// mitochondrion, at 43, spells about a copy of the unit and was removed as a near copy, and
/// the 21.2 kb mitochondrion stayed a linear 18.9 kb.
const VARIANT_OWN_DEPTH: f64 = 0.5;
/// Unitigs looked at for the deeper way's return to the junction (`clean`, `returns_to`): an
/// array of units shorter than k is one looping unitig, of longer ones a few.
const VARIANT_LOOP_UNITIGS: usize = 8;

/// A dead-end branch no deeper than this many times the nuclear share of the node depth is the
/// nuclear flank of a NUMT (see `clean`).
pub const NUMT_BRANCH_FOLD: f64 = 1.5;

/// The longest a NUMT's nuclear flank can be as a dead end, in mean read lengths of the reads
/// assembled: the flank holds what reads of the nuclear copy reach beyond the stretch it shares
/// with the organelle, a read's length from where they start in it, and one more where a later
/// recruitment round took reads that overlap those. A longer dead end at that depth is the
/// organelle's own sequence where its depth falls below the nuclear share, as in a hybrid whose
/// nuclear depth is several haplotypes': Musa (DToL HiFi, recruited reads 14.1 kb on average,
/// nucleus 46x by read medians against 24x by k-mers, mitochondrion 116x) lost 3.5 Mb of
/// mitochondrion as numt_branch dead ends of 33-532 kb, every one 100 % identical to its
/// reference (OZ185503) over its whole length, at depths 30-50 against a removal depth of 59;
/// its real NUMT flanks were 4-29 kb at depths 11-16.
pub const NUMT_BRANCH_MAX_READS: f64 = 2.0;

/// The first `want` bases (or all) of an oriented unitig, spelled from its k-mers.
fn unitig_prefix(t: &Unitig, kmers: &[&[u8]], k: usize, forward: bool, want: usize) -> Vec<u8> {
    let n = t.nodes.len();
    let mut seq: Vec<u8> = Vec::new();
    for i in 0..n {
        // walking a reversed unitig, node j follows node j + 1 at node j + 1's distance
        let (j, d) = if forward {
            (i, t.nodes[i].1)
        } else {
            (n - 1 - i, if i == 0 { 0 } else { t.nodes[n - i].1 })
        };
        let o = t.nodes[j].0;
        let km = if o.1 == forward {
            kmers[o.0].to_vec()
        } else {
            revcomp(kmers[o.0])
        };
        seq.extend_from_slice(if i == 0 { &km } else { &km[k - d as usize..] });
        if seq.len() >= want {
            break;
        }
    }
    seq
}

/// Share of `a`'s `VARIANT_W`-mers that occur in `b`.
fn shared_share(a: &[u8], b: &[u8]) -> f64 {
    fn words(s: &[u8]) -> impl Iterator<Item = u64> + '_ {
        s.windows(VARIANT_W).filter_map(|w| {
            w.iter().try_fold(0u64, |acc, &c| {
                let v = match c {
                    b'A' | b'a' => 0,
                    b'C' | b'c' => 1,
                    b'G' | b'g' => 2,
                    b'T' | b't' => 3,
                    _ => return None,
                };
                Some(acc << 2 | v)
            })
        })
    }
    let set: FxHashSet<u64> = words(b).collect();
    let (mut hit, mut all) = (0usize, 0usize);
    for w in words(a) {
        all += 1;
        hit += set.contains(&w) as usize;
    }
    if all == 0 {
        0.0
    } else {
        hit as f64 / all as f64
    }
}

/// Effective reference depth for `shallow_component`: if `--depth-reference` seed nodes lock
/// onto a >=2x repeat while >=75% of non-fragmented unitig length above `0.30 * depth` still stands
/// below `0.60 * depth`, use that 1x unitig length-weighted median instead of purging 1x contigs.
/// Used only for high-error long reads (`AssembleParams::high_error`, PacBio CLR); every other
/// read type keeps the plain node depth.
fn shallow_reference_depth(
    dp: &[f64],
    len: &[usize],
    remove: &[bool],
    fragmented: usize,
    depth: f64,
) -> f64 {
    let mut long_units: Vec<(f64, usize)> = dp
        .iter()
        .zip(len.iter())
        .zip(remove.iter())
        .filter(|((_, &l), &rem)| !rem && l >= fragmented)
        .map(|((&d, &l), _)| (d, l))
        .filter(|&(d, _)| d >= 0.30 * depth)
        .collect();
    if long_units.is_empty() {
        return depth;
    }
    long_units.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let total_bp: usize = long_units.iter().map(|&(_, l)| l).sum();
    if total_bp == 0 {
        return depth;
    }
    let mut acc = 0usize;
    let mut p50 = depth;
    let mut p75 = depth;
    let mut got50 = false;
    for &(d, l) in &long_units {
        acc += l;
        if !got50 && acc * 2 >= total_bp {
            p50 = d;
            got50 = true;
        }
        if acc * 4 >= total_bp * 3 {
            p75 = d;
            break;
        }
    }
    if p75 < 0.60 * depth { depth.min(p50) } else { depth }
}
fn is_zero_usize(n: &usize) -> bool { *n == 0 }

/// Shortest tip or bubble arm the diagnostic MTPT cleaning guard (`assemble graph
/// --mtpt-plastid`) considers, and the mitochondrial flank its read witness must carry.
/// Off in `ovasm run`: on Alnus glutinosa it kept 12 proposals and broke the graph.
const MTPT_GUARD_MIN_BP: usize = 1_000;
const MTPT_GUARD_FLANK_BP: usize = 1_000;

/// One round of graph cleaning on unitigs; returns how many unitigs were removed.
///
/// Sequencing errors that recur in a minority of reads leave three shapes: short dead ends
/// (tips), short detours that rejoin the main path nearby (bubbles, simple or nested) and short
/// or shallow isolated pieces. Each is removed only when clearly shallower than its surroundings. Real
/// recombination joins distant parts of the genome and does not rejoin nearby, so it forms none
/// of these shapes. Near copies of the organelle sequence (NUMTs, minor alleles) leave arms of any
/// length that spell what the deeper way beside them spells; recombination leads into different
/// sequence, so the comparison tells them apart.
///
/// A NUMT longer than a read also leaves a dead end: reads of the nuclear copy run from sequence
/// that is the organelle's into the nuclear flank beside it, at the nuclear depth. Given the
/// nuclear share of the organelle's depth (`numt_depth`, that share of the node depth times
/// `NUMT_BRANCH_FOLD`), a dead-end branch off a junction where a deeper way goes on, no deeper
/// than that and no longer than `NUMT_BRANCH_MAX_READS` mean read lengths (`numt_max_len`), goes. The Medicago truncatula A17 mitochondrion (623x, nucleus
/// 84x: 13.5%) kept a 4,732 bp dead end at 12% of its depth off a junction whose other way had
/// 166 reads against its 19; its reads run from the mitochondrion into sequence like neither its
/// reference (NC_029641) nor its plastid, uneven and 2-5 times the mitochondrion's depth along
/// the whole library, as a nuclear repeat is. A molecule's end where recruitment stopped is no
/// branch, and stays.
#[allow(clippy::too_many_arguments)]
fn clean(
    unitigs: &[Unitig],
    links: &[ULink],
    count: &[u32],
    k: usize,
    depth: f64,
    kmers: &[&[u8]],
    alive: &mut [bool],
    stats: &mut CleanStats,
    audit: &mut Vec<CleanEvent>,
    keep_short_isolated: bool,
    numt_depth: Option<f64>,
    numt_max_len: Option<usize>,
    deep_bubble_fraction: Option<f64>,
    high_error: bool,
    mtpt: Option<&MtptReadSupport<'_>>,
    pooled: Option<(bool, PooledPhaseInput<'_>, &mut Option<serde_json::Value>)>,
) -> Result<usize> {
    let n = unitigs.len();
    let len: Vec<usize> = unitigs
        .iter()
        .map(|t| k + t.nodes[1..].iter().map(|(_, d)| *d as usize).sum::<usize>())
        .collect();
    let dp: Vec<f64> = unitigs
        .iter()
        .map(|t| t.nodes.iter().map(|(o, _)| count[o.0] as f64).sum::<f64>() / t.nodes.len() as f64)
        .collect();
    // neighbours at each end: [left, right]
    let mut nb: Vec<[Vec<usize>; 2]> = vec![[Vec::new(), Vec::new()]; n];
    for &(((a, af), (b, bf)), _) in links {
        nb[a][af as usize].push(b); // leaves a at its right end when a is forward
        nb[b][(!bf) as usize].push(a); // enters b at its left end when b is forward
    }
    for e in &mut nb {
        for side in e.iter_mut() {
            side.sort_unstable();
            side.dedup();
        }
    }
    // An error touches every k-mer over ~2k bp, and syncmer sampling can add up to k - s on each
    // side, so an error bubble or tip spans up to ~4k.
    // oriented unitig -> oriented unitigs it continues into
    let mut out: FxHashMap<(usize, bool), Vec<(usize, bool)>> = FxHashMap::default();
    for &(((a, af), (b, bf)), _) in links {
        out.entry((a, af)).or_default().push((b, bf));
        out.entry((b, !bf)).or_default().push((a, !af));
    }
    let mut ov: FxHashMap<(OEnd, OEnd), usize> = FxHashMap::default();
    for &(((a, af), (b, bf)), o) in links {
        ov.insert(((a, af), (b, bf)), o);
        ov.insert(((b, !bf), (a, !af)), o);
    }
    let mut phased_branches = FxHashMap::default();
    if let Some((dense, input, report)) = pooled {
        let view = pooled::View {
            unitigs, kmers, k, lengths: &len, depths: &dp, genome_depth: depth,
            edges: &out, overlaps: &ov,
        };
        if let Some(assessment) = pooled::inspect(&view, dense, input)? {
            *report = Some(assessment.report);
            phased_branches = assessment.branches;
        }
    }
    let short = 4 * k;
    // reference depth never below half the genome's depth
    let floor = 0.5 * depth;
    // The deepest of several ways on from a unitig end is never an error to remove: at a site
    // where systematic errors split the reads several ways (ONT homopolymers), the true branch
    // can hold barely half the reads, fall below half a repeat neighbour's depth and would
    // otherwise go in the same round as its error siblings, breaking the path. One such end is
    // enough (at its other end the true branch may compete with a repeat, which is deeper), but
    // an end with no rival does not count: an error branch is often the sole way into the short
    // piece where it rejoins.
    // Only one way is the deepest: at low depth the two lengths of a homopolymer that splits the
    // reads evenly often hold exactly equal counts (Tibet-0 at 150x: 11 and 11 against ~45 on
    // either side), and protecting both would leave the bubble standing. Ties go to more k-mer
    // observations, then to the lower index (the same way at both ends of a bubble).
    let mass: Vec<u64> = unitigs
        .iter()
        .map(|t| t.nodes.iter().map(|(o, _)| count[o.0] as u64).sum())
        .collect();
    let mut strongest_at = vec![false; n];
    for succ in out.values().filter(|s| s.len() > 1) {
        let top = succ.iter().map(|&(v, _)| v).max_by(|&x, &y| {
            dp[x]
                .total_cmp(&dp[y])
                .then(mass[x].cmp(&mass[y]))
                .then(y.cmp(&x))
        });
        if let Some(v) = top {
            strongest_at[v] = true;
        }
    }
    let mut remove = vec![false; n];
    let mut why = vec![""; n];
    for u in 0..n {
        if let Some(&keep) = phased_branches.get(&u) {
            if !keep {
                remove[u] = true;
                why[u] = "pooled_secondary_allele";
                stats.bubbles_popped += 1;
            }
            continue;
        }
        let [l, r] = &nb[u];
        // Joined only to itself (a hairpin or self-loop, e.g. a (CG)n run that is its own
        // reverse complement): as isolated as a unitig with no links. A circle closed on itself
        // is compacted as `circular` and stays.
        let alone = l.iter().chain(r).all(|&v| v == u);
        match (l.is_empty() || alone, r.is_empty() || alone) {
            (true, true) => {
                let t = &unitigs[u];
                // A circle shorter than k is a tandem array with a unit shorter than k: no
                // molecule, and its length is not in the graph. Recruitment pulls in nuclear
                // satellites this way (Altai-5, Est-1: a 62 bp unit at half the organelle
                // depth, absent from the published mitogenome and plastome). The smallest
                // plant mitochondrial plasmids are over 1 kb, so real circles stay.
                let period = if t.circular {
                    t.nodes[1..].iter().map(|(_, d)| *d as usize).sum::<usize>() + t.close as usize
                } else {
                    usize::MAX
                };
                if period < k {
                    remove[u] = true;
                    why[u] = "tandem_circle";
                    let unit = unitig_prefix(t, kmers, k, true, period);
                    let circle = TandemCircle {
                        period,
                        depth: dp[u],
                        unit: String::from_utf8_lossy(&unit[..period.min(unit.len())]).into_owned(),
                    };
                    if !stats.tandem_circles.contains(&circle) {
                        stats.tandem_circles.push(circle);
                    }
                } else if !t.circular
                    && (dp[u] < 0.25 * depth || (len[u] < 2 * k && !keep_short_isolated))
                {
                    remove[u] = true;
                    why[u] = "isolated";
                    stats.isolated_removed += 1;
                }
            }
            (true, false) | (false, true) => {
                let side = if l.is_empty() { r } else { l };
                let strongest = side.iter().map(|&v| dp[v]).fold(floor, f64::max);
                if len[u] < short && dp[u] < 0.5 * strongest && !strongest_at[u] {
                    remove[u] = true;
                    why[u] = "tip";
                    stats.tips_removed += 1;
                } else if numt_depth.is_some_and(|d| dp[u] <= d)
                    && numt_max_len.is_none_or(|m| len[u] <= m)
                    && !strongest_at[u]
                    && !unitigs[u].circular
                    && out.values().any(|s| s.len() > 1 && s.iter().any(|&(v, _)| v == u))
                {
                    // one of several ways on from a junction, the others deeper (it is not the
                    // strongest there), and as shallow as a nuclear copy's reads
                    remove[u] = true;
                    why[u] = "numt_branch";
                    stats.numt_branches_removed += 1;
                    stats.numt_branch_bp += len[u];
                }
            }
            (false, false) => {
                let around = l.iter().chain(r).map(|&v| dp[v]).fold(floor, f64::max);
                // An arm shorter than 2k differs from its sibling in a few bases that reads
                // cannot place it by (ONT splits a homopolymer about half and half): unless it is
                // the deepest way on somewhere, it goes whatever its depth.
                if len[u] < short
                    && (dp[u] < 0.5 * around || len[u] < 2 * k)
                    && !strongest_at[u]
                    && has_detour(u, &out, &len, len[u] + 2 * k)
                {
                    if deep_bubble_fraction.is_some_and(|f| dp[u] >= f * depth) {
                        // A high-depth short allele can be real; retention does not certify
                        // organelle origin and can also retain systematic errors or NUMTs.
                        stats.experimental_protected_bubble_proposals += 1;
                    } else {
                        remove[u] = true;
                        why[u] = "bubble";
                        stats.bubbles_popped += 1;
                    }
                }
            }
        }
    }
    // A shallow arm that spells the bases of the deeper way beside it is a near copy of that
    // sequence: a NUMT recruited with the organelle reads (Col-0's chromosome 2 copy is ~99.9%
    // identical and, at ~0.1x the mitochondrial depth, sits at the min_count threshold) or a
    // minor allele. Its length is where the copy's differences happen to fall, far beyond an
    // error's 4k; a real alternative, such as a recombining repeat's other exit, leads into
    // different flanking sequence. It goes whatever its length, and is counted. An arm as deep
    // as the molecule's own sequence is no near copy, whatever the deeper way (`VARIANT_OWN_DEPTH`).
    let deepest_of = |succ: &[(usize, bool)], skip: usize| {
        succ.iter()
            .filter(|o| o.0 != skip)
            .copied()
            .max_by(|x, y| dp[x.0].total_cmp(&dp[y.0]))
    };
    // Whether the way `start` leads back to the junction `to` within a few unitigs: the deeper way
    // is then a loop the arm leaves (a tandem array and the way out of it), not a sequence the arm
    // runs beside. Without it every arm from half the node depth was kept, and where the node depth
    // is low the near copies stayed: Ganoderma resinaceum (PMAT2 benchmark, node depth 5 from the
    // protein seeds, the median of its nodes 9), 28 unitigs and 2 molecules became 61 and 27.
    let returns_to = |start: OEnd, to: OEnd| {
        let mut seen: Vec<OEnd> = vec![start];
        let mut i = 0;
        while i < seen.len() && seen.len() <= VARIANT_LOOP_UNITIGS {
            let cur = seen[i];
            i += 1;
            if cur == to {
                return true;
            }
            for &nx in out.get(&cur).map(|s| s.as_slice()).unwrap_or(&[]) {
                if !seen.contains(&nx) {
                    seen.push(nx);
                }
            }
        }
        seen[i..].contains(&to)
    };
    let mut junctions: Vec<(&OEnd, &Vec<OEnd>)> = out.iter().filter(|(_, s)| s.len() > 1).collect();
    junctions.sort_unstable_by_key(|(from, _)| **from);
    for (&from, succ) in junctions {
        let Some(best) = deepest_of(succ, usize::MAX) else {
            continue;
        };
        for &arm in succ {
            let u = arm.0;
            if u == best.0
                || remove[u]
                || strongest_at[u]
                || phased_branches.contains_key(&u)
                || unitigs[u].circular
                || dp[u] >= 0.5 * dp[best.0]
                || (dp[u] >= VARIANT_OWN_DEPTH * depth && returns_to(best, from))
            {
                continue;
            }
            let a = unitig_prefix(&unitigs[u], kmers, k, arm.1, usize::MAX);
            let a = &a[ov[&(from, arm)].min(a.len())..];
            if a.len() < 2 * VARIANT_W {
                continue;
            }
            // the deeper way, followed through its deepest continuations for as long as the arm
            let want = a.len() + a.len() / 10 + 100;
            let mut b: Vec<u8> = Vec::new();
            let (mut prev, mut cur) = (from, best);
            for _ in 0..16 {
                let need = want - b.len() + ov[&(prev, cur)];
                let s = unitig_prefix(&unitigs[cur.0], kmers, k, cur.1, need);
                b.extend_from_slice(&s[ov[&(prev, cur)].min(s.len())..]);
                if b.len() >= want {
                    break;
                }
                match out.get(&cur).and_then(|s| deepest_of(s, u)) {
                    Some(nx) => (prev, cur) = (cur, nx),
                    None => break,
                }
            }
            b.truncate(want);
            if shared_share(a, &b) >= VARIANT_SHARE {
                remove[u] = true;
                why[u] = "variant_arm";
                stats.variant_arms_removed += 1;
                stats.variant_arm_bp += a.len();
            }
        }
    }
    let mut comp: Vec<usize> = (0..n).collect();
    fn root(c: &mut [usize], mut x: usize) -> usize {
        while c[x] != x {
            c[x] = c[c[x]];
            x = c[x];
        }
        x
    }
    for &(((a, _), (b, _)), _) in links {
        let (ra, rb) = (root(&mut comp, a), root(&mut comp, b));
        comp[ra] = rb;
    }
    let mut deepest: FxHashMap<usize, f64> = FxHashMap::default();
    // longest unitig of each component, or usize::MAX when it holds a circle
    let mut longest: FxHashMap<usize, usize> = FxHashMap::default();
    for (u, &d) in dp.iter().enumerate() {
        let r = root(&mut comp, u);
        let e = deepest.entry(r).or_insert(0.0);
        *e = e.max(d);
        let l = longest.entry(r).or_insert(0);
        *l = (*l).max(if unitigs[u].circular {
            usize::MAX
        } else {
            len[u]
        });
    }
    // A component with no unitig of some length is a tangle of a high-copy nuclear repeat or
    // low-complexity sequence: only unique sequence compacts into long unitigs, and an
    // organelle molecule, even a small plasmid, has some. (Nipponbare short reads, k 127: 25
    // such components, longest unitig <= 251 bp, none of it mitochondrial; every organelle
    // component of the benchmarks has one of >= 60 kb.)
    let fragmented = (4 * k).min(1000);
    let shallow_ref_depth = if high_error {
        shallow_reference_depth(&dp, &len, &remove, fragmented, depth)
    } else {
        depth
    };
    for u in 0..n {
        let r = root(&mut comp, u);
        if remove[u] || unitigs[u].circular {
            continue;
        }
        if deepest[&r] < 0.3 * shallow_ref_depth {
            remove[u] = true;
            why[u] = "shallow_component";
            stats.shallow_component_removed += 1;
        } else if longest[&r] < fragmented {
            remove[u] = true;
            why[u] = "fragmented_component";
            stats.fragmented_component_removed += 1;
        }
    }
    if let Some(support) = mtpt {
        let mut queries = Vec::new();
        for u in (0..n).filter(|&u| remove[u] && matches!(why[u], "tip" | "bubble") && len[u] >= MTPT_GUARD_MIN_BP) {
            let seq = unitig_prefix(&unitigs[u], kmers, k, true, len[u]);
            let shares_plastid = mostly_plastid(&seq, support.plastid);
            if support.original_mito_tips {
                if why[u] != "tip" || shares_plastid { continue; }
            } else if !shares_plastid { continue; }
            for (&(from, to), &overlap) in &ov {
                if to.0 != u || from.0 == u || remove[from.0] || overlap >= seq.len() { continue; }
                if support.original_mito_tips
                    && (dp[from.0] < 0.60 * depth || seq.len() - overlap < 500)
                {
                    continue;
                }
                let flank = unitig_prefix(&unitigs[from.0], kmers, k, !from.1, overlap + MTPT_GUARD_FLANK_BP);
                if flank.len() <= overlap || !diagnostic_markers(&flank[overlap..], support.plastid) { continue; }
                if support.original_mito_tips && flank.len() - overlap < MTPT_GUARD_FLANK_BP {
                    continue;
                }
                let mut span = revcomp(&flank);
                if to.1 { span.extend(&seq[overlap..]); }
                else { span.extend(&revcomp(&seq)[overlap..]); }
                queries.push((u, span));
            }
        }
        for u in support.witnesses(&queries)? {
            remove[u] = false;
            match why[u] {
                "tip" => stats.tips_removed -= 1,
                "bubble" => stats.bubbles_popped -= 1,
                _ => unreachable!("only tip and bubble proposals have MTPT witnesses"),
            }
            if support.original_mito_tips {
                stats.read_backed_tips_retained += 1;
            } else {
                stats.mtpt_protected_proposals += 1;
            }
        }
    }
    let mut removed = 0;
    for (u, t) in unitigs.iter().enumerate().filter(|&(u, _)| remove[u]) {
        for (o, _) in &t.nodes {
            alive[o.0] = false;
        }
        removed += 1;
        audit.push(CleanEvent {
            nodes: t
                .nodes
                .iter()
                .map(|(o, _)| hash_bytes(kmers[o.0]))
                .collect(),
            round: stats.rounds,
            rule: why[u],
            length: len[u],
            depth: dp[u],
            neighbours: [nb[u][0].len(), nb[u][1].len()],
            sequence: unitig_prefix(t, kmers, k, true, usize::MAX),
        });
    }
    Ok(removed)
}

/// One unitig removed by `clean`: kept so a lost region can be traced to the rule that removed
/// it. Lengths and sequence are in the graph's own coordinates (compressed runs in HPC).
pub(crate) struct CleanEvent {
    nodes: Vec<u64>,
    round: usize,
    rule: &'static str,
    length: usize,
    depth: f64,
    neighbours: [usize; 2],
    sequence: Vec<u8>,
}

fn write_clean_audit(path: &Path, audit: &[CleanEvent], audit_only: bool) -> Result<()> {
    let mut text = String::new();
    for (i, e) in audit.iter().enumerate() {
        writeln!(
            text,
            ">c{i} rule={} round={} length={} depth={:.1} left_links={} right_links={} action={}
{}",
            e.rule,
            e.round,
            e.length,
            e.depth,
            e.neighbours[0],
            e.neighbours[1],
            if audit_only {
                "proposed_retained"
            } else {
                "removed"
            },
            std::str::from_utf8(&e.sequence)?
        )?;
    }
    fs::write(path, text)?;
    Ok(())
}

/// k values tried by `run_auto_k`, largest first.
pub const K_LADDER: [usize; 8] = [1001, 701, 501, 351, 251, 201, 151, 101];
/// Node depth a k must reach to be taken by `run_auto_k`.
pub const AUTO_K_NODE_DEPTH: f64 = 22.0;

/// Node depth under which the automatic node threshold may be 2 instead of 3 (`build`).
const LOW_DEPTH_NODES: f64 = 8.0;
/// Node depth under which it may be 1. At 4-5x a node seen by two reads is missing wherever two
/// of the two or three reads there carry an error in its k-mer; HiFi errors are rare enough that
/// the k-mers seen once are mostly true, and cleaning removes the error tips. Canis lupus
/// mitochondrion from the 11 reads (75 kb) the PMAT2 benchmark's 10 Mb yield: at k 201-701 one
/// circular 16.7 kb unitig with a threshold of 1 (PMAT2: 16,720 bp), two to four pieces of
/// 9.8-14.9 kb with 2.
const VERY_LOW_DEPTH_NODES: f64 = 6.0;

/// (open ends, unitigs, longer total, larger k): smaller is better.
type LadderScore = (usize, usize, std::cmp::Reverse<usize>, std::cmp::Reverse<usize>);

/// Unitigs a deep graph may have for its open ends to send the ladder further down. Organelle
/// graphs of a few unitigs with an open end are a broken circle; large graphs keep the k their
/// depth chose (their open ends are mostly removed branches, and a smaller k merges repeats).
pub const OPEN_END_MAX_UNITIGS: usize = 4;
/// Node threshold of the second ladder for a small graph still open (`run_auto_k_cleaning`): a
/// stretch present in a fraction of the copies (an optional intron, say) stays under a tenth of the
/// node depth at every k. Rhizosphaera kalkhoffii: open at every k at the automatic 11-20, one
/// circular 44,388 bp unitig at k 201 with 3.
const OPEN_END_MIN_COUNT: u32 = 3;

/// The k to assemble at, from the k tried (`scored`): where the node depth did not choose one (no
/// k reached the target) or the chosen graph is small and open, the k with the fewest open ends,
/// then the fewest unitigs, the longest, the largest. Rhizosphaera kalkhoffii mitochondrion (PMAT2
/// benchmark, 604 reads at about 106x): k 1001 lost a 10.5 kb stretch under its node threshold and
/// gave one open 33.8 kb unitig, k 201 one circular 44,388 bp unitig (PMAT2: 44,388 bp).
/// Platycnemis pennipes (about 18x, no k at the target): the smallest k, 101, gave three unitigs and
/// a 14.9 kb representative, k 1001 a closed two-unitig graph of 17.2 kb (PMAT2: 17,361 bp).
///
/// Where the node depth did choose, a larger k tried on the way down still wins when its graph is
/// small and closed (at most `OPEN_END_MAX_UNITIGS` unitigs, no open end), if it scores better than the chosen
/// graph and holds `CLOSED_SAME_SEQUENCE` of the longest graph tried: the
/// node-depth target stands in for a graph that does not fall apart, and a closed graph shows that
/// directly, while a smaller k than needed merges short repeats. Apamea monoglypha (PMAT2 benchmark,
/// 36 reads): one closed graph of 3 unitigs at k 251, 201 and 151, node depth 18-21 by the seeds,
/// below the target 22 that k 101 reached with 6 unitigs and two linear pieces (the count-weighted
/// median, 22 at k 151, had stopped there: one circle, 100% of the reference).
fn ladder_choice(scored: &[(LadderScore, usize)], last: &AssembleReport, target: f64) -> Option<usize> {
    let last_score = scored.iter().find(|x| x.1 == last.k).map(|x| x.0);
    let small_and_open = last.unitigs <= OPEN_END_MAX_UNITIGS && last_score.is_some_and(|x| x.0 > 0);
    if last.auto_k_depth() >= target && !small_and_open {
        let longest = scored.iter().map(|x| x.0 .2 .0).max().unwrap_or(0) as f64;
        return scored
            .iter()
            .filter(|x| {
                x.0 .0 == 0
                    && x.0 .1 <= OPEN_END_MAX_UNITIGS
                    && x.0 .2 .0 as f64 >= CLOSED_SAME_SEQUENCE * longest
            })
            .min_by_key(|x| x.0)
            .filter(|x| last_score.is_some_and(|l| x.0 < l))
            .map(|x| x.1);
    }
    scored.iter().min_by_key(|x| x.0).map(|x| x.1)
}

/// Share of the longest graph tried that a closed small graph must hold to be the same sequence
/// (`ladder_choice`): the k tried differ by a few k-mer overlaps per unitig (Apamea monoglypha:
/// 15,667-15,767 bp at k 251-101); a closed loop of one repeat holds a small part.
const CLOSED_SAME_SEQUENCE: f64 = 0.9;

/// Unitig ends of a GFA without a link.
pub fn open_ends(gfa: &Path) -> usize {
    let Ok(text) = fs::read_to_string(gfa) else {
        return 0;
    };
    let mut ends: FxHashSet<(String, bool)> = FxHashSet::default();
    let mut used: FxHashSet<(String, bool)> = FxHashSet::default();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f.first() {
            Some(&"S") if f.len() > 1 => {
                ends.insert((f[1].to_string(), false));
                ends.insert((f[1].to_string(), true));
            }
            // L a o1 b o2: a's right end when o1 is +, b's left end when o2 is +
            Some(&"L") if f.len() > 4 => {
                used.insert((f[1].to_string(), f[2] == "+"));
                used.insert((f[3].to_string(), f[4] != "+"));
            }
            _ => {}
        }
    }
    ends.difference(&used).count()
}

/// Assemble at the largest k of `K_LADDER` whose node depth reaches `AUTO_K_NODE_DEPTH`, or at
/// the smallest if none does.
///
/// A node is a k-mer seen error-free, and a HiFi read gives one over 1001 bp only about a third
/// of the time, so the node depth at k = 1001 is about a third of the read depth: enough at
/// Nipponbare's (node depth 226), not at 30x, where the graph falls apart (Zou cohort, 12
/// accessions thinned: one circle in 2/12 at k = 1001, 12/12 at k = 251). A shorter k sees
/// more error-free k-mers but resolves fewer repeats on its own (Nipponbare at 501: 10-14 of
/// 16 junctions, at 1001: 16), and too short merges short repeats (k = 101 at 30x: 10/12), so
/// k drops only as far as the depth demands. Across 15-30x the accessions came out as one
/// circle once the node depth reached about 22. Each k tried is a fresh pass over the reads,
/// cheap at the depths that need it.
///
/// When even k = 101 stays under the target (about 20x and less), the reads are self-corrected
/// (`ovasm assemble correct` with its defaults) and the ladder is climbed again on the corrected reads,
/// written next to the graph (`<out>.corrected.fa`, named in the report). Correction makes a
/// read's k-mers error-free over longer stretches, which is what the node depth lacks there; at
/// higher depth it can only lose detail, so it is not used (12 Zou accessions thinned: one
/// circle within 10 bp in 9/12 at 15x and 12/12 at 20x with correction, 8 and 11 without; at
/// 30x 12/12 without, 11 with).
pub fn run_auto_k(
    inputs: Vec<PathBuf>,
    s: usize,
    min_count: Option<u32>,
    min_count_fraction: Option<f64>,
    target: f64,
    out_gfa: &Path,
    out_json: &Path,
) -> Result<AssembleReport> {
    run_auto_k_with_context(
        inputs,
        s,
        min_count,
        min_count_fraction,
        target,
        out_gfa,
        out_json,
        None,
    )
}

pub fn run_auto_k_with_context(
    inputs: Vec<PathBuf>,
    s: usize,
    min_count: Option<u32>,
    min_count_fraction: Option<f64>,
    target: f64,
    out_gfa: &Path,
    out_json: &Path,
    context: Option<&Path>,
) -> Result<AssembleReport> {
    run_auto_k_cleaning(
        inputs,
        s,
        min_count,
        min_count_fraction,
        target,
        out_gfa,
        out_json,
        context,
        false,
        None,
        None,
        false,
        None,
        PooledPhaseInput::Off,
    )
}

fn run_auto_k_cleaning(
    inputs: Vec<PathBuf>,
    s: usize,
    min_count: Option<u32>,
    min_count_fraction: Option<f64>,
    target: f64,
    out_gfa: &Path,
    out_json: &Path,
    context: Option<&Path>,
    cleaning_audit_only: bool,
    nuclear_share: Option<f64>,
    depth_reference: Option<&'static Path>,
    high_error: bool,
    mtpt: Option<&MtptReadSupport<'_>>,
    phase: PooledPhaseInput<'_>,
) -> Result<AssembleReport> {
    let run_backbone = |reads, params, out, report| {
        run_backbone_layout_guard(reads, params, out, report, Coordinates::Bases, None, mtpt, phase)
    };
    let ladder = |reads: &[PathBuf],
                  tried: &mut Vec<(usize, f64, Option<f64>)>|
     -> Result<AssembleReport> {
        let mut last = None;
        // Depth depends on the read set and k, even when the internal rescue fixes min_count.
        // Each raw or corrected ladder owns its own measurements.
        let mut filter_depth_by_k = FxHashMap::default();
        // every k tried, by (open ends, unitigs, longer, larger k): the choice when the node depth
        // does not make it (see `ladder_choice`)
        let mut scored: Vec<(LadderScore, usize)> = Vec::new();
        for (i, &k) in K_LADDER.iter().enumerate() {
            let r = run_backbone(
                reads.to_vec(),
                AssembleParams {
                    cleaning_audit_only,
                    k,
                    s,
                    min_count,
                    min_count_fraction,
                    nuclear_share, depth_reference: depth_reference, high_error,
                },
                out_gfa,
                out_json,
            )?;
            tried.push((k, r.node_depth, r.filter_depth));
            filter_depth_by_k.insert(k, r.filter_depth);
            let open = open_ends(out_gfa);
            if r.unitigs > 0 {
                scored.push((
                    (
                        open,
                        r.unitigs,
                        std::cmp::Reverse(r.total_length),
                        std::cmp::Reverse(k),
                    ),
                    k,
                ));
            }
            let deep = r.auto_k_depth() >= target;
            // a deep graph that is closed is done; a small deep graph with open ends goes on down
            // the ladder (a stretch under the threshold at this k breaks the circle)
            let done = (deep && (open == 0 || r.unitigs > OPEN_END_MAX_UNITIGS))
                || i + 1 == K_LADDER.len();
            last = Some(r);
            if done {
                break;
            }
        }
        let last = last.expect("the ladder is not empty");
        let initial_filter_depth = |k| {
            filter_depth_by_k
                .get(&k)
                .copied()
                .context("internal rescue needs depth from the initial attempt at this k")
        };
        let mut choice = ladder_choice(&scored, &last, target).map(|k| (k, min_count));
        let mut ran_low = false;
        // a small graph still open at the automatic threshold: a stretch of the organelle sits
        // under it at every k (OPEN_END_MIN_COUNT); the ladder again at that threshold, kept only
        // where it closes more ends
        let best = choice
            .and_then(|(k, _)| scored.iter().find(|x| x.1 == k))
            .or_else(|| scored.iter().find(|x| x.1 == last.k));
        if let Some(&(b, _)) = best {
            if b.0 > 0 && b.1 <= OPEN_END_MAX_UNITIGS && min_count.is_none() {
                let mut low = b;
                for &k in K_LADDER.iter() {
                    let r = run_backbone(
                        reads.to_vec(),
                        AssembleParams {
                            cleaning_audit_only,
                            k,
                            s,
                            min_count: Some(OPEN_END_MIN_COUNT),
                            min_count_fraction,
                            nuclear_share, depth_reference: depth_reference, high_error,
                        },
                        out_gfa,
                        out_json,
                    )?;
                    tried.push((k, r.node_depth, initial_filter_depth(k)?));
                    let open = open_ends(out_gfa);
                    let score = (
                        open,
                        r.unitigs,
                        std::cmp::Reverse(r.total_length),
                        std::cmp::Reverse(k),
                    );
                    if r.unitigs > 0 && score.0 < low.0 && score < low {
                        low = score;
                        choice = Some((k, Some(OPEN_END_MIN_COUNT)));
                    }
                }
                ran_low = true;
            }
        }
        // the second ladder overwrote the graph files: the choice is assembled again in any case
        match choice.or(ran_low.then_some((last.k, min_count))) {
            Some((k, mc)) if ran_low || k != last.k || mc != min_count => {
                eprintln!(
                    "[ovasm] k {k}{} gives the fewest open ends and unitigs of the k tried; assembling at it",
                    mc.map_or(String::new(), |m| format!(" (node threshold {m})"))
                );
                let mut r = run_backbone(
                    reads.to_vec(),
                    AssembleParams {
                        cleaning_audit_only,
                        k,
                        s,
                        min_count: mc,
                        min_count_fraction,
                        nuclear_share, depth_reference: depth_reference, high_error,
                    },
                    out_gfa,
                    out_json,
                )?;
                if ran_low && mc.is_some() {
                    r.filter_depth = initial_filter_depth(k)?;
                }
                tried.push((k, r.node_depth, r.filter_depth));
                Ok(r)
            }
            _ => Ok(last),
        }
    };
    let mut tried = Vec::new();
    let mut r = ladder(&inputs, &mut tried)?;
    if r.auto_k_depth() < target {
        let corrected = out_gfa.with_extension("corrected.fa");
        let correction = crate::correct::run(
            inputs.clone(),
            Vec::new(),
            &[17, 25],
            &[15, 21, 25],
            crate::correct::CorrectParams {
                k: 17,
                min_count: None,
                length_tolerance: 0.2,
                max_gap: 1000,
                max_steps: 20_000,
                keep_ends: false,
                relative: 0.0,
                peak_fraction: 0.3,
                local_depth: false,
                high_error,
            },
            &corrected,
            &out_gfa.with_extension("correct.json"),
        )?;
        let before = r.bases;
        // Correction can keep no read at all, and an empty FASTA is no input to the ladder
        // (PMAT2 benchmark, Limnoperna fortunei ERR9713993, its 0.13 Gbp random draw: 5
        // mitochondrial reads at ~2x, "solid >= 11 (1 k-mers)" at k 25 trimmed 99.5%, and the
        // run stopped on "cannot read assembly.corrected.fa: Failed to read the first two
        // bytes"). The original ladder has already written its graph.
        let kept_some = fs::metadata(&corrected).is_ok_and(|m| m.len() > 0)
            && correction.rounds.last().is_some_and(|round| round.reads_out > 0);
        let corrected_graph = if kept_some {
            Some(ladder(std::slice::from_ref(&corrected), &mut tried)?)
        } else {
            None
        };
        match corrected_graph {
            Some(mut rc) if 2 * rc.bases >= before => {
                rc.corrected_reads = Some(corrected.display().to_string());
                r = rc;
            }
            Some(_) => {
                // Correction needs depth for its solid k-mers: at about 5x it trimmed away what the
                // reads held (Canis lupus mitochondrion from 10 Mb of HiFi reads, the PMAT2 benchmark's
                // lowest-depth test: 11 reads, 75 kb -> 5 reads, 1.4 kb, no unitig). The uncorrected
                // reads' graph is the better one then.
                eprintln!(
                    "[ovasm] correction kept under half of the bases (too shallow to correct); assembling the reads as they are"
                );
                r = ladder(&inputs, &mut tried)?;
                r.uncorrected_shallow = true;
            }
            None => {
                eprintln!("[ovasm] correction kept no reads; retaining the original read graph");
                r.uncorrected_shallow = true;
            }
        }
    }
    add_junctions(&mut r, &inputs, out_gfa, context)?;
    if tried.iter().any(|&(_, _, filter)| filter.is_some()) {
        r.k_filter_depths = tried.iter().map(|&(_, _, filter)| filter).collect();
    }
    r.k_tried = tried.into_iter().map(|(k, depth, _)| (k, depth)).collect();
    if cleaning_audit_only {
        bind_cleaning_audit(out_gfa, &out_gfa.with_extension("cleaning.json"))?;
    }
    fs::write(out_json, serde_json::to_string_pretty(&r)?)?;
    Ok(r)
}

pub fn run(
    inputs: Vec<PathBuf>,
    p: AssembleParams,
    out_gfa: &Path,
    out_json: &Path,
) -> Result<AssembleReport> {
    run_with_context(inputs, p, out_gfa, out_json, None)
}

pub fn run_with_context(
    inputs: Vec<PathBuf>,
    p: AssembleParams,
    out_gfa: &Path,
    out_json: &Path,
    context: Option<&Path>,
) -> Result<AssembleReport> {
    run_with_context_guard(inputs, p, out_gfa, out_json, context, None, None, PooledPhaseInput::Off)
}

fn run_with_context_guard(
    inputs: Vec<PathBuf>, p: AssembleParams, out_gfa: &Path, out_json: &Path,
    context: Option<&Path>, deep_bubble_fraction: Option<f64>, mtpt: Option<&MtptReadSupport<'_>>,
    phase: PooledPhaseInput<'_>,
) -> Result<AssembleReport> {
    let mut r = run_backbone_layout_guard(inputs.clone(), p, out_gfa, out_json, Coordinates::Bases, deep_bubble_fraction, mtpt, phase)?;
    add_junctions(&mut r, &inputs, out_gfa, context)?;
    if p.cleaning_audit_only {
        bind_cleaning_audit(out_gfa, &out_gfa.with_extension("cleaning.json"))?;
    }
    fs::write(out_json, serde_json::to_string_pretty(&r)?)?;
    Ok(r)
}

/// Coordinates the one assembly engine builds its graph in. Homopolymer runs are an internal
/// encoding: reads are run-compressed for the backbone and every graph run length is restored
/// from original-read observations before the shared stages that follow. Graph k and lengths
/// inside the backbone are then counted in runs, never base-pair parameters reinterpreted.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Coordinates {
    Bases,
    HomopolymerRuns,
}

/// k, in homopolymer runs, when that encoding is requested without one.
pub const HPC_DEFAULT_K: usize = 1001;

pub(crate) fn bind_cleaning_audit(gfa: &Path, audit: &Path) -> Result<()> {
    let mut v: serde_json::Value = serde_json::from_str(&fs::read_to_string(audit)?)?;
    v["restored_graph_fingerprint"] = serde_json::json!(crate::unzip::graph_fingerprint(
        &crate::evidence::parse_gfa(gfa)?
    ));
    fs::write(audit, serde_json::to_string_pretty(&v)?)?;
    Ok(())
}

/// Shape statistics of a written GFA, in bases.
pub(crate) struct GraphShape {
    pub unitigs: usize,
    pub links: usize,
    pub links_with_overlap: usize,
    pub circular_unitigs: usize,
    pub total_length: usize,
    pub n50: usize,
    pub longest: usize,
}

pub(crate) fn graph_shape(gfa: &Path) -> Result<GraphShape> {
    let graph = crate::evidence::parse_gfa(gfa)?;
    let mut lengths: Vec<_> = graph.seqs.iter().map(Vec::len).collect();
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let total_length = lengths.iter().sum();
    let mut acc = 0;
    let n50 = lengths
        .iter()
        .find(|&&l| {
            acc += l;
            acc * 2 >= total_length
        })
        .copied()
        .unwrap_or(0);
    Ok(GraphShape {
        unitigs: lengths.len(),
        links: graph.links.len(),
        links_with_overlap: graph.overlaps.iter().filter(|&&x| x > 0).count(),
        circular_unitigs: graph.links.iter().filter(|(a, b)| a == b).count(),
        total_length,
        n50,
        longest: lengths.first().copied().unwrap_or(0),
    })
}

/// Shared engine stage after the backbone: original-read support for junctions hidden inside
/// long-k unitigs (see `junctions`), with optional whole-read nuclear context. Runs on the
/// base-sequence GFA in both coordinate encodings; `k` is in the backbone's own units.
pub(crate) fn restore_junctions(
    out_gfa: &Path,
    inputs: &[PathBuf],
    k: usize,
    s: usize,
    min_count: u32,
    coordinates: Coordinates,
    context: Option<&Path>,
) -> Result<Option<crate::junctions::JunctionReport>> {
    if s == 0 {
        if context.is_some() {
            bail!("whole-read nuclear context currently requires HiFi sparse assembly");
        }
        return Ok(None);
    }
    let graph = crate::evidence::parse_gfa(out_gfa)?;
    let context = context
        .map(|path| {
            crate::read_context::ReadContext::load(path, &graph, &crate::junctions::hifi_evidence())
        })
        .transpose()?;
    let mut report = crate::junctions::restore(
        out_gfa,
        inputs,
        k,
        s,
        min_count,
        coordinates == Coordinates::HomopolymerRuns,
        |read, a, b| match &context {
            Some(ctx) => ctx.nuclear_flanked(read, a, b),
            None => Ok(false),
        },
    )?;
    report.read_context = context.map(|ctx| ctx.summary);
    Ok(Some(report))
}

fn add_junctions(
    r: &mut AssembleReport,
    inputs: &[PathBuf],
    out_gfa: &Path,
    context: Option<&Path>,
) -> Result<()> {
    let started = Instant::now();
    let Some(report) = restore_junctions(
        out_gfa,
        inputs,
        r.k,
        r.s,
        r.min_count,
        Coordinates::Bases,
        context,
    )?
    else {
        return Ok(());
    };
    if report.retained_junctions > 0 {
        let g = graph_shape(out_gfa)?;
        r.total_length = g.total_length;
        r.unitigs = g.unitigs;
        r.longest = g.longest;
        r.links = g.links;
        r.links_with_overlap = g.links_with_overlap;
        r.circular_unitigs = g.circular_unitigs;
        r.n50 = g.n50;
    }
    r.elapsed_seconds += started.elapsed().as_secs_f64();
    r.junction_rescue = Some(report);
    Ok(())
}

/// What `run_engine` is asked to do. `k: None` picks k automatically, which is defined in
/// bases only (`K_LADDER`); homopolymer coordinates take k in runs (default `HPC_DEFAULT_K`).
/// `min_count: None` is decided by the backbone from node depth in either encoding.
pub struct EngineParams<'a> {
    pub cleaning_audit_only: bool,
    pub coordinates: Coordinates,
    pub k: Option<usize>,
    pub s: usize,
    pub min_count: Option<u32>,
    pub min_count_fraction: Option<f64>,
    pub nuclear_share: Option<f64>,
    /// `AssembleParams::depth_reference`.
    pub depth_reference: Option<&'static Path>,
    pub auto_k_depth: f64,
    pub context: Option<&'a Path>,
    pub experimental_deep_bubble_fraction: Option<f64>,
    /// `AssembleParams::high_error`.
    pub high_error: bool,
    pub mtpt: Option<&'a MtptReadSupport<'a>>,
}

/// The report of one engine run, in the encoding's existing JSON schema.
pub enum EngineReport {
    Bases(AssembleReport),
    HomopolymerRuns(crate::hpc::HpcReport),
}

/// The one assembly engine: one backbone (closed-syncmer graph, relative arc rule, audited
/// cleaning, read-agreed gap rescue), then the shared original-read junction stage. The
/// homopolymer encoding adds run compression before and run-length restoration after the
/// backbone; it is not a separate product or a statement about chromosome number.
pub fn run_engine(
    inputs: Vec<PathBuf>,
    p: EngineParams,
    out_gfa: &Path,
    out_json: &Path,
) -> Result<EngineReport> {
    run_engine_with_pooled(inputs, p, out_gfa, out_json, PooledPhaseInput::Off)
}

pub(crate) fn run_engine_with_pooled(
    inputs: Vec<PathBuf>,
    p: EngineParams,
    out_gfa: &Path,
    out_json: &Path,
    phase: PooledPhaseInput<'_>,
) -> Result<EngineReport> {
    if phase.enabled() && p.s != 0 && (p.cleaning_audit_only || p.coordinates != Coordinates::Bases) {
        bail!("pooled phasing requires active cleaning and a base-coordinate graph");
    }
    if let Some(fraction) = p.experimental_deep_bubble_fraction {
        if !matches!(p.coordinates, Coordinates::Bases) || p.s != 0 || p.cleaning_audit_only {
            bail!("experimental deep-bubble protection requires base coordinates, --s 0 and active cleaning");
        }
        if !(fraction > 0.0 && fraction <= 1.0) {
            bail!("experimental deep-bubble fraction must be in (0, 1]");
        }
        let k = match p.k {
            Some(k) => k,
            None => { let (k, median) = dense_k(&inputs)?; eprintln!("[ovasm] dense mode: median read length {median} bp, k {k}"); k }
        };
        let params = AssembleParams { cleaning_audit_only: false, k, s: p.s,
            min_count: p.min_count, min_count_fraction: p.min_count_fraction, nuclear_share: p.nuclear_share , depth_reference: p.depth_reference, high_error: p.high_error,};
        return run_with_context_guard(inputs, params, out_gfa, out_json, p.context, Some(fraction), p.mtpt, phase).map(EngineReport::Bases);
    }
    match p.coordinates {
        Coordinates::HomopolymerRuns => {
            let k = p.k.unwrap_or(HPC_DEFAULT_K);
            crate::hpc::run(
                &inputs,
                AssembleParams {
                    cleaning_audit_only: p.cleaning_audit_only,
                    k,
                    s: p.s,
                    min_count: p.min_count,
                    min_count_fraction: p.min_count_fraction,
                    nuclear_share: p.nuclear_share, depth_reference: p.depth_reference, high_error: p.high_error,
                },
                out_gfa,
                out_json,
                p.context,
            )
            .map(EngineReport::HomopolymerRuns)
        }
        Coordinates::Bases => match p.k {
            None if p.s != 0 => run_auto_k_cleaning(
                inputs,
                p.s,
                p.min_count,
                p.min_count_fraction,
                p.auto_k_depth,
                out_gfa,
                out_json,
                p.context,
                p.cleaning_audit_only,
                p.nuclear_share,
                p.depth_reference,
                p.high_error,
                p.mtpt,
                phase,
            )
            .map(EngineReport::Bases),
            k => {
                let k = match k {
                    Some(k) => k,
                    None => {
                        let (k, median) = dense_k(&inputs)?;
                        eprintln!("[ovasm] dense mode: median read length {median} bp, k {k}");
                        k
                    }
                };
                run_with_context_guard(
                    inputs,
                    AssembleParams {
                        cleaning_audit_only: p.cleaning_audit_only,
                        k,
                        s: p.s,
                        min_count: p.min_count,
                        min_count_fraction: p.min_count_fraction,
                        nuclear_share: p.nuclear_share, depth_reference: p.depth_reference, high_error: p.high_error,
                    },
                    out_gfa,
                    out_json,
                    p.context,
                    None,
                    p.mtpt,
                    phase,
                )
                .map(EngineReport::Bases)
            }
        },
    }
}

fn run_backbone(
    inputs: Vec<PathBuf>,
    p: AssembleParams,
    out_gfa: &Path,
    out_json: &Path,
) -> Result<AssembleReport> {
    run_backbone_layout(inputs, p, out_gfa, out_json, Coordinates::Bases)
}

/// The backbone for either coordinate encoding; `inputs` are always the original reads.
/// Homopolymer coordinates run-compress each read as it is read in (no intermediate file) and
/// keep the original node-containing unitigs and their exact overlaps: HPC consensus needs
/// them, so nothing is filled, shifted or trimmed before observations are assigned. The
/// default base-coordinate assembler retains its existing layout.
pub(crate) fn run_backbone_layout(
    inputs: Vec<PathBuf>, p: AssembleParams, out_gfa: &Path, out_json: &Path, coordinates: Coordinates,
) -> Result<AssembleReport> {
    run_backbone_layout_guard(inputs, p, out_gfa, out_json, coordinates, None, None, PooledPhaseInput::Off)
}

fn run_backbone_layout_guard(
    inputs: Vec<PathBuf>, p: AssembleParams, out_gfa: &Path, out_json: &Path,
    coordinates: Coordinates, deep_bubble_fraction: Option<f64>, mtpt: Option<&MtptReadSupport<'_>>,
    phase: PooledPhaseInput<'_>,
) -> Result<AssembleReport> {
    let preserve_overlaps = coordinates == Coordinates::HomopolymerRuns;
    if let Some(f) = p.min_count_fraction {
        if !(f > 0.0 && f <= 1.0) {
            bail!("min-count fraction must be in (0, 1], got {f}");
        }
    }
    let dense = p.s == 0;
    if p.k % 2 == 0 || (!dense && (p.s >= p.k || p.s > crate::kmer::MAX_K || p.s < 5)) {
        bail!(
            "k must be odd and larger than s, and s in 5..={} (or 0: every k-mer)",
            crate::kmer::MAX_K
        );
    }
    let t0 = Instant::now();
    let (rx, reader) = read_batches(&inputs);
    // canonical hash -> occurrence count, canonical sequence, read-record count
    let mut nodes: FxHashMap<u64, GraphNode> = FxHashMap::default();
    // canonical ((a, fwd), (b, fwd), distance) -> count
    let mut edges: FxHashMap<EdgeKey, u32> = FxHashMap::default();
    let (mut reads, mut bases, mut sampled) = (0u64, 0u64, 0u64);
    // every read's sampled k-mers in read order, for gap rescue
    let mut read_samples: Vec<Vec<Sample>> = Vec::new();
    // Dense mode (short reads): a random error makes k new k-mers and edges seen once each,
    // tens of millions at organelle depth. Their first sighting only goes into a Bloom filter,
    // so counts start from the second. Gap rescue (for systematic long-read errors) is off:
    // keeping every read's k-mers would take gigabytes.
    let mut seen_nodes = dense.then(|| crate::correct::Bloom::new(30));
    let mut seen_edges = dense.then(|| crate::correct::Bloom::new(30));
    let mut seen_in_read = (!dense && coordinates == Coordinates::Bases && p.min_count.is_none())
        .then(FxHashSet::default);
    let mut repeated_in_read = false;
    for mut batch in rx {
        for r in &mut batch {
            r.seq.make_ascii_uppercase();
        }
        if coordinates == Coordinates::HomopolymerRuns {
            batch.par_iter_mut().try_for_each(|r| -> Result<()> {
                r.seq = crate::hpc::compress(&r.seq)?.0;
                Ok(())
            })?;
        }
        let per_read: Vec<Vec<Sample>> =
            batch.par_iter().map(|r| sample_read(&r.seq, &p)).collect();
        for (r, samples) in batch.iter().zip(per_read) {
            reads += 1;
            bases += r.seq.len() as u64;
            sampled += samples.len() as u64;
            if let Some(seen) = seen_in_read.as_mut() {
                seen.clear();
            }
            for &(h, fwd, pos) in &samples {
                if let Some(b) = seen_nodes.as_mut() {
                    if !b.insert(h) {
                        continue;
                    }
                }
                let e = nodes.entry(h).or_insert_with(|| {
                    let km = &r.seq[pos as usize..pos as usize + p.k];
                    (0, if fwd { km.to_vec() } else { revcomp(km) }, 0)
                });
                e.0 += 1;
                if let Some(seen) = seen_in_read.as_mut() {
                    if seen.insert(h) {
                        e.2 += 1;
                    } else {
                        repeated_in_read = true;
                    }
                }
            }
            for w in samples.windows(2) {
                let d = w[1].2 - w[0].2;
                if d as usize >= p.k {
                    continue; // a gap (non-ACGT run) between the two k-mers
                }
                let (a, b) = ((w[0].0, w[0].1), (w[1].0, w[1].1));
                let rc = ((b.0, !b.1), (a.0, !a.1));
                let key = if (a, b) <= rc { (a, b) } else { rc };
                if let Some(bl) = seen_edges.as_mut() {
                    let mut hs = FxHasher::default();
                    key.hash(&mut hs);
                    d.hash(&mut hs);
                    if !bl.insert(hs.finish()) {
                        continue;
                    }
                }
                *edges.entry((key.0, key.1, d)).or_default() += 1;
            }
            if !dense {
                read_samples.push(samples);
            }
        }
    }
    reader.join().expect("reader thread panicked")?;

    // Depth and threshold from the node-count distribution.
    let mut counts: Vec<u32> = nodes.values().map(|v| v.0).filter(|&c| c >= 3).collect();
    counts.sort_unstable();
    let mut node_depth = sequence_depth(&counts);
    // When no read contains a node twice, both distributions are identical. Otherwise reuse the
    // count buffer to estimate support without retaining a second whole-graph histogram input.
    let mut support_depth = repeated_in_read.then(|| {
        counts.clear();
        counts.extend(nodes.values().map(|v| v.2).filter(|&c| c >= 3));
        counts.sort_unstable();
        sequence_depth(&counts)
    });
    if let Some(path) = p.depth_reference.filter(|_| matches!(coordinates, Coordinates::Bases)) {
        let text = fs::read_to_string(path)
            .with_context(|| format!("cannot read {}", path.display()))?;
        let mut seen: FxHashSet<u64> = FxHashSet::default();
        let mut at: Vec<u32> = Vec::new();
        let mut anchor_support: Vec<u32> = Vec::new();
        for rec in text.split('>').skip(1) {
            let seq: Vec<u8> = rec
                .lines()
                .skip(1)
                .flat_map(|l| l.trim().bytes())
                .map(|b| b.to_ascii_uppercase())
                .collect();
            for (h, _, _) in sample_read(&seq, &p) {
                // solid nodes only, as the count-weighted median takes them (count >= 3): the
                // seeds are reads, and at k 1001 most of a HiFi read's k-mers hold one of its
                // errors (0.999^1001 = 0.37 error-free), each a node of count 1 (Trichoderma
                // longibrachiatum: the median of all its seed nodes was 1, threshold 1, 127
                // unitigs; Acleris sparsana killed at 30.6 GB)
                // and at most as many as there are reads: one read meets a node once unless the
                // node repeats inside it, so a count above the read count is a tandem repeat, not
                // depth (Gibbula magus, 8 reads at ~4x: a repeat at count 90 taken as the
                // sequence depth, min count 9, every node gone at every k)
                if seen.insert(h) {
                    if let Some(v) = nodes.get(&h).filter(|v| v.0 >= 3 && u64::from(v.0) <= reads) {
                        at.push(v.0);
                        if repeated_in_read && v.2 >= 3 {
                            anchor_support.push(v.2);
                        }
                    }
                }
            }
        }
        if anchor_support.len() >= DEPTH_REFERENCE_MIN_NODES {
            anchor_support.sort_unstable();
            // the seed nodes' own estimate, not the plain median: recurring errors of the raw
            // seed reads outnumber the true anchors at low counts (Lathyrus linifolius plastid:
            // median 7 where the anchors stood at 110, min count 2, 53 unitigs)
            support_depth = Some(seed_node_depth(&anchor_support));
        }
        if at.len() >= DEPTH_REFERENCE_MIN_NODES {
            at.sort_unstable();
            // the same estimate as over all nodes, not the plain median: among the solid nodes
            // of raw seed reads the recurring errors (counts 3 to 5) outnumber the true k-mers,
            // and the median falls in that tail (Buddleja davidii plastid, 2,532 reads at k
            // 1001: median 4 at 1,065 seed nodes where the sequence stood at 11, min count 1,
            // 39,158 nodes, 343 unitigs for a 154 kb circle)
            let own = seed_node_depth(&at);
            eprintln!(
                "[ovasm] node depth {own:.0} at the {} nodes of {} (all nodes {node_depth:.0})",
                at.len(),
                path.display()
            );
            // The seeds' own depth, not the lower of the two: all the nodes of a deep read set
            // stand at its recurring errors (Acer campestre mitochondrion: all nodes 13, seed
            // nodes 124; at 13 min count 3, 10,769 nodes, 292 unitigs, 11.6 GB; Rubus caesius
            // 15 against 143, coverage 0.9999 to 0.9986).
            node_depth = own;
        }
    }
    // Use read-record support to lower an occurrence-based cutoff inflated by repeats. A
    // different histogram peak or anchor set cannot make the cutoff stricter.
    let filter_depth = seen_in_read
        .is_some()
        .then_some(support_depth.unwrap_or(node_depth).min(node_depth));
    let threshold_depth = filter_depth.unwrap_or(node_depth);
    if threshold_depth != node_depth {
        eprintln!(
            "[ovasm] automatic filter depth {threshold_depth:.0} from read-record support (occurrence depth {node_depth:.0})"
        );
    }
    // The automatic threshold is at least 3, 2 under LOW_DEPTH_NODES and 1 under
    // VERY_LOW_DEPTH_NODES: at about 5x a count of 3
    // drops every stretch where coverage dips to two reads (Canis lupus mitochondrion from 10 Mb of
    // HiFi reads, the PMAT2 benchmark's lowest-depth test: 2 unitigs, 14.2 of 16.7 kb).
    let floor = if threshold_depth < VERY_LOW_DEPTH_NODES {
        1
    } else if threshold_depth < LOW_DEPTH_NODES {
        2
    } else {
        3
    };
    let min_count = p.min_count.unwrap_or_else(|| match p.min_count_fraction {
        Some(f) => ((threshold_depth * f + 1e-9) as u32).max(floor),
        None => ((threshold_depth / 10.0) as u32).max(floor),
    });

    // Keep nodes and edges seen at least min_count times, plus whatever gap rescue adds.
    let mut keep: FxHashSet<u64> = nodes
        .iter()
        .filter(|(_, v)| v.0 >= min_count)
        .map(|(&h, _)| h)
        .collect();
    let mut extra: Vec<EdgeKey> = Vec::new();
    let mut cleaning = CleanStats::default();
    let mut pooled_or_heteroplasmic = None;
    let mut audit = Vec::new();
    let mut rescue = RescueStats::default();
    // The first cleaning keeps short isolated pieces so that gap rescue can see them: near a
    // molecule end or a hard stretch, single nodes just over min_count lose the edges between
    // them and are otherwise deleted before reads are asked whether they continue a dead end
    // (Schoenoplectus WGS: the last 1,384 runs of one chromosome). The graph is then rebuilt
    // and cleaned as usual, so pieces no reads join are still removed.
    let mut deferring = !dense;
    let (ids, edges_kept, unitigs, links) = loop {
        let (ids, adj, edges_kept) = build_graph(&keep, &nodes, &edges, &extra, min_count);
        let count: Vec<u32> = ids.iter().map(|h| nodes[h].0).collect();
        let kmers: Vec<&[u8]> = ids.iter().map(|h| nodes[h].1.as_slice()).collect();
        let mut alive = vec![true; ids.len()];
        let (unitigs, links) = loop {
            let unitigs = compact(&adj, &alive);
            let links = unitig_links(&adj, &alive, &unitigs, p.k);
            let saved_alive = p.cleaning_audit_only.then(|| alive.clone());
            let diagnose = cleaning.rounds == 0 && coordinates == Coordinates::Bases;
            let removed = clean(
                &unitigs,
                &links,
                &count,
                p.k,
                node_depth,
                &kmers,
                &mut alive,
                &mut cleaning,
                &mut audit,
                deferring,
                p.nuclear_share.map(|s| NUMT_BRANCH_FOLD * s * node_depth),
                (reads > 0).then(|| (NUMT_BRANCH_MAX_READS * bases as f64 / reads as f64) as usize),
                deep_bubble_fraction,
                p.high_error,
                mtpt,
                diagnose.then_some((dense, phase, &mut pooled_or_heteroplasmic)),
            )?;
            cleaning.rounds += 1;
            if let Some(saved) = saved_alive {
                alive = saved;
                break (unitigs, links);
            }
            if removed == 0 || cleaning.rounds >= 50 {
                break (unitigs, links);
            }
        };
        let deferred = std::mem::replace(&mut deferring, false);
        // the deferred pass adds one rescue round before the usual two
        if !deferred && rescue.rounds >= 2 + usize::from(!dense) {
            break (ids, edges_kept, unitigs, links);
        }
        rescue.rounds += 1;
        let found = rescue_gaps(&ids, &unitigs, &links, &read_samples, p.k);
        if found.is_empty() && !deferred {
            break (ids, edges_kept, unitigs, links);
        }
        for chain in &found {
            rescue.gaps += 1;
            for w in chain.windows(2) {
                let (a, b, d) = ((w[0].0, w[0].1), (w[1].0, w[1].1), w[1].2 - w[0].2);
                let rc = ((b.0, !b.1), (a.0, !a.1));
                let key = if (a, b) <= rc { (a, b) } else { rc };
                extra.push((key.0, key.1, d));
            }
            for &(h, _, _) in chain {
                if keep.insert(h) {
                    rescue.nodes += 1;
                }
            }
        }
    };

    let oseq = |o: ONode| -> Vec<u8> {
        let s = &nodes[&ids[o.0]].1;
        if o.1 {
            s.clone()
        } else {
            revcomp(s)
        }
    };
    let mut seqs: Vec<Vec<u8>> = Vec::with_capacity(unitigs.len());
    for (u, t) in unitigs.iter().enumerate() {
        let mut seq = oseq(t.nodes[0].0);
        for &(n, d) in &t.nodes[1..] {
            let o = oseq(n);
            let ov = p.k - d as usize;
            if seq[seq.len() - ov..] != o[..ov] {
                bail!("unitig {u}: consecutive k-mers disagree on their overlap (hash collision?)");
            }
            seq.extend_from_slice(&o[ov..]);
        }
        seqs.push(seq);
    }
    // Dense mode keeps no per-read samples for gap rescue; dead ends facing each other are
    // joined by their exact sequence overlap instead.
    let mut links = links;
    let mut overlap_joins = 0;
    let circular: Vec<bool> = unitigs.iter().map(|t| t.circular).collect();
    let gaps_filled = if preserve_overlaps {
        0
    } else if dense {
        let joins = join_dead_ends(&seqs, &links, &circular, (p.k / 3).max(31), p.k - 2, false);
        overlap_joins = joins.len();
        links.extend(joins);
        fill_gaps(&mut seqs, &mut links, &circular, &inputs, GAP_MAX, 3)?
    } else {
        // Long reads leave dead ends whose sequence already overlaps where they should join: at
        // low depth no read holds a whole k-mer across the junction, yet both sides carry the
        // shared stretch. The Limnoperna fortunei mitochondrion (PMAT2 benchmark, ~4x, k 1001)
        // was one 18,713 bp unitig whose two ends shared 198 bp; the gap fill, walking on from
        // the exit past what it already shared, took 154 more bases off a stray read before it
        // met the start, and the molecule stayed linear at 18,836 bp (circle 18,515 bp).
        // Joining the shared stretch first leaves the fill only real gaps. An overlap of up to
        // 2k bases may hold no sampled k-mer of both ends (one in every k - s + 1 starts).
        let joins = join_dead_ends(&seqs, &links, &circular, GAP_K, 2 * p.k, true);
        overlap_joins = joins.len();
        links.extend(joins);
        fill_gaps(&mut seqs, &mut links, &circular, &inputs, LONG_GAP_MAX, 1)?
    };
    let boundary_bp_moved = if preserve_overlaps {
        0
    } else {
        normalize_boundaries(&mut seqs, &links)
    };
    let (links, links_blunted) = if preserve_overlaps {
        (links, 0)
    } else {
        blunt_links(&mut seqs, &links)
    };
    let mut gfa = String::from("H\tVN:Z:1.0\n");
    let mut lengths = Vec::new();
    for (u, (t, seq)) in unitigs.iter().zip(&seqs).enumerate() {
        let mut counts: Vec<u32> = t.nodes.iter().map(|(n, _)| nodes[&ids[n.0]].0).collect();
        let depth: f64 = counts.iter().map(|&c| c as f64).sum::<f64>() / counts.len() as f64;
        // dm: the median node count. A stretch read far more often than the rest of a unitig
        // (a plastid-derived insert in the mitochondrion, recruited plastid reads piling onto
        // it) lifts the mean, not the median: Nipponbare's short-read unitig of 37 kb holding
        // 7 kb of plastid sequence has mean 1.72x the genome's depth and would pass as a
        // two-copy repeat, while a real repeat is deep along its whole length.
        counts.sort_unstable();
        let median = counts[counts.len() / 2];
        writeln!(
            gfa,
            "S\tu{u}\t{}\tLN:i:{}\tdp:f:{depth:.1}\tdm:f:{median}.0\tNC:i:{}",
            std::str::from_utf8(seq)?,
            seq.len(),
            t.nodes.len()
        )?;
        lengths.push(seq.len());
    }
    let sign = |f: bool| if f { '+' } else { '-' };
    for &(((a, af), (b, bf)), ov) in &links {
        writeln!(gfa, "L\tu{a}\t{}\tu{b}\t{}\t{ov}M", sign(af), sign(bf))?;
    }
    fs::create_dir_all(out_gfa.parent().unwrap_or(Path::new(".")))?;
    // This is a new backbone attempt. Its optional rescue snapshot must not come
    // from a preceding k or an earlier invocation using the same output path.
    let prior_backbone = out_gfa.with_extension("backbone.gfa");
    if prior_backbone.exists() {
        fs::remove_file(prior_backbone)?;
    }
    fs::write(out_gfa, &gfa)?;
    let cleaning_audit = out_gfa.with_extension("cleaning.fa");
    write_clean_audit(&cleaning_audit, &audit, p.cleaning_audit_only)?;
    if p.cleaning_audit_only {
        let proposals:Vec<_>=audit.iter().enumerate().map(|(i,e)| {
            let event_nodes:BTreeSet<_>=e.nodes.iter().copied().collect();
            let retained:Vec<_>=unitigs.iter().enumerate().filter(|(_,t)|t.nodes.iter().any(|(o,_)|event_nodes.contains(&ids[o.0])))
                .map(|(u,_)|format!("u{u}")).collect();
            serde_json::json!({"id":format!("c{i}"),"rule":e.rule,"round":e.round,"length":e.length,
                "depth":e.depth,"retained_backbone_segments":retained,"applied":false,
                "entry_read_support":null,"exit_read_support":null})
        }).collect();
        fs::write(
            out_gfa.with_extension("cleaning.json"),
            serde_json::to_string_pretty(&serde_json::json!({
                "mode":"audit_only","coordinate_unit":if preserve_overlaps {"runs"}else{"bases"},
                "stage":"backbone before original-read junction restoration", "proposals":proposals,
                "support_note":"proposals are structural; original-read support is measured separately on the restored base graph"
            }))?,
        )?;
    }

    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let total: usize = lengths.iter().sum();
    let mut acc = 0;
    let n50 = lengths
        .iter()
        .find(|&&l| {
            acc += l;
            acc * 2 >= total
        })
        .copied()
        .unwrap_or(0);
    let report = AssembleReport {
        cleaning_audit_only: p.cleaning_audit_only,
        pooled_or_heteroplasmic,
        experimental_deep_bubble_fraction: deep_bubble_fraction,
        junction_rescue: None,
        cleaning_audit: cleaning_audit.display().to_string(),
        k: p.k,
        s: p.s,
        reads,
        bases,
        sampled_kmers: sampled,
        distinct_nodes: nodes.len(),
        min_count,
        min_count_auto: p.min_count.is_none(),
        node_depth,
        filter_depth,
        nodes_kept: ids.len(),
        edges_kept,
        cleaning,
        rescue,
        overlap_joins,
        gaps_filled,
        boundary_bp_moved,
        links_blunted,
        links_with_overlap: links.iter().filter(|l| l.1 > 0).count(),
        unitigs: unitigs.len(),
        circular_unitigs: unitigs.iter().filter(|t| t.circular).count(),
        links: links.len(),
        total_length: total,
        n50,
        longest: lengths.first().copied().unwrap_or(0),
        elapsed_seconds: t0.elapsed().as_secs_f64(),
        peak_rss_mb: peak_rss_mb(),
        k_tried: Vec::new(),
        k_filter_depths: Vec::new(),
        corrected_reads: None,
        uncorrected_shallow: false,
    };
    fs::create_dir_all(out_json.parent().unwrap_or(Path::new(".")))?;
    fs::write(out_json, serde_json::to_string_pretty(&report)?)
        .with_context(|| format!("cannot write {}", out_json.display()))?;
    Ok(report)
}

/// Height, relative to the peak's, of the bins `depth_peak` takes as the peak's plateau.
const PLATEAU: f64 = 0.9;

/// Share of the nodes `sequence_depth`'s valley must leave above it (`depth_peak`).
const MIN_PAST_VALLEY: f64 = 0.05;

/// Width of a bin of `sequence_depth`'s histogram above `DEPTH_INTEGER_BINS`: 5% of the count.
const DEPTH_BIN: f64 = 1.05;
/// Below this count every count is a bin of its own: 5%-wide bins there are narrower than one
/// count, most of them empty, and an empty bin reads as a valley (rice SAMEA115396709: the error
/// tail's count 4 taken for the peak, depth 4, min count 1).
const DEPTH_INTEGER_BINS: u32 = 20;

/// The depth most of the sequence stands at, from the sorted counts of its solid nodes: the
/// densest bin, per count, past the valley after the error tail, as the median count
/// of its nodes. Each node is one k-mer of sequence, so the bins weigh sequence length. The
/// count-weighted median it replaces weighs nodes by their count, and follows high-copy sequence
/// once that holds half the k-mer mass: the rice mitochondrion of SAMEA115396709 from 100 bp
/// reads, whose plastid-derived stretches (a few percent of its length at about 15 times its
/// depth) held more than half, gave depth ~1,182 where the rest of it stood near 44, min count
/// 118, and 15 kb of a ~490 kb molecule. Falls back to the count-weighted median when the
/// histogram has no valley.
pub(crate) fn sequence_depth(counts: &[u32]) -> f64 {
    depth_peak(counts, false)
}

/// `sequence_depth` for a few hundred nodes (those of the seed reads): past the valley the peak
/// is the bin with the most nodes for its relative width, not for its width in counts. A depth
/// of d spreads its nodes over about sqrt(d) counts, so by count a handful of recurring errors
/// in one integer bin is denser than a few hundred true nodes at 150 (Carex sylvatica
/// mitochondrion: 5 at its 288 seed nodes where all the nodes stood at 152, min count 1,
/// 52.9 GB; 19 of 59 DToL plants had the seed depth a quarter of the nodes' or less).
pub(crate) fn seed_node_depth(counts: &[u32]) -> f64 {
    depth_peak(counts, true)
}

fn depth_peak(counts: &[u32], relative: bool) -> f64 {
    if counts.is_empty() {
        return 0.0;
    }
    let n0 = DEPTH_INTEGER_BINS;
    let bin = |c: u32| {
        if c < n0 {
            c as usize
        } else {
            n0 as usize + (f64::from(c) / f64::from(n0)).ln().div_euclid(DEPTH_BIN.ln()) as usize
        }
    };
    let lower = |i: usize| {
        if i < n0 as usize {
            i as f64
        } else {
            f64::from(n0) * DEPTH_BIN.powi((i - n0 as usize) as i32)
        }
    };
    let mut hist = vec![0u64; bin(*counts.last().unwrap()) + 2];
    for &c in counts {
        hist[bin(c)] += 1;
    }
    // the first count of bin `i`: the counts are integers, and a 5% bin above `DEPTH_INTEGER_BINS`
    // holds one or two of them by turns (21-22 in one, 23 alone), so its width in counts is
    // the integers it holds, not its real width
    let first_count = |i: usize| -> u64 {
        if i <= n0 as usize {
            return i as u64;
        }
        let mut c = lower(i).ceil() as u64;
        while c > u64::from(n0) && bin((c - 1) as u32) >= i {
            c -= 1;
        }
        while bin(c as u32) < i {
            c += 1;
        }
        c
    };
    // per count, so integer and 5% bins are on one scale and the peak is the mode of the counts.
    // By real width the bin of 21-22 stood at twice the density of its neighbours: a valley at 20
    // and a peak at 21 wherever the sequence was shallower than ~25 (rice SAMEA115396709 at 15x
    // of mitochondrion: the k-mer gate gave 21 for depths of 8 to 50 throughout)
    let density: Vec<f64> = hist
        .iter()
        .enumerate()
        .map(|(i, &h)| h as f64 / (first_count(i + 1) - first_count(i)).max(1) as f64)
        .collect();
    // nodes from bin `i` on: a valley must leave the peak `MIN_PAST_VALLEY` of them, not a
    // few scattered high counts (an empty bin among them reads as a valley too)
    let mut past = vec![0u64; hist.len() + 1];
    for i in (0..hist.len()).rev() {
        past[i] = past[i + 1] + hist[i];
    }
    let first = bin(counts[0]);
    // the lowest count is a valley when the counts rise from it: a sequence shallow enough to
    // peak a few counts above the floor has no valley before its peak, and the first one lay in
    // its tail (rice SAMEA115396709 subsampled, 21-mers of the mitochondrion's own bait k-mers:
    // counts of 3 rising to a peak at 6-7, read as 25 from a bump of the tail)
    let valley = if first + 1 < density.len() && density[first] < density[first + 1] {
        Some(first)
    } else {
        (first + 1..density.len() - 1).find(|&i| {
            density[i] <= density[i - 1]
                && density[i] < density[i + 1]
                && past[i] as f64 >= MIN_PAST_VALLEY * counts.len() as f64
        })
    };
    // nodes per relative width: h / ln(upper / lower), bin 0 (count 0) never holds a node
    let height = |i: usize| {
        if relative && i > 0 {
            hist[i] as f64 / (lower(i + 1) / lower(i)).ln()
        } else {
            density[i]
        }
    };
    let peak = valley.and_then(|v| {
        (v..hist.len()).max_by(|&x, &y| height(x).total_cmp(&height(y)).then(y.cmp(&x)))
    });
    match peak {
        Some(i) if hist[i] > 0 => {
            // the peak's plateau: the bins next to it within `PLATEAU` of its height, so a flat
            // top (a spread sequence, bins of nearly equal density) stands at its middle, not at
            // whichever bin sampling noise made the highest
            let (mut a, mut b) = (i, i);
            while a > valley.unwrap_or(0) && height(a - 1) >= PLATEAU * height(i) {
                a -= 1;
            }
            while b + 1 < hist.len() && height(b + 1) >= PLATEAU * height(i) {
                b += 1;
            }
            let at: Vec<u32> = counts.iter().copied().filter(|&c| (a..=b).contains(&bin(c))).collect();
            f64::from(at[at.len() / 2])
        }
        _ => {
            let total: u64 = counts.iter().map(|&c| c as u64).sum();
            let mut acc = 0u64;
            counts
                .iter()
                .find(|&&c| {
                    acc += c as u64;
                    acc * 2 >= total
                })
                .copied()
                .unwrap_or(0) as f64
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_shallow_sequence_is_not_read_at_21() {
        // k-mers of a sequence at mean depth 13, spread as a negative binomial (dispersion 8, as
        // shallow subsampled libraries are), counts of 3 and more: the 5% bin of 21-22 holds two
        // counts, and by its real width it made a valley at 20 and a peak at 21
        let (mean, r) = (13.0f64, 8.0f64);
        let q = r / (r + mean);
        let mut pmf = q.powf(r);
        let mut counts = Vec::new();
        for c in 1..120u32 {
            pmf *= (f64::from(c) - 1.0 + r) / f64::from(c) * (1.0 - q);
            if c >= 3 {
                counts.extend(std::iter::repeat(c).take((20_000.0 * pmf).round() as usize));
            }
        }
        let d = super::sequence_depth(&counts);
        assert!((9.0..=17.0).contains(&d), "{d}");
        // a valley among a few scattered high counts is no valley: nothing past it to stand at
        let mut tail = counts.clone();
        tail.extend([60, 61, 90]);
        let d = super::sequence_depth(&tail);
        assert!((9.0..=17.0).contains(&d), "{d}");
    }

    #[test]
    fn a_sequence_peaking_just_above_the_floor_is_read_at_its_peak_not_in_its_tail() {
        // k-mers at mean depth 7 (negative binomial, dispersion 8), counts of 3 and more: they
        // rise from 3 to the peak, with no valley before it; a bump of other k-mers at 24-26
        // (a few kb at another depth) lies past the first valley of the tail
        let (mean, r) = (7.0f64, 8.0f64);
        let q = r / (r + mean);
        let mut pmf = q.powf(r);
        let mut counts = Vec::new();
        for c in 1..80u32 {
            pmf *= (f64::from(c) - 1.0 + r) / f64::from(c) * (1.0 - q);
            if c >= 3 {
                counts.extend(std::iter::repeat(c).take((40_000.0 * pmf).round() as usize));
            }
        }
        counts.extend(std::iter::repeat(24).take(400).chain(std::iter::repeat(25).take(600)).chain(std::iter::repeat(26).take(400)));
        counts.sort_unstable();
        let d = super::sequence_depth(&counts);
        assert!((5.0..=8.0).contains(&d), "{d}");
    }

    #[test]
    fn the_sequence_depth_is_where_most_of_the_sequence_stands() {
        fn poisson_like(n: usize, mean: f64, seed: u64) -> Vec<u32> {
            // a binomial-ish spread around mean, deterministic
            let mut x = seed;
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    let u = ((x >> 11) as f64) / ((1u64 << 53) as f64);
                    (mean * (0.8 + 0.4 * u)).round().max(3.0) as u32
                })
                .collect()
        }
        // 490 kb at ~44, 30 kb at ~1,180 (more than half the mass), an error tail at 3-5
        let mut counts = poisson_like(490_000, 44.0, 1);
        counts.extend(poisson_like(30_000, 1180.0, 2));
        counts.extend(std::iter::repeat(3).take(40_000));
        counts.extend(std::iter::repeat(4).take(15_000));
        counts.extend(std::iter::repeat(5).take(6_000));
        counts.sort_unstable();
        let d = sequence_depth(&counts);
        assert!((38.0..=50.0).contains(&d), "{d}");
        // a contiguous error tail from 3 up, far more nodes than the molecule at its low counts
        // (rice SAMEA115396709 from 100 bp reads: 760,237 distinct, ~490 kb of molecule)
        let mut tailed = poisson_like(490_000, 44.0, 4);
        for c in 3u32..=25 {
            tailed.extend(std::iter::repeat(c).take((2_000_000 / (c * c)) as usize));
        }
        tailed.sort_unstable();
        let d = sequence_depth(&tailed);
        assert!((38.0..=50.0).contains(&d), "{d}");
        // the count-weighted median follows the high-copy stretch
        let total: u64 = counts.iter().map(|&c| c as u64).sum();
        let mut acc = 0;
        let median = *counts.iter().find(|&&c| { acc += c as u64; acc * 2 >= total }).unwrap();
        assert!(median > 900, "{median}");
        // one genome, no error tail: its own depth
        let mut one = poisson_like(100_000, 300.0, 3);
        one.sort_unstable();
        let d = sequence_depth(&one);
        assert!((260.0..=340.0).contains(&d), "{d}");
        assert_eq!(sequence_depth(&[]), 0.0);
    }

    #[test]
    fn a_few_hundred_seed_nodes_stand_at_their_depth_not_at_recurring_errors() {
        // 188 true nodes spread over 125..175, 100 nodes of recurring errors at 3..9 that do not
        // fall off evenly (a dip at 4): by count the bin of 5 is the densest past that dip
        let mut counts: Vec<u32> = (0..188).map(|i| 125 + (i * 50 / 188) as u32).collect();
        for (c, n) in [(3u32, 22usize), (4, 12), (5, 30), (6, 14), (7, 10), (8, 7), (9, 5)] {
            counts.extend(std::iter::repeat(c).take(n));
        }
        counts.sort_unstable();
        assert_eq!(super::sequence_depth(&counts), 5.0);
        let d = super::seed_node_depth(&counts);
        assert!((125.0..=175.0).contains(&d), "{d}");
        // errors the majority, the sequence at 11 (Buddleja davidii plastid seeds)
        let mut low: Vec<u32> = Vec::new();
        for (c, n) in [(3u32, 300usize), (4, 200), (5, 120), (6, 60), (7, 40), (8, 45), (9, 70), (10, 85), (11, 90), (12, 80), (13, 55), (14, 30)] {
            low.extend(std::iter::repeat(c).take(n));
        }
        low.sort_unstable();
        let d = super::seed_node_depth(&low);
        assert!((10.0..=12.0).contains(&d), "{d}");
    }

    use super::*;

    fn seq(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed;
        (0..n)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(s >> 62) as usize]
            })
            .collect()
    }

    #[test]
    fn an_edge_under_min_count_survives_when_it_holds_a_share_of_its_nodes() {
        let nodes: FxHashMap<u64, GraphNode> =
            [(1, 100), (2, 100), (3, 100), (4, 5), (5, 5), (9, 1)]
                .into_iter()
                .map(|(h, c)| (h, (c, Vec::new(), 0)))
                .collect();
        let keep: FxHashSet<u64> = [1, 2, 3, 4, 5].into_iter().collect();
        let mut edges = FxHashMap::default();
        edges.insert(((1, true), (2, true), 10), 40); // 0.40 of its nodes: kept under 80
        edges.insert(((2, true), (3, true), 10), 20); // 0.20: not kept
        edges.insert(((4, true), (5, true), 10), 2); // 0.40 but under three reads: not kept
        edges.insert(((3, true), (9, true), 10), 90); // a node below min_count: not kept
        let (_, _, kept) = build_graph(&keep, &nodes, &edges, &[], 80);
        assert_eq!(kept, 1);
        let (_, _, kept) = build_graph(&keep, &nodes, &edges, &[], 2);
        assert_eq!(
            kept,
            4 - 1,
            "min_count alone still keeps every edge it reaches"
        );
    }

    #[test]
    fn syncmers_are_strand_symmetric_and_never_too_far_apart() {
        let (k, s) = (51, 11);
        let x = seq(5000, 3);
        let fw = closed_syncmers(&x, k, s);
        let rc = closed_syncmers(&revcomp(&x), k, s);
        let mirrored: Vec<usize> = rc.iter().rev().map(|&p| x.len() - k - p).collect();
        assert_eq!(fw, mirrored);
        assert!(
            fw.windows(2).all(|w| w[1] - w[0] <= k - s),
            "window guarantee"
        );
        let density = fw.len() as f64 / (x.len() - k + 1) as f64;
        assert!(
            (density - 2.0 / (k - s + 1) as f64).abs() < 0.02,
            "{density}"
        );
    }

    #[test]
    fn a_non_acgt_base_splits_runs() {
        let mut x = seq(400, 4);
        x[200] = b'N';
        let got = closed_syncmers(&x, 31, 9);
        assert!(got.iter().all(|&p| p + 31 <= 200 || p > 200));
    }

    fn fastq(dir: &Path, reads: &[Vec<u8>]) -> PathBuf {
        let p = dir.join("reads.fa");
        let text: String = reads
            .iter()
            .enumerate()
            .map(|(i, r)| format!(">r{i}\n{}\n", std::str::from_utf8(r).unwrap()))
            .collect();
        fs::write(&p, text).unwrap();
        p
    }

    fn tmpdir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("ovasm-assemble-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn automatic_k_keeps_the_raw_graph_when_correction_drops_every_read() {
        let dir = tmpdir("empty-correction");
        let gfa = dir.join("raw.gfa");
        let json = dir.join("raw.json");
        let report = run_auto_k(
            vec![fastq(&dir, &[seq(1_400, 163)])],
            31,
            None,
            None,
            AUTO_K_NODE_DEPTH,
            &gfa,
            &json,
        )
        .unwrap();
        assert_eq!(fs::metadata(gfa.with_extension("corrected.fa")).unwrap().len(), 0);
        assert!(report.corrected_reads.is_none());
        assert_eq!(report.reads, 1);
        assert_eq!(report.bases, 1_400);
        assert!(report.unitigs > 0);
        assert!(gfa.is_file());
        assert!(json.is_file());
        fs::remove_dir_all(&dir).ok();
    }

    /// Tile reads over a circular genome, both strands, at the given depth.
    fn tile(genome: &[u8], len: usize, step: usize) -> Vec<Vec<u8>> {
        let circ = [genome, &genome[..len]].concat();
        (0..genome.len())
            .step_by(step)
            .enumerate()
            .map(|(i, st)| {
                let r = circ[st..st + len].to_vec();
                if i % 2 == 0 {
                    r
                } else {
                    revcomp(&r)
                }
            })
            .collect()
    }

    fn params() -> AssembleParams {
        AssembleParams {
            cleaning_audit_only: false,
            k: 101,
            s: 15,
            min_count: Some(3),
            min_count_fraction: None,
            nuclear_share: None, depth_reference: None, high_error: false,
        }
    }

    #[test]
    fn a_long_read_gap_is_filled_by_the_reads_majority() {
        // Two dead ends 300 bp apart; five reads span the gap, three with A and two with C at
        // one gap position (a split call). The dense-mode rule (3x the next base) stops there;
        // the long-read rule takes the majority and reaches the entry.
        let (x, gap, y) = (seq(400, 21), seq(300, 22), seq(400, 23));
        let reads: Vec<Vec<u8>> = (0..5)
            .map(|i| {
                let mut g = gap.clone();
                g[150] = if i < 3 { b'A' } else { b'C' };
                [&x[200..], &g[..], &y[..200]].concat()
            })
            .collect();
        let dir = tmpdir("majority-fill");
        let input = fastq(&dir, &reads);
        let mut expected = gap.clone();
        expected[150] = b'A';
        for (dominance, filled) in [(3, false), (1, true)] {
            let mut seqs = vec![x.clone(), y.clone()];
            let mut links: Vec<ULink> = Vec::new();
            let n = fill_gaps(
                &mut seqs,
                &mut links,
                &[false, false],
                std::slice::from_ref(&input),
                LONG_GAP_MAX,
                dominance,
            )
            .unwrap();
            assert_eq!(n > 0, filled, "dominance {dominance}");
            if filled {
                // the exit unitig now spells the gap (and the link overlaps the entry's start)
                let joined = &seqs[0];
                assert!(joined
                    .windows(expected.len())
                    .any(|w| w == expected.as_slice()));
                assert_eq!(links.len(), 1);
            }
        }
        fs::remove_dir_all(&dir).ok();
    }

    fn gfa_segments(gfa: &str) -> Vec<String> {
        gfa.lines()
            .filter(|l| l.starts_with("S\t"))
            .map(|l| l.split('\t').nth(2).unwrap().to_string())
            .collect()
    }

    #[test]
    fn a_circular_genome_assembles_into_one_closed_unitig() {
        let g = seq(20_000, 11);
        let dir = tmpdir("circle");
        let reads = tile(&g, 3000, 100);
        let rep = run(
            vec![fastq(&dir, &reads)],
            params(),
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        assert_eq!(rep.unitigs, 1);
        let gfa = fs::read_to_string(dir.join("a.gfa")).unwrap();
        let u = gfa_segments(&gfa).remove(0);
        let links: Vec<&str> = gfa.lines().filter(|l| l.starts_with("L\t")).collect();
        assert_eq!(links.len(), 1, "closed by a self link");
        let ov: usize = links[0]
            .split('\t')
            .nth(5)
            .unwrap()
            .trim_end_matches('M')
            .parse()
            .unwrap();
        let circle = &u[..u.len() - ov];
        assert_eq!(circle.len(), g.len());
        let doubled = [g.clone(), g.clone()].concat();
        let rc = revcomp(circle.as_bytes());
        assert!(
            doubled
                .windows(g.len())
                .any(|w| w == circle.as_bytes() || w == rc.as_slice()),
            "the unitig is a rotation of the genome"
        );
    }

    #[test]
    fn recurring_errors_close_together_are_cleaned_back_to_one_circle() {
        // Two systematic errors 300 bp apart, each in a different fifth of the reads: above the
        // count threshold, their k-mers cross into each other and form a nested bubble.
        let g = seq(20_000, 31);
        let mut reads = tile(&g, 3000, 50);
        for (i, rd) in reads.iter_mut().enumerate() {
            let fwd = i % 2 == 0;
            let start = (i * 50) % g.len();
            for (err, every) in [(5000usize, 5usize), (5300, 7)] {
                let within = (err + g.len() - start) % g.len();
                if i % every == 0 && within < rd.len() {
                    let p = if fwd { within } else { rd.len() - 1 - within };
                    rd[p] = if rd[p] == b'A' { b'C' } else { b'A' };
                }
            }
        }
        let dir = tmpdir("nested");
        let rep = run(
            vec![fastq(&dir, &reads)],
            AssembleParams {
                cleaning_audit_only: false,
                k: 101,
                s: 15,
                min_count: None,
                min_count_fraction: None,
                nuclear_share: None, depth_reference: None, high_error: false,
            },
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        assert!(
            rep.cleaning.bubbles_popped + rep.cleaning.tips_removed > 0,
            "errors formed structure"
        );
        assert_eq!(
            rep.unitigs,
            1,
            "{:?}",
            fs::read_to_string(dir.join("a.gfa"))
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with("S"))
                .collect::<Vec<_>>()
        );
        assert_eq!(rep.circular_unitigs, 1);
    }

    #[test]
    fn a_dead_end_longer_than_two_reads_stays_at_numt_depth() {
        // The same 20 kb circle at 60x and, off it, 12 kb of other sequence at ~8x tiled by 3 kb
        // reads: a NUMT's nuclear flank reaches about a read beyond the shared stretch, so a dead
        // end of four read lengths is the organelle's own (Musa: 33-532 kb dead ends at 30-50
        // against a removal depth of 59). With A17's nuclear share it stays.
        let g = seq(20_000, 41);
        let other = seq(14_000, 43);
        let mut reads = tile(&g, 3000, 50);
        let arm = [&g[8_000..9_500], &other[..12_000]].concat();
        reads.extend((0..=arm.len() - 3000).step_by(375).map(|st| arm[st..st + 3000].to_vec()));
        let dir = tmpdir("numt-branch-long");
        let input = fastq(&dir, &reads);
        let r = run(
            vec![input],
            AssembleParams { nuclear_share: Some(84.0 / 623.0), ..params() },
            &dir.join("long.gfa"),
            &dir.join("long.json"),
        )
        .unwrap();
        assert_eq!(r.cleaning.numt_branches_removed, 0);
        assert!(r.unitigs > 1, "the long dead end stays");
    }

    #[test]
    fn a_dead_end_branch_as_shallow_as_a_numt_goes_with_the_nuclear_share() {
        // A 20 kb circle at 60x and eight reads of a NUMT: 1.5 kb of the circle and then 1.5-2.2
        // kb of nuclear sequence, a dead end of ~1.8 kb at ~8x off the circle, past the length a
        // tip may have. With the nuclear share of A17 (13.5%) it goes and the circle closes;
        // without one, or with a far smaller one, it stays.
        let g = seq(20_000, 41);
        let nuclear = seq(4_000, 42);
        let mut reads = tile(&g, 3000, 50);
        for i in 0..8 {
            reads.push([&g[8_000 + 100 * i..9_500], &nuclear[..1_500 + 100 * i]].concat());
        }
        let dir = tmpdir("numt-branch");
        let input = fastq(&dir, &reads);
        let assemble = |share: Option<f64>, name: &str| {
            run(
                vec![input.clone()],
                AssembleParams { nuclear_share: share, ..params() },
                &dir.join(format!("{name}.gfa")),
                &dir.join(format!("{name}.json")),
            )
            .unwrap()
        };
        let with = assemble(Some(84.0 / 623.0), "with");
        assert!(with.cleaning.numt_branches_removed > 0);
        assert_eq!((with.unitigs, with.circular_unitigs), (1, 1));
        for (share, name) in [(None, "without"), (Some(0.01), "small")] {
            let r = assemble(share, name);
            assert_eq!(r.cleaning.numt_branches_removed, 0, "{name}");
            assert!(r.unitigs > 1, "{name}: the branch stays");
        }
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn audit_cleaning_records_proposals_and_preserves_their_nodes() {
        let genome = seq(20_000, 31);
        let mut reads = tile(&genome, 3000, 50);
        for (i, rd) in reads.iter_mut().enumerate() {
            let within = (5000 + genome.len() - (i * 50) % genome.len()) % genome.len();
            if i % 5 == 0 && within < rd.len() {
                let p = if i % 2 == 0 {
                    within
                } else {
                    rd.len() - 1 - within
                };
                rd[p] = if rd[p] == b'A' { b'C' } else { b'A' };
            }
        }
        let dir = tmpdir("audit-clean");
        let input = fastq(&dir, &reads);
        let p = AssembleParams {
            cleaning_audit_only: true,
            k: 101,
            s: 15,
            min_count: None,
            min_count_fraction: None,
            nuclear_share: None, depth_reference: None, high_error: false,
        };
        let report = run_backbone(
            vec![input],
            p,
            &dir.join("audit.gfa"),
            &dir.join("audit.json"),
        )
        .unwrap();
        assert!(report.cleaning_audit_only);
        assert!(report.unitigs > 1);
        let v: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(dir.join("audit.cleaning.json")).unwrap())
                .unwrap();
        let proposals = v["proposals"].as_array().unwrap();
        assert!(!proposals.is_empty());
        for row in proposals {
            assert_eq!(row["applied"], false);
            assert!(!row["retained_backbone_segments"]
                .as_array()
                .unwrap()
                .is_empty());
        }
    }

    #[test]
    fn experimental_guard_rejects_unsupported_modes_before_reading_inputs() {
        let params = |k, s, fraction| EngineParams {
            cleaning_audit_only: false, coordinates: Coordinates::Bases, k, s,
            min_count: None, min_count_fraction: None, nuclear_share: None, depth_reference: None, high_error: false,
            auto_k_depth: AUTO_K_NODE_DEPTH, context: None,
            experimental_deep_bubble_fraction: Some(fraction), mtpt: None,
        };
        let dir = tmpdir("deep-guard-invalid");
        let out = dir.join("must-not-be-created");
        for p in [params(Some(77), 0, 0.0), params(Some(77), 31, 0.75)] {
            assert!(run_engine(Vec::new(), p, &out, &out).is_err());
        }
        assert!(!out.exists());
    }

    #[test]
    fn experimental_guard_accepts_automatic_dense_k() {
        let dir = tmpdir("deep-guard-auto-k");
        let reads = dir.join("reads.fa");
        fs::write(&reads, format!(">r1\n{}\n>r2\n{}\n", "ACGT".repeat(38), "ACGT".repeat(38))).unwrap();
        let p = EngineParams { cleaning_audit_only: false, coordinates: Coordinates::Bases,
            k: None, s: 0, min_count: None, min_count_fraction: None, nuclear_share: None, depth_reference: None, high_error: false,
            auto_k_depth: AUTO_K_NODE_DEPTH, context: None, experimental_deep_bubble_fraction: Some(0.15), mtpt: None };
        let result = run_engine(vec![reads], p, &dir.join("graph.gfa"), &dir.join("report.json")).unwrap();
        match result { EngineReport::Bases(report) => { assert_eq!(report.k, 129); assert_eq!(report.experimental_deep_bubble_fraction, Some(0.15)); }, _ => panic!("expected dense graph") }
        fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn cleaning_retains_only_mtpt_tips_threaded_from_a_mitochondrial_flank() {
        let dna = |mut seed: u64| -> Vec<u8> {
            (0..1_001).map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(seed >> 35 & 3) as usize]
            }).collect()
        };
        let seqs = [dna(434), dna(435)];
        let kmers: Vec<_> = seqs.iter().map(Vec::as_slice).collect();
        let units: Vec<_> = (0..2).map(|i| Unitig { nodes: vec![((i, true), 0)], circular: false, close: 0 }).collect();
        let pt = CanonicalKmers::new(&seqs[1], crate::graph_end_addback::K).map(|(_, km)| km).collect();
        let dir = tmpdir("low-depth-mtpt-tip");
        let reads = [dir.join("reads.fa")];
        let write = |n: usize, linked: bool| {
            let seq = if linked { seqs.concat() } else { seqs[1].clone() };
            let seq = std::str::from_utf8(&seq).unwrap();
            let text: String = (0..n).map(|i| format!(">r{i}\n{seq}\n")).collect();
            fs::write(&reads[0], text).unwrap();
        };
        let retained = || {
            let support = MtptReadSupport::new(&pt, &reads);
            let mut alive = vec![true; 2];
            let mut stats = CleanStats::default();
            clean(&units, &[(((0, true), (1, true)), 0)], &[100, 10], 1001, 100.0, &kmers,
                &mut alive, &mut stats, &mut Vec::new(), false, None, None, None, false, Some(&support), None).unwrap();
            (alive[1], stats.mtpt_protected_proposals)
        };
        write(4, false);
        assert_eq!(retained(), (false, 0));
        write(2, true);
        assert_eq!(retained(), (false, 0));
        write(3, true);
        assert_eq!(retained(), (true, 1));
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn experimental_guard_retains_deep_bubble_but_keeps_default_cleaning() {
        let unitigs = vec![
            Unitig { nodes: vec![((0, true), 0), ((4, true), 10)], circular: false, close: 0 },
            Unitig { nodes: vec![((1, true), 0)], circular: false, close: 0 },
            Unitig { nodes: vec![((2, true), 0)], circular: false, close: 0 },
            Unitig { nodes: vec![((3, true), 0), ((5, true), 10)], circular: false, close: 0 },
        ];
        let links = vec![(((0,true),(1,true)),0), (((1,true),(3,true)),0),
                         (((0,true),(2,true)),0), (((2,true),(3,true)),0)];
        let count = vec![1000,800,1000,1000,1000,1000];
        let kmers: Vec<&[u8]> = vec![b"AAA",b"CCC",b"GGG",b"TTT",b"AAC",b"TTA"];
        let run = |threshold| {
            let mut alive = vec![true; 6];
            let mut stats = CleanStats::default();
            let mut audit = Vec::new();
            clean(&unitigs, &links, &count, 3, 1000.0, &kmers, &mut alive,
                  &mut stats, &mut audit, false, None, None, threshold, false, None, None).unwrap();
            (alive[1], stats.bubbles_popped, stats.experimental_protected_bubble_proposals)
        };
        let baseline = run(None);
        assert!(!baseline.0 && baseline.1 >= 1);
        let protected = run(Some(0.75));
        assert!(protected.0 && protected.2 >= 1);
        let below = run(Some(0.9));
        assert!(!below.0);
    }

    #[test]
    fn a_detour_is_seen_where_its_arm_rejoins_a_step_later() {
        // A -> {T, E}; T -> Y; E -> F -> Y. E's exit F is itself part of the error arm, so the
        // arms rejoin only at Y, one step past E's exits.
        type Out = FxHashMap<(usize, bool), Vec<(usize, bool)>>;
        let link = |out: &mut Out, a: usize, b: usize| {
            out.entry((a, true)).or_default().push((b, true));
            out.entry((b, false)).or_default().push((a, false));
        };
        let (a, t, e, f, y) = (0, 1, 2, 3, 4);
        let len = vec![5000, 300, 300, 300, 5000];
        let mut out = Out::default();
        for (x, z) in [(a, t), (a, e), (t, y), (e, f), (f, y)] {
            link(&mut out, x, z);
        }
        assert!(has_detour(e, &out, &len, 300 + 2 * 101));
        // E -> F dead-ends: a branch, not a bubble
        let mut out = Out::default();
        for (x, z) in [(a, t), (a, e), (t, y), (e, f)] {
            link(&mut out, x, z);
        }
        assert!(!has_detour(e, &out, &len, 300 + 2 * 101));
    }

    #[test]
    fn dead_ends_sharing_a_shorter_overlap_are_joined_mutually() {
        // X ends with the first 60 bp of Y (k - 1 would be 100). Z also starts with 40 bp of
        // X's end: a shorter match that loses to Y.
        let x = seq(1000, 71);
        let y = [x[940..].to_vec(), seq(1000, 72)].concat();
        let z = [x[960..].to_vec(), seq(1000, 73)].concat();
        let seqs = vec![x, y, z];
        let joins = join_dead_ends(&seqs, &[], &[false; 3], 33, 99, false);
        assert_eq!(joins, vec![(((0, true), (1, true)), 60)]);
        // too short an overlap is not a join
        assert!(join_dead_ends(&seqs[..2], &[], &[false; 2], 61, 99, false).is_empty());
        // a linear unitig whose ends overlap closes into a circle
        let c = seq(1000, 74);
        let circle = [c.clone(), c[..50].to_vec()].concat();
        assert_eq!(
            join_dead_ends(&[circle], &[], &[false], 33, 99, false),
            vec![(((0, false), (0, false)), 50)] // the canonical side of the self-link
        );
    }

    #[test]
    fn dead_ends_meeting_in_a_homopolymer_join_when_the_run_is_unique() {
        // Pseudognaphalium luteoalbum (half of the HiFi run): one dead end ran into a poly-A of
        // 53 bp, the other started with 51 A; reads disagree on the run's length, so no k-mer
        // crossed it and the gap fill cannot walk a homopolymer. The 51 A they share match the
        // exit at three offsets in a row: one place there, one in the entry, joined. A run as
        // long elsewhere in the graph still makes it a repeat.
        let a = |n: usize| vec![b'A'; n];
        let shared = a(51);
        let exit = [seq(3000, 102), b"T".to_vec(), a(53)].concat();
        let entry = [a(51), b"TGAAG".to_vec(), seq(3000, 103)].concat();
        let pair = [exit.clone(), entry.clone()];
        assert_eq!(occurrences(&pair, &shared, 2), 2);
        let joins = join_dead_ends(&pair, &[], &[false, false], GAP_K, 2002, true);
        assert_eq!(joins, vec![(((0, true), (1, true)), 51)]);
        let elsewhere = [seq(500, 104), b"C".to_vec(), a(51), b"C".to_vec(), seq(500, 105)].concat();
        let three = [exit, entry, elsewhere];
        assert!(join_dead_ends(&three, &[], &[false, false, true], GAP_K, 2002, true).is_empty());
    }

    #[test]
    fn a_short_overlap_joins_long_read_dead_ends_only_where_it_is_unique() {
        // A linear unitig whose two ends share 198 bp: a circle at any length of overlap.
        let c = seq(5000, 81);
        let circle = [c.clone(), c[..198].to_vec()].concat();
        assert_eq!(
            join_dead_ends(&[circle.clone()], &[], &[false], GAP_K, 2002, true),
            vec![(((0, false), (0, false)), 198)]
        );
        // the shared stretch also lies inside another unitig: a repeat, no join
        let other = [seq(800, 82), c[..198].to_vec(), seq(800, 83)].concat();
        let both = [circle.clone(), other.clone()];
        assert!(join_dead_ends(&both, &[], &[false, true], GAP_K, 2002, true).is_empty());
        // likewise on the other strand
        let both_rc = [circle.clone(), revcomp(&other)];
        assert!(join_dead_ends(&both_rc, &[], &[false, true], GAP_K, 2002, true).is_empty());
        // without the uniqueness test (dense mode) the overlap alone decides
        assert_eq!(
            join_dead_ends(&both, &[], &[false, true], GAP_K, 2002, false),
            vec![(((0, false), (0, false)), 198)]
        );
    }

    #[test]
    fn a_shallow_circle_whose_ends_overlap_closes_without_extra_sequence() {
        // Long reads at 2x over a 12 kb circle, none holding a whole sampled k-mer across the
        // origin: two reads run into it and stop one base short of the first sampled k-mer past
        // it, two start at the circle's first base. The one unitig's ends share the stretch
        // between, longer than the gap fill's window, which therefore cannot close it; joined by
        // that overlap it is the circle, base for base (Limnoperna fortunei, ~4x, k 1001).
        let (k, s) = (501, 31);
        let g = seq(12_000, 91);
        let n = g.len();
        let circ = [g.clone(), g.clone()].concat();
        let sampled = closed_syncmers(&circ, k, s);
        let first = sampled[0]; // the unitig's first node
        let prev = *sampled.iter().filter(|&&q| q < n + first).last().unwrap();
        let end = n + first + k - 1; // reads into the origin stop here
        let shared = prev + k - n - first;
        assert!(
            shared > GAP_WINDOW && shared < k - 1,
            "setup: ends share {shared} bp"
        );
        let mut reads: Vec<Vec<u8>> = Vec::new();
        let starts: Vec<usize> = (0..n - 3000).step_by(1200).chain([n - 3000]).collect();
        for (i, &st) in starts.iter().enumerate() {
            for (j, len) in [3000, 2500].into_iter().enumerate() {
                let r = if st + 3000 == n {
                    g[n - len..].to_vec() // the last two end at the origin
                } else {
                    g[st..st + len].to_vec()
                };
                reads.push(if (i + j) % 2 == 0 { r } else { revcomp(&r) });
            }
        }
        reads.push(circ[n - 2500..end].to_vec());
        reads.push(revcomp(&circ[n - 2000..end]));
        let dir = tmpdir("shallow-overlap");
        let rep = run(
            vec![fastq(&dir, &reads)],
            AssembleParams {
                k,
                s,
                min_count: Some(2),
                ..params()
            },
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        let gfa = fs::read_to_string(dir.join("a.gfa")).unwrap();
        assert_eq!(rep.unitigs, 1, "{gfa}");
        assert_eq!(rep.overlap_joins, 1, "{gfa}");
        let u = gfa_segments(&gfa).remove(0);
        let links: Vec<&str> = gfa.lines().filter(|l| l.starts_with("L\t")).collect();
        assert_eq!(links.len(), 1, "closed by a self link");
        let ov: usize = links[0]
            .split('\t')
            .nth(5)
            .unwrap()
            .trim_end_matches('M')
            .parse()
            .unwrap();
        let circle = &u.as_bytes()[..u.len() - ov];
        assert_eq!(circle.len(), n, "no sequence beyond the circle");
        let rc = revcomp(circle);
        assert!(circ.windows(n).any(|w| w == circle || w == rc.as_slice()));
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_short_run_joined_only_to_itself_is_removed_like_an_isolated_one() {
        // A circle plus reads of a (CG)n run: its k-mers are their own reverse complements'
        // neighbours, so the run's unitig links only to itself.
        let g = seq(20_000, 61);
        let mut reads = tile(&g, 3000, 100);
        let cg = b"CG".repeat(150);
        reads.extend((0..20).map(|_| cg.clone()));
        let dir = tmpdir("selfonly");
        let rep = run(
            vec![fastq(&dir, &reads)],
            params(),
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        assert_eq!((rep.unitigs, rep.circular_unitigs), (1, 1));
        let gfa = fs::read_to_string(dir.join("a.gfa")).unwrap();
        assert!(!gfa.contains("CGCGCGCGCGCGCGCGCGCGCGCG"), "the run is gone");
    }

    #[test]
    fn a_true_branch_holding_under_half_the_reads_survives_its_error_siblings() {
        // At 10,000 only 45% of the reads carry the true base; the rest split over the three
        // others (ONT-style systematic error). The true branch is below half its neighbours'
        // depth like every error branch, but it is the deepest way on, so it stays.
        let g = seq(20_000, 51);
        let mut reads = tile(&g, 3000, 50);
        for (i, rd) in reads.iter_mut().enumerate() {
            let start = (i * 50) % g.len();
            let within = (10_000 + g.len() - start) % g.len();
            if i % 20 >= 9 && within < rd.len() {
                let p = if i % 2 == 0 {
                    within
                } else {
                    rd.len() - 1 - within
                };
                let others: Vec<u8> = b"ACGT".iter().copied().filter(|&b| b != rd[p]).collect();
                rd[p] = others[i % 3];
            }
        }
        let dir = tmpdir("split");
        let rep = run(
            vec![fastq(&dir, &reads)],
            params(),
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        assert!(
            rep.cleaning.bubbles_popped > 0,
            "error branches formed bubbles"
        );
        assert_eq!((rep.unitigs, rep.circular_unitigs), (1, 1));
        let u = gfa_segments(&fs::read_to_string(dir.join("a.gfa")).unwrap()).remove(0);
        let (fw, rc) = (u.as_bytes().to_vec(), revcomp(u.as_bytes()));
        let site = &g[9_900..10_100];
        assert!(
            fw.windows(200).any(|w| w == site) || rc.windows(200).any(|w| w == site),
            "the true base was kept"
        );
    }

    #[test]
    fn a_gap_below_the_count_threshold_is_rescued_by_reads_that_agree() {
        // Every read over 10,000..10,028 carries its own error there except two clean ones, so
        // the true k-mers across it are seen twice (< min_count 3) and the circle breaks open.
        let g = seq(20_000, 41);
        let mut reads = tile(&g, 3000, 100);
        for (i, rd) in reads.iter_mut().enumerate() {
            let start = (i * 100) % g.len();
            let within = (10_000 + i % 28 + g.len() - start) % g.len();
            if start != 8000 && start != 8500 && within < rd.len() {
                let p = if i % 2 == 0 {
                    within
                } else {
                    rd.len() - 1 - within
                };
                rd[p] = if rd[p] == b'A' { b'C' } else { b'A' };
            }
        }
        let dir = tmpdir("rescue");
        let rep = run(
            vec![fastq(&dir, &reads)],
            params(),
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        assert_eq!(rep.rescue.gaps, 1);
        assert_eq!((rep.unitigs, rep.circular_unitigs), (1, 1));
        let gfa = fs::read_to_string(dir.join("a.gfa")).unwrap();
        let u = gfa_segments(&gfa).remove(0);
        let doubled = [g.clone(), g.clone()].concat();
        let rc = revcomp(u.as_bytes());
        assert!(
            doubled
                .windows(u.len().min(g.len()))
                .any(|w| u.as_bytes().starts_with(w) || rc.starts_with(w)),
            "the rescued circle spells the genome"
        );
    }

    #[test]
    fn a_repeat_collapses_into_a_branching_unitig_and_errors_drop_out() {
        // Circle: A R B R' ... with the same 600 bp repeat twice (k = 101 < 600).
        let (a, b, r) = (seq(8000, 21), seq(8000, 22), seq(600, 23));
        let g = [a.clone(), r.clone(), b.clone(), r.clone()].concat();
        let mut reads = tile(&g, 3000, 60);
        // Sprinkle one substitution into every 7th read: its k-mers become singletons.
        for (i, rd) in reads.iter_mut().enumerate().filter(|(i, _)| i % 7 == 0) {
            let p = (i * 37) % rd.len();
            rd[p] = if rd[p] == b'A' { b'C' } else { b'A' };
        }
        let dir = tmpdir("repeat");
        let rep = run(
            vec![fastq(&dir, &reads)],
            params(),
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        let gfa = fs::read_to_string(dir.join("a.gfa")).unwrap();
        let segs = gfa_segments(&gfa);
        assert_eq!(
            rep.unitigs, 3,
            "A-side, B-side and the collapsed repeat: {segs:?}"
        );
        assert_eq!(rep.links, 4);
        // The repeat unitig holds the sampled k-mers inside R: a substring of R (or its
        // reverse complement); the links' overlaps carry R's ends.
        let rstr = std::str::from_utf8(&r).unwrap();
        let rrc = String::from_utf8(revcomp(&r)).unwrap();
        // After boundary normalization the repeat unitig holds all of R (a few bases more only
        // where A and B happen to agree with each other next to R).
        let rep_seg: Vec<&String> = segs
            .iter()
            .filter(|s| s.contains(rstr) || s.contains(&rrc))
            .collect();
        assert_eq!(rep_seg.len(), 1, "{segs:?}");
        assert!(rep_seg[0].len() <= 600 + 8, "{}", rep_seg[0].len());
        assert!(rep.boundary_bp_moved > 0);
    }

    #[test]
    fn unitig_prefix_spells_both_orientations() {
        // ACGTTGCAAT as 5-mers at 0, 3 and 5; the middle one stored reverse complemented
        let kmers: Vec<&[u8]> = vec![b"ACGTT", b"TGCAA", b"GCAAT"];
        let t = Unitig {
            nodes: vec![((0, true), 0), ((1, false), 3), ((2, true), 2)],
            circular: false,
            close: 0,
        };
        assert_eq!(
            unitig_prefix(&t, &kmers, 5, true, usize::MAX),
            b"ACGTTGCAAT"
        );
        assert_eq!(
            unitig_prefix(&t, &kmers, 5, false, usize::MAX),
            b"ATTGCAACGT"
        );
        // stops once it has what was asked for
        assert_eq!(unitig_prefix(&t, &kmers, 5, true, 4), b"ACGTT");
        assert!(b"ATTGCAACGT".starts_with(&unitig_prefix(&t, &kmers, 5, false, 6)));
    }

    #[test]
    fn the_way_out_of_a_tandem_array_stays_at_the_molecules_depth() {
        // A 16.6 kb circle, 12 kb of it unique and then 10 copies of a 455 bp unit, in 3 kb reads
        // every 50 bp (60x), at k 1001: the array is a loop as deep as the reads holding its
        // copies, more than twice the 1001-mers leading out of it, which spell about a copy of
        // the unit. They are the molecule's own sequence at its depth, no near copy, and the
        // unique unitig stays joined to the array at both of its ends.
        let unique = seq(12_000, 95);
        let unit = seq(455, 96);
        let array: Vec<u8> = unit.iter().cycle().take(455 * 10).copied().collect();
        let g = [unique, array].concat();
        let dir = tmpdir("array-exit");
        let rep = run(
            vec![fastq(&dir, &tile(&g, 3000, 50))],
            AssembleParams {
                k: 1001,
                s: 31,
                min_count: Some(3),
                ..params()
            },
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        let gfa = fs::read_to_string(dir.join("a.gfa")).unwrap();
        assert_eq!(rep.cleaning.variant_arms_removed, 0, "{gfa}");
        // the longest unitig (the unique sequence) has a link at each end
        let segs = gfa_segments(&gfa);
        let longest = (0..segs.len()).max_by_key(|&i| segs[i].len()).unwrap();
        let name = format!("u{longest}");
        let ends: BTreeSet<(bool, bool)> = gfa
            .lines()
            .filter(|l| l.starts_with("L\t"))
            .flat_map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let mut v = Vec::new();
                if f[1] == name {
                    v.push((true, f[2] == "+"));
                }
                if f[3] == name {
                    v.push((true, f[4] == "-"));
                }
                v
            })
            .collect();
        assert_eq!(ends.len(), 2, "{gfa}");
    }

    #[test]
    fn a_near_copy_shares_its_words_and_other_sequence_does_not() {
        let base: Vec<u8> = (0..2000u64)
            .map(|i| b"ACGT"[(mix64(i) % 4) as usize])
            .collect();
        let mut copy = base.clone();
        for i in (100..2000).step_by(400) {
            copy[i] = if copy[i] == b'A' { b'C' } else { b'A' }; // 5 differences in 2 kb
        }
        assert!(shared_share(&copy, &base) > 0.95);
        let other: Vec<u8> = (5000..7000u64)
            .map(|i| b"ACGT"[(mix64(i) % 4) as usize])
            .collect();
        assert!(shared_share(&other, &base) < 0.05);
        assert_eq!(shared_share(b"ACGT", &base), 0.0);
    }

    #[test]
    fn a_tandem_array_shorter_than_k_is_reported_not_kept_as_a_molecule() {
        // 40 copies of a 62 bp unit and nothing else: one isolated circle of period 62
        let unit = b"TCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGATACACACAGACTGTGAGTA";
        let array: Vec<u8> = unit.iter().copied().cycle().take(62 * 40).collect();
        let reads: Vec<Vec<u8>> = (0..30)
            .map(|i| array[(i * 37) % 600..(i * 37) % 600 + 1800].to_vec())
            .collect();
        let dir = tmpdir("tandem");
        let rep = run(
            vec![fastq(&dir, &reads)],
            AssembleParams {
                cleaning_audit_only: false,
                k: 101,
                s: 15,
                min_count: Some(3),
                min_count_fraction: None,
                nuclear_share: None, depth_reference: None, high_error: false,
            },
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        assert_eq!(rep.unitigs, 0);
        assert_eq!(rep.cleaning.tandem_circles.len(), 1);
        let c = &rep.cleaning.tandem_circles[0];
        assert_eq!(c.period, 62);
        // the reported unit is a rotation of the true unit, on either strand
        let doubled = [unit.as_slice(), unit.as_slice()].concat();
        let rc: Vec<u8> = crate::evidence::revcomp(&doubled);
        let u = c.unit.as_bytes();
        assert!(
            doubled.windows(62).any(|w| w == u) || rc.windows(62).any(|w| w == u),
            "{}",
            c.unit
        );
    }

    #[test]
    fn automatic_k_keeps_1001_when_deep_and_steps_down_when_not() {
        let g = seq(12_000, 7);
        // deep: a read every 50 bp of 3 kb (60x) -> node depth well over the target at 1001
        let dir = tmpdir("autok-deep");
        let rep = run_auto_k(
            vec![fastq(&dir, &tile(&g, 3000, 50))],
            31,
            None,
            None,
            AUTO_K_NODE_DEPTH,
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        assert_eq!(rep.k, 1001);
        assert_eq!(rep.k_tried.len(), 1);
        assert_eq!(rep.k_filter_depths, vec![Some(rep.k_tried[0].1)]);
        // shallow: a read every 600 bp (5x) -> no k reaches the target; every k is tried,
        // largest first, and the one with the fewest unitigs is assembled again and kept
        // (LOW_DEPTH_NODES)
        let dir = tmpdir("autok-shallow");
        let rep = run_auto_k(
            vec![fastq(&dir, &tile(&g, 3000, 600))],
            31,
            None,
            None,
            AUTO_K_NODE_DEPTH,
            &dir.join("a.gfa"),
            &dir.join("a.json"),
        )
        .unwrap();
        // raw reads first, every k (and the chosen one again), then the same on the self-corrected
        // reads; error-free tiles give the fewest unitigs at the largest k
        let ks: Vec<usize> = rep.k_tried.iter().map(|x| x.0).collect();
        let n = K_LADDER.len();
        assert_eq!(ks[..n], K_LADDER);
        assert_eq!(ks[n + 1..2 * n + 1], K_LADDER);
        assert_eq!(rep.k, *ks.last().unwrap());
        assert_eq!(rep.k, 1001);
        let corrected = rep
            .corrected_reads
            .clone()
            .expect("shallow reads are corrected");
        assert!(Path::new(&corrected).is_file());
        // the report on disk carries both ladders too
        let json: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(dir.join("a.json")).unwrap()).unwrap();
        assert_eq!(json["k_tried"].as_array().unwrap().len(), ks.len());
        assert_eq!(json["corrected_reads"].as_str(), Some(corrected.as_str()));
    }

    #[test]
    fn the_k_ladder_does_not_treat_occurrences_as_read_support() {
        use std::cmp::Reverse;
        let scored = [
            ((0, 5, Reverse(12_000), Reverse(501)), 501),
            ((1, 5, Reverse(10_000), Reverse(351)), 351),
        ];
        let mut last = AssembleReport {
            k: 351,
            unitigs: 5,
            node_depth: 90.0,
            filter_depth: Some(4.0),
            ..Default::default()
        };
        assert_eq!(ladder_choice(&scored, &last, AUTO_K_NODE_DEPTH), Some(501));
        last.filter_depth = None;
        assert_eq!(ladder_choice(&scored, &last, AUTO_K_NODE_DEPTH), None);
    }

    #[test]
    fn within_read_repeats_do_not_inflate_the_automatic_filter_depth() {
        let dir = tmpdir("repeat-filter-depth");
        let unit = seq(2_500, 77);
        let input = fastq(&dir, &vec![unit.repeat(40); 4]);
        let anchor = dir.join("anchor.fa");
        fs::write(&anchor, format!(">repeat\n{}\n", std::str::from_utf8(&unit).unwrap())).unwrap();
        let anchor: &'static Path = Box::leak(anchor.into_boxed_path());
        let at = |name: &str, depth_reference, min_count| {
            run(
                vec![input.clone()],
                AssembleParams {
                    cleaning_audit_only: false,
                    k: 101,
                    s: 15,
                    min_count,
                    min_count_fraction: None,
                    nuclear_share: None,
                    depth_reference,
                    high_error: false,
                },
                &dir.join(format!("{name}.gfa")),
                &dir.join(format!("{name}.json")),
            )
            .unwrap()
        };
        let anchored = at("anchored", Some(anchor), None);
        let global = at("global", None, None);
        for report in [&anchored, &global] {
            assert_eq!(report.reads, 4);
            assert!(report.node_depth >= 150.0, "{}", report.node_depth);
            assert_eq!(report.filter_depth, Some(4.0));
            assert_eq!(report.min_count, 1);
        }
        let explicit = at("explicit", Some(anchor), Some(12));
        assert_eq!(explicit.node_depth, anchored.node_depth);
        assert_eq!(explicit.filter_depth, None);
        assert_eq!(explicit.min_count, 12);
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn the_automatic_threshold_follows_the_min_count_fraction() {
        let g = seq(12_000, 7);
        let dir = tmpdir("min-count-fraction");
        let input = fastq(&dir, &tile(&g, 3000, 50));
        let at = |fraction: Option<f64>, name: &str| {
            run(
                vec![input.clone()],
                AssembleParams {
                    cleaning_audit_only: false,
                    k: 101,
                    s: 15,
                    min_count: None,
                    min_count_fraction: fraction,
                    nuclear_share: None, depth_reference: None, high_error: false,
                },
                &dir.join(format!("{name}.gfa")),
                &dir.join(format!("{name}.json")),
            )
        };
        let default = at(None, "default").unwrap();
        // the unchanged rule: a tenth of the node depth, at least 3
        assert_eq!(
            default.min_count,
            ((default.node_depth / 10.0) as u32).max(3)
        );
        assert!(default.min_count_auto);
        let tenth = at(Some(0.1), "tenth").unwrap();
        assert_eq!(tenth.min_count, default.min_count);
        let half = at(Some(0.5), "half").unwrap();
        assert_eq!(
            half.min_count,
            ((half.node_depth * 0.5 + 1e-9) as u32).max(3)
        );
        assert!(half.min_count > default.min_count);
        // an explicit count still wins over the fraction
        let explicit = run(
            vec![input.clone()],
            AssembleParams {
                cleaning_audit_only: false,
                k: 101,
                s: 15,
                min_count: Some(4),
                min_count_fraction: Some(0.5),
                nuclear_share: None, depth_reference: None, high_error: false,
            },
            &dir.join("explicit.gfa"),
            &dir.join("explicit.json"),
        )
        .unwrap();
        assert_eq!(explicit.min_count, 4);
        assert!(!explicit.min_count_auto);
        for bad in [0.0, -0.1, 1.5, f64::NAN] {
            assert!(at(Some(bad), "bad").is_err(), "{bad}");
        }
        fs::remove_dir_all(&dir).ok();
    }
    #[test]
    fn a_closed_small_graph_on_the_way_down_beats_a_larger_deep_one() {
        let sc = |open, unitigs, len, k| ((open, unitigs, std::cmp::Reverse(len), std::cmp::Reverse(k)), k);
        let last = AssembleReport { k: 101, unitigs: 6, node_depth: 22.0, ..Default::default() };
        // Apamea monoglypha: open at k 1001-351, closed 3 unitigs at 251-151, 6 at 101 (deep)
        let scored = vec![sc(2, 5, 12_000, 1001), sc(0, 3, 15_754, 251), sc(0, 3, 15_767, 201),
            sc(0, 3, 15_667, 151), sc(0, 6, 15_701, 101)];
        assert_eq!(ladder_choice(&scored, &last, 22.0), Some(201));
        // a closed loop of one repeat is not the same sequence
        let scored = vec![sc(0, 1, 900, 1001), sc(0, 6, 15_701, 101)];
        assert_eq!(ladder_choice(&scored, &last, 22.0), None);
        // the deep graph is itself best: kept
        let last = AssembleReport { k: 151, unitigs: 3, node_depth: 22.0, ..Default::default() };
        let scored = vec![sc(1, 4, 15_000, 201), sc(0, 3, 15_667, 151)];
        assert_eq!(ladder_choice(&scored, &last, 22.0), None);
    }

    #[test]
    fn shallow_component_guards_repeat_inflated_depth_without_keeping_true_shallow() {
        let mut count = Vec::new();
        let mut mk_unitig = |steps: usize, depth_c: u32| {
            let start = count.len();
            let mut nodes = vec![((start, true), 0)];
            count.push(depth_c);
            for i in 1..=steps {
                nodes.push(((start + i, true), 50));
                count.push(depth_c);
            }
            (Unitig { nodes, circular: false, close: 0 }, start..count.len())
        };
        // Case A: 1x organelle (205-220x across 4 unitigs) + 2x repeat (450x) + genuine 1x edge (150x)
        // + shallow nuclear NUMT (30x), with `--depth-reference` inflated to 535x.
        let (u0, _) = mk_unitig(100, 220);
        let (u1, _) = mk_unitig(100, 210);
        let (u2, _) = mk_unitig(100, 215);
        let (u3, r3) = mk_unitig(40, 205);
        let (u4, _) = mk_unitig(40, 450); // 2x repeat
        let (u5, r5) = mk_unitig(40, 150); // genuine 1x edge at 150x (< 0.3*535=160.5)
        let (u6, r6) = mk_unitig(40, 30); // shallow 2-unitig NUMT component at 30x (< 0.3*215=64.5)
        let (u7, r7) = mk_unitig(40, 30);
        let unitigs = vec![u0, u1, u2, u3, u4, u5, u6, u7];
        let links = [(((6, true), (7, true)), 10)];
        let kmer = vec![b'A'; 101];
        let kmers: Vec<&[u8]> = vec![kmer.as_slice(); count.len()];
        let run = |high_error: bool| {
            let mut alive = vec![true; count.len()];
            let mut stats = CleanStats::default();
            let mut audit = Vec::new();
            clean(
                &unitigs,
                &links,
                &count,
                101,
                535.0,
                &kmers,
                &mut alive,
                &mut stats,
                &mut audit,
                false,
                None,
                None,
                None,
                high_error,
                None,
                None,
            ).unwrap();
            (alive, stats)
        };
        // high-error reads (CLR): the repeat-inflated depth is replaced by the 1x median
        let (alive, stats) = run(true);
        assert!(alive[r5.start], "150x genuine 1x component must survive 2x-inflated depth 535");
        assert!(!alive[r6.start] && !alive[r7.start], "30x shallow NUMT component must still be removed");
        assert_eq!(stats.shallow_component_removed, 2);
        // every other read type keeps the old cut at 0.3 x the given depth (160.5)
        let (alive, stats) = run(false);
        assert!(!alive[r5.start], "switch off: 150x component is under 0.3 x 535 and goes, as before");
        assert!(!alive[r6.start] && !alive[r7.start]);
        assert!(alive[r3.start], "205x component stays above 0.3 x 535");
        assert_eq!(stats.shallow_component_removed, 3);

        // Case B: normal depth=100 graph with 60% shallow 25x component (< 0.3*100) must ignore the <30x
        // tail when computing shallow_reference_depth and remove the 25x shallow component.
        let dp_b = vec![100.0, 25.0, 25.0];
        let len_b = vec![2_000, 3_000, 3_000];
        let rem_b = vec![false; 3];
        assert_eq!(shallow_reference_depth(&dp_b, &len_b, &rem_b, 404, 100.0), 100.0);
    }

}
