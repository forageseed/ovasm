//! Stage 2: read evidence on an assembly graph (`ovasm check evidence`).
//!
//! Every GFA link becomes a junction sequence (end of the left segment + start of the right
//! segment, `flank` bp each side). A read supports a link when its exact k-mer hits on that
//! junction are collinear (one diagonal) and anchor at least `min_anchor` bp on both sides of
//! the joint. From the supported links of one read, consecutive joints spaced by a segment's
//! length form traversals `X -> S -> Y`; at a repeat with two entries and two exits these give
//! the two pairings (the "master" and the recombinant configuration) and the minority share.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::Serialize;

use crate::kmer::CanonicalKmers;
use crate::recruit::{peak_rss_mb, read_batches};
use crate::repeat_depth::{FlankCalibration, Measure};

pub(crate) mod backbone_hits;
mod junction_flanks;

/// Oriented segment: (segment index, forward?).
pub type Oriented = (usize, bool);

pub struct Graph {
    pub names: Vec<String>,
    pub seqs: Vec<Vec<u8>>,
    /// Unique physical adjacencies (from, to) with GFA orientation.
    pub links: Vec<(Oriented, Oriented)>,
    /// Overlap (bp) of each link: the end of `from` equals the start of `to` over this length.
    pub overlaps: Vec<usize>,
}

#[inline]
fn revcomp_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        b'R' | b'r' => b'Y',
        b'Y' | b'y' => b'R',
        b'S' | b's' => b'S',
        b'W' | b'w' => b'W',
        b'K' | b'k' => b'M',
        b'M' | b'm' => b'K',
        b'B' | b'b' => b'V',
        b'D' | b'd' => b'H',
        b'H' | b'h' => b'D',
        b'V' | b'v' => b'B',
        _ => b'N',
    }
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().copied().map(revcomp_base).collect()
}

pub(crate) fn flip(o: Oriented) -> Oriented {
    (o.0, !o.1)
}

pub fn parse_gfa(path: &Path) -> Result<Graph> {
    let text =
        fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?;
    let mut g = Graph {
        names: Vec::new(),
        seqs: Vec::new(),
        links: Vec::new(),
        overlaps: Vec::new(),
    };
    let mut index: FxHashMap<String, usize> = FxHashMap::default();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.first() == Some(&"S") {
            if f.len() < 3 || f[2] == "*" {
                bail!(
                    "segment {:?} has no sequence; evidence needs sequences in the GFA",
                    f.get(1)
                );
            }
            index.insert(f[1].to_string(), g.names.len());
            g.names.push(f[1].to_string());
            g.seqs.push(f[2].as_bytes().to_ascii_uppercase());
        }
    }
    let mut adjacencies = BTreeSet::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.first() != Some(&"L") {
            continue;
        }
        if f.len() < 6 {
            bail!("malformed link line: {line}");
        }
        let overlap = match f[5] {
            "*" => 0,
            cigar => cigar
                .strip_suffix('M')
                .and_then(|n| n.parse::<usize>().ok())
                .with_context(|| format!("link {line:?}: overlap must be <n>M"))?,
        };
        let seg = |name: &str| {
            index
                .get(name)
                .copied()
                .with_context(|| format!("link to unknown segment {name}"))
        };
        let (a, b) = ((seg(f[1])?, f[2] == "+"), (seg(f[3])?, f[4] == "+"));
        if overlap >= g.seqs[a.0].len() || overlap >= g.seqs[b.0].len() {
            bail!("link {line:?}: overlap is not shorter than both segments");
        }
        // Some producers emit both A -> B and reverse-complement B -> A.
        // These are the same adjacency, not competing read assignments. Different
        // orientations or overlaps still describe distinct candidate junctions.
        if adjacencies.insert((Graph::link_key(a, b), overlap)) {
            g.links.push((a, b));
            g.overlaps.push(overlap);
        }
    }
    Ok(g)
}

impl Graph {
    pub(crate) fn oriented_seq(&self, o: Oriented) -> Vec<u8> {
        if o.1 {
            self.seqs[o.0].clone()
        } else {
            revcomp(&self.seqs[o.0])
        }
    }

    pub fn label(&self, o: Oriented) -> String {
        format!("{}{}", self.names[o.0], if o.1 { '+' } else { '-' })
    }

    /// Canonical key of a link: a link and its reverse complement are the same adjacency.
    fn link_key(a: Oriented, b: Oriented) -> (Oriented, Oriented) {
        let rc = (flip(b), flip(a));
        if (a, b) <= rc {
            (a, b)
        } else {
            rc
        }
    }
}

#[derive(Clone, Copy)]
pub struct EvidenceParams {
    /// Count exact overlap-edge words separately from long-span repeat evidence.
    pub short_read_adjacency: bool,
    pub k: usize,
    pub flank: usize,
    pub min_anchor: usize,
    /// Hits whose diagonals differ by at most this many bp are chained.
    pub diag_tol: i64,
    pub min_side_hits: usize,
    /// Allowed deviation of joint spacing from the middle segment length (fraction, floor 50 bp).
    pub spacing_tol: f64,
    pub bootstrap: usize,
    pub seed: u64,
    /// Longest segment still treated as a repeat inside phased paths.
    pub max_repeat_len: usize,
}

pub(crate) struct Junction {
    link: usize,
    /// Joint = end of the left segment in junction coordinates (the overlap lies just before it).
    left_len: usize,
    overlap: usize,
    /// Required anchor on each side: `min_anchor`, capped at 90% of a short segment
    /// (a read covering nearly all of a short segment is as strong as it gets).
    anchor_left: i64,
    anchor_right: i64,
}

pub(crate) struct Index {
    k: usize,
    junctions: Vec<Junction>,
    /// canonical k-mer -> (junction, position in junction, k-mer is forward-canonical there)
    map: FxHashMap<u64, Vec<(u32, u32, bool)>>,
}

struct AdjacencyWord {
    seq: Vec<u8>,
    reverse: Vec<u8>,
    links: Vec<usize>,
    occurs_inside_segment: bool,
}

struct AdjacencyIndex {
    words: Vec<AdjacencyWord>,
    prefixes: FxHashMap<u64, Vec<(usize, bool)>>,
    k: usize,
}

/// A dense de Bruijn edge is witnessed by its overlap plus a base on either side.
/// Keep at least the evidence k bases when the overlap is shorter. This word proves
/// local adjacency only: it never enters the crossing, traversal or phasing counts.
fn adjacency_index(g: &Graph, p: &EvidenceParams) -> AdjacencyIndex {
    let mut index = AdjacencyIndex {
        words: Vec::new(),
        prefixes: FxHashMap::default(),
        k: p.k,
    };
    let mut identical: BTreeMap<Vec<u8>, Vec<usize>> = BTreeMap::new();
    if !p.short_read_adjacency {
        return index;
    }
    for (li, &(a, b)) in g.links.iter().enumerate() {
        let ov = g.overlaps[li];
        if ov == 0 {
            continue;
        }
        let (left, right) = (g.oriented_seq(a), g.oriented_seq(b));
        if left[left.len() - ov..] != right[..ov] {
            continue;
        }
        let extra = p.k.saturating_sub(ov).max(2);
        let (l, r) = (extra / 2, extra - extra / 2);
        if left.len() - ov < l || right.len() - ov < r {
            continue;
        }
        let mut word = left[left.len() - ov - l..].to_vec();
        word.extend_from_slice(&right[ov..ov + r]);
        let reverse = revcomp(&word);
        identical.entry(word.min(reverse)).or_default().push(li);
    }
    for (seq, links) in identical {
        let (pos, key) = CanonicalKmers::new(&seq, p.k).next().unwrap();
        let fwd = forward_is_canonical(&seq[pos..pos + p.k], key);
        index
            .prefixes
            .entry(key)
            .or_default()
            .push((index.words.len(), fwd));
        index.words.push(AdjacencyWord {
            reverse: revcomp(&seq),
            seq,
            links,
            occurs_inside_segment: false,
        });
    }
    // An edge word also found inside a segment cannot identify that edge from a
    // short read. Retain its count as ambiguous instead of claiming adjacency.
    for seq in &g.seqs {
        for wi in matching_adjacency_words(seq, &index) {
            index.words[wi].occurs_inside_segment = true;
        }
    }
    index
}

fn matching_adjacency_words(read: &[u8], index: &AdjacencyIndex) -> BTreeSet<usize> {
    let mut matches = BTreeSet::new();
    for (pos, key) in CanonicalKmers::new(read, index.k) {
        let Some(words) = index.prefixes.get(&key) else {
            continue;
        };
        let fwd = forward_is_canonical(&read[pos..pos + index.k], key);
        for &(wi, prefix_fwd) in words {
            let word = &index.words[wi];
            let (start, target) = if fwd == prefix_fwd {
                (Some(pos), &word.seq)
            } else {
                ((pos + index.k).checked_sub(word.seq.len()), &word.reverse)
            };
            let Some(start) = start else {
                continue;
            };
            let Some(aligned) = read.get(start..start + target.len()) else {
                continue;
            };
            if !aligned.eq_ignore_ascii_case(target) {
                continue;
            }
            matches.insert(wi);
        }
    }
    matches
}

fn adjacencies(read: &[u8], index: &AdjacencyIndex) -> (Vec<usize>, Vec<usize>) {
    let (mut supported, mut ambiguous) = (BTreeSet::new(), BTreeSet::new());
    for wi in matching_adjacency_words(read, index) {
        let word = &index.words[wi];
        if word.links.len() == 1 && !word.occurs_inside_segment {
            supported.insert(word.links[0]);
        } else {
            ambiguous.extend(word.links.iter().copied());
        }
    }
    (
        supported.into_iter().collect(),
        ambiguous.into_iter().collect(),
    )
}

fn forward_is_canonical(kmer_seq: &[u8], canon: u64) -> bool {
    let mut v = 0u64;
    for &b in kmer_seq {
        v = (v << 2)
            | match b.to_ascii_uppercase() {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                _ => 3,
            };
    }
    v == canon
}

/// Bp without a shared k-mer after which a common beginning has ended (a substitution breaks k
/// k-mers, a small indel a few more).
const SHARED_GAP: usize = 100;

/// Near-identical beginning of `x` and `y`: exact k-mer matches along one diagonal, which may
/// drift by `tol` bp (small indels), until none for `SHARED_GAP` bp. Returns where it ends in
/// `x` and in `y` (0 when they begin differently).
#[derive(Clone, Copy)]
struct OrientedSlice<'a> {
    seq: &'a [u8],
    forward: bool,
    skip: usize,
}

impl<'a> OrientedSlice<'a> {
    fn new(seq: &'a [u8], forward: bool, skip: usize) -> Self {
        Self { seq, forward, skip }
    }

    #[inline]
    fn len(&self) -> usize {
        self.seq.len().saturating_sub(self.skip)
    }

    #[inline]
    fn byte_at(&self, i: usize) -> u8 {
        if self.forward {
            self.seq[self.skip + i]
        } else {
            revcomp_base(self.seq[self.seq.len() - 1 - self.skip - i])
        }
    }
}

fn shared_beginning_slices(x: OrientedSlice<'_>, y: OrientedSlice<'_>, k: usize, tol: i64) -> (usize, usize) {
    let (mut diag, mut end, mut i) = (0i64, 0usize, 0usize);
    while i + k <= x.len() && i <= end + SHARED_GAP {
        let hit = (0..=tol).flat_map(|t| [t, -t]).find(|&t| {
            let q = i as i64 + diag + t;
            q >= 0
                && q as usize + k <= y.len()
                && (0..k).all(|j| x.byte_at(i + j) == y.byte_at(q as usize + j))
        });
        if let Some(t) = hit {
            diag += t;
            end = i + k;
        }
        i += 1;
    }
    (end, (end as i64 + diag).max(0) as usize)
}

#[cfg(test)]
fn shared_beginning(x: &[u8], y: &[u8], k: usize, tol: i64) -> (usize, usize) {
    shared_beginning_slices(
        OrientedSlice::new(x, true, 0),
        OrientedSlice::new(y, true, 0),
        k,
        tol,
    )
}

/// Junction window (bp beyond the overlap) on the [left, right] side of every link: `flank`, or
/// further where links at the same segment end only diverge after a long shared stretch. Their
/// hits there count for both, so a read must outscore the rival exit on the rest of the window
/// (`pick_winner`); when even a read through all of it cannot, both windows reach `flank` past
/// the shared stretch. A17's mitochondrion: a 2.7 kb branch began with the main exit's first
/// 2,155 bp but for 3 substitutions, and all 152 reads across the circle's join were ambiguous.
fn windows_from_slices<'a>(
    seg_seq: impl Fn(usize) -> &'a [u8],
    links: &[(Oriented, Oriented)],
    overlaps: &[usize],
    p: &EvidenceParams,
    flank: usize,
) -> Vec<[usize; 2]> {
    let mut win = vec![[flank; 2]; links.len()];
    // segment end -> (link, its side beyond that end, that side read away from the joint)
    let mut ends: FxHashMap<(usize, bool), Vec<(usize, usize, OrientedSlice<'a>)>> =
        FxHashMap::default();
    for (li, &(a, b)) in links.iter().enumerate() {
        let ov = overlaps[li];
        // leaves a's right end if a is forward; enters b's left end if b is forward
        ends.entry((a.0, a.1))
            .or_default()
            .push((li, 1, OrientedSlice::new(seg_seq(b.0), b.1, ov)));
        ends.entry((b.0, !b.1))
            .or_default()
            .push((li, 0, OrientedSlice::new(seg_seq(a.0), !a.1, ov)));
    }
    // a read through the whole window: `flank` hits on each side of its own exit, the shared
    // ones on the other's far side
    let decided = |shared: usize| {
        let w = flank as u32;
        pick_winner(&[2 * w, w + shared.min(flank) as u32]).is_some()
    };
    for rivals in ends.values() {
        for (i, &(li, si, x)) in rivals.iter().enumerate() {
            for &(lj, sj, y) in &rivals[i + 1..] {
                if li == lj {
                    continue;
                }
                let (ex, ey) = shared_beginning_slices(x, y, p.k, p.diag_tol);
                if !decided(ex.min(ey)) {
                    win[li][si] = win[li][si].max(ex + flank);
                    win[lj][sj] = win[lj][sj].max(ey + flank);
                }
            }
        }
    }
    win
}

fn windows(g: &Graph, p: &EvidenceParams, flank: usize) -> Vec<[usize; 2]> {
    windows_from_slices(|i| &g.seqs[i], &g.links, &g.overlaps, p, flank)
}

/// Most ways a short junction side goes on into the graph (`onward`); a side with more keeps its
/// own sequence alone.
const ONWARD_WAYS: usize = 8;

/// The sequences beyond the end of `o`, one per way through the segments after it (each after its
/// overlap), up to `want` bp; a way ends early at a dead end or a segment it already passed. One
/// empty sequence when `o` leads nowhere or more than `ONWARD_WAYS` ways do.
fn onward(
    g: &Graph,
    next: &FxHashMap<Oriented, Vec<(Oriented, usize)>>,
    o: Oriented,
    want: usize,
) -> Vec<Vec<u8>> {
    let mut done: Vec<Vec<u8>> = Vec::new();
    // (way so far, its last segment, segments passed)
    let mut open = vec![(Vec::new(), o, vec![o.0])];
    while let Some((way, at, seen)) = open.pop() {
        let ahead: Vec<&(Oriented, usize)> = next
            .get(&at)
            .into_iter()
            .flatten()
            .filter(|(nx, _)| !seen.contains(&nx.0))
            .collect();
        if way.len() >= want || ahead.is_empty() {
            done.push(way);
        }
        else {
            for &&(nx, ov) in &ahead {
                let s = g.oriented_seq(nx);
                let mut w = way.clone();
                w.extend_from_slice(&s[ov.min(s.len())..]);
                let mut passed = seen.clone();
                passed.push(nx.0);
                open.push((w, nx, passed));
            }
        }
        if done.len() + open.len() > ONWARD_WAYS {
            return vec![Vec::new()];
        }
    }
    for w in &mut done {
        w.truncate(want);
    }
    done.sort();
    done.dedup();
    done
}

/// Where the junction sequence of one link comes from: the last `left_len` bases of oriented `a`
/// (from `left_skip` on) followed by `right_len` bases of oriented `b` after their overlap.
#[derive(Clone, Copy)]
pub(crate) struct JunctionPiece {
    a: Oriented,
    b: Oriented,
    left_skip: usize,
    left_len: usize,
    overlap: usize,
    right_len: usize,
}

/// The junction of every link, in link order (`build_index`, `backbone_hits::Layout`).
pub(crate) fn junction_pieces_from_slices<'a>(
    seg_seq: impl Fn(usize) -> &'a [u8],
    links: &[(Oriented, Oriented)],
    overlaps: &[usize],
    p: &EvidenceParams,
) -> Vec<(Junction, JunctionPiece)> {
    // keep room beyond the anchor so one error at the flank edge cannot veto support
    let win = windows_from_slices(&seg_seq, links, overlaps, p, p.flank.max(p.min_anchor + 500));
    links
        .iter()
        .enumerate()
        .map(|(li, &(a, b))| {
            let (la, lb) = (seg_seq(a.0).len(), seg_seq(b.0).len());
            // Left keeps the overlap at its end; right starts after it. Support must reach the
            // unique sequence on both sides of the overlap.
            let ov = overlaps[li];
            let [wl, wr] = win[li];
            let left_skip = la.saturating_sub(wl + ov);
            let left_len = la - left_skip;
            let right_len = lb.min(ov + wr) - ov;
            let junction = Junction {
                link: li,
                left_len,
                overlap: ov,
                anchor_left: p.min_anchor.min((left_len - ov) * 9 / 10) as i64,
                anchor_right: p.min_anchor.min(right_len * 9 / 10) as i64,
            };
            (junction, JunctionPiece { a, b, left_skip, left_len, overlap: ov, right_len })
        })
        .collect()
}

pub(crate) fn build_index(g: &Graph, p: &EvidenceParams) -> Index {
    let mut idx = Index {
        k: p.k,
        junctions: Vec::new(),
        map: FxHashMap::default(),
    };
    // keep room beyond the anchor so one error at the flank edge cannot veto support
    let win = windows(g, p, p.flank.max(p.min_anchor + 500));
    let mut next: FxHashMap<Oriented, Vec<(Oriented, usize)>> = FxHashMap::default();
    for (li, &(a, b)) in g.links.iter().enumerate() {
        next.entry(a).or_default().push((b, g.overlaps[li]));
        next.entry(flip(b)).or_default().push((flip(a), g.overlaps[li]));
    }
    // a side must hold `min_side_hits` k-mers
    let reach = p.k + p.min_side_hits - 1;
    for (li, &(a, b)) in g.links.iter().enumerate() {
        let sa = g.oriented_seq(a);
        let sb = g.oriented_seq(b);
        // Left keeps the overlap at its end; right starts after it. Support must reach the
        // unique sequence on both sides of the overlap.
        let ov = g.overlaps[li];
        let [wl, wr] = win[li];
        let own_left_seq = &sa[sa.len().saturating_sub(wl + ov)..];
        let own_right_seq = &sb[ov..sb.len().min(ov + wr)];
        // A side shorter than `min_anchor` goes on into the segments beyond it, one junction per
        // way (`onward`): reads cross a link into a short segment and go on. Without this a link
        // whose side holds fewer than `min_side_hits` k-mers had no read at all. Nipponbare ONT
        // mitochondrion (e632af1): all 81 such links of 348 (u39+ -> u241+, 80 bp overlap into a
        // 108 bp segment) had 0 reads, and the molecule broke at each: 27 pieces. A read takes
        // one way; `crossings` keeps one crossing per link.
        let (own_left, own_right) = (own_left_seq.len() - ov, own_right_seq.len());
        let befores = if own_left < p.min_anchor {
            onward(g, &next, flip(a), p.min_anchor - own_left)
        } else {
            vec![Vec::new()]
        };
        let afters = if own_right < p.min_anchor {
            onward(g, &next, b, p.min_anchor - own_right)
        } else {
            vec![Vec::new()]
        };
        let anchor = |own: usize, all: usize| {
            let anchor = p.min_anchor.min(own * 9 / 10);
            if all > own { anchor.max(reach).min(all) } else { anchor }
        };
        for before in &befores {
        for after in &afters {
        let mut left = revcomp(before);
        left.extend_from_slice(own_left_seq);
        let mut right = own_right_seq.to_vec();
        right.extend_from_slice(after);
        let (anchor_left, anchor_right) = (anchor(own_left, left.len() - ov), anchor(own_right, right.len()));
        let mut j = left.clone();
        j.extend_from_slice(&right);
        let ji = idx.junctions.len() as u32;
        for (pos, kmer) in CanonicalKmers::new(&j, p.k) {
            let fwd = forward_is_canonical(&j[pos..pos + p.k], kmer);
            idx.map.entry(kmer).or_default().push((ji, pos as u32, fwd));
        }
        idx.junctions.push(Junction {
            link: li,
            left_len: left.len(),
            overlap: ov,
            anchor_left: anchor_left as i64,
            anchor_right: anchor_right as i64,
        });
        }
        }
    }
    idx
}

/// A supported link in one read, in read coordinates and read direction: the read leaves
/// `from` at `from_end` and enters `to` at `to_start` (`to_start = from_end - overlap`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Crossing {
    link: usize,
    along: bool,
    to_start: i64,
    from_end: i64,
    /// Collinear k-mer hits supporting this crossing (both sides).
    score: u32,
    /// Hits over the k-mers the read spans, on its sparser side: near 1 for a copy of the junction
    /// (a HiFi error costs k of them), far less for a read that only resembles it.
    share: f32,
}

/// Collinear k-mer hits of a read on every junction: (junction, along) -> sorted
/// [(diagonal, junction position)].
fn junction_hits(read: &[u8], idx: &Index) -> FxHashMap<(u32, bool), Vec<(i64, u32)>> {
    let k = idx.k as i64;
    let mut hits: FxHashMap<(u32, bool), Vec<(i64, u32)>> = FxHashMap::default();
    for (rpos, kmer) in CanonicalKmers::new(read, idx.k) {
        let Some(entries) = idx.map.get(&kmer) else {
            continue;
        };
        let rfwd = forward_is_canonical(&read[rpos..rpos + idx.k], kmer);
        for &(ji, jpos, jfwd) in entries {
            let along = rfwd == jfwd;
            let diag = if along {
                rpos as i64 - jpos as i64
            } else {
                rpos as i64 + jpos as i64 + k
            };
            hits.entry((ji, along)).or_default().push((diag, jpos));
        }
    }
    for h in hits.values_mut() {
        h.sort_unstable();
    }
    hits
}

/// Chains of hits on one diagonal (within `diag_tol`), as index ranges into sorted hits.
fn diagonal_chains(h: &[(i64, u32)], diag_tol: i64) -> Vec<std::ops::Range<usize>> {
    let mut out = Vec::new();
    let mut start = 0;
    while start < h.len() {
        let mut end = start + 1;
        while end < h.len() && h[end].0 - h[end - 1].0 <= diag_tol {
            end += 1;
        }
        out.push(start..end);
        start = end;
    }
    out
}

/// Hits on the unique left and right side of a junction when the chain anchors on both sides
/// as a crossing needs (`anchor_left`/`anchor_right`, `min_side_hits`), else None.
fn anchored_sides(
    chain: &[(i64, u32)],
    junction: &Junction,
    k: i64,
    p: &EvidenceParams,
) -> Option<(usize, usize, i64, i64)> {
    let joint = junction.left_len as i64;
    let unique_left_end = joint - junction.overlap as i64;
    let min_j = chain.iter().map(|x| x.1 as i64).min()?;
    let max_j = chain.iter().map(|x| x.1 as i64 + k).max()?;
    let left = chain
        .iter()
        .filter(|x| (x.1 as i64 + k) <= unique_left_end)
        .count();
    let right = chain.iter().filter(|x| x.1 as i64 >= joint).count();
    (unique_left_end - min_j >= junction.anchor_left
        && max_j - joint >= junction.anchor_right
        && left >= p.min_side_hits
        && right >= p.min_side_hits)
        .then_some((left, right, min_j, max_j))
}

/// How many times one read crosses each link: its anchored chains on separate diagonals,
/// the more of the two orientations. `crossings` keeps one crossing per link and orientation
/// (the best chain), so a read through a tandem array, which passes the array's unit
/// junction once per copy, shows as one pass there; this counts each pass. Haliclona
/// indistincta (ERR12666651, PMAT2 panel): one read held five copies of the 986 bp unit of its
/// control-region array, eleven reads three, while the walks recorded at most one.
///
/// With each count go the read distances between consecutive passes (their diagonals differ by
/// the unit's length): a read longer than a circular genome also crosses its links twice, a whole
/// turn apart, which is no tandem unit.
pub(crate) fn crossing_copies(
    read: &[u8],
    idx: &Index,
    p: &EvidenceParams,
) -> FxHashMap<usize, (u32, Vec<i64>)> {
    let k = idx.k as i64;
    let mut out: FxHashMap<usize, (u32, Vec<i64>)> = FxHashMap::default();
    for ((ji, _along), h) in junction_hits(read, idx) {
        let junction = &idx.junctions[ji as usize];
        let diags: Vec<i64> = diagonal_chains(&h, p.diag_tol)
            .into_iter()
            .filter(|r| anchored_sides(&h[r.clone()], junction, k, p).is_some())
            .map(|r| h[r.start + (r.end - r.start) / 2].0)
            .collect();
        let n = diags.len() as u32;
        if n > out.get(&junction.link).map_or(0, |e| e.0) {
            let spacing = diags.windows(2).map(|w| w[1] - w[0]).collect();
            out.insert(junction.link, (n, spacing));
        }
    }
    out
}

/// The best anchored chain of one read on one junction and orientation, offered chain by chain
/// in diagonal order (`crossings`; `backbone_hits` offers the same chains from range counts).
#[derive(Default)]
struct BestChain {
    left: usize,
    right: usize,
    diag: i64,
    share: f32,
}

impl BestChain {
    /// A chain anchored on both sides (`anchored_sides`): `left`/`right` hits, junction span
    /// [`min_j`, `max_j`), diagonal of its middle hit computed only when the chain is kept.
    fn offer(
        &mut self,
        junction: &Junction,
        k: i64,
        (left, right, min_j, max_j): (usize, usize, i64, i64),
        middle_diag: impl FnOnce() -> i64,
    ) {
        if left.min(right) > self.left.min(self.right) {
            let joint = junction.left_len as i64;
            let unique_left_end = joint - junction.overlap as i64;
            // k-mers between two junction positions
            let spanned = |from: i64, to: i64| (to - from - k + 1).max(1) as f32;
            self.left = left;
            self.right = right;
            self.diag = middle_diag();
            self.share = (left as f32 / spanned(min_j, unique_left_end))
                .min(right as f32 / spanned(joint, max_j));
        }
    }

    fn crossing(&self, junction: &Junction, along: bool) -> Option<Crossing> {
        (self.left > 0).then(|| {
            let joint = junction.left_len as i64;
            let ov = junction.overlap as i64;
            // Along: [.. left unique | overlap | right ..] -> `to` starts at the overlap.
            // Against: the read shows the reverse complement, so the overlap follows the joint.
            let (to_start, from_end) = if along {
                (self.diag + joint - ov, self.diag + joint)
            } else {
                (self.diag - joint, self.diag - joint + ov)
            };
            Crossing {
                link: junction.link,
                along,
                to_start,
                from_end,
                score: (self.left + self.right) as u32,
                share: self.share,
            }
        })
    }
}

/// Offer every chain of one junction's sorted hits (`junction_hits`) to `best`.
fn offer_chains(best: &mut BestChain, h: &[(i64, u32)], junction: &Junction, k: i64, p: &EvidenceParams) {
    for range in diagonal_chains(h, p.diag_tol) {
        let chain = &h[range];
        if let Some(sides) = anchored_sides(chain, junction, k, p) {
            best.offer(junction, k, sides, || chain[chain.len() / 2].0);
        }
    }
}

pub(crate) fn crossings(read: &[u8], idx: &Index, p: &EvidenceParams) -> Vec<Crossing> {
    let k = idx.k as i64;
    // a link has one junction per way its short sides go on (`build_index`): keep its best
    let mut best: FxHashMap<(usize, bool), Crossing> = FxHashMap::default();
    for ((ji, along), h) in junction_hits(read, idx) {
        let junction = &idx.junctions[ji as usize];
        let mut chain = BestChain::default();
        offer_chains(&mut chain, &h, junction, k, p);
        if let Some(c) = chain.crossing(junction, along) {
            let e = best.entry((c.link, along)).or_insert(c);
            if c.score > e.score {
                *e = c;
            }
        }
    }
    let mut out: Vec<Crossing> = best.into_values().collect();
    out.sort_by_key(|c| (c.link, c.along));
    out
}

/// Decide between crossings that compete for the same place in a read: alternatives out of
/// (or into) the same segment end, e.g. `u7+ -> u9+` vs `u7+ -> u10+` when u9 and u10 begin
/// with the same sequence. `scores[i]` is the number of collinear k-mer hits of alternative i;
/// the shared side contributes equally, so differences come from the side that diverges.
/// Returns the index of the alternative the read supports, or `None` when the read cannot
/// tell them apart (it is then reported as ambiguous and counted for none of them).
fn pick_winner(scores: &[u32]) -> Option<usize> {
    // Best must beat the runner-up by both an absolute margin (noise on noisy reads) and a
    // relative one (the shared side inflates both scores on long reads).
    let mut order: Vec<usize> = (0..scores.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(scores[i]));
    let (best, second) = (scores[order[0]], scores.get(order[1]).copied().unwrap_or(0));
    (best >= second + 10.max(second / 20)).then_some(order[0])
}

/// Oriented (from, to) of a crossing in read direction.
fn crossing_ends_links(links: &[(Oriented, Oriented)], c: &Crossing) -> (Oriented, Oriented) {
    let (a, b) = links[c.link];
    if c.along {
        (a, b)
    } else {
        (flip(b), flip(a))
    }
}

/// Whether the read shows `m`'s `to` segment in full: another crossing leaves that segment about
/// its length after `m` enters it (or, with `backward`, enters `m`'s `from` about its length
/// before `m` leaves it).
fn walked_through_lens(
    links: &[(Oriented, Oriented)],
    seg_lens: &[usize],
    cs: &[Crossing],
    m: &Crossing,
    backward: bool,
    tol: f64,
) -> bool {
    let (mf, mt) = crossing_ends_links(links, m);
    let seg = if backward { mf } else { mt };
    let len = seg_lens[seg.0] as f64;
    cs.iter().any(|c| {
        let (cf, ct) = crossing_ends_links(links, c);
        let span = if backward {
            (ct == seg).then(|| (m.from_end - c.to_start) as f64)
        } else {
            (cf == seg).then(|| (c.from_end - m.to_start) as f64)
        };
        span.is_some_and(|s| (s - len).abs() <= (len * tol).max(50.0))
    })
}

/// Competitive assignment within one read. Returns the crossings kept and the links of groups
/// the read could not resolve.
///
/// Rivals are first compared by their collinear hits. When that is a tie, e.g. because one exit
/// is entirely a prefix of the other so the link's flanks cannot separate them, the read's next
/// (or previous) crossing decides: the rival whose segment the read demonstrably walks through
/// wins, if exactly one does.
pub(crate) fn assign(g: &Graph, cs: Vec<Crossing>, tol: f64) -> (Vec<Crossing>, Vec<usize>) {
    let seg_lens: Vec<usize> = g.seqs.iter().map(Vec::len).collect();
    assign_with_lens(&g.links, &seg_lens, cs, tol)
}

fn find_group(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// The crossings of one read in groups of rivals (crossings of different links that leave one
/// segment end, or enter one, within `SAME_PLACE` bp of each other, and all joined through such
/// pairs), each group in index order. The groups come in the order of the pairwise scan this
/// replaces: that scan met the rival pairs (i, j), i < j, by i then j, and gave the group of j the
/// number of the group of i, so a group is numbered by the root the same unions leave here.
fn rival_groups(links: &[(Oriented, Oriented)], cs: &[Crossing]) -> Vec<Vec<usize>> {
    const SAME_PLACE: i64 = 100;
    let ends = |c: &Crossing| crossing_ends_links(links, c);
    let n = cs.len();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    if n > 1 {
        let mut by_from: FxHashMap<Oriented, Vec<usize>> = FxHashMap::default();
        let mut by_to: FxHashMap<Oriented, Vec<usize>> = FxHashMap::default();
        for (i, c) in cs.iter().enumerate() {
            let (fi, ti) = ends(c);
            by_from.entry(fi).or_default().push(i);
            by_to.entry(ti).or_default().push(i);
        }
        let mut near = |buckets: FxHashMap<Oriented, Vec<usize>>, at: &dyn Fn(usize) -> i64| {
            for mut bucket in buckets.into_values() {
                if bucket.len() < 2 {
                    continue;
                }
                bucket.sort_unstable_by_key(|&i| at(i));
                for a in 0..bucket.len() {
                    let ia = bucket[a];
                    for &ib in &bucket[a + 1..] {
                        if at(ib) - at(ia) > SAME_PLACE {
                            break;
                        }
                        if cs[ia].link != cs[ib].link {
                            pairs.push((ia.min(ib), ia.max(ib)));
                        }
                    }
                }
            }
        };
        near(by_from, &|i| cs[i].from_end);
        near(by_to, &|i| cs[i].to_start);
    }
    pairs.sort_unstable();
    pairs.dedup();
    let mut parent: Vec<usize> = (0..n).collect();
    for (i, j) in pairs {
        let (ri, rj) = (find_group(&mut parent, i), find_group(&mut parent, j));
        if ri != rj {
            parent[rj] = ri;
        }
    }
    let mut groups: Vec<Vec<usize>> = vec![Vec::new(); n];
    for i in 0..n {
        let root = find_group(&mut parent, i);
        groups[root].push(i);
    }
    groups.retain(|g| !g.is_empty());
    groups
}

fn assign_with_lens(
    links: &[(Oriented, Oriented)],
    seg_lens: &[usize],
    cs: Vec<Crossing>,
    tol: f64,
) -> (Vec<Crossing>, Vec<usize>) {
    let ends = |c: &Crossing| crossing_ends_links(links, c);
    let (mut kept, mut ambiguous) = (Vec::new(), Vec::new());
    for group in rival_groups(links, &cs) {
        let members: Vec<&Crossing> = group.iter().map(|&i| &cs[i]).collect();
        if members.len() == 1 {
            kept.push(*members[0]);
            continue;
        }
        let scores: Vec<u32> = members.iter().map(|c| c.score).collect();
        let by_walk = || {
            // rivals sharing their `from` differ in where the read goes next, else where it came from
            let backward = ends(members[0]).0 != ends(members[1]).0;
            let through: Vec<usize> = (0..members.len())
                .filter(|&i| walked_through_lens(links, seg_lens, &cs, members[i], backward, tol))
                .collect();
            (through.len() == 1).then(|| through[0])
        };
        match pick_winner(&scores).or_else(by_walk) {
            Some(w) => kept.push(*members[w]),
            None => ambiguous.extend(members.iter().map(|c| c.link)),
        }
    }
    (kept, ambiguous)
}

/// Complete original-record witnesses for a candidate junction. A read is counted once,
/// even if the caller supplied the same record in more than one input file.
#[derive(Clone, Debug, Serialize)]
pub struct JunctionWitness {
    pub read_id: String,
    pub read_length: usize,
    pub repeat_query_start: i64,
    pub repeat_query_end: i64,
    pub along: bool,
    pub collinear_hits: u32,
    pub nuclear_flanked: bool,
}

pub(crate) struct JunctionSupport {
    pub records_scanned: u64,
    pub unique_records: u64,
    pub eligible_counts: Vec<u64>,
    pub witnesses: Vec<Vec<JunctionWitness>>,
    pub ambiguous_reads: Vec<u64>,
}

/// Least `Crossing::share` of a junction witness. The candidate junctions are all the graph
/// there is, so nothing outscores a read from elsewhere that resembles one of them: in the
/// Schoenoplectus lacustris plastid, 21 sub-k inverted repeats of the large single-copy region
/// gained 8-512 alternative reads each, all from the inverted repeat or through the normal
/// junction, with 26-1,170 collinear hits where a read through both windows has ~3,900; restored,
/// they cut the region into 43 pieces and 11 molecules of 0.4-2.2 kb.
const JUNCTION_MIN_SHARE: f32 = 0.5;

/// The same collinear-hit and competitive-assignment rules as `evidence`, without
/// bootstrap or topology inference, from reads that are copies of a junction's context
/// (`JUNCTION_MIN_SHARE`). `nuclear_flanked` evaluates the complete input
/// record; it must not infer origin from a recruitment label or short shared match.
///
/// `backbone`: the graph `g`'s segments are cut from, as (backbone, where each segment of `g`
/// starts in it); the reads are then looked up on the backbone once (`backbone_hits`), with the
/// same crossings. `OVASM_JUNCTION_INDEX=1` uses the per-junction index regardless.
fn collect_junction_support<F, C, K>(
    links: &[(Oriented, Oriented)],
    seg_lens: &[usize],
    inputs: &[PathBuf],
    p: &EvidenceParams,
    find_crossings: C,
    nuclear_flanked: F,
    keep_witness: K,
) -> Result<JunctionSupport>
where
    C: Fn(&[u8]) -> Vec<Crossing> + Sync,
    F: Fn(&crate::recruit::Rec, i64, i64) -> Result<bool> + Sync,
    K: Fn(usize) -> bool + Sync,
{
    use std::hash::Hasher;
    let mut eligible_counts = vec![0u64; links.len()];
    let mut witnesses = vec![Vec::new(); links.len()];
    let mut ambiguous_reads = vec![0; links.len()];
    let mut seen: FxHashMap<Vec<u8>, (usize, u64)> = FxHashMap::default();
    let mut records_scanned = 0;
    let (rx, reader) = read_batches(inputs);
    for batch in rx {
        records_scanned += batch.len() as u64;
        let supported: Vec<Result<_>> = batch
            .par_iter()
            .map(|r| {
                let id =
                    r.id.split(|c| c.is_ascii_whitespace())
                        .next()
                        .unwrap_or(&[]);
                if id.is_empty() {
                    bail!("junction evidence requires nonempty original read IDs");
                }
                let mut hash = rustc_hash::FxHasher::default();
                hash.write(&r.seq.to_ascii_uppercase());
                let mut close: Vec<Crossing> = find_crossings(&r.seq);
                close.retain(|c| c.share >= JUNCTION_MIN_SHARE);
                // `crossings` comes in hash order; the order decides which of a read's two
                // crossings of one link (both orientations) is its witness there
                close.sort_unstable_by_key(|c| (c.link, c.along));
                let (cs, ambiguous) = assign_with_lens(links, seg_lens, close, p.spacing_tol);
                let mut name: Option<String> = None;
                let mut per_link = rustc_hash::FxHashSet::default();
                let mut rows = Vec::new();
                for c in cs {
                    if !per_link.insert(c.link) {
                        continue;
                    }
                    let source = nuclear_flanked(r, c.to_start, c.from_end)?;
                    let witness = if keep_witness(c.link) {
                        let read_id = match &name {
                            Some(n) => n.clone(),
                            None => {
                                let s = std::str::from_utf8(id)?.to_string();
                                name = Some(s.clone());
                                s
                            }
                        };
                        Some(JunctionWitness {
                            read_id,
                            read_length: r.seq.len(),
                            repeat_query_start: c.to_start,
                            repeat_query_end: c.from_end,
                            along: c.along,
                            collinear_hits: c.score,
                            nuclear_flanked: source,
                        })
                    } else {
                        None
                    };
                    rows.push((c.link, source, witness));
                }
                Ok((id.to_vec(), r.seq.len(), hash.finish(), rows, ambiguous))
            })
            .collect();
        for result in supported {
            let (id, length, hash, rows, mut ambiguous) = result?;
            if let Some(previous) = seen.insert(id, (length, hash)) {
                if previous != (length, hash) {
                    bail!("the same read ID names different complete records in junction evidence");
                }
                continue;
            }
            for (link, source, row) in rows {
                if !source {
                    eligible_counts[link] += 1;
                }
                if let Some(row) = row {
                    witnesses[link].push(row);
                }
            }
            ambiguous.sort_unstable();
            ambiguous.dedup();
            for link in ambiguous {
                ambiguous_reads[link] += 1;
            }
        }
    }
    reader.join().expect("reader thread panicked")?;
    Ok(JunctionSupport {
        records_scanned,
        unique_records: seen.len() as u64,
        eligible_counts,
        witnesses,
        ambiguous_reads,
    })
}

pub(crate) fn junction_support_slices<F, K>(
    sg: &backbone_hits::SliceGraph<'_>,
    inputs: &[PathBuf],
    p: &EvidenceParams,
    nuclear_flanked: F,
    keep_witness: K,
) -> Result<JunctionSupport>
where
    F: Fn(&crate::recruit::Rec, i64, i64) -> Result<bool> + Sync,
    K: Fn(usize) -> bool + Sync,
{
    let filter = junction_flanks::JunctionFlanks::new(sg, p);
    let position_checked = |seq: &[u8], mut crossings: Vec<Crossing>| {
        crossings.retain(|c| c.share >= JUNCTION_MIN_SHARE && filter.supports(c, seq, p));
        crossings
    };
    let layout = std::env::var_os("OVASM_JUNCTION_INDEX")
        .is_none()
        .then(|| backbone_hits::Layout::new_from_slices(sg, p))
        .flatten();
    if let Some(layout) = layout {
        let seg_lens: Vec<usize> = sg.slices.iter().map(|s| s.len).collect();
        return collect_junction_support(
            &sg.links,
            &seg_lens,
            inputs,
            p,
            |seq| position_checked(seq, layout.crossings(seq, p)),
            nuclear_flanked,
            keep_witness,
        );
    }
    let mat = sg.materialize();
    let idx = build_index(&mat, p);
    let seg_lens: Vec<usize> = mat.seqs.iter().map(Vec::len).collect();
    collect_junction_support(
        &mat.links,
        &seg_lens,
        inputs,
        p,
        |seq| position_checked(seq, crossings(seq, &idx, p)),
        nuclear_flanked,
        keep_witness,
    )
}

#[allow(dead_code)]
pub(crate) fn junction_support<F>(
    g: &Graph,
    backbone: Option<(&Graph, &[backbone_hits::SliceSource])>,
    inputs: &[PathBuf],
    p: &EvidenceParams,
    nuclear_flanked: F,
) -> Result<JunctionSupport>
where
    F: Fn(&crate::recruit::Rec, i64, i64) -> Result<bool> + Sync,
{
    let layout = backbone
        .filter(|_| std::env::var_os("OVASM_JUNCTION_INDEX").is_none())
        .and_then(|(b, sources)| backbone_hits::Layout::new(g, b, sources, p));
    let idx = match layout {
        Some(_) => None,
        None => Some(build_index(g, p)),
    };
    let seg_lens: Vec<usize> = g.seqs.iter().map(Vec::len).collect();
    collect_junction_support(
        &g.links,
        &seg_lens,
        inputs,
        p,
        |seq| match (&layout, &idx) {
            (Some(layout), _) => layout.crossings(seq, p),
            (None, Some(idx)) => crossings(seq, idx, p),
            (None, None) => unreachable!("an index is built without a backbone layout"),
        },
        nuclear_flanked,
        |_| true,
    )
}

/// Directed step in read order: (from, to, read start of `to`, read end of `from`).
pub(crate) type Step = (Oriented, Oriented, i64, i64);

pub(crate) fn read_steps(g: &Graph, cs: &[Crossing]) -> Vec<Step> {
    let mut steps: Vec<Step> = cs
        .iter()
        .map(|c| {
            let (a, b) = g.links[c.link];
            if c.along {
                (a, b, c.to_start, c.from_end)
            } else {
                (flip(b), flip(a), c.to_start, c.from_end)
            }
        })
        .collect();
    steps.sort_by_key(|s| s.2);
    steps
}

/// Whether step `s2` continues step `s1` through their shared segment: the read enters the
/// segment at `s1` and leaves it at `s2`, spanning about its length.
fn continues(g: &Graph, s1: &Step, s2: &Step, tol: f64) -> bool {
    if s2.0 != s1.1 {
        return false;
    }
    let len = g.seqs[s1.1 .0].len() as f64;
    let span = (s2.3 - s1.2) as f64;
    (span - len).abs() <= (len * tol).max(50.0)
}

/// Walks in one read: maximal chains of steps, each continuing the previous one.
fn walks(g: &Graph, steps: &[Step], tol: f64) -> Vec<Vec<Oriented>> {
    let n = steps.len();
    let mut used = vec![false; n];
    let mut out = Vec::new();
    for i in 0..n {
        if used[i] {
            continue;
        }
        used[i] = true;
        let mut walk = vec![steps[i].0, steps[i].1];
        let mut cur = i;
        while let Some(j) =
            (cur + 1..n).find(|&j| !used[j] && continues(g, &steps[cur], &steps[j], tol))
        {
            used[j] = true;
            walk.push(steps[j].1);
            cur = j;
        }
        out.push(walk);
    }
    out
}

/// A walk and its reverse complement are the same path; keep the smaller.
fn canonical_walk(w: &[Oriented]) -> Vec<Oriented> {
    let rc: Vec<Oriented> = w.iter().rev().map(|&o| flip(o)).collect();
    if w <= rc.as_slice() {
        w.to_vec()
    } else {
        rc
    }
}

fn observed_walk_counts(read_walks: &[Vec<Vec<Oriented>>]) -> BTreeMap<Vec<Oriented>, u64> {
    let mut counts = BTreeMap::new();
    for ws in read_walks {
        let unique: BTreeSet<_> = ws.iter().map(|w| canonical_walk(w)).collect();
        for w in unique {
            *counts.entry(w).or_default() += 1;
        }
    }
    counts
}

/// Traversals X -> S -> Y: three consecutive segments of a walk.
pub(crate) fn traversals(
    g: &Graph,
    steps: &[Step],
    tol: f64,
) -> Vec<(Oriented, Oriented, Oriented)> {
    let mut out: Vec<(Oriented, Oriented, Oriented)> = walks(g, steps, tol)
        .iter()
        .flat_map(|w| w.windows(3).map(canonical_walk).collect::<Vec<_>>())
        .map(|w| (w[0], w[1], w[2]))
        .collect();
    out.sort();
    out.dedup();
    out
}

/// A collapsed repeat is at least this many times deeper than the graph's median depth. On the
/// Nipponbare gold graph repeats sit at 1.56-2.35x and unique segments at most 1.19x.
const REPEAT_FOLD: f64 = 1.35;
/// A segment end's second-strongest way must hold at least this share of the strongest's reads
/// for the end to count as a crossroad end (see `crossroads`).
const CROSSROAD_SHARE: f64 = 1.0 / 3.0;
/// A crossroad (`crossroads`) at most this many times the median depth and at least
/// `CROSSROAD_LONG` bp long is single-copy whatever its ways: over that length depth is no noise.
/// The Medicago arabica mitochondrion (HiFi) has a 69.7 kb circle of two segments, 23.4 and 46.3
/// kb at 0.92x the median, that recombines with the rest through repeats shorter than k: both of
/// their ends have two well-read ways. As repeats they were left out of every molecule, and 70 kb
/// of the 317 kb genome with them. The repeats the crossroad rule is for are short or deeper
/// (142-555 bp at 0.84-1.37x in the Zou accessions at 15x; the Geg-14 18.9 kb repeat at 1.37x).
const CROSSROAD_ONE_COPY: f64 = 1.2;
const CROSSROAD_LONG: usize = 5_000;

/// Mean depth of every segment from its GFA tags (dp, DP, KC/LN or RC/LN), if all have one.
fn segment_depths(text: &str, g: &Graph) -> Option<Vec<f64>> {
    let tags = crate::unify::segment_tags(text);
    g.names
        .iter()
        .zip(&g.seqs)
        .map(|(n, s)| {
            tags.get(n)
                .and_then(|t| crate::unify::depth(t, s.len()))
                .map(|d| d.0)
        })
        .collect()
}

/// Depths for calling repeats: ovasm assemble graph's median node depth (`dm`) where present, else
/// the backend's depth. A stretch read far more often than the rest of a segment (plastid
/// reads piling onto a plastid-derived insert) lifts the mean, not the median, while a real
/// repeat is deep along its whole length. Only repeat calls use it; the reported depths and
/// every other rule keep the mean, which near-threshold decisions were tuned on.
fn repeat_depths(text: &str, g: &Graph) -> Option<Vec<f64>> {
    let tags = crate::unify::segment_tags(text);
    g.names
        .iter()
        .zip(&g.seqs)
        .map(|(n, s)| {
            let t = tags.get(n)?;
            t.get("dm")
                .and_then(|v| v.parse::<f64>().ok())
                .or_else(|| crate::unify::depth(t, s.len()).map(|d| d.0))
        })
        .collect()
}

/// Length-weighted median depth: the depth of the base in the middle of the graph.
fn median_depth(g: &Graph, depth: &[f64]) -> f64 {
    let mut v: Vec<(f64, usize)> = depth
        .iter()
        .copied()
        .zip(g.seqs.iter().map(Vec::len))
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    let half = v.iter().map(|x| x.1).sum::<usize>() / 2;
    let mut acc = 0;
    v.iter()
        .find(|x| {
            acc += x.1;
            acc > half
        })
        .map_or(0.0, |x| x.0)
}

// Unresolved local depth keeps the legacy operational role. A new repeat role
// requires bilateral depth and directly observed repeated visits. A demotion
// requires a reciprocal comparator and no repeated-visit witness.
struct RepeatDepth<'a> {
    values: Option<&'a [f64]>,
    median: f64,
    flanks: Option<&'a [Measure]>,
}

impl<'a> RepeatDepth<'a> {
    #[cfg(test)]
    fn legacy(g: &Graph, values: Option<&'a [f64]>) -> Self {
        Self::new(g, values, None)
    }

    fn new(g: &Graph, values: Option<&'a [f64]>, flanks: Option<&'a [Measure]>) -> Self {
        Self { values, median: values.map_or(0.0, |d| median_depth(g, d)), flanks }
    }

    fn local(&self, segment: usize) -> Option<(f64, crate::repeat_depth::Bounds, Measure)> {
        let measurement = self.flanks?[segment];
        Some((measurement.segment_depth?, measurement.anchor_range?, measurement))
    }

    fn at_least(&self, segment: usize, fold: f64) -> bool {
        self.at_least_or(segment, fold, false)
    }

    fn at_least_or(&self, segment: usize, fold: f64, without_depth: bool) -> bool {
        if let Some((d, range, measurement)) = self.local(segment) {
            if measurement.can_promote() && d >= fold * range.maximum {
                return true;
            }
            if measurement.can_demote() && d < fold * range.minimum {
                return false;
            }
        }
        self.values.map_or(without_depth, |d| d[segment] >= fold * self.median)
    }

    fn at_most(&self, segment: usize, fold: f64) -> bool {
        if let Some((d, range, measurement)) = self.local(segment) {
            if measurement.can_demote() && d <= fold * range.minimum {
                return true;
            }
            if measurement.can_promote() && d > fold * range.maximum {
                return false;
            }
        }
        self.median > 0.0 && self.values.is_some_and(|d| d[segment] <= fold * self.median)
    }

    fn has_depth_evidence(&self) -> bool {
        self.values.is_some() || self.flanks.is_some_and(|values| {
            values.iter().any(|m| m.segment_depth.is_some() && m.anchor_range.is_some())
        })
    }
}

/// Repeat segments: a branching end (two or more distinct read-supported links) and, when the
/// GFA records depth, at least `REPEAT_FOLD` times the median depth. Without depth the inference
/// is limited to segments short enough for reads to span. A depth-backed repeat remains a
/// repeat even when no read spans it; linearize reports its topological pairings as ambiguous.
/// Everything else anchors phased paths. Only supported links count: a spurious link from
/// the assembler must not turn a unique segment into a repeat. Depth matters because a graph's
/// branch points move with its k: a repeat close to k in length is not collapsed into a node of
/// its own but smeared onto the ends of unique segments, which then branch without being repeats.
/// Segments where two well-read ways meet at both ends. On one molecule a single-copy segment
/// has one way in and one way out; two ways at each end, both read often, mean two passes, so
/// the segment is a repeat whatever its depth says. At low depth a short repeat's depth is
/// noise (Zou accessions thinned to 15x, k = 101: 142-555 bp repeats at 0.84-1.37x the median,
/// each end with ways read 5-13 times), and as an anchor it can be passed once only, so the
/// molecule cannot close (Geg-14 at 30x: its 18.9 kb repeat at 1.37x, ends read 19/23 and
/// 18/22, came out linear and one copy short). A minority configuration leaves one way much
/// weaker than the other and stays out (`CROSSROAD_SHARE`).
fn crossroads(g: &Graph, link_reads: &[u64]) -> Vec<bool> {
    // (segment, right end?) -> reads of each distinct way (other segment end) leaving it
    let mut ends: FxHashMap<(usize, bool), FxHashMap<Oriented, u64>> = FxHashMap::default();
    for (&(a, b), &n) in g.links.iter().zip(link_reads) {
        if n == 0 || a.0 == b.0 {
            continue;
        }
        // leaves a's right end if a is forward; enters b's left end if b is forward
        for (end, other) in [((a.0, a.1), b), ((b.0, !b.1), flip(a))] {
            let e = ends.entry(end).or_default().entry(other).or_default();
            *e = (*e).max(n);
        }
    }
    let crossing = |end: (usize, bool)| {
        ends.get(&end).is_some_and(|ways| {
            let mut r: Vec<u64> = ways.values().copied().collect();
            r.sort_unstable_by(|x, y| y.cmp(x));
            r.len() >= 2 && r[1] as f64 >= CROSSROAD_SHARE * r[0] as f64
        })
    };
    (0..g.seqs.len())
        .map(|s| crossing((s, true)) && crossing((s, false)))
        .collect()
}

/// Segments that depth says are single-copy even at a crossroad (`CROSSROAD_ONE_COPY`).
fn single_copy_crossroads(g: &Graph, depth: &RepeatDepth<'_>) -> Vec<bool> {
    (0..g.seqs.len())
        .map(|s| g.seqs[s].len() >= CROSSROAD_LONG && depth.at_most(s, CROSSROAD_ONE_COPY))
        .collect()
}

/// Shallow minority stub threshold (fraction of median depth) and length ceiling below which a
/// minor nuclear/variant bubble or dead-end tip does not turn its flanking unique segment into a
/// multi-copy repeat when a non-stub neighbour already leaves that end.
const STUB_DEPTH_FOLD: f64 = 0.25;
const STUB_MAX_LEN: usize = 1_000;

fn repeat_segments(
    g: &Graph,
    max_len: usize,
    supported: &[bool],
    depth: &RepeatDepth<'_>,
) -> Vec<bool> {
    let mut keys: Vec<(Oriented, Oriented)> = g
        .links
        .iter()
        .zip(supported)
        .filter(|(_, &s)| s)
        .map(|(&(a, b), _)| Graph::link_key(a, b))
        .collect();
    keys.sort();
    keys.dedup();
    let mut raw_degree: FxHashMap<(usize, bool), usize> = FxHashMap::default();
    let mut end_nbrs: FxHashMap<(usize, bool), Vec<usize>> = FxHashMap::default();
    for &(a, b) in &keys {
        *raw_degree.entry((a.0, a.1)).or_default() += 1; // leaves a's right end if a is forward
        *raw_degree.entry((b.0, !b.1)).or_default() += 1; // enters b's left end if b is forward
        end_nbrs.entry((a.0, a.1)).or_default().push(b.0);
        end_nbrs.entry((b.0, !b.1)).or_default().push(a.0);
    }
    let shallow_stub: Vec<bool> = (0..g.seqs.len())
        .map(|s| {
            depth.median > 0.0
                && depth
                    .values
                    .is_some_and(|d| d[s] < STUB_DEPTH_FOLD * depth.median)
                && (g.seqs[s].len() < STUB_MAX_LEN
                    || raw_degree.get(&(s, false)).copied().unwrap_or(0) == 0
                    || raw_degree.get(&(s, true)).copied().unwrap_or(0) == 0)
        })
        .collect();
    let eff_degree = |s: usize, end: bool| -> usize {
        let Some(nbrs) = end_nbrs.get(&(s, end)) else {
            return 0;
        };
        if !shallow_stub[s] && nbrs.iter().any(|&n| !shallow_stub[n]) {
            nbrs.iter().filter(|&&n| !shallow_stub[n]).count()
        } else {
            nbrs.len()
        }
    };
    let mut repeat: Vec<bool> = (0..g.seqs.len())
        .map(|s| {
            let branching = eff_degree(s, true) >= 2 || eff_degree(s, false) >= 2;
            branching && depth.at_least_or(s, REPEAT_FOLD, g.seqs[s].len() <= max_len)
        })
        .collect();
    // A deep segment inside a chain of repeats branches at neither end (its neighbours do):
    // one whose neighbours at both ends are all repeats is part of the chain (Nipponbare short
    // reads: a 4.4 kb two-copy segment between two repeats). Graph links count here, since
    // short reads cannot test every link; the depth keeps a deep unique segment out (an MTPT
    // at 3.75x between unique neighbours stays an anchor).
    if depth.has_depth_evidence() {
        let mut side: FxHashMap<(usize, bool), Vec<usize>> = FxHashMap::default();
        for &(a, b) in &g.links {
            side.entry((a.0, a.1)).or_default().push(b.0);
            side.entry((b.0, !b.1)).or_default().push(a.0);
        }
        loop {
            let add: Vec<usize> = (0..g.seqs.len())
                .filter(|&s| !repeat[s] && !shallow_stub[s] && depth.at_least(s, REPEAT_FOLD))
                .filter(|&s| {
                    [true, false].iter().all(|&end| {
                        side.get(&(s, end)).is_some_and(|v| {
                            let has_non_stub = v.iter().any(|&n| !shallow_stub[n]);
                            let mut kept = v
                                .iter()
                                .copied()
                                .filter(|&n| !has_non_stub || !shallow_stub[n])
                                .peekable();
                            kept.peek().is_some() && kept.all(|n| n != s && repeat[n])
                        })
                    })
                })
                .collect();
            if add.is_empty() {
                break;
            }
            for s in add {
                repeat[s] = true;
            }
        }
    }
    repeat
}

/// The two ends of a split inverted repeat each meet both ends of one
/// single-copy segment. Confirm the intervening chain with local junction reads.
/// This establishes repeat roles without claiming that a read phases both flanks.
fn extend_inverted_repeat_chains(
    g: &Graph,
    link_reads: &[u64],
    depth: &RepeatDepth<'_>,
    repeat: &mut [bool],
) {
    let mut ends = FxHashMap::<Oriented, BTreeMap<Oriented, u64>>::default();
    for (&(from, to), &reads) in g.links.iter().zip(link_reads) {
        if reads < 3 {
            continue;
        }
        for (a, b) in [(from, to), (flip(to), flip(from))] {
            let n = ends.entry(a).or_default().entry(b).or_default();
            *n = (*n).max(reads);
        }
    }
    let flank = |from: Oriented| -> Option<(usize, u64)> {
        let ways = ends.get(&from)?;
        let ((anchor, _), first) = ways.first_key_value()?;
        let ((other, _), second) = ways.last_key_value()?;
        if ways.len() != 2 || anchor != other || *anchor == from.0
            || repeat[*anchor]
            || first.min(second) * 3 < *first.max(second)
            || [false, true].iter().any(|&strand| {
                !ends.get(&(*anchor, strand)).is_some_and(|ways| {
                    ways.len() == 1 && ways.contains_key(&flip(from))
                })
            })
        {
            return None;
        }
        Some((*anchor, *first.max(second)))
    };
    let mut promoted = Vec::new();
    for (segment, _) in repeat.iter().enumerate() {
        for strand in [false, true] {
            let endpoint = (segment, strand);
            let Some((near, near_reads)) = flank(endpoint) else { continue };
            let mut path = Vec::new();
            let mut seen = rustc_hash::FxHashSet::default();
            let mut end = flip(endpoint);
            let mut weakest = u64::MAX;
            while end.0 != near && seen.insert(end.0) && depth.at_least(end.0, 1.10) {
                path.push(end.0);
                if let Some((far, far_reads)) = flank(end) {
                    if far != near && path.len() > 1 && weakest >= near_reads.max(far_reads)
                        && path.iter().any(|&s| repeat[s])
                    {
                        promoted.extend_from_slice(&path);
                    }
                    break;
                }
                let Some(ways) = ends.get(&end).filter(|ways| ways.len() == 1) else { break };
                let (&next, &n) = ways.first_key_value().unwrap();
                if !ends.get(&flip(next)).is_some_and(|ways| ways.len() == 1) {
                    break;
                }
                weakest = weakest.min(n);
                end = next;
            }
        }
    }
    for s in promoted {
        repeat[s] = true;
    }
}

/// Depth (fraction of the median) from which an ambiguously joined segment is a repeat.
const AMBIGUOUS_FOLD: f64 = 1.1;

/// Repeats the depth rule missed whose junction reads say so: a segment branching at both ends
/// (counting links that only ambiguous reads cross) with a link whose every crossing read fits
/// another link as well, i.e. whose junction occurs twice, at >= 1.1x the median depth. Salvia
/// short reads: a 628 bp inverted repeat (two copies) at 1.18x, two of its four links crossed
/// by 31 reads each and all of them ambiguous. A unique segment's junction reads are placed
/// (Nipponbare ONT: a 19.5 kb segment branching at both ends at 1.19x is not).
fn ambiguous_repeats(
    g: &Graph,
    repeat: &[bool],
    link_reads: &[u64],
    link_ambiguous: &[u64],
    depth: &RepeatDepth<'_>,
    max_len: usize,
) -> Vec<usize> {
    if !depth.has_depth_evidence() {
        return Vec::new();
    }
    let mut ends: FxHashMap<(usize, bool), std::collections::BTreeSet<(Oriented, Oriented)>> =
        FxHashMap::default();
    let mut touches = vec![false; g.seqs.len()];
    for (li, &(a, b)) in g.links.iter().enumerate() {
        let (n, amb) = (link_reads[li], link_ambiguous[li]);
        if n == 0 && amb == 0 {
            continue;
        }
        let key = Graph::link_key(a, b);
        ends.entry((a.0, a.1)).or_default().insert(key);
        ends.entry((b.0, !b.1)).or_default().insert(key);
        if n == 0 {
            touches[a.0] = true;
            touches[b.0] = true;
        }
    }
    let branching = |s: usize, end: bool| ends.get(&(s, end)).map_or(0, |v| v.len()) >= 2;
    (0..g.seqs.len())
        .filter(|&s| {
            !repeat[s]
                && touches[s]
                && depth.at_least(s, AMBIGUOUS_FOLD)
                && g.seqs[s].len() <= max_len
                && branching(s, true)
                && branching(s, false)
        })
        .collect()
}

/// A bridge carrying at least this share of the reads leaving its anchor end is where that end
/// goes (not one of several configurations).
const HIDDEN_DOMINANT: f64 = 0.8;

/// Candidates for segments passed more than once that depth did not flag (it compresses on
/// noisy reads: a two-copy repeat measured 1.0-1.3x the median on ONT). Bridges are phased paths
/// and direct links between non-repeats. If an end of an unflagged segment is where two
/// different segments' ends each send nearly all their reads, both walks may cross it. A unique
/// segment next to a recombining repeat instead splits its reads between configurations, so no
/// single bridge dominates. This also fires on a plain branch whose two sides dead-end into it,
/// hence only candidates: `crossed_in_two_contexts` decides.
fn hidden_repeats(
    g: &Graph,
    repeat: &[bool],
    phased: &BTreeMap<Vec<Oriented>, u64>,
    link_reads: &[u64],
    max_len: usize,
) -> Vec<usize> {
    let mut br: Vec<(Oriented, Oriented, u64)> = Vec::new();
    for (w, &n) in phased {
        let (a, b) = (w[0], w[w.len() - 1]);
        br.push((a, b, n));
        br.push((flip(b), flip(a), n));
    }
    let mut seen = std::collections::BTreeSet::new();
    for (li, &(a, b)) in g.links.iter().enumerate() {
        let n = link_reads[li];
        if repeat[a.0] || repeat[b.0] || n == 0 || !seen.insert(Graph::link_key(a, b)) {
            continue;
        }
        br.push((a, b, n));
        if (flip(b), flip(a)) != (a, b) {
            br.push((flip(b), flip(a), n));
        }
    }
    let mut total: BTreeMap<Oriented, u64> = BTreeMap::new();
    for &(a, _, n) in &br {
        *total.entry(a).or_default() += n;
    }
    // entered end -> segments whose end sends nearly all its reads there
    let mut into: BTreeMap<Oriented, std::collections::BTreeSet<usize>> = BTreeMap::new();
    for &(a, b, n) in &br {
        if a.0 != b.0 && n >= 3 && n as f64 >= HIDDEN_DOMINANT * total[&a] as f64 {
            into.entry(b).or_default().insert(a.0);
        }
    }
    let mut out: Vec<usize> = into
        .iter()
        .filter(|(b, from)| from.len() >= 2 && !repeat[b.0] && g.seqs[b.0].len() <= max_len)
        .map(|(b, _)| b.0)
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// Depth (fraction of the median) from which a segment is part of the main genome.
const MAJOR_DEPTH: f64 = 0.5;

/// Whether reads cross `s` (inside a phased path, counted as a repeat) in two contexts with
/// different segments on both sides, each seen in at least 3 reads and flanked by `major`
/// segments: two copies of it in the genome. A unique segment is crossed in one context, or
/// also in a low-frequency configuration whose flanks are shallow (a conformation that reuses
/// it, not a second copy: at Nipponbare 55 kb a 1.3 kb segment is crossed by 157 reads between
/// flanks at 0.8x and by 115 between flanks at 0.3-0.4x).
fn crossed_in_two_contexts(
    phased: &BTreeMap<Vec<Oriented>, u64>,
    s: usize,
    major: &[bool],
) -> bool {
    let mut contexts: Vec<(Oriented, Oriented)> = Vec::new();
    for (w, &n) in phased {
        if n < 3 || !major[w[0].0] || !major[w[w.len() - 1].0] {
            continue;
        }
        for i in 1..w.len().saturating_sub(1) {
            if w[i].0 != s {
                continue;
            }
            // oriented so that s reads forward
            let (a, b) = if w[i].1 {
                (w[0], w[w.len() - 1])
            } else {
                (flip(w[w.len() - 1]), flip(w[0]))
            };
            contexts.push((a, b));
        }
    }
    contexts.iter().enumerate().any(|(i, x)| {
        contexts[i + 1..]
            .iter()
            .any(|y| x.0 .0 != y.0 .0 && x.1 .0 != y.1 .0)
    })
}

/// Locally phased paths in a walk: unique segment, one or more repeats, unique segment.
fn phased_paths(walk: &[Oriented], repeat: &[bool]) -> Vec<Vec<Oriented>> {
    let anchors: Vec<usize> = (0..walk.len()).filter(|&i| !repeat[walk[i].0]).collect();
    anchors
        .windows(2)
        .filter(|w| w[1] - w[0] >= 2)
        .map(|w| canonical_walk(&walk[w[0]..=w[1]]))
        .collect()
}

#[derive(Serialize)]
pub struct LinkSupport {
    pub from: String,
    pub to: String,
    /// Reads assigned to this link (competing alternatives resolved per read).
    pub reads: u64,
    /// Reads that matched this link and a rival equally well (counted for neither).
    pub ambiguous_reads: u64,
    /// Exact overlap-edge word support, independent of long-span crossing support.
    pub adjacency_reads: u64,
    /// The exact edge word occurs at multiple graph links, so it assigns none.
    pub adjacency_ambiguous_reads: u64,
}

#[derive(Serialize)]
pub struct Alternative {
    pub to: String,
    pub reads: u64,
    pub ambiguous_reads: u64,
}

#[derive(Serialize)]
pub struct BranchSupport {
    /// Oriented segment whose outgoing end branches (reverse-complemented ends are merged).
    pub from: String,
    pub alternatives: Vec<Alternative>,
    pub minority_fraction: Option<f64>,
    pub minority_ci95: Option<(f64, f64)>,
}

#[derive(Serialize)]
pub struct Traversal {
    pub path: String,
    pub reads: u64,
}

/// Read distances between leaving one anchor into the repeats beyond it and entering the next
/// anchor out of them (see `anchor_spans`).
#[derive(Serialize)]
pub struct AnchorSpan {
    /// The anchor left, oriented in the direction of travel.
    pub from: String,
    /// The anchor entered.
    pub to: String,
    /// Bases each read holds between the end of `from` and the start of `to`, ascending.
    pub spans: Vec<i64>,
}

/// Anchor-to-anchor read distances across repeats: in each read, a crossing from an anchor into
/// a repeat, the next crossing into an anchor, and only repeats crossed between them. How many
/// times a read passes a tandem array's loop is what no crossing tells (every copy's junction
/// looks the same) but its length does: a read holds as many bases between the array's two
/// flanks as the array has. Linearization lays the loop down that many times (see
/// `linearize::bridges`).
fn anchor_spans(
    repeat: &[bool],
    read_steps: &[Vec<Step>],
) -> BTreeMap<(Oriented, Oriented), Vec<i64>> {
    let mut out: BTreeMap<(Oriented, Oriented), Vec<i64>> = BTreeMap::new();
    for steps in read_steps {
        for (i, s) in steps.iter().enumerate() {
            if repeat[s.0 .0] || !repeat[s.1 .0] {
                continue;
            }
            let Some(j) = (i + 1..steps.len()).find(|&j| !repeat[steps[j].1 .0]) else {
                continue;
            };
            if steps[i + 1..=j].iter().any(|t| !repeat[t.0 .0]) {
                continue;
            }
            let (x, y) = (s.0, steps[j].1);
            let key = (x, y).min((flip(y), flip(x)));
            out.entry(key).or_default().push(steps[j].2 - s.3);
        }
    }
    for v in out.values_mut() {
        v.sort_unstable();
    }
    out
}

#[derive(Serialize)]
pub struct RepeatPairing {
    /// Middle segment (repeat) in the orientation the pairing is reported.
    pub repeat: String,
    pub entries: Vec<String>,
    pub exits: Vec<String>,
    /// Reads for (entry0->exit0 + entry1->exit1) and (entry0->exit1 + entry1->exit0).
    pub pairing_reads: (u64, u64),
    pub minority_fraction: Option<f64>,
    pub minority_ci95: Option<(f64, f64)>,
}

#[derive(Serialize)]
pub struct LinkCopies {
    pub from: String,
    pub to: String,
    /// [crossings in one read, reads with exactly that many], for counts of two or more.
    pub reads_by_crossings: Vec<(u32, u64)>,
    /// Median read distance between consecutive crossings in those reads: the tandem unit's
    /// length, or a circle's when reads wrap around it.
    pub median_spacing: i64,
}

#[derive(Serialize)]
pub struct EvidenceReport {
    pub graph: String,
    /// Graph-bound, contributing-record-deduplicated continuous linkage. Legacy local
    /// counts below retain their original semantics for comparison and compatibility.
    pub thread_evidence: crate::thread_evidence::ThreadEvidence,
    pub reads_scanned: u64,
    /// Longest supplied read, including reads without informative graph alignments.
    /// Length eligibility does not establish support at a particular repeat locus.
    pub maximum_read_length: usize,
    pub reads_with_support: u64,
    pub links: Vec<LinkSupport>,
    pub links_supported: usize,
    pub adjacency_supported_links: usize,
    pub branches: Vec<BranchSupport>,
    pub traversals: Vec<Traversal>,
    pub repeats: Vec<RepeatPairing>,
    /// Segments treated as repeats. Depth-backed repeats have no length cap; without depth,
    /// topology-only inference is limited to `max_repeat_len`.
    pub repeat_segments: Vec<String>,
    /// Of those, the ones found from phasing rather than depth (see `hidden_repeats`).
    pub hidden_repeats: Vec<String>,
    /// Of those, the ones found from junction reads that fit two copies (see
    /// `ambiguous_repeats`).
    pub ambiguous_repeats: Vec<String>,
    /// Per-segment depth from the GFA tags, when every segment has one.
    pub segment_depths: Option<BTreeMap<String, f64>>,
    /// Length-weighted median of `segment_depths`.
    pub median_depth: Option<f64>,
    /// Candidate-flank tag ranges, only when explicitly requested. Missing ranges are unresolved.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) repeat_depth_calibration: Option<FlankCalibration>,
    /// Unique -> repeat(s) -> unique paths observed in single reads, most supported first.
    pub phased_paths: Vec<Traversal>,
    /// Maximal consecutive junction chains observed within individual reads. Each path is
    /// counted once per read, merging its reverse complement. Unlike phased_paths, these
    /// preserve linkage between multiple repeat contexts; marginal counts cannot recover it.
    pub observed_walks: Vec<Traversal>,
    /// Links some single read crosses two or more times (a tandem array's unit junction, once
    /// per copy the read holds), with the reads at each count (`crossing_copies`). A molecule
    /// has at least as many copies as one read shows (`linearize::lay_read_copies`).
    pub link_copies_in_reads: Vec<LinkCopies>,
    /// Read distances from one anchor across repeats to the next (see `anchor_spans`).
    pub anchor_spans: Vec<AnchorSpan>,
    pub params: serde_json::Value,
    pub elapsed_seconds: f64,
    pub peak_rss_mb: Option<f64>,
}

fn splitmix(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Point estimate and bootstrap 95% interval of the share of `minority` among `minority + majority`.
pub fn minority_share(
    minority: u64,
    majority: u64,
    reps: usize,
    seed: u64,
) -> (Option<f64>, Option<(f64, f64)>) {
    let n = minority + majority;
    if n == 0 {
        return (None, None);
    }
    let est = minority as f64 / n as f64;
    if reps == 0 {
        return (Some(est), None);
    }
    let mut state = seed ^ n;
    let mut draws: Vec<f64> = (0..reps)
        .map(|_| {
            let mut m = 0u64;
            for _ in 0..n {
                if splitmix(&mut state) % n < minority {
                    m += 1;
                }
            }
            m as f64 / n as f64
        })
        .collect();
    draws.sort_by(f64::total_cmp);
    let lo = draws[(reps as f64 * 0.025) as usize];
    let hi = draws[((reps as f64 * 0.975) as usize).min(reps - 1)];
    (Some(est), Some((lo, hi)))
}

pub fn run(
    gfa: &Path,
    inputs: Vec<PathBuf>,
    p: EvidenceParams,
    out: &Path,
) -> Result<EvidenceReport> {
    run_with_flank_calibration(gfa, inputs, p, out, false)
}

pub(crate) fn run_with_flank_calibration(
    gfa: &Path,
    inputs: Vec<PathBuf>,
    p: EvidenceParams,
    out: &Path,
    flank_repeat_depth: bool,
) -> Result<EvidenceReport> {
    if flank_repeat_depth && p.short_read_adjacency {
        bail!("flank repeat depth requires long-read crossings without short-read adjacency");
    }
    let t0 = Instant::now();
    let g = parse_gfa(gfa)?;
    let gfa_text = fs::read_to_string(gfa)?;
    let depths = segment_depths(&gfa_text, &g);
    let rdepths = repeat_depths(&gfa_text, &g);
    let idx = build_index(&g, &p);
    let adjacency = adjacency_index(&g, &p);
    let (rx, reader) = read_batches(&inputs);

    let mut link_reads = vec![0u64; g.links.len()];
    let mut link_ambiguous = vec![0u64; g.links.len()];
    let mut adjacency_reads = vec![0u64; g.links.len()];
    let mut adjacency_ambiguous = vec![0u64; g.links.len()];
    let mut traversal_reads: BTreeMap<(Oriented, Oriented, Oriented), u64> = BTreeMap::new();
    let (mut scanned, mut supported) = (0u64, 0u64);
    let mut maximum_read_length = 0;
    type PerRead = (
        Vec<Crossing>,
        Vec<usize>,
        Vec<(Oriented, Oriented, Oriented)>,
        Vec<Vec<Oriented>>,
        Vec<usize>,
        Vec<usize>,
        FxHashMap<usize, (u32, Vec<i64>)>,
        Vec<Step>,
    );
    // Reads by how many times one read crosses a link, for links some read crosses twice or
    // more (`crossing_copies`).
    let mut link_copies: BTreeMap<usize, BTreeMap<u32, u64>> = BTreeMap::new();
    let mut link_spacing: BTreeMap<usize, Vec<i64>> = BTreeMap::new();
    // crossings of each read that crosses two or more joints, for `anchor_spans`
    let mut spanning_steps: Vec<Vec<Step>> = Vec::new();
    // Walks of each informative read; phased paths need the repeats, and the repeats need the
    // link support of the whole scan.
    let mut read_walks: Vec<Vec<Vec<Oriented>>> = Vec::new();
    let mut thread_counter = crate::thread_evidence::ThreadCounter::default();
    for batch in rx {
        scanned += batch.len() as u64;
        maximum_read_length =
            maximum_read_length.max(batch.iter().map(|r| r.seq.len()).max().unwrap_or(0));
        let per_read: Vec<PerRead> = batch
            .par_iter()
            .map(|r| {
                let (cs, ambiguous) = assign(&g, crossings(&r.seq, &idx, &p), p.spacing_tol);
                let steps = read_steps(&g, &cs);
                let tr = traversals(&g, &steps, p.spacing_tol);
                let ws: Vec<Vec<Oriented>> = walks(&g, &steps, p.spacing_tol)
                    .into_iter()
                    .filter(|w| w.len() >= 3)
                    .collect();
                let (adj, adj_ambiguous) = adjacencies(&r.seq, &adjacency);
                let copies = if cs.is_empty() {
                    FxHashMap::default()
                } else {
                    crossing_copies(&r.seq, &idx, &p)
                };
                (cs, ambiguous, tr, ws, adj, adj_ambiguous, copies, steps)
            })
            .collect();
        for (record, (cs, ambiguous, tr, ws, adj, adj_ambiguous, copies, steps)) in
            batch.iter().zip(per_read)
        {
            for (link, (n, spacing)) in copies {
                if n >= 2 {
                    *link_copies.entry(link).or_default().entry(n).or_default() += 1;
                    link_spacing.entry(link).or_default().extend(spacing);
                }
            }
            if steps.len() >= 2 {
                spanning_steps.push(steps);
            }
            let local_adjacencies: Vec<_> = adj.iter().map(|&i| g.links[i]).collect();
            thread_counter.observe(&record.id, &record.seq, &read_steps(&g, &cs),
                !ambiguous.is_empty(), &ws, &local_adjacencies, p.short_read_adjacency)?;
            for link in adj {
                adjacency_reads[link] += 1;
            }
            for link in adj_ambiguous {
                adjacency_ambiguous[link] += 1;
            }
            if !ws.is_empty() {
                read_walks.push(ws);
            }
            if !cs.is_empty() {
                supported += 1;
            }
            for (links, counts) in [
                (
                    cs.iter().map(|c| c.link).collect::<Vec<_>>(),
                    &mut link_reads,
                ),
                (ambiguous, &mut link_ambiguous),
            ] {
                let mut seen = links;
                seen.sort_unstable();
                seen.dedup();
                for l in seen {
                    counts[l] += 1;
                }
            }
            for t in tr {
                *traversal_reads.entry(t).or_default() += 1;
            }
        }
    }
    reader.join().expect("reader thread panicked")?;

    // Both measurements identify a local graph adjacency. Dense overlaps can be
    // longer than a short read's two flanking anchors, so a uniquely matched edge
    // word may be the only observation of a branch. Ignoring it here turns a
    // depth-backed repeat into a single-copy anchor. These counts never enter
    // read_walks, traversals or phased_reads: independent junctions do not phase
    // the repeat between them.
    let supported_links: Vec<bool> = link_reads
        .iter()
        .zip(&adjacency_reads)
        .map(|(&crossing, &adjacency)| crossing > 0 || adjacency > 0)
        .collect();
    let calibration = flank_repeat_depth.then(|| {
        FlankCalibration::new(&g, &gfa_text, &thread_counter, REPEAT_FOLD)
    });
    let repeat_depth = RepeatDepth::new(&g, rdepths.as_deref(),
        calibration.as_ref().map(|(_, _, median)| median.as_slice()));
    let mean_depth = RepeatDepth::new(&g, depths.as_deref(),
        calibration.as_ref().map(|(_, mean, _)| mean.as_slice()));
    let mut repeat = repeat_segments(&g, p.max_repeat_len, &supported_links, &repeat_depth);
    let one_copy = single_copy_crossroads(&g, &repeat_depth);
    for ((r, c), one) in repeat.iter_mut().zip(crossroads(&g, &link_reads)).zip(one_copy) {
        *r |= c && !one;
    }
    let ambiguous = ambiguous_repeats(
        &g,
        &repeat,
        &link_reads,
        &link_ambiguous,
        &mean_depth,
        p.max_repeat_len,
    );
    for &s in &ambiguous {
        repeat[s] = true;
    }
    extend_inverted_repeat_chains(&g, &link_reads, &repeat_depth, &mut repeat);
    let phase = |repeat: &[bool]| {
        let mut out: BTreeMap<Vec<Oriented>, u64> = BTreeMap::new();
        for ws in &read_walks {
            let mut ph: Vec<Vec<Oriented>> =
                ws.iter().flat_map(|w| phased_paths(w, repeat)).collect();
            ph.sort();
            ph.dedup();
            for path in ph {
                *out.entry(path).or_default() += 1;
            }
        }
        out
    };
    let mut phased_reads = phase(&repeat);
    // Segments at genome-level depth: a context between two of them is the main genome, not a
    // low-frequency configuration (the same cut as linearize's optional anchors).
    let major: Vec<bool> = match depths.as_deref() {
        Some(d) => {
            let md = median_depth(&g, d);
            d.iter().map(|&x| x >= MAJOR_DEPTH * md).collect()
        }
        None => vec![true; g.seqs.len()],
    };
    // Repeats the depth missed, shown by the reads: candidates are tried as repeats and kept
    // when reads cross them in two different contexts; rephase until none is left.
    let mut hidden: Vec<usize> = Vec::new();
    for _ in 0..4 {
        let cands = hidden_repeats(&g, &repeat, &phased_reads, &link_reads, p.max_repeat_len);
        if cands.is_empty() {
            break;
        }
        let mut trial = repeat.clone();
        for &s in &cands {
            trial[s] = true;
        }
        let tried = phase(&trial);
        let confirmed: Vec<usize> = cands
            .into_iter()
            .filter(|&s| crossed_in_two_contexts(&tried, s, &major))
            .collect();
        if confirmed.is_empty() {
            break;
        }
        for s in confirmed {
            repeat[s] = true;
            hidden.push(s);
        }
        phased_reads = phase(&repeat);
    }

    // Branches: group links by their canonical outgoing oriented end.
    let mut by_end: BTreeMap<Oriented, Vec<(Oriented, u64, u64)>> = BTreeMap::new();
    let mut seen_keys = std::collections::BTreeSet::new();
    for (li, &(a, b)) in g.links.iter().enumerate() {
        if !seen_keys.insert(Graph::link_key(a, b)) {
            continue;
        }
        let (n, amb) = (link_reads[li], link_ambiguous[li]);
        by_end.entry(a).or_default().push((b, n, amb));
        if (flip(b), flip(a)) != (a, b) {
            by_end.entry(flip(b)).or_default().push((flip(a), n, amb));
        }
    }
    let mut branches = Vec::new();
    let mut seed = p.seed;
    for (from, mut alts) in by_end {
        if alts.len() < 2 {
            continue;
        }
        alts.sort_by_key(|x| std::cmp::Reverse(x.1));
        let total: u64 = alts.iter().map(|a| a.1).sum();
        let (frac, ci) = minority_share(total - alts[0].1, alts[0].1, p.bootstrap, seed);
        seed = seed.wrapping_add(1);
        branches.push(BranchSupport {
            from: g.label(from),
            alternatives: alts
                .iter()
                .map(|(to, n, amb)| Alternative {
                    to: g.label(*to),
                    reads: *n,
                    ambiguous_reads: *amb,
                })
                .collect(),
            minority_fraction: frac,
            minority_ci95: ci,
        });
    }

    // Repeat pairings: a middle segment with exactly two entries and two exits among traversals
    // (in one orientation; the reverse orientation is the same repeat).
    let mut repeats = Vec::new();
    let mut by_mid: BTreeMap<Oriented, Vec<(Oriented, Oriented, u64)>> = BTreeMap::new();
    for (&(x, s, y), &n) in &traversal_reads {
        let key = if s.1 {
            (x, s, y)
        } else {
            (flip(y), flip(s), flip(x))
        };
        by_mid.entry(key.1).or_default().push((key.0, key.2, n));
    }
    for (mid, trs) in &by_mid {
        let mut entries: Vec<Oriented> = trs.iter().map(|t| t.0).collect();
        let mut exits: Vec<Oriented> = trs.iter().map(|t| t.1).collect();
        entries.sort();
        entries.dedup();
        exits.sort();
        exits.dedup();
        if entries.len() != 2 || exits.len() != 2 {
            continue;
        }
        let count = |x: Oriented, y: Oriented| {
            trs.iter()
                .filter(|t| t.0 == x && t.1 == y)
                .map(|t| t.2)
                .sum::<u64>()
        };
        let a = count(entries[0], exits[0]) + count(entries[1], exits[1]);
        let b = count(entries[0], exits[1]) + count(entries[1], exits[0]);
        let (frac, ci) = minority_share(a.min(b), a.max(b), p.bootstrap, seed);
        seed = seed.wrapping_add(1);
        repeats.push(RepeatPairing {
            repeat: g.label(*mid),
            entries: entries.iter().map(|&o| g.label(o)).collect(),
            exits: exits.iter().map(|&o| g.label(o)).collect(),
            pairing_reads: (a, b),
            minority_fraction: frac,
            minority_ci95: ci,
        });
    }

    let spans = anchor_spans(&repeat, &spanning_steps);
    let links: Vec<LinkSupport> = g
        .links
        .iter()
        .zip(link_reads.iter().zip(&link_ambiguous))
        .enumerate()
        .map(|(i, (&(a, b), (&n, &amb)))| LinkSupport {
            from: g.label(a),
            to: g.label(b),
            reads: n,
            ambiguous_reads: amb,
            adjacency_reads: adjacency_reads[i],
            adjacency_ambiguous_reads: adjacency_ambiguous[i],
        })
        .collect();
    let report = EvidenceReport {
        graph: gfa.display().to_string(),
        thread_evidence: thread_counter.report(&g, p.short_read_adjacency, &inputs),
        reads_scanned: scanned,
        maximum_read_length,
        reads_with_support: supported,
        links_supported: link_reads.iter().filter(|&&n| n > 0).count(),
        adjacency_supported_links: adjacency_reads.iter().filter(|&&n| n > 0).count(),
        links,
        branches,
        traversals: traversal_reads
            .iter()
            .map(|(&(x, s, y), &n)| Traversal {
                path: format!("{} {} {}", g.label(x), g.label(s), g.label(y)),
                reads: n,
            })
            .collect(),
        repeats,
        segment_depths: depths
            .as_ref()
            .map(|d| g.names.iter().cloned().zip(d.iter().copied()).collect()),
        median_depth: depths.as_deref().map(|d| median_depth(&g, d)),
        repeat_depth_calibration: calibration.map(|(report, _, _)| report),
        repeat_segments: (0..g.seqs.len())
            .filter(|&s| repeat[s])
            .map(|s| g.names[s].clone())
            .collect(),
        hidden_repeats: hidden.iter().map(|&s| g.names[s].clone()).collect(),
        ambiguous_repeats: ambiguous.iter().map(|&s| g.names[s].clone()).collect(),
        phased_paths: {
            let mut v: Vec<Traversal> = phased_reads
                .iter()
                .map(|(w, &n)| Traversal {
                    path: w.iter().map(|&o| g.label(o)).collect::<Vec<_>>().join(" "),
                    reads: n,
                })
                .collect();
            v.sort_by(|a, b| b.reads.cmp(&a.reads).then_with(|| a.path.cmp(&b.path)));
            v
        },
        observed_walks: {
            observed_walk_counts(&read_walks)
                .into_iter()
                .map(|(w, reads)| Traversal {
                    path: w.iter().map(|&o| g.label(o)).collect::<Vec<_>>().join(" "),
                    reads,
                })
                .collect()
        },
        link_copies_in_reads: link_copies
            .into_iter()
            .map(|(li, by)| LinkCopies {
                from: g.label(g.links[li].0),
                to: g.label(g.links[li].1),
                reads_by_crossings: by.into_iter().collect(),
                median_spacing: {
                    let mut v = link_spacing.remove(&li).unwrap_or_default();
                    v.sort_unstable();
                    v.get(v.len() / 2).copied().unwrap_or(0)
                },
            })
            .collect(),
        anchor_spans: spans
            .into_iter()
            .map(|((x, y), spans)| AnchorSpan {
                from: g.label(x),
                to: g.label(y),
                spans,
            })
            .collect(),
        params: serde_json::json!({
            "k": p.k, "flank": p.flank, "min_anchor": p.min_anchor, "diag_tol": p.diag_tol,
            "min_side_hits": p.min_side_hits, "spacing_tol": p.spacing_tol, "bootstrap": p.bootstrap,
            "max_repeat_len": p.max_repeat_len,
            "short_read_adjacency": p.short_read_adjacency,
            "adjacency_rule": "exact overlap-edge word; local adjacency only, not repeat phase",
            "repeat_adjacency_rule": "unique strict crossing or unique exact edge word; neither infers a repeat pairing",
            "repeat_rule": if depths.is_some() { "branching + depth, then phasing" } else { "branching, then phasing" },
        }),
        elapsed_seconds: t0.elapsed().as_secs_f64(),
        peak_rss_mb: peak_rss_mb(),
    };
    fs::create_dir_all(out.parent().unwrap_or(Path::new(".")))?;
    fs::write(out, serde_json::to_string_pretty(&report)?)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    #[test]
    fn anchor_spans_measure_the_bases_between_two_anchors_across_repeats() {
        // anchors 0 and 2, repeat 1 as a loop: a read leaves 0 at 5,000, crosses the loop's
        // own junction twice and enters 2 at 7,275; another meets anchor 2 in between
        let (a, r, b) = ((0, true), (1, true), (2, true));
        let repeat = [false, true, false];
        let through = vec![(a, r, 5000, 5000), (r, r, 5455, 5455), (r, r, 5910, 5910), (r, b, 7275, 7275)];
        let broken = vec![(a, r, 100, 100), (r, b, 300, 300), (b, r, 900, 900), (r, a, 1000, 1000)];
        let spans = anchor_spans(&repeat, &[through.clone(), through, broken]);
        // read backwards, the same span is the walk from 2- to 0-; the smaller key holds both
        let key = ((0, true), (2, true));
        assert_eq!(spans[&key], vec![200, 2275, 2275]);
        assert_eq!(spans[&((0, false), (2, false))], vec![100]);
        // a crossing between two anchors with no repeat is no span
        assert!(anchor_spans(&repeat, &[vec![(a, b, 10, 10), (b, a, 50, 50)]]).is_empty());
    }

    #[test]
    fn reverse_complement_preserves_iupac_graph_alleles() {
        assert_eq!(super::revcomp(b"ACGTRYSWKMBDHVN"), b"NBDHVKMWSRYACGT");
        assert_eq!(super::revcomp(&super::revcomp(b"ACGTRYSWKMBDHVN")), b"ACGTRYSWKMBDHVN");
    }

    use super::*;

    #[test]
    fn rival_groups_are_those_of_the_pairwise_scan_in_its_order() {
        // the scan `rival_groups` replaced (evidence::assign before dcb9ba3)
        fn scan(links: &[(Oriented, Oriented)], cs: &[Crossing]) -> Vec<Vec<usize>> {
            const SAME_PLACE: i64 = 100;
            let ends = |c: &Crossing| crossing_ends_links(links, c);
            let n = cs.len();
            let mut group: Vec<usize> = (0..n).collect();
            for i in 0..n {
                for j in i + 1..n {
                    let ((fi, ti), (fj, tj)) = (ends(&cs[i]), ends(&cs[j]));
                    let rival = cs[i].link != cs[j].link
                        && ((fi == fj && (cs[i].from_end - cs[j].from_end).abs() <= SAME_PLACE)
                            || (ti == tj && (cs[i].to_start - cs[j].to_start).abs() <= SAME_PLACE));
                    if rival {
                        let (gi, gj) = (group[i], group[j]);
                        group.iter_mut().filter(|x| **x == gj).for_each(|x| *x = gi);
                    }
                }
            }
            let mut ids = group.clone();
            ids.sort_unstable();
            ids.dedup();
            ids.into_iter().map(|id| (0..n).filter(|&i| group[i] == id).collect()).collect()
        }
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = |m: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % m) as usize
        };
        let (mut reordered, mut merged) = (0, 0);
        for _ in 0..20_000 {
            let links: Vec<(Oriented, Oriented)> =
                (0..5).map(|_| ((next(3), next(2) == 0), (next(3), next(2) == 0))).collect();
            let mut cs: Vec<Crossing> = (0..2 + next(7))
                .map(|_| Crossing {
                    link: next(5),
                    along: next(2) == 0,
                    to_start: [0, 60, 100, 101, 160, 500][next(6)],
                    from_end: [0, 60, 100, 101, 160, 500][next(6)],
                    score: 0,
                    share: 1.0,
                })
                .collect();
            cs.sort_unstable_by_key(|c| (c.link, c.along));
            let (want, got) = (scan(&links, &cs), rival_groups(&links, &cs));
            assert_eq!(got, want, "{links:?} {:?}", cs.iter().map(|c| (c.link, c.along, c.to_start, c.from_end)).collect::<Vec<_>>());
            merged += usize::from(want.iter().any(|g| g.len() > 2));
            // the scan does not number a group by its first member
            reordered += usize::from(want.windows(2).any(|w| w[0][0] > w[1][0]));
        }
        assert!(merged > 1000 && reordered > 100, "{merged} {reordered}");
    }

    fn dense_edge() -> (Graph, Vec<u8>) {
        let seq = rng_seq(500, 510);
        (
            Graph {
                names: vec!["left".into(), "right".into()],
                seqs: vec![seq[..300].to_vec(), seq[174..].to_vec()],
                links: vec![((0, true), (1, true))],
                overlaps: vec![126],
            },
            seq,
        )
    }

    #[test]
    fn dense_branch_adjacencies_identify_a_repeat_without_phasing_it() {
        let r = rng_seq(360, 521);
        let left1 = [rng_seq(500, 522), r[..126].to_vec()].concat();
        let left2 = [rng_seq(500, 523), r[..126].to_vec()].concat();
        let right1 = [r[234..].to_vec(), rng_seq(500, 524)].concat();
        let right2 = [r[234..].to_vec(), rng_seq(500, 525)].concat();
        let seqs = [&left1, &left2, &r, &right1, &right2];
        let dir = std::env::temp_dir().join(format!("ovasm-dense-repeat-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let gfa = dir.join("graph.gfa");
        let reads = dir.join("reads.fastq");
        let mut graph = String::new();
        for (i, seq) in seqs.iter().enumerate() {
            graph.push_str(&format!(
                "S\tn{i}\t{}\tdp:f:{}\n",
                std::str::from_utf8(seq).unwrap(),
                if i == 2 { 20 } else { 10 }
            ));
        }
        for (a, b) in [(0, 2), (1, 2), (2, 3), (2, 4)] {
            graph.push_str(&format!("L\tn{a}\t+\tn{b}\t+\t126M\n"));
        }
        fs::write(&gfa, graph).unwrap();
        let junctions = [
            [left1[499..500].to_vec(), r[..127].to_vec()].concat(),
            [left2[499..500].to_vec(), r[..127].to_vec()].concat(),
            [r[233..].to_vec(), right1[126..127].to_vec()].concat(),
            [r[233..].to_vec(), right2[126..127].to_vec()].concat(),
        ];
        let mut fq = String::new();
        for (i, seq) in junctions.iter().enumerate() {
            fq.push_str(&format!(
                "@r{i}\n{}\n+\n{}\n",
                std::str::from_utf8(seq).unwrap(),
                "I".repeat(seq.len())
            ));
        }
        fs::write(&reads, fq).unwrap();
        let mut p = params();
        p.short_read_adjacency = true;
        p.min_anchor = 40;
        p.min_side_hits = 5;
        p.bootstrap = 0;
        let report = run(&gfa, vec![reads.clone()], p, &dir.join("evidence.json")).unwrap();
        assert_eq!(report.reads_scanned, 4);
        assert!(report
            .links
            .iter()
            .all(|l| l.reads == 0 && l.adjacency_reads == 1));
        assert_eq!(report.repeat_segments, vec!["n2"]);
        assert!(report.phased_paths.is_empty());
        assert!(report.traversals.is_empty());
        // With the short-read evidence disabled the old strict measurement
        // observes none of these links, so it cannot identify the branch.
        p.short_read_adjacency = false;
        let strict = run(&gfa, vec![reads], p, &dir.join("strict.json")).unwrap();
        assert!(strict.repeat_segments.is_empty());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn dense_edge_word_supports_short_read_adjacency_without_long_span_evidence() {
        let (g, seq) = dense_edge();
        let mut p = params();
        p.min_anchor = 40;
        p.min_side_hits = 5;
        p.short_read_adjacency = true;
        let read = &seq[160..310];
        assert!(crossings(read, &build_index(&g, &p), &p).is_empty());
        let idx = adjacency_index(&g, &p);
        assert_eq!(adjacencies(read, &idx), (vec![0], vec![]));
        assert_eq!(adjacencies(&revcomp(read), &idx), (vec![0], vec![]));
        assert_eq!(adjacencies(&seq[174..300], &idx), (vec![], vec![]));
        let mut wrong = read.to_vec();
        wrong[13] = if wrong[13] == b'A' { b'C' } else { b'A' };
        assert_eq!(adjacencies(&wrong, &idx), (vec![], vec![]));
        p.short_read_adjacency = false;
        assert_eq!(
            adjacencies(read, &adjacency_index(&g, &p)),
            (vec![], vec![])
        );
    }

    #[test]
    fn identical_dense_edge_words_are_ambiguous_and_assign_no_link() {
        let (mut g, seq) = dense_edge();
        g.names.push("duplicate".into());
        g.seqs.push(g.seqs[1].clone());
        g.links.push(((0, true), (2, true)));
        g.overlaps.push(126);
        let mut p = params();
        p.short_read_adjacency = true;
        assert_eq!(
            adjacencies(&seq[160..310], &adjacency_index(&g, &p)),
            (vec![], vec![0, 1])
        );
    }

    #[test]
    fn an_edge_word_inside_another_segment_is_ambiguous() {
        let (mut g, seq) = dense_edge();
        g.names.push("internal_copy".into());
        g.seqs.push(revcomp(&seq[150..320]));
        let mut p = params();
        p.short_read_adjacency = true;
        let idx = adjacency_index(&g, &p);
        assert_eq!(adjacencies(&seq[160..310], &idx), (vec![], vec![0]));
        assert_eq!(
            adjacencies(&revcomp(&seq[160..310]), &idx),
            (vec![], vec![0])
        );
    }

    #[test]
    fn local_adjacencies_do_not_create_a_long_repeat_traversal() {
        let repeat = rng_seq(2000, 511);
        let left = [rng_seq(200, 512), repeat[..126].to_vec()].concat();
        let right = [repeat[1874..].to_vec(), rng_seq(200, 513)].concat();
        let g = Graph {
            names: vec!["a".into(), "repeat".into(), "b".into()],
            seqs: vec![left.clone(), repeat.clone(), right.clone()],
            links: vec![((0, true), (1, true)), ((1, true), (2, true))],
            overlaps: vec![126, 126],
        };
        let mut p = params();
        p.short_read_adjacency = true;
        p.min_anchor = 40;
        let reads = [
            [left[199..200].to_vec(), repeat[..127].to_vec()].concat(),
            [repeat[1873..].to_vec(), right[126..127].to_vec()].concat(),
        ];
        let idx = adjacency_index(&g, &p);
        for (i, read) in reads.iter().enumerate() {
            assert_eq!(adjacencies(read, &idx), (vec![i], vec![]));
            let (crossed, _) = assign(&g, crossings(read, &build_index(&g, &p), &p), p.spacing_tol);
            let steps = read_steps(&g, &crossed);
            assert!(traversals(&g, &steps, p.spacing_tol).is_empty());
            assert!(walks(&g, &steps, p.spacing_tol).is_empty());
        }
    }

    #[test]
    fn joint_walks_keep_repeat_linkage_and_count_once_per_read() {
        let a = vec![(0, true), (1, true), (2, true), (3, true), (4, true)];
        let b = vec![(0, true), (1, true), (5, true), (3, true), (6, true)];
        let rc: Vec<_> = a.iter().rev().map(|&o| flip(o)).collect();
        let counts = observed_walk_counts(&[
            vec![a.clone(), a.clone(), rc],
            vec![a.clone()],
            vec![b.clone()],
        ]);
        assert_eq!(counts.len(), 2);
        assert_eq!(counts[&canonical_walk(&a)], 2);
        assert_eq!(counts[&canonical_walk(&b)], 1);
        assert!(counts.keys().all(|w| w.len() == 5));
    }

    fn rng_seq(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed;
        (0..n)
            .map(|_| b"ACGT"[(splitmix(&mut s) % 4) as usize])
            .collect()
    }

    #[test]
    fn longest_uninformative_read_is_recorded_without_inventing_support() {
        let directory =
            std::env::temp_dir().join(format!("ovasm-evidence-length-{}", std::process::id()));
        fs::create_dir_all(&directory).unwrap();
        let a = rng_seq(1000, 281);
        let b = rng_seq(1000, 282);
        let graph = directory.join("graph.gfa");
        fs::write(
            &graph,
            format!(
                "S\tA\t{}\nS\tB\t{}\nL\tA\t+\tB\t+\t0M\n",
                String::from_utf8_lossy(&a),
                String::from_utf8_lossy(&b)
            ),
        )
        .unwrap();
        let reads = directory.join("reads.fasta");
        fs::write(
            &reads,
            format!(
                ">informative\n{}{}\n>long-unrelated\n{}\n",
                String::from_utf8_lossy(&a[600..]),
                String::from_utf8_lossy(&b[..400]),
                String::from_utf8_lossy(&rng_seq(3000, 283))
            ),
        )
        .unwrap();
        let report = run(
            &graph,
            vec![reads],
            params(),
            &directory.join("evidence.json"),
        )
        .unwrap();
        assert_eq!(report.reads_scanned, 2);
        assert_eq!(report.maximum_read_length, 3000);
        assert_eq!(report.reads_with_support, 1);
        assert_eq!(report.links[0].reads, 1);
        fs::remove_dir_all(directory).unwrap();
    }

    fn params() -> EvidenceParams {
        EvidenceParams {
            short_read_adjacency: false,
            k: 21,
            flank: 500,
            min_anchor: 200,
            diag_tol: 20,
            min_side_hits: 5,
            spacing_tol: 0.05,
            bootstrap: 200,
            seed: 1,
            max_repeat_len: 20_000,
        }
    }

    /// X -> R1 -> R2 -> Y with side links Z -> R1 and R2 -> W, so R1 and R2 both branch.
    fn repeat_chain() -> (Graph, [Vec<u8>; 6]) {
        let [x, r1, r2, y, z, w] = [41, 42, 43, 44, 45, 46].map(|i| rng_seq(2000, i));
        let g = Graph {
            names: ["X", "R1", "R2", "Y", "Z", "W"].map(String::from).to_vec(),
            seqs: vec![
                x.clone(),
                r1.clone(),
                r2.clone(),
                y.clone(),
                z.clone(),
                w.clone(),
            ],
            links: vec![
                ((0, true), (1, true)),
                ((4, true), (1, true)),
                ((1, true), (2, true)),
                ((2, true), (3, true)),
                ((2, true), (5, true)),
            ],
            overlaps: vec![0; 5],
        };
        (g, [x, r1, r2, y, z, w])
    }

    #[test]
    fn repeats_are_branching_segments_within_the_length_limit() {
        let (g, _) = repeat_chain();
        assert_eq!(
            repeat_segments(&g, 20_000, &[true; 5], &RepeatDepth::legacy(&g, None)),
            vec![false, true, true, false, false, false]
        );
        assert_eq!(repeat_segments(&g, 1000, &[true; 5], &RepeatDepth::legacy(&g, None)), vec![false; 6]);
        // Without reads on Z -> R1, R1 no longer branches.
        assert_eq!(
            repeat_segments(&g, 20_000, &[true, false, true, true, true], &RepeatDepth::legacy(&g, None)),
            vec![false, false, true, false, false, false]
        );
    }

    #[test]
    fn a_branching_segment_at_single_copy_depth_is_not_a_repeat() {
        let (g, _) = repeat_chain();
        // R1 at 2x depth stays a repeat; R2 branches too but sits at unique-segment depth.
        let depth = [100.0, 200.0, 105.0, 100.0, 95.0, 100.0];
        assert_eq!(
            repeat_segments(&g, 20_000, &[true; 5], &RepeatDepth::legacy(&g, Some(&depth))),
            vec![false, true, false, false, false, false]
        );
        let text = "S\tX\tACGT\tdp:f:10\nS\tR1\tACGT\tKC:i:80\nS\tR2\tACGT\n";
        let tiny = Graph {
            names: ["X", "R1", "R2"].map(String::from).to_vec(),
            seqs: vec![b"ACGT".to_vec(); 3],
            links: vec![],
            overlaps: vec![],
        };
        assert_eq!(
            segment_depths(text, &tiny),
            None,
            "one segment has no depth tag"
        );
        let text = "S\tX\tACGT\tdp:f:10\nS\tR1\tACGT\tKC:i:80\nS\tR2\tACGT\tDP:f:7\n";
        assert_eq!(segment_depths(text, &tiny), Some(vec![10.0, 20.0, 7.0]));
    }

    #[test]
    fn depth_backed_repeats_do_not_depend_on_the_read_span_limit() {
        let (g, _) = repeat_chain();
        let depth = [100.0, 200.0, 200.0, 100.0, 100.0, 100.0];
        // Both repeat segments exceed the topology-only limit. Their copy-depth evidence
        // still excludes them from the single-copy anchors used for representative paths.
        assert_eq!(
            repeat_segments(&g, 1000, &[true; 5], &RepeatDepth::legacy(&g, Some(&depth))),
            vec![false, true, true, false, false, false]
        );
    }

    #[test]
    fn inverted_repeat_chain_needs_two_reciprocal_flanks_and_a_supported_join() {
        let g = Graph {
            names: (0..4).map(|i| format!("u{i}")).collect(),
            seqs: [110_000, 29_000, 20_000, 11_000].map(|n| vec![b'A'; n]).into(),
            links: vec![
                ((0, false), (2, false)),
                ((0, true), (2, false)),
                ((1, false), (3, false)),
                ((1, false), (3, true)),
                ((1, true), (2, true)),
            ],
            overlaps: vec![0; 5],
        };
        let depth = RepeatDepth::legacy(&g, Some(&[130.0, 192.0, 155.0, 118.0]));
        let initial = [false, true, false, false];
        let mut repeat = initial;
        extend_inverted_repeat_chains(&g, &[159, 137, 179, 176, 818], &depth, &mut repeat);
        assert_eq!(repeat, [false, true, true, false]);
        let mut repeat = initial;
        extend_inverted_repeat_chains(&g, &[159, 137, 179, 176, 15], &depth, &mut repeat);
        assert_eq!(repeat, initial);
    }

    #[test]
    fn a_read_across_two_repeats_gives_one_phased_path() {
        let (g, [x, r1, r2, y, ..]) = repeat_chain();
        let idx = build_index(&g, &params());
        let repeat = repeat_segments(&g, 20_000, &[true; 5], &RepeatDepth::legacy(&g, None));
        let read = cat(&[&x[1200..], &r1, &r2, &y[..900]]);
        for read in [read.clone(), revcomp(&read)] {
            let (cs, _) = assign(&g, crossings(&read, &idx, &params()), 0.05);
            let ws = walks(&g, &read_steps(&g, &cs), 0.05);
            assert_eq!(ws.len(), 1);
            let paths = phased_paths(&ws[0], &repeat);
            let fw = vec![(0, true), (1, true), (2, true), (3, true)];
            assert_eq!(paths, vec![canonical_walk(&fw)]);
        }
        // Stopping inside R2 phases nothing: the read never reaches a unique exit.
        let partial = cat(&[&x[1200..], &r1, &r2[..1500]]);
        let (cs, _) = assign(&g, crossings(&partial, &idx, &params()), 0.05);
        let ws = walks(&g, &read_steps(&g, &cs), 0.05);
        assert!(ws.iter().all(|w| phased_paths(w, &repeat).is_empty()));
    }

    /// Repeat R between A..B and C..D: graph links A->R, C->R, R->B, R->D.
    fn repeat_graph() -> (Graph, [Vec<u8>; 5]) {
        let [a, b, c, d, r] = [1, 2, 3, 4, 5].map(|i| rng_seq(2000, i));
        let g = Graph {
            names: ["A", "B", "C", "D", "R"].map(String::from).to_vec(),
            seqs: vec![a.clone(), b.clone(), c.clone(), d.clone(), r.clone()],
            links: vec![
                ((0, true), (4, true)),
                ((2, true), (4, true)),
                ((4, true), (1, true)),
                ((4, true), (3, true)),
            ],
            overlaps: vec![0; 4],
        };
        (g, [a, b, c, d, r])
    }

    #[test]
    fn mirrored_gfa_links_preserve_read_support_and_repeat_pairing() {
        let (original, [a, b, _, _, r]) = repeat_graph();
        let mut text = String::new();
        for (name, seq) in original.names.iter().zip(&original.seqs) {
            text.push_str(&format!("S\t{name}\t{}\n", String::from_utf8_lossy(seq)));
        }
        for &(from, to) in &original.links {
            for (x, y) in [(from, to), (flip(to), flip(from)), (from, to)] {
                text.push_str(&format!(
                    "L\t{}\t{}\t{}\t{}\t0M\n",
                    original.names[x.0],
                    if x.1 { '+' } else { '-' },
                    original.names[y.0],
                    if y.1 { '+' } else { '-' },
                ));
            }
        }
        let path =
            std::env::temp_dir().join(format!("ovasm-mirrored-links-{}.gfa", std::process::id()));
        fs::write(&path, text).unwrap();
        let graph = parse_gfa(&path).unwrap();
        fs::remove_file(path).unwrap();
        assert_eq!(graph.links, original.links);
        let idx = build_index(&graph, &params());
        let read = cat(&[&a[1400..], &r, &b[..600]]);
        for read in [read.clone(), revcomp(&read)] {
            let (kept, ambiguous) = assign(&graph, crossings(&read, &idx, &params()), 0.05);
            let mut links: Vec<_> = kept.iter().map(|c| c.link).collect();
            links.sort();
            assert_eq!(links, vec![0, 2]);
            assert!(ambiguous.is_empty());
            let tr = traversals(&graph, &read_steps(&graph, &kept), 0.05);
            assert_eq!(tr.len(), 1, "the read resolves A -> R -> B");
        }
    }

    #[test]
    fn mirrored_gfa_dedup_keeps_different_orientations_and_overlaps() {
        let path =
            std::env::temp_dir().join(format!("ovasm-distinct-links-{}.gfa", std::process::id()));
        fs::write(
            &path,
            "S\tA\tACGTACGT\nS\tB\tACGTACGT\n\
            L\tA\t+\tB\t+\t0M\nL\tB\t-\tA\t-\t0M\n\
            L\tA\t+\tB\t+\t2M\nL\tB\t-\tA\t-\t2M\n\
            L\tA\t+\tB\t-\t0M\nL\tB\t+\tA\t-\t0M\n",
        )
        .unwrap();
        let graph = parse_gfa(&path).unwrap();
        fs::remove_file(path).unwrap();
        assert_eq!(
            graph.links,
            vec![
                ((0, true), (1, true)),
                ((0, true), (1, true)),
                ((0, true), (1, false))
            ]
        );
        assert_eq!(graph.overlaps, vec![0, 2, 0]);
    }

    /// S -> U1 and S -> U2, where U1 and U2 begin with `shared` bp of identical sequence.
    fn twin_exits(shared: usize) -> (Graph, Vec<u8>, Vec<u8>) {
        let s = rng_seq(3000, 31);
        let common = rng_seq(shared, 32);
        let u1 = cat(&[&common, &rng_seq(3000, 33)]);
        let u2 = cat(&[&common, &rng_seq(3000, 34)]);
        let g = Graph {
            names: ["S", "U1", "U2"].map(String::from).to_vec(),
            seqs: vec![s.clone(), u1.clone(), u2],
            links: vec![((0, true), (1, true)), ((0, true), (2, true))],
            overlaps: vec![0, 0],
        };
        (g, s, u1)
    }

    #[test]
    fn read_goes_to_the_exit_it_continues_into() {
        // shared 300 bp < flank: the read's hits beyond the shared part decide.
        let (g, s, u1) = twin_exits(300);
        let idx = build_index(&g, &params());
        let read = cat(&[&s[1500..], &u1[..1500]]);
        let (kept, ambiguous) = assign(&g, crossings(&read, &idx, &params()), 0.05);
        assert_eq!(kept.iter().map(|c| c.link).collect::<Vec<_>>(), vec![0]);
        assert!(ambiguous.is_empty());
    }

    #[test]
    fn a_short_exit_inside_a_longer_one_is_decided_by_the_next_crossing() {
        // S -> U1 and S -> U2, where U1 (1200 bp) is a prefix of U2; U1 continues into V.
        // The S-joint flanks cannot tell them apart, but the read walks through U1 into V.
        let s = rng_seq(3000, 51);
        let u1 = rng_seq(1200, 52);
        let u2 = cat(&[&u1, &rng_seq(2000, 53)]);
        let v = rng_seq(3000, 54);
        let g = Graph {
            names: ["S", "U1", "U2", "V"].map(String::from).to_vec(),
            seqs: vec![s.clone(), u1.clone(), u2, v.clone()],
            links: vec![
                ((0, true), (1, true)),
                ((0, true), (2, true)),
                ((1, true), (3, true)),
            ],
            overlaps: vec![0, 0, 0],
        };
        let idx = build_index(&g, &params());
        let read = cat(&[&s[1500..], &u1, &v[..1500]]);
        for read in [read.clone(), revcomp(&read)] {
            let (kept, ambiguous) = assign(&g, crossings(&read, &idx, &params()), 0.05);
            let mut links: Vec<usize> = kept.iter().map(|c| c.link).collect();
            links.sort();
            assert_eq!(links, vec![0, 2], "S->U1 and U1->V");
            assert!(ambiguous.is_empty());
        }
        // Without the continuation into V the read stays ambiguous between U1 and U2.
        let stops = cat(&[&s[1500..], &u1]);
        let (kept, ambiguous) = assign(&g, crossings(&stops, &idx, &params()), 0.05);
        assert!(kept.iter().all(|c| c.link != 1), "never credited to U2");
        let _ = ambiguous;
    }

    #[test]
    fn exits_identical_across_the_flank_are_told_apart_past_it() {
        // shared 2000 bp > flank: the windows reach past the shared part, where U1 and U2 differ.
        let (g, s, u1) = twin_exits(2000);
        let idx = build_index(&g, &params());
        let read = cat(&[&s[1500..], &u1[..2500]]);
        let (kept, ambiguous) = assign(&g, crossings(&read, &idx, &params()), 0.05);
        assert_eq!(kept.iter().map(|c| c.link).collect::<Vec<_>>(), vec![0]);
        assert!(ambiguous.is_empty());
        // A read that ends inside the shared part cannot tell them apart.
        let short = cat(&[&s[1500..], &u1[..1900]]);
        let (kept, mut ambiguous) = assign(&g, crossings(&short, &idx, &params()), 0.05);
        assert!(kept.is_empty());
        ambiguous.sort();
        assert_eq!(ambiguous, vec![0, 1]);
    }

    #[test]
    fn exits_alike_but_for_substitutions_past_the_flank_are_told_apart() {
        // A17's mitochondrion: a branch begins with the main exit's first 2,155 bp but for 3
        // substitutions, then turns elsewhere. Reads across the joint go to the exit they follow.
        let s = rng_seq(3000, 61);
        let main = rng_seq(5000, 62);
        let mut branch = main[..2155].to_vec();
        for i in [400, 1200, 2000] {
            branch[i] = if branch[i] == b'A' { b'C' } else { b'A' };
        }
        branch.extend(rng_seq(600, 63));
        let g = Graph {
            names: ["S", "MAIN", "BRANCH"].map(String::from).to_vec(),
            seqs: vec![s.clone(), main.clone(), branch.clone()],
            links: vec![((0, true), (1, true)), ((0, true), (2, true))],
            overlaps: vec![0, 0],
        };
        let p = EvidenceParams {
            flank: 2000,
            min_anchor: 500,
            ..params()
        };
        assert_eq!(windows(&g, &p, 2000), vec![[2000, 4155], [2000, 4155]]);
        let idx = build_index(&g, &p);
        for (read, link) in [
            (cat(&[&s[1000..], &main[..4000]]), 0),
            (cat(&[&s[1000..], &branch]), 1),
        ] {
            for read in [read.clone(), revcomp(&read)] {
                let (kept, ambiguous) = assign(&g, crossings(&read, &idx, &p), p.spacing_tol);
                assert_eq!(kept.iter().map(|c| c.link).collect::<Vec<_>>(), vec![link]);
                assert!(ambiguous.is_empty());
            }
        }
    }

    /// A 15 bp segment between two long ones, shorter than k: neither link has a k-mer on its short side, yet
    /// a read through all three crosses both, seen on the segments beyond the short one.
    #[test]
    fn links_into_a_short_segment_are_seen_beyond_it() {
        let (a, s, c) = (rng_seq(3000, 81), rng_seq(15, 82), rng_seq(3000, 83));
        let g = Graph {
            names: ["A", "S", "C"].map(String::from).to_vec(),
            seqs: vec![a.clone(), s.clone(), c.clone()],
            links: vec![((0, true), (1, true)), ((1, true), (2, true))],
            overlaps: vec![0, 0],
        };
        let p = params();
        let idx = build_index(&g, &p);
        let read = cat(&[&a[1000..], &s, &c[..2000]]);
        for read in [read.clone(), revcomp(&read)] {
            let (kept, _) = assign(&g, crossings(&read, &idx, &p), p.spacing_tol);
            let mut links: Vec<usize> = kept.iter().map(|c| c.link).collect();
            links.sort_unstable();
            assert_eq!(links, vec![0, 1]);
        }
        // a read that leaves the short segment for elsewhere supports neither link through it
        let read = cat(&[&a[1000..], &s, &rng_seq(2000, 84)]);
        assert!(assign(&g, crossings(&read, &idx, &p), p.spacing_tol).0.iter().all(|c| c.link != 1));
    }

    /// The short segment branches after it, to C or D: a read through either way crosses the
    /// link into it, once.
    #[test]
    fn links_into_a_short_segment_that_branches_are_seen_on_each_way() {
        let (a, s, c, d) = (rng_seq(3000, 85), rng_seq(15, 86), rng_seq(3000, 87), rng_seq(3000, 88));
        let g = Graph {
            names: ["A", "S", "C", "D"].map(String::from).to_vec(),
            seqs: vec![a.clone(), s.clone(), c.clone(), d.clone()],
            links: vec![((0, true), (1, true)), ((1, true), (2, true)), ((1, true), (3, true))],
            overlaps: vec![0, 0, 0],
        };
        let p = params();
        let idx = build_index(&g, &p);
        for (beyond, link) in [(&c, 1), (&d, 2)] {
            let read = cat(&[&a[1000..], &s, &beyond[..2000]]);
            for read in [read.clone(), revcomp(&read)] {
                let (kept, ambiguous) = assign(&g, crossings(&read, &idx, &p), p.spacing_tol);
                let mut links: Vec<usize> = kept.iter().map(|c| c.link).collect();
                links.sort_unstable();
                assert_eq!(links, vec![0, link]);
                assert!(ambiguous.is_empty());
            }
        }
    }

    #[test]
    fn exits_whose_shared_part_leaves_the_window_decisive_keep_it() {
        // 300 bp shared of a 700 bp window: a read through the rest is told apart already.
        let (g, _, _) = twin_exits(300);
        assert_eq!(windows(&g, &params(), 700), vec![[700, 700]; 2]);
        let (g, _, _) = twin_exits(2000);
        assert_eq!(windows(&g, &params(), 700), vec![[700, 2700]; 2]);
    }

    #[test]
    fn shared_beginning_spans_substitutions_and_small_indels() {
        let x = rng_seq(3000, 71);
        assert_eq!(shared_beginning(&x, &x, 21, 30), (3000, 3000));
        // a substitution at 500, 5 bp inserted at 1000, then unrelated after 2000
        let mut y = x[..1000].to_vec();
        y[500] = if y[500] == b'A' { b'C' } else { b'A' };
        y.extend_from_slice(b"ACGTA");
        y.extend_from_slice(&x[1000..2000]);
        y.extend(rng_seq(1000, 72));
        assert_eq!(shared_beginning(&x, &y, 21, 30), (2000, 2005));
        assert_eq!(shared_beginning(&x, &rng_seq(3000, 73), 21, 30), (0, 0));
    }

    #[test]
    fn overlapping_links_need_reads_through_the_overlap() {
        // X -300M- S -300M- Y, with S reversed in the GFA to exercise orientation.
        let ov = 300;
        let x = rng_seq(3000, 21);
        let body = rng_seq(1500, 22);
        let y_tail = rng_seq(3000, 23);
        let s: Vec<u8> = cat(&[&x[x.len() - ov..], &body, &y_tail[..ov]]);
        let y: Vec<u8> = y_tail.clone();
        let g = Graph {
            names: ["X", "S", "Y"].map(String::from).to_vec(),
            seqs: vec![x.clone(), revcomp(&s), y.clone()],
            links: vec![((0, true), (1, false)), ((1, false), (2, true))],
            overlaps: vec![ov, ov],
        };
        let idx = build_index(&g, &params());
        let read = cat(&[&x[1500..], &body, &y[..1200]]);
        for read in [read.clone(), revcomp(&read)] {
            let cs = crossings(&read, &idx, &params());
            assert_eq!(cs.len(), 2, "both overlapping links supported");
            let tr = traversals(&g, &read_steps(&g, &cs), 0.05);
            assert_eq!(tr.len(), 1, "S spans len(S) between the two joints");
        }
        // A read that stops inside the overlap of S -> Y proves nothing about Y.
        let short = cat(&[&x[1500..], &body, &y[..ov]]);
        let cs = crossings(&short, &idx, &params());
        assert_eq!(cs.iter().map(|c| c.link).collect::<Vec<_>>(), vec![0]);
    }

    fn cat(parts: &[&[u8]]) -> Vec<u8> {
        parts.concat()
    }

    /// X -> U, U -> U, U -> Y: a tandem unit. A read through four copies crosses U -> U three
    /// times; `crossings` keeps one of them, `crossing_copies` counts all three.
    #[test]
    fn crossing_copies_count_each_pass_of_a_tandem_unit() {
        let (x, u, y) = (rng_seq(800, 601), rng_seq(400, 602), rng_seq(800, 603));
        let g = Graph {
            names: vec!["x".into(), "u".into(), "y".into()],
            seqs: vec![x.clone(), u.clone(), y.clone()],
            links: vec![((0, true), (1, true)), ((1, true), (1, true)), ((1, true), (2, true))],
            overlaps: vec![0, 0, 0],
        };
        let p = params();
        let idx = build_index(&g, &p);
        let read = cat(&[&x[300..], &u, &u, &u, &u, &y[..500]]);
        let copies = crossing_copies(&read, &idx, &p);
        assert_eq!(copies.get(&1), Some(&(3, vec![400, 400])));
        assert_eq!(copies[&0].0, 1);
        assert_eq!(copies[&2].0, 1);
        let once = crossings(&read, &idx, &p).iter().filter(|c| c.link == 1).count();
        assert_eq!(once, 1);
        // its reverse complement crosses as often
        let back = crossing_copies(&revcomp(&read), &idx, &p);
        assert_eq!(back.get(&1), Some(&(3, vec![400, 400])));
    }

    #[test]
    fn spanning_read_supports_both_joints_and_the_traversal() {
        let (g, [a, b, _, _, r]) = repeat_graph();
        let idx = build_index(&g, &params());
        let read = cat(&[&a[1400..], &r, &b[..600]]);
        for read in [read.clone(), revcomp(&read)] {
            let cs = crossings(&read, &idx, &params());
            let mut links: Vec<usize> = cs.iter().map(|c| c.link).collect();
            links.sort();
            assert_eq!(links, vec![0, 2]);
            let tr = traversals(&g, &read_steps(&g, &cs), 0.05);
            assert_eq!(tr.len(), 1);
            let (x, s, y) = tr[0];
            assert!(
                ((x, s, y) == ((0, true), (4, true), (1, true)))
                    || ((x, s, y) == ((1, false), (4, false), (0, false)))
            );
        }
    }

    #[test]
    fn short_anchor_or_wrong_exit_is_not_support() {
        let (g, [a, b, _, _, r]) = repeat_graph();
        let idx = build_index(&g, &params());
        // only 100 bp into B: below min_anchor
        let cs = crossings(&cat(&[&a[1400..], &r[..800]]), &idx, &params());
        assert_eq!(cs.iter().map(|c| c.link).collect::<Vec<_>>(), vec![0]);
        let cs = crossings(&cat(&[&r[1200..], &b[..100]]), &idx, &params());
        assert!(cs.is_empty());
        // R followed by unrelated sequence supports neither exit
        let cs = crossings(&cat(&[&r[1000..], &rng_seq(800, 99)]), &idx, &params());
        assert!(cs.is_empty());
    }

    #[test]
    fn a_hidden_repeat_is_crossed_in_two_major_contexts() {
        // Segments 0..4 are anchors A B C D, 4 is a known repeat R, 5 is S. Reads cross S after
        // R in two contexts: A R S B and C R S D.
        let o = |s: usize| (s, true);
        let mut phased: BTreeMap<Vec<Oriented>, u64> = BTreeMap::new();
        phased.insert(vec![o(0), o(4), o(5), o(1)], 20);
        phased.insert(vec![o(2), o(4), o(5), o(3)], 15);
        assert!(crossed_in_two_contexts(&phased, 5, &[true; 6]));
        // the same seen from the other strand is still two contexts
        let mut rc: BTreeMap<Vec<Oriented>, u64> = BTreeMap::new();
        rc.insert(vec![o(0), o(4), o(5), o(1)], 20);
        rc.insert(vec![(3, false), (5, false), (4, false), (2, false)], 15);
        assert!(crossed_in_two_contexts(&rc, 5, &[true; 6]));
        // the second context between shallow flanks is a low-frequency configuration
        let mut shallow = [true; 6];
        shallow[2] = false;
        assert!(!crossed_in_two_contexts(&phased, 5, &shallow));
        // too few reads, or one context only
        phased.insert(vec![o(2), o(4), o(5), o(3)], 2);
        assert!(!crossed_in_two_contexts(&phased, 5, &[true; 6]));
    }

    #[test]
    fn minority_share_brackets_the_estimate() {
        let (est, ci) = minority_share(30, 70, 500, 7);
        let (lo, hi) = ci.unwrap();
        assert!((est.unwrap() - 0.3).abs() < 1e-9);
        assert!(lo < 0.3 && hi > 0.3 && lo > 0.15 && hi < 0.45);
    }

    #[test]
    fn soft_masked_reads_count_like_uppercase() {
        let (g, [a, b, _, _, r]) = repeat_graph();
        let idx = build_index(&g, &params());
        let read = cat(&[&a[1400..], &r, &b[..600]]).to_ascii_lowercase();
        let rc = revcomp(&read).to_ascii_lowercase();
        for read in [read, rc] {
            assert_eq!(crossings(&read, &idx, &params()).len(), 2);
        }
    }

    #[test]
    fn repeat_calls_take_the_median_depth_and_reports_keep_the_mean() {
        let text = "S\ta\tACGT\tdp:f:172.0\tdm:f:100.0\nS\tb\tACGT\tdp:f:100.0\n";
        let g = Graph {
            names: vec!["a".into(), "b".into()],
            seqs: vec![b"ACGT".to_vec(), b"ACGT".to_vec()],
            links: vec![],
            overlaps: vec![],
        };
        assert_eq!(repeat_depths(text, &g), Some(vec![100.0, 100.0]));
        assert_eq!(segment_depths(text, &g), Some(vec![172.0, 100.0]));
    }

    #[test]
    fn two_well_read_ways_at_both_ends_make_a_repeat_whatever_the_depth() {
        // X between A/B on its left and C/D on its right
        let g = Graph {
            names: ["A", "B", "X", "C", "D"].map(String::from).to_vec(),
            seqs: vec![b"ACGT".to_vec(); 5],
            links: vec![
                ((0, true), (2, true)),
                ((1, true), (2, true)),
                ((2, true), (3, true)),
                ((2, true), (4, true)),
            ],
            overlaps: vec![0; 4],
        };
        assert_eq!(
            crossroads(&g, &[9, 8, 7, 11]),
            vec![false, false, true, false, false]
        );
        // a minority way at one end (2 of 20 reads) is a minority configuration, not a copy
        assert_eq!(crossroads(&g, &[18, 2, 7, 11]), vec![false; 5]);
        // unread links do not count
        assert_eq!(crossroads(&g, &[9, 0, 7, 11]), vec![false; 5]);
    }

    #[test]
    fn a_long_crossroad_at_single_copy_depth_is_no_repeat() {
        // Medicago arabica: a 23 kb segment at 0.92x the median with two ways at each end
        let seg = |n: usize| vec![b'A'; n];
        let g = Graph {
            names: ["A", "X", "S", "R"].map(String::from).to_vec(),
            seqs: vec![seg(40_000), seg(23_000), seg(800), seg(18_900)],
            links: vec![],
            overlaps: vec![],
        };
        // X single-copy; S short (its depth is noise); R at 1.37x, a two-copy repeat (Geg-14)
        let depth = [110.0, 101.0, 95.0, 151.0];
        assert_eq!(single_copy_crossroads(&g, &RepeatDepth::legacy(&g, Some(&depth))), vec![true, true, false, false]);
        assert_eq!(single_copy_crossroads(&g, &RepeatDepth::legacy(&g, None)), vec![false; 4]);
    }

    #[test]
    fn shallow_numt_stubs_do_not_turn_flanking_unique_segments_into_repeats() {
        // Main backbone A (24 kb, 160x from 100x mt + 60x NUMT) -> B (70 kb, 100x) -> R -> A,
        // plus a 400 bp 18x nuclear NUMT rearrangement stub S branching off A+ -> S+ -> B+,
        // while R (1,400 bp, 190x) genuinely branches to an 85 kb 38x sub-circle U0 and to A.
        let g = Graph {
            names: ["U0", "R", "A", "B", "S"].map(String::from).to_vec(),
            seqs: vec![
                vec![b'A'; 85_000],
                vec![b'C'; 1_400],
                vec![b'G'; 24_000],
                vec![b'T'; 70_000],
                vec![b'A'; 400],
            ],
            links: vec![
                ((0, true), (1, true)),
                ((1, true), (0, true)),
                ((1, true), (2, true)),
                ((2, true), (3, true)),
                ((3, true), (1, true)),
                ((2, true), (4, true)),
                ((4, true), (3, true)),
            ],
            overlaps: vec![0; 7],
        };
        let depth = [38.0, 190.0, 160.0, 100.0, 18.0];
        let rep = repeat_segments(&g, 20_000, &[true; 7], &RepeatDepth::legacy(&g, Some(&depth)));
        // Only R (index 1) is a genuine repeat; A (index 2) is not promoted by stub S (index 4).
        assert_eq!(rep, vec![false, true, false, false, false]);
    }
}

#[cfg(test)]
mod flank_depth_fallback_tests {
    use super::*;

    #[test]
    fn an_inconclusive_flank_range_preserves_the_topology_only_fallback() {
        let candidate = [Measure {
            segment_depth: Some(80.0),
            anchor_range: Some(crate::repeat_depth::Bounds { minimum: 80.0, maximum: 80.0 }),
            direct_comparator: true,
            reciprocal_comparator: false,
            repeated_visit_records: 0,
        }];
        let depth = RepeatDepth { values: None, median: 0.0, flanks: Some(&candidate) };
        assert!(depth.at_least_or(0, REPEAT_FOLD, true));
        assert!(!depth.at_least(0, REPEAT_FOLD));
    }

    #[test]
    fn repeat_promotion_needs_bilateral_depth_and_multiple_revisited_records() {
        let range = crate::repeat_depth::Bounds { minimum: 9.0, maximum: 10.0 };
        for (direct, visits, expected) in [(false, 0, false), (false, 2, false),
                                          (true, 0, false), (true, 1, false), (true, 2, true)] {
            let candidate = [Measure {
                segment_depth: Some(22.0),
                anchor_range: Some(range),
                direct_comparator: direct,
                reciprocal_comparator: !direct,
                repeated_visit_records: visits,
            }];
            let depth = RepeatDepth { values: Some(&[22.0]), median: 22.0, flanks: Some(&candidate) };
            assert_eq!(depth.at_least(0, REPEAT_FOLD), expected);
            assert_eq!(depth.at_most(0, CROSSROAD_ONE_COPY), !expected);
        }
    }
}
