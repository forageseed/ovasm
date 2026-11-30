//! Low-copy components beside the organelle: where their reads go past their ends.
//!
//! The component filter (or its safety net) keeps a component without target genes, or one
//! shallower than the mitochondrial band, in the organelle graph. Depth alone does not say what
//! it is: twice the nuclear depth says it is no single-copy nuclear sequence, not that it is the
//! organelle's. So the recruited reads that reach an outer end of such a component are followed
//! past it (`judge`):
//!
//! - into the same component (it closes) or into another kept component (it joins the
//!   organelle): the organelle's, delivered with `low_copy=true` when shallow;
//! - into sequence of no component, by reads at about the nuclear depth (fewer than `BAND` times
//!   D_nuc reads past the end): a nuclear insertion or NUMT. Without target genes it goes to
//!   `molecules.low_confidence.fasta`; with them it stays, marked `possible_numt=true`;
//! - no read past its ends: delivered, `evidence=depth_only`.
//!
//! D_nuc is the depth gate's nuclear peak (`recruitment.depth_gate.nuclear_peak_depth`, read
//! depth of the k-mer sketch). Graph depth (`dp`) is on another scale: the main component's graph
//! depth over the organelle's read depth (`recruitment.read_depth`) converts it, so D_nuc in graph
//! units is D_nuc times that ratio. Every threshold is a multiple of D_nuc, none an absolute
//! depth. Reads past an end are counted on the recruited reads, a read depth already; the graph
//! depth of a small component is not reliable enough to decide on (Carex depauperata: u32 at
//! graph depth 1.6 x D_nuc, but 0.38 x D_nuc of recruited reads cross it).
//!
//! Carex depauperata (HiFi, PRJEB50879; whole-library reads mapped for the check): the 55,468 bp
//! component (u10, u15, u49), not in the DToL reference, at 3.4-6 x D_nuc of reads: 73 of 92
//! reads past its open end go on into itself (a circle); u32 (17.6 kb, 0.9 x D_nuc): every read
//! past its ends into sequence of no component (NUMT); u2+u41 (target genes, 1.2 x D_nuc): into
//! the main component on one side, into nothing on the other (possible NUMT).

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::Result;
use rustc_hash::FxHashMap;
use serde_json::{json, Value};

use crate::evidence::{parse_gfa, Graph};

/// The mitochondrial band: at least this many times D_nuc. Below it a component with target
/// genes is judged too (`possible_numt`), and reads past an end at fewer than this many times
/// D_nuc are at the nuclear depth.
pub const BAND: f64 = 1.5;
/// A component under this share of the main component's graph depth is low copy.
pub const LOW_COPY_SHARE: f64 = 0.5;
/// File, beside molecules.fasta, of what this judges not the organelle's.
pub const LOW_CONFIDENCE_FASTA: &str = "molecules.low_confidence.fasta";
const K: usize = 25;
/// A read's alignment to the segment has to come this close to the end to reach it.
const EDGE: i64 = 300;
/// Read bases past the end for the read to count.
const MIN_TAIL: i64 = 1_000;
/// Read bases past the end that are placed.
const TAIL_WINDOW: i64 = 3_000;
/// Shared k-mers on one diagonal that tie a read to a segment.
const MIN_HITS: usize = 30;
const DIAG_TOL: i64 = 100;
/// Share of the tail's k-mers that place it in a component.
const MIN_PLACED_SHARE: f64 = 0.1;
/// Reads past an end that say anything.
const MIN_END_READS: u32 = 3;

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// `(start, canonical k-mer, the forward strand is the canonical one)`.
fn kmers(seq: &[u8]) -> Vec<(usize, u64, bool)> {
    let mask = (1u64 << (2 * K)) - 1;
    let shift = 2 * (K - 1);
    let (mut f, mut r, mut valid) = (0u64, 0u64, 0usize);
    let mut out = Vec::with_capacity(seq.len());
    for (i, &b) in seq.iter().enumerate() {
        match code(b) {
            Some(c) => {
                f = ((f << 2) | c) & mask;
                r = (r >> 2) | ((3 - c) << shift);
                valid += 1;
                if valid >= K {
                    out.push((i + 1 - K, f.min(r), f <= r));
                }
            }
            None => valid = 0,
        }
    }
    out
}

/// One outer end of a judged component: a segment and its side.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct End {
    seg: usize,
    at_start: bool,
}

#[derive(Default, Clone)]
struct EndReads {
    past: u32,
    closes: u32,
    joins: u32,
    removed: u32,
    unplaced: u32,
    /// Kept components the reads join, by component index.
    joined: BTreeSet<usize>,
}

/// The graph's unique k-mers: segment, start, forward is canonical.
struct Index {
    map: FxHashMap<u64, (u32, u32, bool)>,
}

impl Index {
    fn new(g: &Graph) -> Self {
        let mut map: FxHashMap<u64, (u32, u32, bool)> = FxHashMap::default();
        let mut dup = rustc_hash::FxHashSet::default();
        for (s, seq) in g.seqs.iter().enumerate() {
            for (p, km, fwd) in kmers(seq) {
                if map.insert(km, (s as u32, p as u32, fwd)).is_some() {
                    dup.insert(km);
                }
            }
        }
        for km in dup {
            map.remove(&km);
        }
        Self { map }
    }
}

struct Hit {
    seg: usize,
    spos: i64,
    rpos: i64,
    same: bool,
}

/// What a read says about `end`: None when it does not reach the end or does not go on past it
/// by `MIN_TAIL`; otherwise the component its next `TAIL_WINDOW` bases fall in (Some(None) for
/// none).
fn past_end(hits: &[Hit], end: End, seg_len: i64, read_len: i64, comp_of: &[usize]) -> Option<Option<usize>> {
    // diagonals of hits on the segment, either strand: (strand, diagonal, segment position)
    let diag_of = |h: &Hit| if h.same { h.spos - h.rpos } else { h.spos + h.rpos };
    let mut on: Vec<(bool, i64, i64)> = hits.iter().filter(|h| h.seg == end.seg).map(|h| (h.same, diag_of(h), h.spos)).collect();
    if on.len() < MIN_HITS {
        return None;
    }
    on.sort_unstable();
    // groups of one strand whose diagonals stay within DIAG_TOL of the group's first; the
    // biggest that reaches the end (a read round a circle meets the segment twice)
    let mut best: Option<(usize, bool, i64)> = None;
    let mut lo = 0;
    while lo < on.len() {
        let mut hi = lo;
        while hi < on.len() && on[hi].0 == on[lo].0 && on[hi].1 - on[lo].1 <= DIAG_TOL {
            hi += 1;
        }
        let group = &on[lo..hi];
        if group.len() >= MIN_HITS {
            let smin = group.iter().map(|x| x.2).min().unwrap_or(i64::MAX);
            let smax = group.iter().map(|x| x.2 + K as i64).max().unwrap_or(i64::MIN);
            let reaches = if end.at_start { smin <= EDGE } else { smax >= seg_len - EDGE };
            if reaches && best.map_or(true, |b| group.len() > b.0) {
                best = Some((group.len(), group[0].0, group[group.len() / 2].1));
            }
        }
        lo = hi;
    }
    let (_, same, diag) = best?;
    let in_cluster = |h: &Hit| h.seg == end.seg && h.same == same && (diag_of(h) - diag).abs() <= DIAG_TOL;
    // the read interval past the end
    let k1 = K as i64 - 1;
    let (from, to) = match (same, end.at_start) {
        // read x = segment position + (rpos - spos) = position - diag
        (true, true) => (-diag - TAIL_WINDOW, -diag),
        (true, false) => (seg_len - diag, seg_len - diag + TAIL_WINDOW),
        // read x = diag + K - 1 - segment position
        (false, true) => (diag + k1 + 1, diag + k1 + 1 + TAIL_WINDOW),
        (false, false) => (diag + k1 - (seg_len - 1) - TAIL_WINDOW, diag + k1 - (seg_len - 1)),
    };
    let (from, to) = (from.max(0), to.min(read_len));
    if to - from < MIN_TAIL {
        return None;
    }
    let mut by_comp: BTreeMap<usize, usize> = BTreeMap::new();
    for h in hits.iter().filter(|h| h.rpos >= from && h.rpos + K as i64 <= to && !in_cluster(h)) {
        *by_comp.entry(comp_of[h.seg]).or_default() += 1;
    }
    let window = (to - from - k1).max(1) as f64;
    Some(
        by_comp
            .into_iter()
            .max_by_key(|&(c, n)| (n, std::cmp::Reverse(c)))
            .filter(|&(_, n)| n as f64 >= MIN_PLACED_SHARE * window)
            .map(|(c, _)| c),
    )
}

/// A molecule of molecules.fasta: its header and sequence, and its path's segments.
struct Molecule {
    header: String,
    seq: String,
    path: Vec<(String, bool)>,
}

fn read_molecules(path: &Path) -> Result<Vec<Molecule>> {
    let mut out: Vec<Molecule> = Vec::new();
    if !path.exists() {
        return Ok(out);
    }
    for line in fs::read_to_string(path)?.lines() {
        if let Some(h) = line.strip_prefix('>') {
            let path = h
                .split_whitespace()
                .find_map(|f| f.strip_prefix("path="))
                .unwrap_or_default()
                .split(',')
                .filter(|s| s.len() > 1)
                .map(|s| (s[..s.len() - 1].to_string(), s.ends_with('+')))
                .collect();
            out.push(Molecule { header: h.to_string(), seq: String::new(), path });
        } else if let Some(m) = out.last_mut() {
            m.seq.push_str(line.trim());
        }
    }
    Ok(out)
}

fn fasta(header: &str, seq: &str) -> String {
    let mut s = format!(">{header}\n");
    for chunk in seq.as_bytes().chunks(80) {
        s.push_str(std::str::from_utf8(chunk).unwrap_or_default());
        s.push('\n');
    }
    s
}

/// What `judge` decided and wrote: the summary's `low_copy`, and the molecules taken out of
/// molecules.fasta (their paths, space separated as linearization.json writes them).
pub struct Judged {
    pub summary: Value,
    pub moved_paths: BTreeSet<String>,
}

/// Judge the low-copy components of the run in `dir` (components.json, molecules.fasta) on the
/// graph `gfa` and the recruited `reads`, with the run's `recruitment` (depth gate, read depth).
/// None when there is nothing to judge: no components.json, no D_nuc, no candidate.
pub fn judge(dir: &Path, gfa: &Path, reads: &[PathBuf], recruitment: &Value) -> Result<Option<Judged>> {
    let comps_path = dir.join("components.json");
    if !comps_path.exists() {
        return Ok(None);
    }
    let comps: Value = serde_json::from_str(&fs::read_to_string(&comps_path)?)?;
    let d_nuc = recruitment["depth_gate"]["nuclear_peak_depth"].as_f64();
    let read_depth = recruitment["read_depth"].as_f64();
    let ref_depth = comps["reference_depth"].as_f64();
    let reference = comps["reference_component"].as_u64().map(|r| r as usize);
    let (Some(d_nuc), Some(read_depth), Some(ref_depth), Some(reference)) = (d_nuc, read_depth, ref_depth, reference) else {
        return Ok(None);
    };
    if d_nuc <= 0.0 || read_depth <= 0.0 || ref_depth <= 0.0 {
        return Ok(None);
    }
    let graph_per_read = ref_depth / read_depth;
    let d_nuc_graph = d_nuc * graph_per_read;
    let list = comps["components"].as_array().cloned().unwrap_or_default();
    let g = parse_gfa(gfa)?;
    let seg_index: FxHashMap<&str, usize> = g.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    // component of each segment; segments of no listed component get one past the end
    let mut comp_of = vec![list.len(); g.names.len()];
    for (ci, c) in list.iter().enumerate() {
        for s in c["segments"].as_array().into_iter().flatten().filter_map(Value::as_str) {
            if let Some(&i) = seg_index.get(s) {
                comp_of[i] = ci;
            }
        }
    }
    let genes = |c: &Value| c["target_genes"].as_array().map_or(0, Vec::len);
    let depth = |c: &Value| c["depth"].as_f64().unwrap_or(0.0);
    let candidates: Vec<usize> = (0..list.len())
        .filter(|&ci| ci != reference && list[ci]["kept"] == true)
        .filter(|&ci| genes(&list[ci]) == 0 || depth(&list[ci]) < BAND * d_nuc_graph)
        .collect();
    if candidates.is_empty() {
        return Ok(None);
    }
    let molecules_path = dir.join("molecules.fasta");
    let molecules = read_molecules(&molecules_path)?;
    let molecule_comp = |m: &Molecule| m.path.first().and_then(|(s, _)| seg_index.get(s.as_str())).map(|&i| comp_of[i]);
    // the outer ends: of each molecule's path, or, without a molecule, the segment ends no other
    // segment's link touches
    let mut touched = vec![[false, false]; g.names.len()];
    for &((a, fa), (b, fb)) in &g.links {
        if a != b {
            touched[a][fa as usize] = true;
            touched[b][!fb as usize] = true;
        }
    }
    let mut ends: BTreeMap<usize, BTreeSet<End>> = BTreeMap::new();
    for &ci in &candidates {
        let mine: Vec<&Molecule> = molecules.iter().filter(|m| molecule_comp(m) == Some(ci)).collect();
        let e = ends.entry(ci).or_default();
        if mine.is_empty() {
            for (s, &c) in comp_of.iter().enumerate() {
                if c == ci {
                    // touched[s][1] is the end side, [0] the start side
                    if !touched[s][0] {
                        e.insert(End { seg: s, at_start: true });
                    }
                    if !touched[s][1] {
                        e.insert(End { seg: s, at_start: false });
                    }
                }
            }
        }
        for m in mine {
            let seg = |x: &(String, bool)| seg_index.get(x.0.as_str()).copied();
            if let (Some(first), Some(last)) = (m.path.first(), m.path.last()) {
                if let (Some(a), Some(b)) = (seg(first), seg(last)) {
                    e.insert(End { seg: a, at_start: first.1 });
                    e.insert(End { seg: b, at_start: !last.1 });
                }
            }
        }
    }
    let all_ends: BTreeSet<End> = ends.values().flatten().copied().collect();
    let end_segs: BTreeSet<usize> = all_ends.iter().map(|e| e.seg).collect();
    let index = Index::new(&g);
    let mut counts: BTreeMap<End, EndReads> = all_ends.iter().map(|&e| (e, EndReads::default())).collect();
    let mut scanned = 0u64;
    for path in reads {
        crate::recruit::for_each_rec(path, |r| {
            scanned += 1;
            let hits: Vec<Hit> = kmers(&r.seq)
                .into_iter()
                .filter_map(|(p, km, fwd)| {
                    index.map.get(&km).map(|&(s, sp, sf)| Hit { seg: s as usize, spos: sp as i64, rpos: p as i64, same: fwd == sf })
                })
                .collect();
            if !hits.iter().any(|h| end_segs.contains(&h.seg)) {
                return;
            }
            for &e in &all_ends {
                let Some(placed) = past_end(&hits, e, g.seqs[e.seg].len() as i64, r.seq.len() as i64, &comp_of) else {
                    continue;
                };
                let c = counts.get_mut(&e).unwrap();
                c.past += 1;
                match placed {
                    Some(p) if p == comp_of[e.seg] => c.closes += 1,
                    Some(p) if p < list.len() && list[p]["kept"] == true => {
                        c.joins += 1;
                        c.joined.insert(p);
                    }
                    Some(_) => c.removed += 1,
                    None => c.unplaced += 1,
                }
            }
        })?;
    }
    // the calls
    let mut rows = Vec::new();
    let mut low_confidence: BTreeSet<usize> = BTreeSet::new();
    let mut tags: BTreeMap<usize, String> = BTreeMap::new();
    for &ci in &candidates {
        let c = &list[ci];
        let d_x = depth(c) / d_nuc_graph;
        let low_copy = depth(c) < LOW_COPY_SHARE * ref_depth;
        let mut nuclear_end = false;
        let (mut closes, mut joins) = (false, false);
        let mut end_rows = Vec::new();
        for e in &ends[&ci] {
            let r = &counts[e];
            let placed = r.closes + r.joins;
            let nuc = r.past >= MIN_END_READS && 2 * r.unplaced >= r.past && (r.past as f64) < BAND * d_nuc;
            let joined = placed >= MIN_END_READS && 2 * placed >= r.past;
            nuclear_end |= nuc;
            closes |= joined && r.closes >= r.joins;
            joins |= joined && r.joins > r.closes;
            end_rows.push(json!({
                "end": format!("{}:{}", g.names[e.seg], if e.at_start { "start" } else { "end" }),
                "reads_past": r.past,
                "reads_past_d_nuc": r.past as f64 / d_nuc,
                "into_itself": r.closes,
                "into_kept_components": r.joins,
                "joined_components": r.joined.iter().collect::<Vec<_>>(),
                "into_removed_components": r.removed,
                "into_no_component": r.unplaced,
                "nuclear_depth_end": nuc,
                "joined": joined,
            }));
        }
        let gene_free = genes(c) == 0;
        let evidence = if closes {
            "reads_close"
        } else if joins {
            "reads_join_organelle"
        } else if nuclear_end {
            "ends_into_nuclear_depth_sequence"
        } else {
            "depth_only"
        };
        let (call, possible_numt) = if gene_free && nuclear_end && !closes && !joins {
            low_confidence.insert(ci);
            ("low_confidence", false)
        } else {
            ("delivered", !gene_free && nuclear_end)
        };
        if call == "delivered" && (low_copy || possible_numt) {
            let mut t = format!(" depth_d_nuc={d_x:.2} evidence={evidence}");
            if low_copy {
                t = format!(" low_copy=true{t}");
            }
            if possible_numt {
                t.push_str(" possible_numt=true");
            }
            tags.insert(ci, t);
        }
        rows.push(json!({
            "component": ci,
            "segments": c["segments"],
            "length": c["length"],
            "graph_depth": depth(c),
            "depth_d_nuc": d_x,
            "target_genes": genes(c),
            "gene_free": gene_free,
            "low_copy": low_copy,
            "evidence": evidence,
            "call": call,
            "possible_numt": possible_numt,
            "ends": end_rows,
        }));
    }
    // molecules.fasta: tags on the delivered, the low-confidence ones moved out
    let (mut kept, mut moved) = (String::new(), String::new());
    let mut moved_paths = BTreeSet::new();
    let mut written: BTreeSet<usize> = BTreeSet::new();
    for m in &molecules {
        let ci = molecule_comp(m);
        match ci {
            Some(ci) if low_confidence.contains(&ci) => {
                let c = &list[ci];
                moved.push_str(&fasta(
                    &format!(
                        "{} depth_d_nuc={:.2} gene_free={} reason=ends_into_nuclear_depth_sequence",
                        m.header,
                        depth(c) / d_nuc_graph,
                        genes(c) == 0
                    ),
                    &m.seq,
                ));
                moved_paths.insert(m.path.iter().map(|(s, f)| format!("{s}{}", if *f { '+' } else { '-' })).collect::<Vec<_>>().join(" "));
                written.insert(ci);
            }
            Some(ci) if tags.contains_key(&ci) => kept.push_str(&fasta(&format!("{}{}", m.header, tags[&ci]), &m.seq)),
            _ => kept.push_str(&fasta(&m.header, &m.seq)),
        }
    }
    // a low-confidence component without a molecule: its segments
    for &ci in low_confidence.difference(&written.clone()) {
        let c = &list[ci];
        for s in c["segments"].as_array().into_iter().flatten().filter_map(Value::as_str) {
            if let Some(&i) = seg_index.get(s) {
                moved.push_str(&fasta(
                    &format!(
                        "{s} component={ci} segment=true depth_d_nuc={:.2} gene_free={} reason=ends_into_nuclear_depth_sequence",
                        depth(c) / d_nuc_graph,
                        genes(c) == 0
                    ),
                    std::str::from_utf8(&g.seqs[i]).unwrap_or_default(),
                ));
            }
        }
    }
    if !tags.is_empty() || !moved_paths.is_empty() {
        fs::write(&molecules_path, kept)?;
    }
    let low_conf_bp: usize = low_confidence.iter().map(|&ci| list[ci]["length"].as_u64().unwrap_or(0) as usize).sum();
    if !low_confidence.is_empty() {
        fs::write(dir.join(LOW_CONFIDENCE_FASTA), moved)?;
    }
    let summary = json!({
        "d_nuc": d_nuc,
        "d_nuc_source": "recruitment.depth_gate.nuclear_peak_depth (read depth, k-mer sketch)",
        "graph_depth_per_read_depth": graph_per_read,
        "graph_depth_per_read_depth_source": "main component graph depth (components.json reference_depth) over recruitment.read_depth",
        "d_nuc_graph": d_nuc_graph,
        "band_d_nuc": BAND,
        "low_copy_share_of_main": LOW_COPY_SHARE,
        "reads_scanned": scanned,
        "components": rows,
        "low_confidence": {
            "count": low_confidence.len(),
            "length": low_conf_bp,
            "fasta": if low_confidence.is_empty() { Value::Null } else { json!(LOW_CONFIDENCE_FASTA) },
        },
        "possible_numt": rows.iter().filter(|r| r["possible_numt"] == true).map(|r| json!({"segments": r["segments"], "length": r["length"], "depth_d_nuc": r["depth_d_nuc"]})).collect::<Vec<_>>(),
        "high_copy_junctions": {
            "measured": false,
            "why": "needs the whole library's reads; the recruited reads hold a nuclear repeat's copies only where they touch the organelle",
        },
    });
    Ok(Some(Judged { summary, moved_paths }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed;
        (0..n)
            .map(|_| {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(s >> 62) as usize]
            })
            .collect()
    }

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|&b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect()
    }

    fn hits_of(index: &Index, read: &[u8]) -> Vec<Hit> {
        kmers(read)
            .into_iter()
            .filter_map(|(p, km, fwd)| index.map.get(&km).map(|&(s, sp, sf)| Hit { seg: s as usize, spos: sp as i64, rpos: p as i64, same: fwd == sf }))
            .collect()
    }

    #[test]
    fn reads_past_an_end_are_placed_on_either_strand() {
        let (a, b) = (random(8_000, 1), random(6_000, 2));
        let g = Graph { names: vec!["a".into(), "b".into()], seqs: vec![a.clone(), b.clone()], links: vec![], overlaps: vec![] };
        let index = Index::new(&g);
        let comp_of = vec![0, 1];
        let nuclear = random(4_000, 3);
        // a's end, then b: joins component 1; then a's end, then nothing
        let joined: Vec<u8> = a[3_000..].iter().chain(&b[..4_000]).copied().collect();
        let unplaced: Vec<u8> = a[3_000..].iter().chain(&nuclear).copied().collect();
        // a's start, read from the other strand: nothing before it
        let start: Vec<u8> = nuclear.iter().chain(&a[..5_000]).copied().collect();
        let end = End { seg: 0, at_start: false };
        for (read, want) in [(&joined, Some(Some(1))), (&unplaced, Some(None))] {
            assert_eq!(past_end(&hits_of(&index, read), end, 8_000, read.len() as i64, &comp_of), want);
            let r = rc(read);
            assert_eq!(past_end(&hits_of(&index, &r), end, 8_000, r.len() as i64, &comp_of), want, "reverse strand");
        }
        let s = End { seg: 0, at_start: true };
        assert_eq!(past_end(&hits_of(&index, &start), s, 8_000, start.len() as i64, &comp_of), Some(None));
        let r = rc(&start);
        assert_eq!(past_end(&hits_of(&index, &r), s, 8_000, r.len() as i64, &comp_of), Some(None));
        // a read inside a: does not go past either end
        let inside = &a[2_000..6_000];
        assert_eq!(past_end(&hits_of(&index, inside), end, 8_000, inside.len() as i64, &comp_of), None);
        // a circle: a's end into a's start
        let circle: Vec<u8> = a[5_000..].iter().chain(&a[..3_000]).copied().collect();
        assert_eq!(past_end(&hits_of(&index, &circle), end, 8_000, circle.len() as i64, &comp_of), Some(Some(0)));
    }
}
