//! High-depth allelic bubbles and optional read-backed phases, before graph cleaning.
use std::path::PathBuf;

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet};
use serde_json::{json, Value};

use super::{flip, unitig_prefix, OEnd, Unitig};
use crate::{kmer::CanonicalKmers, recruit::read_batches};

const MIN_DEPTH: f64 = 32.0;
// At k=127 a PE150 read contributes to only 24 start positions. Require
// molecule-scale depth rather than applying the sparse long-read cutoff.
const MIN_DENSE_DEPTH: f64 = 16.0;
const MAX_BRIDGE_BP: usize = 100_000;
const SITE_FLANK_BP: usize = 96;

#[derive(Clone, Copy, Default)]
pub(crate) enum PhaseInput<'a> {
    #[default]
    Off,
    HiFi(&'a [PathBuf]),
    R10(&'a [PathBuf]),
}

impl PhaseInput<'_> {
    pub(crate) fn enabled(self) -> bool {
        !matches!(self, Self::Off)
    }
}

pub(super) struct View<'a> {
    pub unitigs: &'a [Unitig],
    pub kmers: &'a [&'a [u8]],
    pub k: usize,
    pub lengths: &'a [usize],
    pub depths: &'a [f64],
    pub genome_depth: f64,
    pub edges: &'a FxHashMap<OEnd, Vec<OEnd>>,
    pub overlaps: &'a FxHashMap<(OEnd, OEnd), usize>,
}

impl View<'_> {
    fn next(&self, n: OEnd) -> &[OEnd] {
        self.edges.get(&n).map_or(&[], Vec::as_slice)
    }

    fn seq(&self, n: OEnd, want: usize) -> Vec<u8> {
        unitig_prefix(&self.unitigs[n.0], self.kmers, self.k, n.1, want)
    }

    fn context(&self, from: OEnd, arm: OEnd, to: OEnd) -> Option<Vec<u8>> {
        let enter = *self.overlaps.get(&(from, arm))?;
        let leave = *self.overlaps.get(&(arm, to))?;
        let mut left = crate::evidence::revcomp(&self.seq(flip(from), enter + SITE_FLANK_BP));
        let middle = self.seq(arm, usize::MAX);
        let right = self.seq(to, leave + SITE_FLANK_BP);
        if !left.ends_with(middle.get(..enter)?) || !middle.ends_with(right.get(..leave)?) {
            return None;
        }
        left.extend_from_slice(&middle[enter..]);
        left.extend_from_slice(&right[leave..]);
        Some(left)
    }

    fn spell(&self, walk: &[OEnd], circular: bool) -> Option<Vec<u8>> {
        let mut seq = self.seq(*walk.first()?, usize::MAX);
        for pair in walk.windows(2) {
            let overlap = *self.overlaps.get(&(pair[0], pair[1]))?;
            let next = self.seq(pair[1], usize::MAX);
            if !seq.ends_with(next.get(..overlap)?) {
                return None;
            }
            seq.extend_from_slice(&next[overlap..]);
        }
        if circular {
            let overlap = *self.overlaps.get(&(*walk.last()?, walk[0]))?;
            if !seq.ends_with(seq.get(..overlap)?) {
                return None;
            }
            seq.truncate(seq.len().checked_sub(overlap)?);
        }
        Some(seq)
    }
}

pub(super) struct Assessment {
    pub report: Value,
    /// Unitig -> keep in the ordinary assembly graph.
    pub branches: FxHashMap<usize, bool>,
}

struct Site {
    from: OEnd,
    arms: [OEnd; 2],
    to: OEnd,
    contexts: [Vec<u8>; 2],
    offset: usize,
    shared_suffix: usize,
    variant_span: usize,
    minor_fraction: f64,
    observation: Value,
}

fn label((index, forward): OEnd) -> String {
    format!("preclean.u{index}{}", if forward { '+' } else { '-' })
}

fn variant_bounds(a: &[u8], b: &[u8]) -> Option<(usize, usize)> {
    let prefix = a.iter().zip(b).take_while(|(x, y)| x == y).count();
    let suffix = a[prefix..].iter().rev().zip(b[prefix..].iter().rev())
        .take_while(|(x, y)| x == y).count();
    if prefix < 24 || suffix < 24 {
        return None;
    }
    let (x, y) = (&a[prefix..a.len() - suffix], &b[prefix..b.len() - suffix]);
    let small_edit = if x.len() == y.len() {
        x.len() <= 256 && x.iter().zip(y).filter(|(l, r)| l != r).count() <= 8
    } else {
        x.len().max(y.len()) <= 32 && (x.is_empty() || y.is_empty())
    };
    // Length-only homopolymer calls are ambiguous, especially in ONT.
    (small_edit && x != y && crate::hpc::compress(a).ok()?.0 != crate::hpc::compress(b).ok()?.0)
        .then_some((prefix, suffix))
}

fn sites(g: &View<'_>, local_depth_floor: f64) -> Vec<Site> {
    let mut sites = Vec::new();
    for (&from, next) in g.edges {
        let &[a, b] = next.as_slice() else { continue };
        let [a, b] = if a < b { [a, b] } else { [b, a] };
        let &[to] = g.next(a) else { continue };
        if g.next(b) != [to]
            || g.next(flip(a)) != [flip(from)]
            || g.next(flip(b)) != [flip(from)]
            || !matches!(g.next(flip(to)), [_, _])
            || (from, to) > (flip(to), flip(from))
            || a.0 == b.0 || [from.0, to.0].contains(&a.0) || [from.0, to.0].contains(&b.0)
            || from == flip(to)
            || g.lengths[a.0].max(g.lengths[b.0]) > 4 * g.k
        {
            continue;
        }
        let dp = [g.depths[a.0], g.depths[b.0]];
        let total = dp[0] + dp[1];
        let minor = dp[0].min(dp[1]);
        let local = (g.depths[from.0] + g.depths[to.0]) / 2.0;
        let fraction = minor / total;
        if total < local_depth_floor || minor < 5.0 || fraction < 0.13
            || !(0.68..=1.40).contains(&(total / local))
            || !(0.60..=2.25).contains(&(local / g.genome_depth))
            || !(0.65..=1.55).contains(&(g.depths[from.0] / g.depths[to.0]))
        {
            continue;
        }
        let (Some(aa), Some(bb)) = (g.context(from, a, to), g.context(from, b, to)) else {
            continue;
        };
        let Some((prefix, suffix)) = variant_bounds(&aa, &bb) else { continue };
        let alleles = [aa.as_slice(), bb.as_slice()].map(|s| {
            String::from_utf8_lossy(&s[prefix..s.len() - suffix]).into_owned()
        });
        let span = alleles[0].len().max(alleles[1].len());
        sites.push(Site {
            from, arms: [a, b], to, contexts: [aa, bb], offset: prefix, shared_suffix: suffix,
            variant_span: span, minor_fraction: fraction,
            observation: json!({
                "entrance": label(from), "exit": label(to), "alleles": alleles,
                "allele_unitigs": [label(a), label(b)], "allele_depths": dp,
                "minor_fraction": fraction, "variant_span_bp": span
            }),
        });
    }
    sites.sort_unstable_by_key(|s| (s.from, s.to));
    sites
}

// A site and the orientation in which the graph walk visits it.
type Directed = (usize, bool);
fn reverse((site, forward): Directed) -> Directed { (site, !forward) }

struct Bridge {
    a: Directed,
    b: Directed,
    through: Vec<OEnd>,
    bp: usize,
    gametes: [[u32; 2]; 2],
    witnesses: [[Vec<String>; 2]; 2],
}

fn bridges(g: &View<'_>, sites: &[Site]) -> Vec<Bridge> {
    let mut starts = FxHashMap::default();
    for (index, site) in sites.iter().enumerate() {
        starts.insert(site.from, (index, true));
        starts.insert(flip(site.to), (index, false));
    }
    let mut bridges = Vec::new();
    for (id, site) in sites.iter().enumerate() {
        for (forward, start) in [(true, site.to), (false, flip(site.from))] {
            let a = (id, forward);
            let mut walk = vec![start];
            let (mut current, mut bp) = (start, g.lengths[start.0]);
            let mut seen = FxHashSet::default();
            while bp <= MAX_BRIDGE_BP && seen.insert(current.0) {
                if let Some(&b) = starts.get(&current) {
                    if a.0 != b.0 && (a, b) < (reverse(b), reverse(a)) {
                        bridges.push(Bridge { a, b, through: walk, bp, gametes: [[0; 2]; 2], witnesses: Default::default() });
                    }
                    break;
                }
                let &[next] = g.next(current) else { break };
                if g.next(flip(next)) != [flip(current)] {
                    break;
                }
                bp += g.lengths[next.0] - g.overlaps[&(current, next)];
                walk.push(next);
                current = next;
            }
        }
    }
    bridges
}

// (site, allele, canonical orientation, signed offset from allele position)
type Marker = (usize, usize, bool, i64);

fn markers(sites: &[Site], hpc: bool, k: usize) -> Result<FxHashMap<u64, Marker>> {
    let mut index = FxHashMap::default();
    let mut ambiguous = FxHashSet::default();
    for (id, site) in sites.iter().enumerate() {
        let (seqs, offsets) = if hpc {
            let (a, aa) = crate::hpc::compress(&site.contexts[0])?;
            let (b, bb) = crate::hpc::compress(&site.contexts[1])?;
            ([a, b], [run_at_offset(&aa, site.offset), run_at_offset(&bb, site.offset)])
        } else {
            (site.contexts.clone(), [site.offset; 2])
        };
        let mut counts = FxHashMap::<u64, usize>::default();
        for seq in &seqs {
            for (_, word) in CanonicalKmers::new(seq, k) {
                *counts.entry(word).or_default() += 1;
            }
        }
        for allele in 0..2 {
            let mut words = CanonicalKmers::new(&seqs[allele], k);
            while let Some((pos, word, strand)) = words.next_oriented() {
                if counts[&word] == 1 && index.insert(word, (id, allele, strand, pos as i64 - offsets[allele] as i64)).is_some() {
                    ambiguous.insert(word);
                }
            }
        }
    }
    index.retain(|word, _| !ambiguous.contains(word));
    Ok(index)
}

fn run_at_offset(lengths: &[u32], offset: usize) -> usize {
    let mut end = 0;
    for (i, &length) in lengths.iter().enumerate() {
        end += length as usize;
        if end > offset {
            return i;
        }
    }
    lengths.len()
}

// (allele, orientation within this read, estimated site position)
fn call_read(seq: &[u8], index: &FxHashMap<u64, Marker>, k: usize) -> FxHashMap<usize, (usize, bool, i64)> {
    // Allele markers must agree on orientation and their implied variant position.
    let mut hits = FxHashMap::<(usize, usize, bool), (i64, i64, u64, bool)>::default();
    let mut kmers = CanonicalKmers::new(seq, k);
    while let Some((pos, word, strand)) = kmers.next_oriented() {
        let Some(&(id, allele, expected, offset)) = index.get(&word) else { continue };
        let forward = strand == expected;
        let p = if forward { pos as i64 - offset } else { (pos + k - 1) as i64 + offset };
        let entry = hits.entry((id, allele, forward)).or_insert((p, p, word, false));
        entry.0 = entry.0.min(p);
        entry.1 = entry.1.max(p);
        entry.3 |= entry.2 != word;
    }
    let mut calls = FxHashMap::default();
    let mut ambiguous = FxHashSet::default();
    for ((id, allele, forward), (lo, hi, _, has_two_words)) in hits {
        if has_two_words && hi - lo <= 4 && calls.insert(id, (allele, forward, lo)).is_some() {
            ambiguous.insert(id);
        }
    }
    calls.retain(|id, _| !ambiguous.contains(id));
    calls
}

fn tally(sites: &[Site], bridges: &mut [Bridge], input: PhaseInput<'_>) -> Result<()> {
    let (paths, hpc, k) = match input {
        PhaseInput::HiFi(paths) => (paths, false, 31),
        PhaseInput::R10(paths) => (paths, true, 19),
        PhaseInput::Off => return Ok(()),
    };
    let index = markers(sites, hpc, k)?;
    let mut edges = vec![Vec::new(); sites.len()];
    for (i, e) in bridges.iter().enumerate() {
        edges[e.a.0].push(i);
    }
    let mut seen = FxHashSet::default();
    let (rx, worker) = read_batches(paths);
    for batch in rx {
        for read in batch {
            let calls = if hpc {
                call_read(&crate::hpc::compress(&read.seq)?.0, &index, k)
            } else {
                call_read(&read.seq, &index, k)
            };
            if calls.len() < 2 || !seen.insert(read.id.clone()) {
                continue;
            }
            for (&site, &(a, af, ap)) in &calls {
                for &i in &edges[site] {
                    let e = &mut bridges[i];
                    let Some(&(b, bf, bp)) = calls.get(&e.b.0) else { continue };
                    let forward = af == e.a.1;
                    let dist = ap.abs_diff(bp) as f64;
                    let plausible = if hpc {
                        dist <= e.bp as f64 + 512.0 && dist >= e.bp as f64 * 0.35 - 512.0
                    } else {
                        (dist - e.bp as f64).abs() <= 400.0 + e.bp as f64 * 0.12
                    };
                    if (bf == e.b.1) != forward || (bp > ap) != forward || bp == ap || !plausible {
                        continue;
                    }
                    e.gametes[a][b] += 1;
                    if e.witnesses[a][b].len() < 6 {
                        e.witnesses[a][b].push(String::from_utf8_lossy(&read.id).into_owned());
                    }
                }
            }
        }
    }
    worker.join().map_err(|_| anyhow::anyhow!("pooled read reader panicked"))??;
    Ok(())
}

/// Number of unlinked bases outside the anchor at one end of an open phase.
fn unlinked_end_bp(
    g: &View<'_>, site: &Site, allele: usize, forward_inward: bool, path: &[u8], at_start: bool,
) -> Option<usize> {
    let (outer, arm, shared) = if forward_inward {
        (site.from, site.arms[allele], site.offset)
    } else {
        (flip(site.to), flip(site.arms[allele]), site.shared_suffix)
    };
    let context = &site.contexts[allele];
    let overlap = *g.overlaps.get(&(outer, arm))?;
    // unitig_prefix keeps the complete last k-mer, so a sparse syncmer
    // step can spell more bases than requested. Use the same captured flank.
    let captured = g.seq(flip(outer), overlap.checked_add(SITE_FLANK_BP)?).len();
    let omitted = g.lengths[outer.0].checked_sub(captured)?;
    let inner = omitted.checked_add(context.len())?;
    let observed = if at_start {
        path.get(omitted..inner)?
    } else {
        path.get(path.len().checked_sub(inner)?..path.len().checked_sub(omitted)?)?
    };
    // Compare the exact endpoint context in the direction of the spelled path.
    // This also verifies the endpoint when its chosen allele is a deletion.
    let matches = if forward_inward == at_start {
        observed == context.as_slice()
    } else {
        observed == crate::evidence::revcomp(context).as_slice()
    };
    if !matches {
        return None;
    }
    omitted.checked_add(shared)
}

fn materialize(
    g: &View<'_>, sites: &[Site], bridges: &[Bridge], order: &[Directed], path: &[(usize, bool)], alleles: &[usize], circular: bool,
) -> Option<String> {
    let first = &sites[order[0].0];
    let mut walk = vec![if order[0].1 { first.from } else { flip(first.to) }];
    for (i, (&(id, forward), &allele)) in order.iter().zip(alleles).enumerate() {
        let site = &sites[id];
        let arm = site.arms[allele];
        walk.push(if forward { arm } else { flip(arm) });
        if let Some(&(link, sense)) = path.get(i) {
            let through = &bridges[link].through;
            // In a complete cycle the last bridge returns to the first entrance.
            let take = through.len() - usize::from(circular && i + 1 == path.len());
            if sense { walk.extend(&through[..take]); }
            else { walk.extend(through.iter().rev().take(take).copied().map(flip)); }
        } else {
            walk.push(if forward { site.to } else { flip(site.from) });
        }
    }
    let seq = g.spell(&walk, circular)?;
    let phase_sequence = if circular {
        seq.as_slice()
    } else {
        let &(last, last_forward) = order.last()?;
        let start = unlinked_end_bp(g, first, alleles[0], order[0].1, &seq, true)?;
        let end_flank = unlinked_end_bp(g, &sites[last], *alleles.last()?, !last_forward, &seq, false)?;
        let end = seq.len().checked_sub(end_flank)?;
        seq.get(start..end).filter(|s| !s.is_empty())?
    };
    Some(String::from_utf8_lossy(phase_sequence).into_owned())
}

fn phase(g: &View<'_>, sites: &[Site], bridges: &[Bridge]) -> (Vec<Value>, FxHashMap<usize, bool>, FxHashSet<usize>) {
    let mut next = FxHashMap::default();
    let mut rules = FxHashMap::default();
    for (i, e) in bridges.iter().enumerate() {
        let Some((_, coupling)) = crate::r10_correct::four_gamete_link(e.gametes) else { continue };
        if e.gametes[0][usize::from(!coupling)].min(e.gametes[1][usize::from(coupling)]) < 3 {
            continue;
        }
        next.insert(e.a, (i, true));
        next.insert(reverse(e.b), (i, false));
        rules.insert(i, coupling);
    }
    let mut starts: Vec<_> = next.keys().copied().collect();
    starts.sort_unstable_by_key(|&d| (next.contains_key(&reverse(d)), d));
    let mut visited = FxHashSet::default();
    let mut phased = FxHashSet::default();
    let mut blocks = Vec::new();
    let mut choices = FxHashMap::default();
    for start in starts {
        if visited.contains(&start.0) {
            continue;
        }
        let mut order = vec![start];
        let mut path = Vec::new();
        let mut alleles = vec![0];
        let mut scores = [0u64; 2];
        let mut local = FxHashSet::default();
        local.insert(start.0);
        let (mut closed, mut conflict) = (false, false);
        while let Some(&(id, sense)) = next.get(order.last().expect("first site")) {
            let e = &bridges[id];
            let dest = if sense { e.b } else { reverse(e.a) };
            let a = *alleles.last().expect("first allele");
            let b = a ^ usize::from(!rules[&id]);
            if local.contains(&dest.0) {
                conflict = dest != start || b != 0;
                closed = !conflict;
            } else if visited.contains(&dest.0) {
                break;
            }
            if conflict {
                break;
            }
            let (row, col) = if sense { (a, b) } else { (b, a) };
            scores[0] += u64::from(e.gametes[row][col]);
            scores[1] += u64::from(e.gametes[1 - row][1 - col]);
            path.push((id, sense));
            if closed {
                break;
            }
            local.insert(dest.0);
            order.push(dest);
            alleles.push(b);
        }
        visited.extend(local.iter().copied());
        if conflict || order.len() < 2 {
            continue;
        }
        if scores[1] > scores[0] {
            alleles.iter_mut().for_each(|a| *a = 1 - *a);
        }
        let secondary: Vec<_> = alleles.iter().map(|a| 1 - a).collect();
        let (Some(a), Some(b)) = (
            materialize(g, sites, bridges, &order, &path, &alleles, closed),
            materialize(g, sites, bridges, &order, &path, &secondary, closed),
        ) else { continue };
        for (&(site, _), &allele) in order.iter().zip(&alleles) {
            choices.insert(sites[site].arms[allele].0, true);
            choices.insert(sites[site].arms[1 - allele].0, false);
        }
        phased.extend(local);
        let evidence: Vec<_> = path.iter().enumerate().map(|(i, &(id, forward))| {
            let e = &bridges[id];
            let j = (i + 1) % order.len();
            let (row, col) = if forward { (alleles[i], alleles[j]) } else { (alleles[j], alleles[i]) };
            let [[a, b], [c, d]] = e.gametes;
            json!({
                "from": order[i].0 + 1, "to": order[j].0 + 1, "connector_bp": e.bp,
                "gametes": if forward { [[a,b],[c,d]] } else { [[a,c],[b,d]] },
                "coupled": rules[&id], "read_witnesses": [e.witnesses[row][col].clone(), e.witnesses[1-row][1-col].clone()]
            })
        }).collect();
        blocks.push(json!({
            "bubbles": order.iter().map(|d| d.0 + 1).collect::<Vec<_>>(), "closed_graph": closed, "links": evidence,
            "sequence_boundary": if closed { "linked_cycle" } else { "first_to_last_linked_variant" },
            "primary": {"alleles": alleles, "sequence": a}, "secondary": {"alleles": secondary, "sequence": b}
        }));
    }
    (blocks, choices, phased)
}

pub(super) fn inspect(g: &View<'_>, dense: bool, input: PhaseInput<'_>) -> Result<Option<Assessment>> {
    let local_depth_floor = if dense { MIN_DENSE_DEPTH } else { MIN_DEPTH };
    if g.genome_depth < local_depth_floor * 0.60 { return Ok(None); }
    let sites = sites(g, local_depth_floor);
    if sites.is_empty() { return Ok(None); }
    let bp = g.lengths.iter().sum::<usize>();
    let range = sites.iter().fold([0.5_f64, 0.0_f64], |[lo, hi], s| [lo.min(s.minor_fraction), hi.max(s.minor_fraction)]);
    let mut report = json!({
        "interpretation": "Depth-balanced alternative alleles suggest a pool or heteroplasmy. A consensus path does not identify an individual.",
        "read_policy": if dense { "Short-read allele depths only. Insert length limits linkage; no long-range phasing." }
                       else if input.enabled() { "Independent original reads phase each block; no linkage inferred between blocks." }
                       else { "Pre-clean graph diagnosis. Enable resolve-pooled-haplotypes to test long-read linkage." },
        "allele_bubble_count": sites.len(), "preclean_unitig_bp": bp, "bubbles_per_100kb": 100_000.0 * sites.len() as f64 / bp as f64,
        "min_local_kmer_depth": local_depth_floor,
        "total_variant_span_bp": sites.iter().map(|s| s.variant_span).sum::<usize>(), "minor_fraction_range": range,
        "bubbles": sites.iter().map(|s| &s.observation).collect::<Vec<_>>(),
    });
    let mut choices = FxHashMap::default();
    if input.enabled() && !dense {
        let mut bridges = bridges(g, &sites);
        if !bridges.is_empty() {
            tally(&sites, &mut bridges, input)?;
        }
        let (blocks, branches, phased) = phase(g, &sites, &bridges);
        if !blocks.is_empty() {
            report["phase_blocks"] = json!(blocks);
        }
        let unresolved: Vec<_> = (0..sites.len()).filter(|i| !phased.contains(i)).map(|i| i + 1).collect();
        if !unresolved.is_empty() {
            report["unlinked_bubbles"] = json!(unresolved);
        }
        choices = branches;
    }
    Ok(Some(Assessment { report, branches: choices }))
}

#[cfg(test)]
mod tests {
    use super::*;

    const FIRST_ANCHOR: usize = 196;
    const LAST_ANCHOR: usize = 308;

    fn fixture(f: impl FnOnce(&View<'_>, &[u8], &[u8])) {
        let mut state = 11_u64;
        let a: Vec<_> = (0..505).map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize]
        }).collect();
        let mut b = a.clone();
        // B's true bases at 33 and 472 differ too, but those terminal areas
        // collapsed into common A unitigs in the graph and cannot be phased.
        for i in [33, FIRST_ANCHOR, LAST_ANCHOR, 472] {
            b[i] = b"ACGT".iter().copied().find(|&base| !a[i-1..=i+1].contains(&base)).unwrap();
        }
        let kmers: Vec<&[u8]> = vec![
            &a[0..61], &a[166..227], &b[166..227], &a[222..283],
            &b[278..339], &a[278..339], &a[334..395],
            &a[55..116], &a[110..171], &a[389..450], &a[444..505],
        ];
        let unitigs: Vec<_> = (0..7).map(|i| {
            let mut nodes = vec![((i, true), 0)];
            if i == 0 {
                nodes.extend([((7, true), 55), ((8, true), 55)]);
            } else if i == 6 {
                nodes.extend([((9, true), 55), ((10, true), 55)]);
            }
            Unitig { nodes, circular: false, close: 0 }
        }).collect();
        let mut edges = FxHashMap::<OEnd, Vec<OEnd>>::default();
        let mut overlaps = FxHashMap::default();
        for (l,r) in [(0,1),(0,2),(1,3),(2,3),(3,4),(3,5),(4,6),(5,6)] {
            for (u, v) in [((l,true),(r,true)), ((r,false),(l,false))] {
                edges.entry(u).or_default().push(v);
                overlaps.insert((u,v), 5);
            }
        }
        let view = View {
            unitigs: &unitigs, kmers: &kmers, k: 61,
            lengths: &[171, 61, 61, 61, 61, 61, 171],
            depths: &[100.0, 85.0, 15.0, 100.0, 85.0, 15.0, 100.0],
            genome_depth: 100.0, edges: &edges, overlaps: &overlaps,
        };
        f(&view, &a, &b);
    }

    #[test]
    fn short_reads_report_balanced_bubbles_without_choosing_branches() {
        fixture(|view, _, _| {
            let a = inspect(view, true, PhaseInput::Off).unwrap().unwrap();
            assert_eq!(a.report["allele_bubble_count"], 2);
            assert_eq!(a.report["minor_fraction_range"], json!([0.15, 0.15]));
            assert!(!a.report.as_object().unwrap().contains_key("phase_blocks"));
            assert!(a.branches.is_empty());
        });
    }

    #[test]
    fn dense_graph_detects_bubbles_at_short_read_kmer_occupancy() {
        fixture(|view, _, _| {
            let view = View {
                depths: &[20.0, 10.0, 10.0, 20.0, 10.0, 10.0, 20.0],
                genome_depth: 20.0,
                ..*view
            };
            assert!(inspect(&view, false, PhaseInput::Off).unwrap().is_none());
            assert_eq!(inspect(&view, true, PhaseInput::Off).unwrap().unwrap().report["allele_bubble_count"], 2);
        });
    }

    #[test]
    fn orthogonal_read_pairing_overrides_local_depth_and_keeps_blocks_separate() {
        fixture(|view, a, b| {
            let sites = sites(view, MIN_DEPTH);
            let mut bridges = bridges(view, &sites);
            assert_eq!(bridges.len(), 1);
            assert!(phase(view, &sites, &bridges).0.is_empty());
            let index = markers(&sites, false, 31).unwrap();
            assert_eq!(call_read(a, &index, 31)[&0].0, 0);
            assert_eq!(call_read(a, &index, 31)[&1].0, 1);
            assert_eq!(call_read(&crate::evidence::revcomp(b), &index, 31)[&0].0, 1);
            bridges[0].gametes = [[0, 12], [5, 0]];
            let (blocks, choices, phased) = phase(view, &sites, &bridges);
            assert_eq!(phased.len(), 2);
            assert_eq!(blocks[0]["closed_graph"], false);
            assert_eq!(blocks[0]["primary"]["sequence"], String::from_utf8_lossy(&a[FIRST_ANCHOR..=LAST_ANCHOR]).as_ref());
            assert_eq!(blocks[0]["secondary"]["sequence"], String::from_utf8_lossy(&b[FIRST_ANCHOR..=LAST_ANCHOR]).as_ref());
            assert!(choices[&1] && choices[&5] && !choices[&2] && !choices[&4]);
        });
    }

    #[test]
    fn reversed_open_phase_excludes_unlinked_flanks_of_both_parents() {
        fixture(|view, a, b| {
            assert_eq!(view.seq((0, false), 5 + SITE_FLANK_BP).len(), 116);
            assert_eq!(view.seq((6, true), 5 + SITE_FLANK_BP).len(), 116);
            let sites = sites(view, MIN_DEPTH);
            let bridges = bridges(view, &sites);
            let edge = &bridges[0];
            let order = [reverse(edge.b), reverse(edge.a)];
            let reversed = [(0, false)];
            for (expected, alleles) in [(a, [1, 0]), (b, [0, 1])] {
                let seq = materialize(view, &sites, &bridges, &order, &reversed, &alleles, false).unwrap();
                let expected = crate::evidence::revcomp(&expected[FIRST_ANCHOR..=LAST_ANCHOR]);
                assert_eq!(seq.as_bytes(), expected.as_slice());
            }
        });
    }

    #[test]
    fn run_length_noise_is_not_a_bubble_signal() {
        let a = [vec![b'C'; 40], vec![b'A'; 3], vec![b'T'; 40]].concat();
        let b = [vec![b'C'; 40], vec![b'A'; 4], vec![b'T'; 40]].concat();
        assert!(variant_bounds(&a, &b).is_none());
        assert_eq!(run_at_offset(&[1, 3, 2], 4), 2);
    }
}
