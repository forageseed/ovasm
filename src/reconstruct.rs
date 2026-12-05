//! Reference-graph assisted short-read reconstruction. Reference bases and edges enter
//! the target graph only where complete target reads match them exactly. This is local
//! sequence/adjacency evidence, not long-range phasing or a certificate of origin.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde_json::{json, Value};

use crate::bait::BaitSet;
use crate::evidence::{flip, parse_gfa, revcomp, Graph, Oriented};
use crate::kmer::CanonicalKmers;
use crate::{close, frontier, pan, pipeline, recruit};

const K: usize = 21; // The existing Illumina recruitment preset.
type Edge = (Oriented, Oriented);

fn edge(a: Oriented, b: Oriented) -> Edge {
    (a, b).min((flip(b), flip(a)))
}

struct Walk {
    name: String,
    steps: Vec<Oriented>,
    starts: Vec<usize>,
    sequence: Vec<u8>,
    circular: bool,
    trusted_prior: bool,
    /// Junction evidence (`pan_posterior`): offsets where the walk's own graph branches, so
    /// that its reads did not decide what follows what across them. Empty for a walk its reads
    /// decided throughout; `uj:Z:` (written by `pan merge` from the sample's graph) for a walk
    /// tagged unresolved; None for a walk that is no evidence of junctions at all (reference
    /// fill, external intervals, an unresolved walk of a graph merged before `uj` existed).
    cuts: Option<Vec<usize>>,
}

/// A path tag that leaves a walk usable as junction evidence inside its decided stretches.
fn junction_evidence_tag(t: &str) -> bool {
    t == "st:Z:unresolved_configuration"
        || t == "up:Z:unresolved"
        || !(t.starts_with("rf:") || t.starts_with("up:") || t.starts_with("st:"))
}

/// The offsets of a `uj:Z:` tag: `-` for none, else a comma-separated list.
fn parse_cuts(value: &str) -> Result<Vec<usize>> {
    if value == "-" {
        return Ok(Vec::new());
    }
    value
        .split(',')
        .map(|x| x.parse::<usize>().with_context(|| format!("invalid uj:Z: offset {x:?}")))
        .collect()
}

struct Reference {
    graph: Graph,
    walks: Vec<Walk>,
    sources: BTreeSet<String>,
    input: PathBuf,
}

impl Reference {
    fn read(input: &Path) -> Result<Self> {
        let graph = parse_gfa(input)?;
        if graph.overlaps.iter().any(|&n| n != 0) {
            bail!("reference must be a blunt OV-GFA/pangenome graph (0M links)");
        }
        let names: BTreeMap<_, _> = graph
            .names
            .iter()
            .enumerate()
            .map(|(i, n)| (n.as_str(), i))
            .collect();
        if names.len() != graph.names.len() {
            bail!("duplicate reference segment names");
        }
        let edges: BTreeSet<_> = graph.links.iter().map(|&(a, b)| edge(a, b)).collect();
        let mut walks = Vec::new();
        let mut sources = BTreeSet::new();
        let mut path_names = BTreeSet::new();
        let reference_text = fs::read_to_string(input)?;
        let inferred_segments: BTreeSet<&str> = reference_text.lines().filter_map(|line| {
            let f: Vec<_> = line.split('\t').collect();
            (f.first() == Some(&"S") && f.len() >= 3 && f[3..].iter().any(|t| t.starts_with("rf:") || t.starts_with("up:") || *t == "st:Z:unresolved_configuration")).then(|| f[1])
        }).collect();
        for line in reference_text.lines() {
            let f: Vec<_> = line.split('\t').collect();
            if f[0] != "P" {
                continue;
            }
            if f.len() < 4 || !path_names.insert(f[1].to_string()) {
                bail!("invalid or duplicate reference path");
            }
            let mut steps = Vec::new();
            let mut starts = Vec::new();
            let mut sequence = Vec::new();
            for token in f[2].split(',') {
                let (name, sign) =
                    token.split_at(token.len().checked_sub(1).context("empty path step")?);
                if sign != "+" && sign != "-" {
                    bail!("invalid path orientation");
                }
                let id = *names
                    .get(name)
                    .with_context(|| format!("path references unknown node {name}"))?;
                let step = (id, sign == "+");
                if let Some(&previous) = steps.last() {
                    if !edges.contains(&edge(previous, step)) {
                        bail!("reference path {} crosses an absent edge", f[1]);
                    }
                }
                starts.push(sequence.len());
                sequence.extend(graph.oriented_seq(step));
                steps.push(step);
            }
            let circular = f[4..].contains(&"TP:Z:circular");
            if sequence.is_empty() {
                bail!("empty reference path");
            }
            if circular && !edges.contains(&edge(*steps.last().unwrap(), steps[0])) {
                bail!("circular reference path {} lacks its closing edge", f[1]);
            }
            sources.insert(f[1].split('#').next().unwrap().to_string());
            let trusted_prior = !f[4..].iter().any(|t| t.starts_with("rf:") || t.starts_with("up:") || *t == "st:Z:unresolved_configuration" || *t == "st:Z:reference_fill" || *t == "st:Z:external_walk_interval" || *t == "st:Z:reference_backbone_only")
                && steps.iter().all(|(id, _)| !inferred_segments.contains(graph.names[*id].as_str()));
            let cuts = if trusted_prior {
                Some(Vec::new())
            } else if f[4..].iter().all(|t| junction_evidence_tag(t))
                && steps.iter().all(|(id, _)| !inferred_segments.contains(graph.names[*id].as_str()))
            {
                f[4..].iter().find_map(|t| t.strip_prefix("uj:Z:")).map(parse_cuts).transpose()?
            } else {
                None
            };
            walks.push(Walk {
                name: f[1].into(),
                steps,
                starts,
                sequence,
                circular,
                trusted_prior,
                cuts,
            });
        }
        if walks.is_empty() {
            bail!("reference graph needs P walks, including all source configurations");
        }
        Ok(Self {
            graph,
            walks,
            sources,
            input: input.into(),
        })
    }

    /// The baited sequences: every P walk (a circular one with its boundary words of length
    /// `k`) and every node, with their FASTA names.
    fn bait_sequences(&self, k: usize) -> Vec<(String, Vec<u8>)> {
        let mut out = Vec::new();
        for (i, w) in self.walks.iter().enumerate() {
            let mut seq = w.sequence.clone();
            if w.circular {
                seq.extend(w.sequence.iter().cycle().take(k - 1));
            }
            out.push((format!("{i} source_path={}", w.name), seq));
        }
        // Also retain graph sequence not represented by the finite source paths.
        for (i, seq) in self.graph.seqs.iter().enumerate() {
            out.push((format!("node_{}", self.graph.names[i]), seq.clone()));
        }
        out
    }

    fn stored_bases(&self) -> u64 {
        self.graph.seqs.iter().map(|s| s.len() as u64).sum()
    }

    /// The other individuals' walks that are evidence of junctions (`Walk::cuts`), for
    /// `pan_posterior`: never the sample's own.
    fn panel(&self, sample: &str) -> Vec<crate::pan_posterior::PanelWalk> {
        self.walks
            .iter()
            .filter(|w| w.name.split('#').next() != Some(sample))
            .filter_map(|w| {
                Some(crate::pan_posterior::PanelWalk {
                    run: w.name.split('#').next().unwrap_or("").to_string(),
                    sequence: w.sequence.clone(),
                    circular: w.circular,
                    cuts: w.cuts.clone()?,
                })
            })
            .collect()
    }

    fn add_bait(&self, bait: &mut BaitSet, name: &str, out: &Path) -> Result<Value> {
        let t = bait.target(name)?;
        let mut fasta = String::new();
        for (name, seq) in self.bait_sequences(K) {
            bait.add_sequence(t, &seq);
            writeln!(fasta, ">{name}\n{}", std::str::from_utf8(&seq)?)?;
        }
        fs::write(out, fasta)?;
        let basis = self.stored_bases();
        if basis == 0 {
            bail!("empty reference graph");
        }
        // Resource normalization uses each stored graph base once, not the inflated
        // sum of eight genomes / alternative configurations. It is not genome size.
        bait.targets[t].seed_length = basis;
        bait.targets[t]
            .seed_files
            .push(self.input.display().to_string());
        Ok(
            json!({"gfa": self.input, "source_paths": self.walks.len(), "source_run_names": self.sources,
            "bait_fasta": out, "sampling_basis": "stored_graph_bases_once", "sampling_basis_bases": basis,
            "sampling_basis_is_physical_genome_size": false}),
        )
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
struct Footprint {
    intervals: Vec<(usize, usize, usize)>, // node and half-open forward coordinates
    edges: BTreeSet<Edge>,
}

fn union(mut ranges: Vec<(usize, usize, usize)>) -> Vec<(usize, usize, usize)> {
    ranges.sort_unstable();
    let mut merged: Vec<(usize, usize, usize)> = Vec::new();
    for (s, a, b) in ranges {
        if let Some(last) = merged.last_mut() {
            if last.0 == s && a <= last.2 {
                last.2 = last.2.max(b);
                continue;
            }
        }
        merged.push((s, a, b));
    }
    merged
}

fn intersect(a: &Footprint, b: &Footprint) -> Footprint {
    let mut ranges = Vec::new();
    let (mut i, mut j) = (0, 0);
    while i < a.intervals.len() && j < b.intervals.len() {
        let x = a.intervals[i];
        let y = b.intervals[j];
        if x.0 == y.0 && x.1.max(y.1) < x.2.min(y.2) {
            ranges.push((x.0, x.1.max(y.1), x.2.min(y.2)));
        }
        if (x.0, x.2) <= (y.0, y.2) {
            i += 1;
        } else {
            j += 1;
        }
    }
    Footprint {
        intervals: union(ranges),
        edges: a.edges.intersection(&b.edges).copied().collect(),
    }
}

impl Walk {
    fn matches(&self, start: usize, seq: &[u8]) -> bool {
        if !self.circular && start + seq.len() > self.sequence.len() {
            return false;
        }
        seq.iter()
            .enumerate()
            .all(|(i, &b)| self.sequence[(start + i) % self.sequence.len()] == b)
    }

    fn footprint(&self, mut start: usize, mut length: usize, graph: &Graph) -> Footprint {
        let mut fp = Footprint::default();
        while length > 0 {
            let i = self.starts.partition_point(|&p| p <= start) - 1;
            let step = self.steps[i];
            let offset = start - self.starts[i];
            let n = length.min(graph.seqs[step.0].len() - offset);
            let (a, b) = if step.1 {
                (offset, offset + n)
            } else {
                let end = graph.seqs[step.0].len() - offset;
                (end - n, end)
            };
            fp.intervals.push((step.0, a, b));
            length -= n;
            start += n;
            if length > 0 {
                let next = (i + 1) % self.steps.len();
                fp.edges.insert(edge(step, self.steps[next]));
                start %= self.sequence.len();
            }
        }
        fp.intervals = union(fp.intervals);
        fp
    }
}

struct Mapper<'a> {
    reference: &'a Reference,
    index: FxHashMap<u64, Vec<(usize, usize)>>,
}

impl<'a> Mapper<'a> {
    fn new(reference: &'a Reference) -> Self {
        let mut index: FxHashMap<u64, Vec<(usize, usize)>> = FxHashMap::default();
        for (i, w) in reference.walks.iter().enumerate() {
            let mut seq = w.sequence.clone();
            if w.circular {
                seq.extend(w.sequence.iter().cycle().take(K - 1));
            }
            for (p, key) in CanonicalKmers::new(&seq, K) {
                index.entry(key).or_default().push((i, p));
            }
        }
        Self { reference, index }
    }

    fn map(&self, seq: &[u8]) -> BTreeSet<Footprint> {
        let seq = seq.to_ascii_uppercase();
        let mut rarest = None;
        for (p, key) in CanonicalKmers::new(&seq, K) {
            let Some(hits) = self.index.get(&key) else {
                return BTreeSet::new();
            };
            if rarest
                .as_ref()
                .map_or(true, |(_, prev): &(usize, &Vec<(usize, usize)>)| {
                    hits.len() < prev.len()
                })
            {
                rarest = Some((p, hits));
            }
        }
        let Some((p, hits)) = rarest else {
            return BTreeSet::new();
        };
        let rc = revcomp(&seq);
        let mut seen = BTreeSet::new();
        let mut result = BTreeSet::new();
        for &(i, hit) in hits {
            let w = &self.reference.walks[i];
            for (reverse, (q, s)) in [(p, seq.as_slice()), (seq.len() - K - p, rc.as_slice())]
                .into_iter()
                .enumerate()
            {
                let start = if hit >= q {
                    hit - q
                } else if w.circular {
                    (hit + w.sequence.len() - q % w.sequence.len()) % w.sequence.len()
                } else {
                    continue;
                };
                if seen.insert((i, start, reverse)) && w.matches(start, s) {
                    result.insert(w.footprint(start, seq.len(), &self.reference.graph));
                }
            }
        }
        result
    }
}

fn count_ranges(coverage: &mut [Vec<u32>], fp: &Footprint) {
    for &(s, a, b) in &fp.intervals {
        for c in &mut coverage[s][a..b] {
            *c = c.saturating_add(1);
        }
    }
}

fn covered_ranges(coverage: &[u32]) -> Vec<(usize, usize)> {
    let mut result = Vec::new();
    let mut start = None;
    for (i, &c) in coverage.iter().chain(std::iter::once(&0)).enumerate() {
        if c > 0 && start.is_none() {
            start = Some(i);
        }
        if c == 0 {
            if let Some(a) = start.take() {
                result.push((a, i));
            }
        }
    }
    result
}

/// Each read record contributes once to a graph coordinate, even when dozens of
/// source configuration paths spell the same placement. Ambiguous alternatives
/// contribute to possible coverage; only their common intersection is emitted.
fn project(reference: &Reference, reads: &[PathBuf], sample: &str, out: &Path) -> Result<Value> {
    fs::create_dir_all(out)?;
    let mapper = Mapper::new(reference);
    let empty = || {
        reference
            .graph
            .seqs
            .iter()
            .map(|s| vec![0u32; s.len()])
            .collect::<Vec<_>>()
    };
    let mut certain = empty();
    let mut possible = empty();
    let mut edges: BTreeMap<Edge, u64> = BTreeMap::new();
    let (mut records, mut bases, mut matched, mut unique, mut ambiguous) =
        (0u64, 0u64, 0u64, 0u64, 0u64);
    let (batches, reader) = recruit::read_batches(reads);
    for batch in batches {
        let results: Vec<_> = batch
            .par_iter()
            .map(|r| (r.seq.len(), mapper.map(&r.seq)))
            .collect();
        for (len, placements) in results {
            records += 1;
            bases += len as u64;
            if placements.is_empty() {
                continue;
            }
            matched += 1;
            if placements.len() == 1 {
                unique += 1;
            } else {
                ambiguous += 1;
            }
            let mut common = placements.first().unwrap().clone();
            let mut all = Vec::new();
            for p in &placements {
                common = intersect(&common, p);
                all.extend_from_slice(&p.intervals);
            }
            count_ranges(
                &mut possible,
                &Footprint {
                    intervals: union(all),
                    edges: BTreeSet::new(),
                },
            );
            count_ranges(&mut certain, &common);
            for e in common.edges {
                *edges.entry(e).or_default() += 1;
            }
        }
    }
    reader
        .join()
        .map_err(|_| anyhow::anyhow!("reference projection reader panicked"))??;
    let mut gfa =
        format!("H\tVN:Z:1.0\tov:Z:organelleverse.graph.v1\tsn:Z:{sample}_reference_supported\n");
    let mut report =
        String::from("reference_node\tlength\tcertain_covered_bases\tpossible_covered_bases\n");
    let mut intervals = String::from("reference_node\tstart\tend\tstatus\n");
    let mut pieces = vec![Vec::new(); reference.graph.names.len()];
    let (mut certain_bp, mut possible_bp) = (0u64, 0u64);
    for (s, seq) in reference.graph.seqs.iter().enumerate() {
        let c = certain[s].iter().filter(|&&n| n > 0).count();
        let p = possible[s].iter().filter(|&&n| n > 0).count();
        certain_bp += c as u64;
        possible_bp += p as u64;
        writeln!(
            report,
            "{}\t{}\t{c}\t{p}",
            reference.graph.names[s],
            seq.len()
        )?;
        for (a, b) in covered_ranges(&certain[s]) {
            let name = format!("ref.{s}.{a}.{b}");
            writeln!(
                gfa,
                "S\t{name}\t{}\tLN:i:{}\tRC:i:{}",
                std::str::from_utf8(&seq[a..b])?,
                b - a,
                certain[s][a..b].iter().min().unwrap()
            )?;
            pieces[s].push((a, b, name));
        }
        // A run-length report includes both zero coverage and placements that cannot
        // distinguish alternative reference coordinates. Neither enters the target.
        let status = |i| {
            if certain[s][i] > 0 {
                "certain_exact"
            } else if possible[s][i] > 0 {
                "ambiguous_only"
            } else {
                "unsupported"
            }
        };
        let mut a = 0;
        while a < seq.len() {
            let state = status(a);
            let mut b = a + 1;
            while b < seq.len() && status(b) == state {
                b += 1;
            }
            writeln!(intervals, "{}\t{a}\t{b}\t{state}", reference.graph.names[s])?;
            a = b;
        }
    }
    let boundary = |o: Oriented, exit: bool| -> Option<&str> {
        let terminal_end = o.1 == exit;
        pieces[o.0]
            .iter()
            .find(|(a, b, _)| {
                if terminal_end {
                    *b == reference.graph.seqs[o.0].len()
                } else {
                    *a == 0
                }
            })
            .map(|(_, _, n)| n.as_str())
    };
    let mut kept_edges = 0;
    let mut edge_report = String::from("from\tto\tcertain_exact_read_records\temitted\n");
    for &(a, b) in &reference.graph.links {
        let n = edges.get(&edge(a, b)).copied().unwrap_or(0);
        let ends = boundary(a, true).zip(boundary(b, false));
        let kept = n > 0 && ends.is_some();
        if kept {
            let (x, y) = ends.unwrap();
            writeln!(
                gfa,
                "L\t{x}\t{}\t{y}\t{}\t0M\tRC:i:{n}",
                if a.1 { '+' } else { '-' },
                if b.1 { '+' } else { '-' }
            )?;
            kept_edges += 1;
        }
        writeln!(
            edge_report,
            "{}\t{}\t{n}\t{kept}",
            reference.graph.label(a),
            reference.graph.label(b)
        )?;
    }
    fs::write(out.join("observed-reference.gfa"), gfa)?;
    fs::write(out.join("node-coverage.tsv"), report)?;
    fs::write(out.join("reference-intervals.tsv"), intervals)?;
    fs::write(out.join("edge-support.tsv"), edge_report)?;
    let result = json!({"method":"complete_read_exact_match_to_all_reference_paths",
        "reference_gfa":reference.input, "reference_source_paths":reference.walks.len(), "reference_source_run_names":reference.sources,
        "input_read_files":reads, "records_scanned":records,"bases_scanned":bases,"exact_matching_records":matched,
        "unique_graph_placement_records":unique,"ambiguous_graph_placement_records":ambiguous,"unmatched_records":records-matched,
        "reference_stored_bases":reference.graph.seqs.iter().map(|s|s.len() as u64).sum::<u64>(),
        "certain_exact_reference_bases":certain_bp,"possible_exact_reference_bases":possible_bp,
        "reference_supported_links":kept_edges,"long_range_phase_identified":false,
        "nuclear_origin_certified":false,"physical_origin_certified":false,
        "limitations":["Exact complete-read matches exclude sequencing errors and new alleles; the separate de novo graph retains novel target sequence.",
            "Source P walks limit the searched configurations; a new target recombination can be absent from every source path.",
            "Local exact evidence does not establish origin, copy number, whole chromosome phase or physical topology."]});
    fs::write(
        out.join("projection.json"),
        serde_json::to_string_pretty(&result)?,
    )?;
    Ok(result)
}

/// Export maximal nonbranching oriented walks. Branches remain in the GFA;
/// a local cycle is labelled a graph cycle, not a physical circular chromosome.
fn unitigs(g: &Graph) -> Vec<(Vec<Oriented>, bool)> {
    let mut successors: BTreeMap<Oriented, BTreeSet<Oriented>> = BTreeMap::new();
    let mut predecessors: BTreeMap<Oriented, BTreeSet<Oriented>> = BTreeMap::new();
    for &(a, b) in &g.links {
        for (x, y) in [(a, b), (flip(b), flip(a))] {
            successors.entry(x).or_default().insert(y);
            predecessors.entry(y).or_default().insert(x);
        }
    }
    let degree =
        |map: &BTreeMap<Oriented, BTreeSet<Oriented>>, o| map.get(&o).map_or(0, BTreeSet::len);
    let mut used = BTreeSet::new();
    let mut output = Vec::new();
    let mut starts = Vec::new();
    for i in 0..g.names.len() {
        for o in [(i, true), (i, false)] {
            let extend_back = predecessors
                .get(&o)
                .filter(|p| p.len() == 1)
                .and_then(|p| p.first())
                .is_some_and(|&p| degree(&successors, p) == 1);
            if !extend_back {
                starts.push(o);
            }
        }
    }
    starts.extend((0..g.names.len()).map(|i| (i, true)));
    for first in starts {
        if used.contains(&first.0) {
            continue;
        }
        let mut walk = vec![first];
        used.insert(first.0);
        let mut circular = false;
        loop {
            let last = *walk.last().unwrap();
            let Some(next) = successors
                .get(&last)
                .filter(|p| p.len() == 1)
                .and_then(|p| p.first())
                .copied()
            else {
                break;
            };
            if degree(&predecessors, next) != 1 {
                break;
            }
            if next == first {
                circular = true;
                break;
            }
            if !used.insert(next.0) {
                break;
            }
            walk.push(next);
        }
        output.push((walk, circular));
    }
    output
}

/// Long node-internal k-mers cannot join a one-base allele between two already
/// shared flanks. Quotient only exact parallel nodes with identical sequence
/// and identical incoming/outgoing oriented neighbours. Distinct alleles,
/// isolated components and tandem self-loops remain distinct.
fn coalesce_parallel(file: &Path) -> Result<usize> {
    let old = parse_gfa(file)?;
    let text = fs::read_to_string(file)?;
    let reversed: Vec<_> = old.seqs.iter().map(|s| revcomp(s) < *s).collect();
    let seqs: Vec<_> = old
        .seqs
        .iter()
        .enumerate()
        .map(|(i, s)| if reversed[i] { revcomp(s) } else { s.clone() })
        .collect();
    let mut owners: Vec<_> = (0..seqs.len()).collect();
    let map = |o: Oriented, owners: &[usize]| (owners[o.0], o.1 != reversed[o.0]);
    loop {
        let mut incoming: BTreeMap<Oriented, BTreeSet<Oriented>> = BTreeMap::new();
        let mut outgoing: BTreeMap<Oriented, BTreeSet<Oriented>> = BTreeMap::new();
        for &(a, b) in &old.links {
            let a = map(a, &owners);
            let b = map(b, &owners);
            for (x, y) in [(a, b), (flip(b), flip(a))] {
                incoming.entry(y).or_default().insert(x);
                outgoing.entry(x).or_default().insert(y);
            }
        }
        let mut groups: BTreeMap<(Vec<u8>, Vec<Oriented>, Vec<Oriented>), usize> = BTreeMap::new();
        let mut replacement = owners.clone();
        let mut changed = false;
        for i in 0..seqs.len() {
            if owners[i] != i {
                continue;
            }
            let (Some(left), Some(right)) = (incoming.get(&(i, true)), outgoing.get(&(i, true)))
            else {
                continue;
            };
            if left.iter().chain(right).any(|o| o.0 == i) {
                continue;
            }
            let signature = (
                seqs[i].clone(),
                left.iter().copied().collect(),
                right.iter().copied().collect(),
            );
            let representative = *groups.entry(signature).or_insert(i);
            if representative != i {
                replacement[i] = representative;
                changed = true;
            }
        }
        if !changed {
            break;
        }
        for owner in &mut owners {
            *owner = replacement[*owner];
        }
    }
    let names: BTreeMap<_, _> = old
        .names
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    let label = |o: Oriented| format!("{}{}", old.names[o.0], if o.1 { '+' } else { '-' });
    let mut output = String::new();
    let mut mapping = String::from("pan_node\tindividual_node\treversed\n");
    for (i, n) in old.names.iter().enumerate() {
        let o = map((i, true), &owners);
        if if o.1 {
            seqs[o.0].clone()
        } else {
            revcomp(&seqs[o.0])
        } != old.seqs[i]
        {
            bail!("parallel-node integration changed an input segment sequence");
        }
        writeln!(mapping, "{n}\t{}\t{}", old.names[o.0], !o.1)?;
        if owners[i] == i {
            writeln!(
                output,
                "S\t{n}\t{}\tLN:i:{}",
                std::str::from_utf8(&seqs[i])?,
                seqs[i].len()
            )?;
        }
    }
    let links: BTreeSet<_> = old
        .links
        .iter()
        .map(|&(a, b)| edge(map(a, &owners), map(b, &owners)))
        .collect();
    for &(a, b) in &links {
        writeln!(
            output,
            "L\t{}\t{}\t{}\t{}\t0M",
            old.names[a.0],
            if a.1 { '+' } else { '-' },
            old.names[b.0],
            if b.1 { '+' } else { '-' }
        )?;
    }
    for line in text.lines() {
        let mut f: Vec<_> = line.split('\t').map(str::to_string).collect();
        if f[0] == "H" {
            output = format!("{line}\n{output}");
        }
        if f[0] != "P" {
            continue;
        }
        let mut walk = Vec::new();
        let mut before = Vec::new();
        let mut after = Vec::new();
        for s in f[2].split(',') {
            let i = *names
                .get(&s[..s.len() - 1])
                .context("unknown integrated path node")?;
            let o = (i, s.ends_with('+'));
            let mapped = map(o, &owners);
            before.extend(old.oriented_seq(o));
            after.extend(if mapped.1 {
                seqs[mapped.0].clone()
            } else {
                revcomp(&seqs[mapped.0])
            });
            walk.push(mapped);
        }
        if before != after || walk.windows(2).any(|p| !links.contains(&edge(p[0], p[1]))) {
            bail!("parallel-node integration changed an input path or adjacency");
        }
        f[2] = walk.into_iter().map(label).collect::<Vec<_>>().join(",");
        writeln!(output, "{}", f.join("\t"))?;
    }
    fs::write(file, output)?;
    fs::write(file.with_extension("parallel-nodes.tsv"), mapping)?;
    Ok(owners
        .iter()
        .enumerate()
        .filter(|&(i, &owner)| i != owner)
        .count())
}

fn export_individual(
    observed: &Path,
    denovo: Option<&Path>,
    sample: &str,
    out: &Path,
) -> Result<Value> {
    let mut inputs = Vec::new();
    if !parse_gfa(observed)?.names.is_empty() {
        inputs.push(observed.into());
    }
    if let Some(p) = denovo {
        if !parse_gfa(p)?.names.is_empty() {
            inputs.push(p.into());
        }
    }
    if inputs.is_empty() {
        bail!("neither target reads nor de novo assembly support any sequence");
    }
    let file = out.join("individual.gfa");
    let merged = pan::run(
        &inputs,
        &pan::PanParams { k: 63 },
        &file,
        &out.join("integration.json"),
    )?;
    let text = fs::read_to_string(&file)?;
    let mut gfa = String::new();
    for line in text.lines() {
        if line.starts_with("H\t") {
            writeln!(
                gfa,
                "H\tVN:Z:1.0\tov:Z:organelleverse.individual.v1\tsn:Z:{sample}\tphase:Z:unresolved"
            )?;
        } else {
            // pan's ns counts input graph provenance, not biological sample counts.
            let fields: Vec<_> = line
                .split('\t')
                .filter(|s| !s.starts_with("ns:i:"))
                .collect();
            writeln!(gfa, "{}", fields.join("\t"))?;
        }
    }
    fs::write(&file, &gfa)?;
    let coalesced_parallel_nodes = coalesce_parallel(&file)?;
    gfa = fs::read_to_string(&file)?;
    let graph = parse_gfa(&file)?;
    let mut fasta = String::new();
    let mut lengths = Vec::new();
    for (i, (walk, circular)) in unitigs(&graph).iter().enumerate() {
        let seq: Vec<_> = walk.iter().flat_map(|&o| graph.oriented_seq(o)).collect();
        let name = format!("{sample}#1#contig.{}", i + 1);
        writeln!(
            fasta,
            ">{name} length={} graph_cycle={circular} physical_topology_identified=false\n{}",
            seq.len(),
            std::str::from_utf8(&seq)?
        )?;
        writeln!(
            gfa,
            "P\t{name}\t{}\t*\trole:Z:nonbranching_contig",
            walk.iter()
                .map(|&o| graph.label(o))
                .collect::<Vec<_>>()
                .join(",")
        )?;
        lengths.push(seq.len());
    }
    fs::write(&file, gfa)?;
    fs::write(out.join("individual.fasta"), fasta)?;
    Ok(
        json!({"individual_gfa":file,"individual_fasta":out.join("individual.fasta"),"contig_lengths":lengths,
        "segments":graph.names.len(),"links":graph.links.len(),"stored_bases":graph.seqs.iter().map(Vec::len).sum::<usize>(),
        "pre_context_merge_stored_bases":merged.pan_bases,"coalesced_parallel_nodes":coalesced_parallel_nodes,
        "verified_input_segments":merged.verified_segments,"verified_input_links":merged.verified_links,"verified_input_paths":merged.verified_paths,
        "reference_only_bases_emitted":0,"output_scope":"union_of_certain_read_compatible_reference_intervals_and_de_novo_target_graph",
        "complete_assembly":false,"long_range_phase_identified":false,"physical_molecule_count":null,"physical_topology_identified":false}),
    )
}

/// Ends of graph segments with no link: where the graph stops, not a molecule's chosen end.
fn dead_ends(g: &Graph) -> usize {
    let mut linked = BTreeSet::new();
    for &(a, b) in &g.links {
        // leaving `a` uses its end on the strand it is read; entering `b` its start
        linked.insert((a.0, a.1));
        linked.insert((b.0, !b.1));
    }
    (0..g.names.len())
        .map(|i| usize::from(!linked.contains(&(i, true))) + usize::from(!linked.contains(&(i, false))))
        .sum()
}

pub(crate) fn read_fasta(path: &Path) -> Result<Vec<(String, Vec<u8>)>> {
    let mut out: Vec<(String, Vec<u8>)> = Vec::new();
    for line in fs::read_to_string(path)?.lines() {
        if let Some(h) = line.strip_prefix('>') {
            out.push((h.to_string(), Vec::new()));
        } else if let Some(last) = out.last_mut() {
            last.1.extend_from_slice(line.trim().as_bytes());
        }
    }
    Ok(out)
}

/// The organelle GFA with `molecule` closed: the P walk that spells it gets `fill` (a new
/// segment, unless empty, with `segment_tags`) and the link back to its first step, and is
/// marked circular, with `cj:Z:<how>`. None when no P walk spells the molecule.
///
/// `overlap`: bases the molecule's end and start share (an overlap closure, `close::overlap_join`):
/// the closing link carries them as its overlap. They agree around a homopolymer the two ends
/// hold at different lengths, not base for base, so the link is tagged `ho:Z:homopolymer`.
fn close_gfa(
    text: &str,
    molecule: &[u8],
    fill: &[u8],
    how: &str,
    segment_tags: &str,
    overlap: usize,
) -> Result<Option<String>> {
    let mut seqs: BTreeMap<&str, &[u8]> = BTreeMap::new();
    for line in text.lines() {
        let f: Vec<_> = line.split('\t').collect();
        if f[0] == "S" && f.len() > 2 {
            seqs.insert(f[1], f[2].as_bytes());
        }
    }
    let spell = |steps: &str| -> Option<Vec<u8>> {
        let mut s = Vec::new();
        for t in steps.split(',') {
            let (name, o) = t.split_at(t.len().checked_sub(1)?);
            let seq = seqs.get(name)?;
            s.extend(if o == "+" { seq.to_vec() } else { revcomp(seq) });
        }
        Some(s)
    };
    let Some(walk) = text.lines().find(|l| {
        let f: Vec<_> = l.split('\t').collect();
        f[0] == "P" && f.len() > 2 && spell(f[2]).as_deref() == Some(molecule)
    }) else {
        return Ok(None);
    };
    let f: Vec<_> = walk.split('\t').collect();
    let steps: Vec<&str> = f[2].split(',').collect();
    fn split(t: &str) -> (&str, &str) {
        t.split_at(t.len() - 1)
    }
    let ((first, fo), (last, lo)) = (split(steps[0]), split(steps[steps.len() - 1]));
    let prefix = first.rsplit_once('.').map_or(first, |p| p.0);
    let mut name = format!("{prefix}.{how}_join");
    while seqs.contains_key(name.as_str()) {
        name.push('_');
    }
    let mut new_steps: Vec<String> = steps.iter().map(|s| s.to_string()).collect();
    let mut added = String::new();
    if fill.is_empty() && overlap > 0 {
        writeln!(added, "L\t{last}\t{lo}\t{first}\t{fo}\t{overlap}M\tho:Z:homopolymer")?;
    } else if fill.is_empty() {
        writeln!(added, "L\t{last}\t{lo}\t{first}\t{fo}\t0M")?;
    } else {
        writeln!(
            added,
            "S\t{name}\t{}\tLN:i:{}{segment_tags}\nL\t{last}\t{lo}\t{name}\t+\t0M\nL\t{name}\t+\t{first}\t{fo}\t0M",
            std::str::from_utf8(fill)?,
            fill.len()
        )?;
        new_steps.push(format!("{name}+"));
    }
    let overlaps = if f.len() > 3 && f[3] == "*" {
        "*".to_string()
    } else {
        vec!["0M"; new_steps.len() - 1].join(",")
    };
    let mut closed = format!("P\t{}\t{}\t{overlaps}", f[1], new_steps.join(","));
    for tag in f.iter().skip(4).filter(|t| !t.starts_with("TP:Z:")) {
        write!(closed, "\t{tag}")?;
    }
    write!(closed, "\tTP:Z:circular\tcj:Z:{how}")?;
    let mut out = String::new();
    for line in text.lines() {
        writeln!(out, "{}", if line == walk { closed.as_str() } else { line })?;
    }
    out.push_str(&added);
    Ok(Some(out))
}

/// The de novo assembly graph its evidence and molecules are about: the filtered one where the
/// component filter ran (`RunConfig::other_organelle_filter`), else the whole graph.
fn de_novo_graph(d: &Path) -> PathBuf {
    let filtered = d.join("assembly.filtered.gfa");
    if filtered.exists() {
        filtered
    } else {
        d.join("assembly.gfa")
    }
}

/// Most covers `linearize` reports per component when every configuration is wanted.
const MAX_CONFIGURATIONS: usize = 10_000;
/// Configurations spelled and written (FASTA, GFA walks, list), the best ranked first; the
/// representative always. All of them are ranked and counted; spelling every one of 10,000
/// Arabidopsis mitochondrial configurations held ~3.7 GB of sequence (peak 8.6-11.4 GB against
/// ~5.5 GB) and wrote up to 3.7 GB of FASTA.
const WRITE_CONFIGURATIONS: usize = 20;

/// A walk of the assembly graph as a key equal for the same molecule however it is written: a
/// linear walk or its reverse, a circular one from any step in either direction.
fn walk_key(steps: &[(String, bool)], circular: bool) -> Vec<(String, bool)> {
    let rev: Vec<(String, bool)> = steps.iter().rev().map(|(n, o)| (n.clone(), !o)).collect();
    if !circular {
        return steps.to_vec().min(rev);
    }
    let mut best: Option<Vec<(String, bool)>> = None;
    for w in [steps.to_vec(), rev] {
        for i in 0..w.len() {
            let r: Vec<_> = w[i..].iter().chain(&w[..i]).cloned().collect();
            if best.as_ref().map_or(true, |b| r < *b) {
                best = Some(r);
            }
        }
    }
    best.unwrap_or_default()
}

/// Every configuration of the organelle's graph its reads allow, when they do not decide one:
/// each cover of the anchor graph `linearize` finds (every pairing of every repeat's copies the
/// copy numbers allow), as the molecules it makes. Short reads cannot say which: a plant
/// mitochondrion's repeat longer than the fragments recombines, and its copies' pairings are
/// all as well supported (ZM4: 32 covers of five repeats, among them the held-out HiFi
/// assembly's two molecules). Written to `<organelle>.configurations.fasta` and as P walks of
/// `<organelle>.gfa` (`<sample>_configuration<N>#1#<n>`), all labelled unresolved; the
/// representative molecule stays one of them.
fn configurations(
    dir: &Path,
    out: &Path,
    organelle: &str,
    gfa_out: &Path,
    ref_walks: &[(Vec<u8>, bool)],
    ref_names: &[String],
    prior_reads: &BTreeMap<String, Vec<PathBuf>>,
    target_hifi: &[PathBuf],
    target_hifi_strength: bool,
    panel: &[crate::pan_posterior::PanelWalk],
) -> Result<(Value, Option<Representative>)> {
    let d = dir.join("de-novo");
    // What the panel says of every bridge the reads leave open (`pan_posterior`): the
    // configuration it supports best is built by `linearize` beside the covers it searches.
    let (bridge_graph, bridge_repeat, bridge_views) =
        crate::linearize::open_bridges(&de_novo_graph(&d), &d.join("evidence.json"), 2)?;
    let bridge_walks: Vec<Vec<Oriented>> = bridge_views.iter().map(|b| b.walk.clone()).collect();
    let sites = if dir.join("genotypes.tsv").exists() {
        crate::pan_posterior::read_genotypes(&dir.join("genotypes.tsv"))?
    } else {
        Vec::new()
    };
    let posterior = (!panel.is_empty()).then(|| crate::pan_posterior::posterior(&bridge_graph, &bridge_walks, panel, &sites));
    let bridge_prior = crate::linearize::BridgePrior {
        probability: posterior
            .as_ref()
            .map(|p| bridge_walks.iter().cloned().zip(p.probability.iter().copied()).collect())
            .unwrap_or_default(),
    };
    let solve = |params: crate::linearize::LinearizeParams| {
        let (fasta, partial, report) =
            (d.join("configurations.best.fasta"), d.join("configurations.partial.fasta"), d.join("configurations.json"));
        if posterior.is_some() {
            crate::linearize::run_with_prior(&de_novo_graph(&d), &d.join("evidence.json"), params, &fasta, Some(&partial), &report, &bridge_prior)
        } else {
            crate::linearize::run(&de_novo_graph(&d), &d.join("evidence.json"), params, &fasta, Some(&partial), &report)
        }
    };
    let mut rep = solve(crate::linearize::LinearizeParams {
        min_reads: 2,
        max_steps: 5_000_000,
        adaptive_steps: true,
        max_molecules: 0,
        max_alternatives: MAX_CONFIGURATIONS,
        optional_below: 0.5, master_circle: false,
    })?;
    // For compact graphs, attempt every possible cover size after the automatic envelope.
    // Keep the same hard per-size search budget and expose any truncation; a 12-anchor cap
    // prevents this retry from silently multiplying work on large organelles.
    let max_anchors = rep.components.iter().map(|c| c.anchors.len()).max().unwrap_or(0);
    if rep.components.iter().any(|c| c.cover_size_limited)
        && !rep.components.iter().any(|c| c.search_truncated || c.adaptive_retry)
        && max_anchors > 0 && max_anchors <= 12
    {
        eprintln!("[ovasm] reconstruct {organelle}: expanding compact-graph cover search to {max_anchors} molecules");
        rep = solve(crate::linearize::LinearizeParams { min_reads: 2, max_steps: 5_000_000, adaptive_steps: false,
            max_molecules: max_anchors, max_alternatives: MAX_CONFIGURATIONS, optional_below: 0.5, master_circle: false })?;
    }
    let repeats: BTreeSet<String> = rep.repeats.iter().cloned().collect();
    // the component holding most of the organelle
    let Some(component) = rep.components.iter().max_by_key(|c| {
        c.best.as_ref().map_or(0, |b| b.molecules.iter().map(|m| m.length).sum::<usize>())
    }) else {
        return Ok((json!({"configurations": 0, "reason": "no component"}), None));
    };
    // The panel's cover, where the panel tells bridges apart, goes first: it is built from the
    // bridges, so it is there even when the search above stopped at its budget.
    let pan_cover = component.prior_cover.as_ref().filter(|c| c.decided_ends > 0);
    let covers: Vec<_> = pan_cover.iter().map(|c| &c.cover).chain(component.best.iter()).chain(&component.alternatives).collect();
    let candidate_list_limited = component.candidates + usize::from(pan_cover.is_some()) > covers.len();
    // segments of the organelle graph by the assembly segment they came from, in order
    let text = fs::read_to_string(gfa_out)?;
    let sample = text
        .lines()
        .next()
        .and_then(|h| h.split('\t').find_map(|t| t.strip_prefix("sn:Z:")))
        .unwrap_or("")
        .to_string();
    // The molecules are spelled on the assembly graph, each link's overlap taken off once. The
    // organelle graph is blunt: a segment with an overlapping link loses those bases for every
    // walk, and ZM4's 360 bp repeat (126 bp overlaps to two short tips) came out 126 bp short in
    // walks that pass it without the tips (145,947 bp against the HiFi molecule's 146,073).
    let asm = parse_gfa(&de_novo_graph(&d))?;
    let index: BTreeMap<&str, usize> = asm.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    let mut overlap: BTreeMap<Edge, usize> = BTreeMap::new();
    for (&(a, b), &o) in asm.links.iter().zip(&asm.overlaps) {
        overlap.insert((a, b), o);
        overlap.insert((flip(b), flip(a)), o);
    }
    // The organelle graph is the assembly graph made blunt by `unify`: a walk over assembly
    // segments is one over its pieces (`unify::piece_walk`), named as unify names them. A
    // repeat's bases shared with an overlapping neighbour are a piece owned by the neighbour:
    // ZM4's 360 bp repeat is `u13.1`, `u13.2` and `u12.2`.
    let blunt = crate::unify::blunt_with(&asm, |_, _| Ok(()))?;
    let mut owned = vec![0usize; asm.seqs.len()];
    let mut rank = Vec::with_capacity(blunt.pieces.len());
    for pc in &blunt.pieces {
        owned[pc.owner] += 1;
        rank.push(owned[pc.owner]);
    }
    let piece_name = |piece: usize| -> String {
        let o = blunt.pieces[piece].owner;
        if owned[o] == 1 {
            format!("{sample}.{}", asm.names[o])
        } else {
            format!("{sample}.{}.{}", asm.names[o], rank[piece])
        }
    };
    let spell = |steps: &[(String, bool)], circular: bool| -> Option<Vec<u8>> {
        let walk: Vec<Oriented> = steps
            .iter()
            .map(|(n, o)| index.get(n.as_str()).map(|&i| (i, *o)))
            .collect::<Option<_>>()?;
        let mut seq = asm.oriented_seq(walk[0]);
        for w in walk.windows(2) {
            let o = overlap.get(&(w[0], w[1])).copied().unwrap_or(0);
            seq.extend_from_slice(&asm.oriented_seq(w[1])[o..]);
        }
        if circular {
            let o = overlap.get(&(walk[walk.len() - 1], walk[0])).copied().unwrap_or(0);
            seq.truncate(seq.len() - o);
        }
        Some(seq)
    };
    let short = if organelle == "plastid" { "pt" } else { "mt" };
    let (mut seen, mut fasta, mut walks, mut listed) = (BTreeSet::new(), String::new(), String::new(), Vec::new());
    let mut skipped = 0usize;
    // (reads' score, molecules: (linearize molecule, steps, organelle-graph steps, sequence,
    // what the GFA walk spells))
    type Molecule<'a> = (&'a crate::linearize::Linearization, Vec<(String, bool)>, Vec<String>, Vec<u8>, usize);
    let mut found: Vec<(f64, f64, usize, Vec<Molecule>)> = Vec::new();
    // where the panel's cover is among `found`
    let mut pan_found: Option<usize> = None;
    'covers: for (cover_index, cover) in covers.into_iter().enumerate() {
        let mut key = Vec::new();
        let mut molecules = Vec::new();
        for m in &cover.molecules {
            let steps: Vec<(String, bool)> = m
                .path
                .split_whitespace()
                .map(|t| (t[..t.len() - 1].to_string(), t.ends_with('+')))
                .collect();
            key.push(walk_key(&steps, m.circular));
            // the organelle graph's steps (and what they spell) for it
            let walk: Option<Vec<Oriented>> = steps
                .iter()
                .map(|(n, o)| index.get(n.as_str()).map(|&i| (i, *o)))
                .collect();
            let Some(pw) = walk.and_then(|w| crate::unify::piece_walk(&asm, &blunt, &w, m.circular).ok()) else {
                skipped += 1;
                continue 'covers;
            };
            let gsteps: Vec<String> = pw
                .iter()
                .map(|&(p, f)| format!("{}{}", piece_name(p), if f { '+' } else { '-' }))
                .collect();
            let gseq: usize = pw.iter().map(|&(p, _)| blunt.piece_len(p)).sum();
            // spelled now only to check that it can be; spelled again when written
            if spell(&steps, m.circular).is_none() {
                skipped += 1;
                continue 'covers;
            }
            molecules.push((m, steps, gsteps, Vec::new(), gseq));
        }
        key.sort();
        if seen.insert(key) {
            if cover_index == 0 && pan_cover.is_some() {
                pan_found = Some(found.len());
            }
            found.push((cover.score, cover.ranked_score(), cover.copy_deviation, molecules));
        }
    }
    // The graph's other components (further chromosomes, pieces no bridge joins to the largest):
    // each as the panel has it where the panel tells its bridges apart, else as the search ranks
    // it first. They are part of the representative whichever configuration of the largest
    // component is taken; without them a graph of several components came out as its largest
    // alone (a rice mitochondrion of 30 pieces, an Arabidopsis one with two lone segments).
    // A repeat that `linearize` reports as a piece of its own because its first-ranked covers
    // lay it down nowhere is left out where the configuration taken does lay it down.
    // (path, organelle-graph steps, sequence, circular, the repeat if it is such a piece)
    type Elsewhere = (String, Vec<String>, Vec<u8>, bool, Option<String>);
    let mut elsewhere: Vec<Elsewhere> = Vec::new();
    for other in rep.components.iter().filter(|c| !std::ptr::eq(*c, component)) {
        let Some((cover, _)) = component_choice(other) else {
            continue;
        };
        let unplaced = (other.ranking_model == "unplaced_repeat").then(|| other.anchors.first().cloned()).flatten();
        for m in &cover.molecules {
            let steps: Vec<(String, bool)> = m.path.split_whitespace().map(|t| (t[..t.len() - 1].to_string(), t.ends_with('+'))).collect();
            let walk: Option<Vec<Oriented>> = steps.iter().map(|(n, o)| index.get(n.as_str()).map(|&i| (i, *o))).collect();
            let (Some(pw), Some(seq)) = (walk.and_then(|w| crate::unify::piece_walk(&asm, &blunt, &w, m.circular).ok()), spell(&steps, m.circular)) else {
                skipped += 1;
                continue;
            };
            let gsteps = pw.iter().map(|&(p, f)| format!("{}{}", piece_name(p), if f { '+' } else { '-' })).collect();
            elsewhere.push((m.path.replace(' ', ","), gsteps, seq, m.circular, unplaced.clone()));
        }
    }
    // The reads leave the pairings open; the reference runs' assemblies show which pairings
    // individuals of the species have. Each configuration is ranked by how often the runs hold
    // the pairings it makes (`reference_prior`), first the one most like them.
    let pairings: Vec<Vec<Pairing>> = found
        .iter()
        .map(|(_, _, _, ms)| ms.iter().flat_map(|m| pairings_of(&m.1, m.0.circular, &repeats)).collect())
        .collect();
    // Exclude paths from runs also supplied as reads; retain other trusted paths.
    // A renamed or biologically related run cannot be detected from its label.
    let eligible: Vec<usize> = eligible_path_prior_indices(ref_names, prior_reads);
    let independent_walks: Vec<_> = eligible.iter().map(|&i| ref_walks[i].clone()).collect();
    let independent_names: Vec<_> = eligible.iter().map(|&i| ref_names[i].clone()).collect();
    let prior = reference_prior(&asm, &index, &overlap, &pairings, &independent_walks, &independent_names);
    let mut support: BTreeMap<Pairing, BTreeMap<String, u64>> = BTreeMap::new();
    let mut joint_support: BTreeMap<Vec<(String, bool)>, BTreeMap<String, u64>> = BTreeMap::new();
    let mut read_reports = Vec::new();
    for (sample, files) in prior_reads {
        let report_path = dir.join(format!("prior-read-evidence-{sample}.json"));
        let params = crate::evidence::EvidenceParams { short_read_adjacency: false, k: 21, flank: 2000, min_anchor: 500, diag_tol: 30, min_side_hits: 10, spacing_tol: 0.05, bootstrap: 0, seed: 0, max_repeat_len: 20_000 };
        let report = crate::evidence::run(&de_novo_graph(&d), files.clone(), params, &report_path)?;
        add_prior_traversals(sample, &report.traversals, &repeats, &mut support);
        add_prior_joint_walks(sample, &report.observed_walks, &repeats, &mut joint_support);
        read_reports.push(json!({"sample":sample, "inputs":files, "report":report_path, "reads_scanned":report.reads_scanned, "reads_with_support":report.reads_with_support, "organelle_origin_certified":false, "origin_evidence":"Not assessed by this graph alignment; recruited reads can include nuclear organelle insertions or other homologous sequences."}));
    }
    // Same-individual HiFi supplies target linkage, separate from panel votes.
    // Thresholded presence is a ranking heuristic; do not infer absence or topology.
    let mut target_support: BTreeMap<Pairing, BTreeMap<String, u64>> = BTreeMap::new();
    let mut target_joint_support: BTreeMap<Vec<(String, bool)>, BTreeMap<String, u64>> = BTreeMap::new();
    let target_report = if target_hifi.is_empty() { None } else {
        let path = dir.join("target-hifi-evidence.json");
        let params = crate::evidence::EvidenceParams { short_read_adjacency: false, k: 21, flank: 2000, min_anchor: 500, diag_tol: 30, min_side_hits: 10, spacing_tol: 0.05, bootstrap: 0, seed: 0, max_repeat_len: 20_000 };
        let report = crate::evidence::run(&de_novo_graph(&d), target_hifi.to_vec(), params, &path)?;
        add_prior_traversals("target", &report.traversals, &repeats, &mut target_support);
        add_prior_joint_walks("target", &report.observed_walks, &repeats, &mut target_joint_support);
        // Preserve the native single-record explanatory family separately from the
        // short-read/pan candidate ranking: correlated evidence is not multiplied.
        let native_json = dir.join("target-hifi-native.json");
        let native_fasta = dir.join("target-hifi-native.fasta");
        let native_partial = dir.join("target-hifi-native.partial.fasta");
        let native = crate::linearize::run(
            &de_novo_graph(&d), &path,
            crate::linearize::LinearizeParams { min_reads: 2, max_steps: 5_000_000,
                adaptive_steps: true, max_molecules: 0, max_alternatives: MAX_CONFIGURATIONS,
                optional_below: 0.5, master_circle: false },
            &native_fasta, Some(&native_partial), &native_json,
        )?;
        Some(json!({"inputs": target_hifi, "report": path, "reads_scanned": report.reads_scanned,
            "reads_with_support": report.reads_with_support, "organelle_origin_certified": false,
            "native_solve_report": native_json, "native_solve_fasta": native_fasta,
            "native_decisive": native.decisive,
            "native_decisive_scope": "Native solver flag is conditional on its input graph and evidence; it does not establish graph completeness, repeat lengths, physical topology or organelle origin.",
            "native_physical_topology_identified": native.physical_topology_identified,
            "native_family_scope": "Explanatory family on this graph from the same target HiFi evidence, not independently validated physical isoforms or abundances."}))
    };
    // Audit direct target chains without changing ranking or treating overlapping reads
    // as independent likelihoods. Graph and path limitations can cause unmatched chains.
    let mut target_joint_walks: Vec<_> = target_joint_support.iter().collect();
    target_joint_walks.sort_by(|(a, am), (b, bm)| bm.get("target").cmp(&am.get("target")).then_with(|| a.cmp(b)));
    let target_joint_limit = 1000usize.min((1_000_000usize / found.len().max(1)).max(1));
    let target_joint_truncated = target_joint_walks.len() > target_joint_limit;
    target_joint_walks.truncate(target_joint_limit);
    let target_presence_scores: Vec<f64> = pairings.iter().map(|ps| read_backed_score(ps, &target_support, 1)).collect();
    let target_strength_scores: Vec<f64> = pairings.iter().map(|ps| target_log_strength(ps, &target_support)).collect();
    let target_link_scores = if target_hifi_strength { &target_strength_scores } else { &target_presence_scores };
    // A bounded exploratory support score, not a likelihood; absence can reflect low coverage.
    // Path priors from these read samples were excluded above to avoid double counting.
    // Multiple conformations may coexist in one sample.
    let support_scores: Vec<f64> = pairings.iter().map(|ps| {
        read_backed_score(ps, &support, prior_reads.len())
    }).collect();
    let combined: Vec<f64> = found.iter().enumerate().map(|(i, f)| f.1 + prior.scores[i] + support_scores[i]).collect();
    let weights = relative_weights(&combined);
    // Bound candidate/walk comparisons. Prefer chains supported by more samples, then by
    // read count, then a deterministic path key. The limit is exposed in the report.
    let mut joint_walks: Vec<_> = joint_support.iter().collect();
    joint_walks.sort_by(|(a, am), (b, bm)| bm.len().cmp(&am.len())
        .then_with(|| bm.values().sum::<u64>().cmp(&am.values().sum::<u64>())).then_with(|| a.cmp(b)));
    let joint_evidence_limit = 1000usize.min((1_000_000usize / found.len().max(1)).max(1));
    let joint_evidence_truncated = joint_walks.len() > joint_evidence_limit;
    joint_walks.truncate(joint_evidence_limit);
    let joint_matches: Vec<Vec<usize>> = found.iter().map(|(_, _, _, molecules)| {
        joint_walks.iter().enumerate().filter_map(|(i, (path, _))| {
            molecules.iter().any(|m| contains_joint_walk(&m.1, m.0.circular, path)).then_some(i)
        }).collect()
    }).collect();
    // Each sample contributes at most one vote even if several overlapping chains
    // match the same candidate. Counts within a sample are not independent replicates.
    let joint_scores: Vec<usize> = joint_matches.iter().map(|matches|
        distinct_joint_samples(matches.iter().map(|&i| joint_walks[i].1))
    ).collect();
    let rank_keys: Vec<_> = found.iter().enumerate().map(|(i, f)| candidate_rank_key(f.1, target_link_scores[i], combined[i], joint_scores[i], !target_hifi.is_empty())).collect();
    let mut tie_counts = BTreeMap::new();
    for key in &rank_keys { *tie_counts.entry(*key).or_insert(0usize) += 1; }
    let mut order: Vec<usize> = (0..found.len()).collect();
    // Scores at 1e-9 resolution are tied; linked reads then break ties without adding
    // a second likelihood for the same reads. Remaining ties use deterministic order.
    order.sort_by(|&a, &b| rank_keys[b].cmp(&rank_keys[a]).then(a.cmp(&b)));
    // The panel's cover is configuration 1: among the covers the reads rank alike it has the
    // greatest expected number of correctly joined anchor ends, whatever the search listed.
    if let Some(pc) = pan_found {
        order.retain(|&c| c != pc);
        order.insert(0, pc);
    }
    // A circular representative may replace an incomplete result only when its
    // rank ties the best candidate, regardless of the other candidates' topology.
    let all_major_circular: Vec<bool> = found.iter().map(|(_, _, _, molecules)| {
        let major: Vec<_> = molecules.iter()
            .filter(|m| m.0.length as u64 >= pipeline::MIN_PIECE)
            .collect();
        !major.is_empty() && major.iter().all(|m| m.0.circular)
    }).collect();
    // The panel's cover is the representative whatever its molecules' topology: it is linear
    // only where the graph stops (`final_outputs` joins it as the de novo molecule was joined).
    let circular_candidate = pan_found.or_else(|| best_ranked_circular(&order, &rank_keys, &all_major_circular));
    let mut circular: Option<Representative> = None;
    for (rank, &c) in order.iter().enumerate() {
        let (score, target_rank_score, copy_deviation, molecules) = &found[c];
        let n = rank + 1;
        let big: Vec<_> = molecules.iter().filter(|m| m.0.length as u64 >= pipeline::MIN_PIECE).collect();
        // the other components' molecules that go with the representative
        let extra: Vec<&Elsewhere> = if circular_candidate == Some(c) {
            let laid: BTreeSet<&str> = molecules.iter().flat_map(|m| m.1.iter().map(|s| s.0.as_str())).collect();
            // pieces of a genome only (`MIN_PIECE`): other components also hold unitigs of tens to
            // hundreds of bases (bubbles the cleaning left, ends of reads), which came out as up to
            // 14 extra plastid records of 30-1,300 bp in a held-out Arabidopsis fold
            elsewhere
                .iter()
                .filter(|e| e.2.len() as u64 >= pipeline::MIN_PIECE)
                .filter(|e| e.4.as_deref().map_or(true, |repeat| !laid.contains(repeat)))
                .collect()
        } else {
            Vec::new()
        };
        if circular_candidate == Some(c) {
            let panel_choice = pan_cover.filter(|_| pan_found == Some(c)).map(|p| PanChoice {
                expected_fraction: p.expected_correct_ends / p.ends.max(1) as f64,
                open_ends: p.open_ends,
                decided_ends: p.decided_ends,
                equally_good: p.equally_good,
            });
            circular = Some(Representative {
                configuration: n,
                equally_ranked: panel_choice.as_ref().map_or(tie_counts[&rank_keys[c]], |p| usize::try_from(p.equally_good).unwrap_or(usize::MAX)),
                pieces: big.len() + extra.iter().filter(|m| m.2.len() as u64 >= pipeline::MIN_PIECE).count(),
                molecules: molecules
                    .iter()
                    .enumerate()
                    .map(|(j, m)| (format!("{sample}_configuration{n}#1#{short}.{}", j + 1), spell(&m.1, m.0.circular).unwrap_or_default(), m.0.circular))
                    .chain(extra.iter().enumerate().map(|(j, m)| {
                        (format!("{sample}_configuration{n}#1#{short}.{}", molecules.len() + j + 1), m.2.clone(), m.3)
                    }))
                    .collect(),
                paths: molecules.iter().map(|m| m.0.path.replace(' ', ",")).chain(extra.iter().map(|e| e.0.clone())).collect(),
                panel: panel_choice,
            });
        }
        if rank >= WRITE_CONFIGURATIONS && circular_candidate != Some(c) {
            continue;
        }
        let runs = &prior.runs_with_all[c];
        let mut lengths = Vec::new();
        for (j, (m, steps, gsteps, _, gseq)) in molecules.iter().enumerate() {
            let seq = spell(steps, m.circular).unwrap_or_default();
            let name = format!("{sample}_configuration{n}#1#{short}.{}", j + 1);
            writeln!(
                fasta,
                ">{name} configuration={n} circular={} length={} path={} reads_decide=false reference_prior_ln={:.3} reference_runs_with_all_pairings={}",
                m.circular,
                seq.len(),
                m.path.replace(' ', ","),
                prior.scores[c],
                if runs.is_empty() { "none".to_string() } else { runs.join(",") }
            )?;
            for chunk in seq.chunks(80) {
                writeln!(fasta, "{}", std::str::from_utf8(chunk)?)?;
            }
            writeln!(
                walks,
                "P\t{name}\t{}\t*{}\tcf:i:{n}\tst:Z:unresolved_configuration\trp:f:{:.3}",
                gsteps.join(","),
                if m.circular { "\tTP:Z:circular" } else { "" },
                prior.scores[c]
            )?;
            // the GFA walk spells the blunt segments: shorter where a segment lost bases to an
            // overlapping link this molecule does not use
            lengths.push(json!({"length": seq.len(), "circular": m.circular, "gfa_walk_bp": gseq}));
        }
        // the representative's molecules of the other components, once, with their walks
        {
            for (j, (path, gsteps, seq, circ, _)) in extra.iter().copied().enumerate() {
                let name = format!("{sample}_configuration{n}#1#{short}.{}", molecules.len() + j + 1);
                writeln!(
                    fasta,
                    ">{name} configuration={n} circular={circ} length={} path={path} reads_decide=false other_component=true",
                    seq.len()
                )?;
                for chunk in seq.chunks(80) {
                    writeln!(fasta, "{}", std::str::from_utf8(chunk)?)?;
                }
                writeln!(
                    walks,
                    "P\t{name}\t{}\t*{}\tcf:i:{n}\tst:Z:unresolved_configuration",
                    gsteps.join(","),
                    if *circ { "\tTP:Z:circular" } else { "" }
                )?;
            }
        }
        let detail: Vec<Value> = pairings[c]
            .iter()
            .map(|p| {
                let (seen_in, informative) = prior.observed.get(p).cloned().unwrap_or_default();
                json!({"repeat": p.1 .0, "from": format!("{}{}", p.0 .0, if p.0 .1 {'+'} else {'-'}),
                    "to": format!("{}{}", p.2 .0, if p.2 .1 {'+'} else {'-'}),
                    "runs_with_it": seen_in.len(), "runs_with_its_flanks": informative.len(), "runs": seen_in,
                    "repeat_orientation": if p.1.1 {"+"} else {"-"}, "prior_read_counts": support.get(p), "target_hifi_read_counts": target_support.get(p).and_then(|m| m.get("target"))})
            })
            .collect();
        let target_joint_unmatched: Vec<Value> = target_joint_walks.iter().filter_map(|(path, counts)| {
            (!molecules.iter().any(|m| contains_joint_walk(&m.1, m.0.circular, path))).then(|| json!({
                "path": path.iter().map(|(n,o)| format!("{}{}", n, if *o {'+'} else {'-'})).collect::<Vec<_>>().join(" "),
                "target_read_records": counts.get("target").copied().unwrap_or(0)
            }))
        }).collect();
        listed.push(json!({"configuration": n, "target_hifi_unmatched_joint_walks": target_joint_unmatched, "reads_score_ln": score, "reference_prior_ln": prior.scores[c],
            "target_rank_score": target_rank_score, "target_hifi_support_score": target_presence_scores[c], "target_hifi_log_strength_score": target_strength_scores[c], "target_hifi_ranking_score": target_link_scores[c], "copy_number_deviation": copy_deviation, "combined_score": combined[c], "relative_weight": weights[c], "prior_read_support_score": support_scores[c],
            "joint_walk_sample_support": joint_scores[c], "equally_ranked_candidates": tie_counts[&rank_keys[c]], "joint_walks": joint_matches[c].iter().map(|&i| json!({"path":joint_walks[i].0.iter().map(|(n,o)| format!("{}{}",n,if *o {'+'} else {'-'})).collect::<Vec<_>>().join(" "), "read_counts":joint_walks[i].1})).collect::<Vec<_>>(),
            "reference_runs_with_all_pairings": runs, "pairings": detail, "molecules": lengths}));
    }
    let path = out.join(format!("{organelle}.configurations.fasta"));
    fs::write(&path, fasta)?;
    fs::write(gfa_out, text + &walks)?;
    let best = found.iter().map(|f| f.1).fold(f64::NEG_INFINITY, f64::max);
    let tied = found.iter().filter(|f| best - f.1 < 1e-9).count();
    let raw_best = found.iter().map(|f| f.0).fold(f64::NEG_INFINITY, f64::max);
    let raw_tied = found.iter().filter(|f| raw_best - f.0 < 1e-9).count();
    eprintln!(
        "[ovasm] reconstruct {organelle}: {} configurations ({tied} as well ranked by target evidence as the best); {} reference path runs, {} read-prior runs",
        listed.len(), prior.runs, prior_reads.len()
    );
    Ok((
        json!({"configurations": found.len(), "configurations_written": listed.len(), "as_well_ranked_by_target_evidence_as_the_best": tied, "as_well_supported_by_reads_as_the_best": raw_tied,
        "covers_searched": component.candidates, "search_truncated": component.search_truncated,
        "cover_size_limited": component.cover_size_limited, "candidate_list_limited": candidate_list_limited, "skipped_covers": skipped,
        "reference_runs": prior.runs, "fasta": path, "list": listed,
        "target_hifi_joint_audit": {"walks_evaluated": target_joint_walks.len(), "walk_limit": target_joint_limit, "truncated": target_joint_truncated,
            "interpretation": "Target HiFi walks supported by at least three read records and crossing at least two graph repeat nodes. Per-candidate unmatched means no exact contiguous match in its listed graph walks; it is not proof of absent sequence, false topology, independent molecules, or calibrated likelihood. Read records and walks can overlap; graph errors, mapping ambiguity and truncation apply. Audit does not change ranking."},
        "target_hifi_evidence": target_report, "target_hifi_ranking_method": if target_hifi.is_empty() { "none" } else if target_hifi_strength { "mean_log1p_read_count" } else { "pairing_presence_at_least_3_reads" }, "ranking_basis": if target_hifi.is_empty() { "combined target and pan heuristic score, then panel linked-walk tiebreak" } else { "target short-read graph score, then selected same-individual HiFi score, then pan combined score and linked-walk tiebreak; heuristic, not a posterior" }, "prior_read_evidence": read_reports, "prior_read_origin_certified": false, "prior_nuclear_competition": "not performed by this reconstruction; recruited reads may include nuclear organelle insertions or other homologous sequences", "joint_evidence_truncated": joint_evidence_truncated, "joint_evidence_limit": joint_evidence_limit, "joint_tiebreak_basis": "At equal combined score to 1e-9, count samples with at least three reads supporting a single chain spanning two or more repeat nodes. This is an uncalibrated tiebreak, not independent evidence multiplied into relative weights.", "prior_scoring": "reference paths excluding read-prior sample labels plus read-backed presence mean", "reference_path_runs_excluded_for_read_prior": ref_names.iter().map(|n| n.split('#').next().unwrap_or("")).filter(|n| prior_reads.contains_key(*n)).collect::<BTreeSet<_>>(),
        "weight_interpretation": "Normalized heuristic weights within enumerated candidates, not posterior probabilities. They exclude same-individual HiFi ranking and the linked-walk tiebreak and can disagree with the final ordering. The target score includes copy-number penalties and can include synthetic topological bridge weights; it is not a calibrated data likelihood. The read-backed score is an uncalibrated mean fraction of samples with at least three spanning reads per pairing, added to the target read score with unit weight; samples and pairings may be correlated, absence may reflect low coverage, and the search may be incomplete.",
        "circular_representative": circular.as_ref().map(|r| r.configuration),
        "panel_configuration": pan_found.map(|_| 1),
        "pan_posterior": posterior.as_ref().map(|p| pan_posterior_report(&bridge_graph, &bridge_repeat, &bridge_walks, &bridge_views, p, component.prior_cover.as_ref())),
        "basis": "enumerated covers of the anchor graph; the reads do not decide between \
                  them; ranking is reported in ranking_basis and uses heuristic scores; these do not establish target topology"}),
        circular,
    ))
}

// Traversals are per-read-deduplicated, unique three-step chains of two supported
// junctions. Unlike phased_paths they do not discard a target repeat just because
// the prior sample's depth heuristic classifies the shared segment as single copy.
fn add_prior_traversals(sample: &str, traversals: &[crate::evidence::Traversal], repeats: &BTreeSet<String>, support: &mut BTreeMap<Pairing, BTreeMap<String, u64>>) {
    for traversal in traversals {
        let steps: Vec<(String, bool)> = traversal.path.split_whitespace().filter_map(|x| {
            let (name, sign) = x.split_at(x.len().checked_sub(1)?);
            match sign { "+" => Some((name.to_string(), true)), "-" => Some((name.to_string(), false)), _ => None }
        }).collect();
        if steps.len() != 3 { continue; }
        for pairing in pairings_of(&steps, false, repeats) {
            *support.entry(pairing).or_default().entry(sample.to_string()).or_default() += traversal.reads;
        }
    }
}

fn add_prior_joint_walks(sample: &str, walks: &[crate::evidence::Traversal], repeats: &BTreeSet<String>, support: &mut BTreeMap<Vec<(String, bool)>, BTreeMap<String, u64>>) {
    for walk in walks {
        if walk.reads < 3 { continue; }
        let steps: Vec<(String, bool)> = walk.path.split_whitespace().filter_map(|x| {
            let (name, sign) = x.split_at(x.len().checked_sub(1)?);
            match sign { "+" => Some((name.to_string(), true)), "-" => Some((name.to_string(), false)), _ => None }
        }).collect();
        if steps.len() < 3 || steps.iter().filter(|(n,_)| repeats.contains(n)).count() < 2 { continue; }
        let key = walk_key(&steps, false);
        *support.entry(key).or_default().entry(sample.to_string()).or_default() += walk.reads;
    }
}

fn distinct_joint_samples<'a>(walks: impl Iterator<Item = &'a BTreeMap<String, u64>>) -> usize {
    walks.flat_map(|samples| samples.keys()).collect::<BTreeSet<_>>().len()
}

fn contains_joint_walk(steps: &[(String, bool)], circular: bool, target: &[(String, bool)]) -> bool {
    if steps.is_empty() || target.is_empty() || target.len() > steps.len() { return false; }
    let starts = if circular { steps.len() } else { steps.len() + 1 - target.len() };
    (0..starts).any(|start| {
        let window: Vec<_> = (0..target.len()).map(|i| steps[(start + i) % steps.len()].clone()).collect();
        walk_key(&window, false).as_slice() == target
    })
}

fn eligible_path_prior_indices(names: &[String], prior_reads: &BTreeMap<String, Vec<PathBuf>>) -> Vec<usize> {
    names.iter().enumerate().filter_map(|(i, n)|
        (!prior_reads.contains_key(n.split('#').next().unwrap_or(""))).then_some(i)
    ).collect()
}

// Preserve legacy ordering without target HiFi. With target HiFi, direct evidence
// precedes panel heuristics, without treating either as a calibrated likelihood.
fn candidate_rank_key(short_score: f64, target_link: f64, combined: f64, joint: usize, has_target: bool) -> (i128, i128, i128, usize) {
    if has_target { (score_bucket(short_score), score_bucket(target_link), score_bucket(combined), joint) }
    else { (score_bucket(combined), 0, 0, joint) }
}

// Candidate order is descending by the complete reported ranking key.
fn best_ranked_circular(
    order: &[usize],
    rank_keys: &[(i128, i128, i128, usize)],
    all_major_circular: &[bool],
) -> Option<usize> {
    let best = *rank_keys.get(*order.first()?)?;
    order.iter().copied()
        .take_while(|&candidate| rank_keys[candidate] == best)
        .find(|&candidate| all_major_circular[candidate])
}

// Correlated counts and unequal detection mean this exploratory score is not a
// likelihood or molecule-frequency estimate. Count each candidate pairing once.
fn target_log_strength(pairings: &[Pairing], support: &BTreeMap<Pairing, BTreeMap<String, u64>>) -> f64 {
    let unique: BTreeSet<&Pairing> = pairings.iter().collect();
    if unique.is_empty() { return 0.0; }
    unique.iter().map(|p| (support.get(*p).and_then(|m| m.get("target")).copied().unwrap_or(0) as f64).ln_1p()).sum::<f64>() / unique.len() as f64
}

fn read_backed_score(pairings: &[Pairing], support: &BTreeMap<Pairing, BTreeMap<String, u64>>, samples: usize) -> f64 {
    if pairings.is_empty() || samples == 0 { return 0.0; }
    let unique: BTreeSet<&Pairing> = pairings.iter().collect();
    let count: usize = unique.iter().map(|p| support.get(*p).map_or(0, |m| m.values().filter(|&&n| n >= 3).count())).sum();
    count as f64 / (unique.len() * samples) as f64
}

// Stable normalization of heuristic scores. This does not calibrate them as probabilities.
fn score_bucket(score: f64) -> i128 {
    (score * 1e9).round() as i128
}

fn relative_weights(scores: &[f64]) -> Vec<f64> {
    let max = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !max.is_finite() { return vec![0.0; scores.len()]; }
    let mut weights: Vec<f64> = scores.iter().map(|s| (s - max).exp()).collect();
    let sum: f64 = weights.iter().sum();
    for w in &mut weights { *w /= sum; }
    weights
}

/// A configuration taken as the organelle's representative molecules (`configurations`):
/// its number, molecules of at least `pipeline::MIN_PIECE`, and every molecule as
/// (configuration walk name, sequence, circular).
struct Representative {
    configuration: usize,
    equally_ranked: usize,
    pieces: usize,
    molecules: Vec<(String, Vec<u8>, bool)>,
    /// Each molecule's walk of the de novo graph (the path= of its FASTA header), which
    /// `junction_support` places step by step.
    paths: Vec<String>,
    /// Set when the configuration is the one the reference panel supports best
    /// (`pan_posterior`), not one the ranking of the searched covers gave.
    panel: Option<PanChoice>,
}

/// How far the reference panel supports the configuration it chose.
struct PanChoice {
    /// Expected share of correctly joined anchor ends.
    expected_fraction: f64,
    /// Anchor ends with more than one bridge to take, and those the panel tells apart.
    open_ends: usize,
    decided_ends: usize,
    /// Configurations the reads and the panel rank as well.
    equally_good: u64,
}

/// The cover of a component that goes into the representative: the panel's where the panel
/// tells its bridges apart, else the one the search ranks first.
fn component_choice(c: &crate::linearize::ComponentReport) -> Option<(&crate::linearize::CoverReport, &'static str)> {
    match (&c.prior_cover, &c.best) {
        (Some(p), _) if p.decided_ends > 0 => Some((&p.cover, "pan_posterior")),
        (_, Some(best)) => Some((best, "reads_then_search_order")),
        _ => None,
    }
}

/// The panel's posterior as reported: the model's quantities, the closest relatives, the cover
/// taken and every bridge of an anchor end with more than one.
fn pan_posterior_report(
    g: &Graph,
    repeat: &[bool],
    walks: &[Vec<Oriented>],
    views: &[crate::linearize::BridgeView],
    post: &crate::pan_posterior::Posterior,
    cover: Option<&crate::linearize::PriorCover>,
) -> Value {
    let mut order: Vec<usize> = (0..post.runs.len()).collect();
    order.sort_by(|&a, &b| post.relative_weights[b].total_cmp(&post.relative_weights[a]).then(a.cmp(&b)));
    let closest: Vec<Value> = order
        .iter()
        .take(5)
        .map(|&r| json!({"run": post.runs[r], "weight": post.relative_weights[r]}))
        .collect();
    // the bridges the cover takes, from its molecules' paths
    let index: BTreeMap<&[Oriented], usize> = walks.iter().enumerate().map(|(i, w)| (w.as_slice(), i)).collect();
    let names: BTreeMap<&str, usize> = g.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    let mut taken: BTreeSet<usize> = BTreeSet::new();
    for m in cover.iter().flat_map(|c| &c.cover.molecules) {
        let steps: Vec<Oriented> = m
            .path
            .split_whitespace()
            .filter_map(|t| {
                let (name, sign) = t.split_at(t.len().checked_sub(1)?);
                Some((*names.get(name)?, sign == "+"))
            })
            .collect();
        let at: Vec<usize> = (0..steps.len()).filter(|&i| !repeat[steps[i].0]).collect();
        for (j, &i) in at.iter().enumerate() {
            let walk: Vec<Oriented> = match at.get(j + 1) {
                Some(&k) => steps[i..=k].to_vec(),
                None if m.circular => steps[i..].iter().chain(&steps[..=at[0]]).copied().collect(),
                None => continue,
            };
            let back: Vec<Oriented> = walk.iter().rev().map(|&o| flip(o)).collect();
            for w in [walk, back] {
                if let Some(&b) = index.get(w.as_slice()) {
                    taken.insert(b);
                }
            }
        }
    }
    let mut by_end: BTreeMap<Oriented, Vec<usize>> = BTreeMap::new();
    for (i, w) in walks.iter().enumerate() {
        by_end.entry(w[0]).or_default().push(i);
    }
    let mut junctions: Vec<Value> = Vec::new();
    for at in by_end.values().filter(|at| at.len() > 1) {
        for &i in at {
            junctions.push(json!({
                "bridge": walks[i].iter().map(|&o| g.label(o)).collect::<Vec<_>>().join(" "),
                "probability": post.probability[i], "relatives_share": post.votes[i], "species_frequency": post.frequency[i],
                "runs_holding": post.runs_holding[i], "runs_informative": post.runs_informative[i],
                "taken": taken.contains(&i), "reads": views[i].reads,
                "measured_by_reads": !(views[i].topological || views[i].weak)}));
        }
    }
    json!({
        "model": "The target's junctions are those of its closest relative in the panel unless they changed since; a changed junction is drawn from the species' frequency. Closest relative: posterior of each run from the target's alleles at the graph's variant sites (mismatch rate integrated under Jeffreys' prior). rho: probability that a junction is as the closest relative has it, the panel's own leave-one-out estimate. Probability of a bridge = rho * relatives_share + (1 - rho) * species_frequency. The cover taken maximizes the expected number of correctly joined anchor ends among the covers the target's reads rank alike (exact maximum-weight perfect matching of the anchor ends). No constant is fitted to results; the reads decide nothing between these configurations.",
        "panel_runs": post.runs.len(), "variant_sites_called": post.sites, "closest_relatives": closest,
        "junction_conservation_rho": post.rho, "rho_junctions": post.rho_junctions,
        "cover": cover.map(|c| json!({"anchor_ends": c.ends, "open_ends": c.open_ends, "ends_decided_by_panel": c.decided_ends,
            "expected_correct_ends": c.expected_correct_ends, "expected_correct_fraction": c.expected_correct_ends / c.ends.max(1) as f64,
            "expected_correct_fraction_of_open_ends": (c.open_ends > 0).then(|| (c.expected_correct_ends - (c.ends - c.open_ends) as f64) / c.open_ends as f64),
            "equally_good_configurations": c.equally_good, "matchings_examined": c.matchings_examined,
            "molecules": c.cover.molecules.len(), "copy_number_deviation": c.cover.copy_deviation})),
        "junctions": junctions,
    })
}

/// A repeat's copy entered from one step and left to another: (from, repeat, to), as the
/// lesser of it and its reverse.
type Pairing = ((String, bool), (String, bool), (String, bool));

fn pairings_of(steps: &[(String, bool)], circular: bool, repeats: &BTreeSet<String>) -> Vec<Pairing> {
    let n = steps.len();
    let flip = |s: &(String, bool)| (s.0.clone(), !s.1);
    (0..n)
        .filter(|&i| repeats.contains(&steps[i].0))
        .filter_map(|i| {
            let prev = if i > 0 { Some(&steps[i - 1]) } else { circular.then(|| &steps[n - 1]) }?;
            let next = if i + 1 < n { Some(&steps[i + 1]) } else { circular.then(|| &steps[0]) }?;
            let fwd = (prev.clone(), steps[i].clone(), next.clone());
            let rev = (flip(next), flip(&steps[i]), flip(prev));
            Some(fwd.min(rev))
        })
        .collect()
}

struct Prior {
    /// Reference runs (the first PanSN field of the walks).
    runs: usize,
    /// Each pairing: the runs that hold it, and the runs that hold its entry's flank at all.
    observed: BTreeMap<Pairing, (Vec<String>, Vec<String>)>,
    /// Each configuration: the sum of ln((runs with the pairing + 0.5) / (runs with its flank + 1))
    /// over its pairings.
    scores: Vec<f64>,
    /// Each configuration: the runs that hold every one of its pairings.
    runs_with_all: Vec<Vec<String>>,
}

/// Bases either side of a repeat that place a pairing on a reference walk.
const FLANK_K: usize = 31;

/// How often the reference walks hold each pairing: the entry's last `FLANK_K` bases followed,
/// at the distance the repeat's copy makes (within 5%, at least 20 bp: other individuals' copies differ
/// a little; 200 bp made both pairings of ZM4's 135 and 360 bp repeats "held by 8 of 8"), by the
/// exit's first `FLANK_K` bases, on either strand of any walk of a run.
fn reference_prior(
    asm: &Graph,
    index: &BTreeMap<&str, usize>,
    overlap: &BTreeMap<Edge, usize>,
    pairings: &[Vec<Pairing>],
    walks: &[(Vec<u8>, bool)],
    names: &[String],
) -> Prior {
    let run_of = |w: usize| names[w].split('#').next().unwrap_or("").to_string();
    let all_runs: BTreeSet<String> = (0..walks.len()).map(run_of).collect();
    let oriented = |s: &(String, bool)| index.get(s.0.as_str()).map(|&i| (i, s.1));
    // the probes: an entry's last bases and an exit's first, and the distance between them
    let distinct: BTreeSet<&Pairing> = pairings.iter().flatten().collect();
    let mut probes: BTreeMap<Vec<u8>, Vec<usize>> = BTreeMap::new();
    let mut plans: Vec<(&Pairing, usize, usize, usize, usize)> = Vec::new();
    for &p in &distinct {
        let (Some(a), Some(r), Some(b)) = (oriented(&p.0), oriented(&p.1), oriented(&p.2)) else {
            continue;
        };
        let (sa, sb) = (asm.oriented_seq(a), asm.oriented_seq(b));
        if sa.len() < FLANK_K || sb.len() < FLANK_K {
            continue;
        }
        let gap = asm.seqs[r.0].len() as i64
            - *overlap.get(&(a, r)).unwrap_or(&0) as i64
            - *overlap.get(&(r, b)).unwrap_or(&0) as i64;
        let (ia, ib) = (2 * plans.len(), 2 * plans.len() + 1);
        probes.entry(sa[sa.len() - FLANK_K..].to_ascii_uppercase()).or_default().push(ia);
        probes.entry(sb[..FLANK_K].to_ascii_uppercase()).or_default().push(ib);
        plans.push((p, ia, ib, gap.max(0) as usize, asm.seqs[r.0].len()));
    }
    let longest = plans.iter().map(|p| p.3).max().unwrap_or(0) + 2 * FLANK_K + 400;
    // where each probe lies: (walk, reverse strand?, position)
    let mut at: BTreeMap<usize, Vec<(usize, bool, usize)>> = BTreeMap::new();
    for (w, (seq, circular)) in walks.iter().enumerate() {
        for reverse in [false, true] {
            let mut s = if reverse { revcomp(seq) } else { seq.to_ascii_uppercase() };
            if *circular {
                let wrap: Vec<u8> = s.iter().cycle().take(longest.min(s.len())).copied().collect();
                s.extend(wrap);
            }
            for (pos, x) in s.windows(FLANK_K).enumerate() {
                for &id in probes.get(x).map(Vec::as_slice).unwrap_or(&[]) {
                    at.entry(id).or_default().push((w, reverse, pos));
                }
            }
        }
    }
    let mut observed: BTreeMap<Pairing, (Vec<String>, Vec<String>)> = BTreeMap::new();
    for &(p, ia, ib, gap, len) in &plans {
        let tol = 20.max(len / 20) as i64;
        let (ea, eb) = (at.get(&ia).cloned().unwrap_or_default(), at.get(&ib).cloned().unwrap_or_default());
        let mut with: BTreeSet<String> = BTreeSet::new();
        for &(w, rv, pa) in &ea {
            if eb.iter().any(|&(w2, rv2, pb)| {
                w2 == w && rv2 == rv && ((pb as i64 - (pa + FLANK_K) as i64) - gap as i64).abs() <= tol
            }) {
                with.insert(run_of(w));
            }
        }
        let flanked: BTreeSet<String> = ea.iter().map(|&(w, _, _)| run_of(w)).collect();
        observed.insert(p.clone(), (with.into_iter().collect(), flanked.into_iter().collect()));
    }
    let mut scores = Vec::new();
    let mut runs_with_all = Vec::new();
    for ps in pairings {
        let mut s = 0.0;
        let mut all: BTreeSet<String> = all_runs.clone();
        for p in ps {
            let (with, flanked) = observed.get(p).cloned().unwrap_or_default();
            if !flanked.is_empty() {
                s += ((with.len() as f64 + 0.5) / (flanked.len() as f64 + 1.0)).ln();
            }
            let with: BTreeSet<String> = with.into_iter().collect();
            all = all.intersection(&with).cloned().collect();
        }
        scores.push(s);
        runs_with_all.push(if ps.is_empty() { Vec::new() } else { all.into_iter().collect() });
    }
    Prior {
        runs: all_runs.len(),
        observed,
        scores,
        runs_with_all,
    }
}

// Keep graph uncertainty across manual pan merges and external graph imports.
fn independent_prior(w: &Walk, sample: &str) -> bool {
    w.trusted_prior && w.name.split('#').next() != Some(sample)
}

fn mark_paths_untrusted(text: &str) -> String {
    text.lines().map(|line| {
        let f: Vec<_> = line.split('\t').collect();
        if f.first() == Some(&"P") && !f.iter().any(|t| t.starts_with("up:")) {
            format!("{line}\tup:Z:unresolved\n")
        } else { format!("{line}\n") }
    }).collect()
}

/// The organelle's result as `ovasm run` gives it, at the top of the output: `<organelle>.gfa`
/// (the de novo organelle graph with its molecule paths) and `<organelle>.fasta` (its
/// molecules). A single linear molecule of the genome is first closed with read pairs (`close`)
/// when reads spell its join. It is complete as one circular molecule of at least
/// `pipeline::MIN_PIECE` from a graph without loose segment ends; otherwise every reason is
/// named. Whether the reads decide every repeat pairing is reported beside it (`decisive`):
/// short reads cannot decide a repeat longer than their fragments.
/// `individual.gfa` stays the graph for a species pan graph (reference intervals and de novo).
fn assembly_is_decisive(graph_solver_decisive: bool, k_attempt_accepted: bool) -> bool {
    graph_solver_decisive && k_attempt_accepted
}

fn should_evaluate_configurations(decisive: bool, major_pieces: usize) -> bool {
    !decisive && major_pieces > 0
}

/// Preserve a de novo standalone piece when the panel proposes to join it
/// across a repeat the library cannot span. The full panel walk remains a
/// configuration, while the primary FASTA preserves the observed pieces.
fn cuts_beside_unplaced_repeats(
    joins: &[crate::junction_support::Join],
    adopted: &BTreeSet<String>,
    unplaced: &BTreeSet<&str>,
    paths: &BTreeMap<&str, (&crate::junction_support::Molecule, &[crate::junction_support::Step])>,
) -> Vec<crate::junction_support::Join> {
    let mut cuts = Vec::new();
    for join in joins.iter().filter(|j| {
        j.class == "undetermined_long_repeat"
            && j.crossing_fragments == 0
            && j.expected == 0.0
            && adopted.contains(&j.molecule)
    }) {
        let mut cut_at = |y| {
            let mut cut = join.clone();
            cut.y = y;
            cut.class = "unsupported";
            cuts.push(cut);
        };
        for (anchor, boundary, before_repeat) in
            [(&join.left, join.x, true), (&join.right, join.y, false)]
        {
            let name = anchor.trim_end_matches(['+', '-']);
            if !unplaced.contains(name) {
                continue;
            }
            cut_at(boundary);
            // A direct edge at the other end may put the standalone sequence in
            // a different, ambiguous walk too. Retain the full native step.
            if let Some(&(molecule, steps)) = paths.get(join.molecule.as_str()) {
                if molecule.circular {
                    continue;
                }
                if let Some(step) = steps.iter().find(|step| {
                    let at = if before_repeat { step.end } else { step.start };
                    step.segment == name && step.forward == anchor.ends_with('+') && at == boundary
                }) {
                    let other = if before_repeat { step.start } else { step.end };
                    if other > 0 && other < molecule.sequence.len() {
                        cut_at(other);
                    }
                }
            }
        }
    }
    cuts.sort_by(|a, b| a.molecule.cmp(&b.molecule).then(a.y.cmp(&b.y)));
    cuts.dedup_by(|a, b| a.molecule == b.molecule && a.y == b.y);
    cuts
}

#[test]
fn a_panel_join_across_an_unspanned_repeat_keeps_native_piece_boundaries() {
    let join = crate::junction_support::Join {
        molecule: "representative".into(), left: "l-".into(), right: "r+".into(),
        repeat: vec!["repeat+".into()], x: 1500, y: 4000, repeat_bp: 2500,
        anchor_gap_bp: 2500, crossing_fragments: 0, expected: 0.0,
        p_at_most_observed: 1.0, class: "undetermined_long_repeat",
    };
    let adopted = BTreeSet::from(["representative".into()]);
    let molecule = crate::junction_support::Molecule {
        name: "representative".into(), sequence: vec![b'A'; 5000], circular: false, path: None,
    };
    let steps = [
        crate::junction_support::Step { segment: "l".into(), forward: false, start: 200, end: 1500 },
        crate::junction_support::Step { segment: "r".into(), forward: true, start: 4000, end: 4800 },
    ];
    let paths = BTreeMap::from([("representative", (&molecule, steps.as_slice()))]);
    let both = cuts_beside_unplaced_repeats(std::slice::from_ref(&join), &adopted,
        &BTreeSet::from(["l", "r"]), &paths);
    assert_eq!(both.iter().map(|j| j.y).collect::<Vec<_>>(), vec![200, 1500, 4000, 4800]);
    let spanned = crate::junction_support::Join { crossing_fragments: 1, ..join };
    assert!(cuts_beside_unplaced_repeats(&[spanned], &adopted, &BTreeSet::from(["r"]), &paths).is_empty());
}

fn final_outputs(
    dir: &Path,
    out: &Path,
    organelle: &str,
    de_novo: &Value,
    reads: &[PathBuf],
    walks: &[(Vec<u8>, bool)],
    walk_names: &[String],
    prior_reads: &BTreeMap<String, Vec<PathBuf>>,
    target_hifi: &[PathBuf],
    target_hifi_strength: bool,
    panel: &[crate::pan_posterior::PanelWalk],
) -> Result<Value> {
    let graph = dir.join("de-novo/organelle.gfa");
    let fasta = dir.join("de-novo/molecules.fasta");
    let (gfa_out, fasta_out) = (
        out.join(format!("{organelle}.gfa")),
        out.join(format!("{organelle}.fasta")),
    );
    let mut gfa_text = fs::read_to_string(&graph)?;
    let mut molecules = if fasta.exists() {
        read_fasta(&fasta)?
    } else {
        Vec::new()
    };
    let mut circular: Vec<bool> = molecules
        .iter()
        .map(|(h, _)| h.contains("circular=true"))
        .collect();
    let pieces: Vec<usize> = (0..molecules.len())
        .filter(|&i| molecules[i].1.len() as u64 >= pipeline::MIN_PIECE)
        .collect();
    let mut closure = Value::Null;
    let mut reference_fill = Value::Null;
    let mut reference_bp = 0usize;
    // a join made for the single linear molecule: (the molecule before it, the bases joined in,
    // the header's note, by read pairs?)
    // and the bases cut from its start and its end, for an overlap closure)
    let mut applied_join: Option<(Vec<u8>, Vec<u8>, String, bool, (usize, usize))> = None;
    if let [i] = pieces[..] {
        if !circular[i] {
            eprintln!("[ovasm] reconstruct {organelle}: closing the linear molecule with read pairs");
            let mut c = close::close(&molecules[i].1, reads)?;
            // the reads spell the join; else the pairs join the ends and a reference walk holds
            // sequence of their distance between them
            let mut join: Option<(Vec<u8>, &str, String, String)> = None;
            let mut trim = (0usize, 0usize);
            let mut overlap = None;
            if c.fill.is_some() {
                join = Some((
                    c.sequence.clone(),
                    "read_pairs",
                    String::new(),
                    format!("closed_by=read_pairs join_bp={} joining_pairs={}", c.sequence.len(), c.joining_pairs),
                ));
            } else if let Some(o) = c
                .gap_estimate
                .filter(|_| c.joining_pairs >= close::MIN_JOINING_PAIRS)
                .and_then(|gap| close::overlap_join(&molecules[i].1, gap))
            {
                // the start repeats the end around a homopolymer: cut, no bases added
                trim = (o.head, o.tail);
                overlap = Some(o);
                join = Some((
                    Vec::new(),
                    "read_pairs",
                    String::new(),
                    format!(
                        "closed_by=read_pairs_overlap overlap_bp={} overlap_units={} joining_pairs={} pair_gap_estimate={:.0}",
                        o.head + o.tail,
                        o.units,
                        c.joining_pairs,
                        c.gap_estimate.unwrap_or(0.0)
                    ),
                ));
            } else if let (true, Some(gap)) = (c.joining_pairs >= close::MIN_JOINING_PAIRS, c.gap_estimate) {
                if let Some(f) = close::reference_fill(&molecules[i].1, walks, gap) {
                    let source = &walk_names[f.walk];
                    join = Some((
                        f.sequence.clone(),
                        "reference_fill",
                        format!("\trf:Z:{source}"),
                        format!(
                            "closed_by=reference_fill reference_fill_bp={} reference_walk={source} reference_similarity={:.3} joining_pairs={} pair_gap_estimate={gap:.0}",
                            f.length, f.similarity, c.joining_pairs
                        ),
                    ));
                    reference_fill = json!({"walk": source, "reverse": f.reverse, "length": f.length,
                        "similarity": f.similarity, "candidates": f.candidates,
                        "runner_up": f.runner_up.map(|(w, s)| json!({"walk": walk_names[w], "similarity": s})),
                        "pair_gap_estimate": gap,
                        "basis": "the agreeing reference walk most like the individual (share of its sampled 31-mers); reference bases, not read evidence"});
                }
            }
            if let Some((fill, how, tags, note)) = join {
                match close_gfa(&gfa_text, &molecules[i].1, &fill, how, &tags, trim.0 + trim.1)? {
                    Some(t) => {
                        gfa_text = t;
                        if how == "reference_fill" {
                            reference_bp = fill.len();
                        }
                        applied_join = Some((molecules[i].1.clone(), fill.clone(), note.clone(), how == "read_pairs", trim));
                        let (h, s) = &mut molecules[i];
                        let end = s.len() - trim.1;
                        *s = s[trim.0..end].to_vec();
                        s.extend_from_slice(&fill);
                        let renamed = h
                            .split(' ')
                            .map(|w| {
                                if w == "circular=false" {
                                    "circular=true".to_string()
                                } else if w.starts_with("length=") {
                                    format!("length={}", s.len())
                                } else {
                                    w.to_string()
                                }
                            })
                            .collect::<Vec<_>>()
                            .join(" ");
                        *h = format!("{renamed} {note}");
                        circular[i] = true;
                    }
                    None => {
                        c.fill = None;
                        reference_fill = Value::Null;
                        c.stopped = Some("no P walk of the organelle graph spells the molecule".into());
                    }
                }
            }
            closure = serde_json::to_value(&c)?;
            if let Some(o) = overlap.filter(|_| circular[i]) {
                closure["overlap"] = serde_json::to_value(o)?;
            }
        }
    }
    fs::write(&gfa_out, &gfa_text)?;
    if !molecules.is_empty() {
        let mut text = String::new();
        for (h, s) in &molecules {
            writeln!(text, ">{h}")?;
            for chunk in s.chunks(80) {
                writeln!(text, "{}", std::str::from_utf8(chunk)?)?;
            }
        }
        fs::write(&fasta_out, text)?;
    }
    let solver_decisive = de_novo["decisive"].as_bool().unwrap_or(false);
    let k_accepted = de_novo["k_accepted"].as_bool().unwrap_or(false);
    let decisive = assembly_is_decisive(solver_decisive, k_accepted);
    let loose = dead_ends(&parse_gfa(&gfa_out)?);
    let mut reasons = Vec::new();
    if !k_accepted {
        reasons.push("no short-read k attempt met its assembly acceptance and read-covered reference retry floor".to_string());
    }
    if pieces.len() != 1 {
        reasons.push(format!(
            "{} molecules of at least {} bp",
            pieces.len(),
            pipeline::MIN_PIECE
        ));
    }
    if pieces.iter().any(|&i| !circular[i]) {
        reasons.push("the molecule is linear".to_string());
    }
    if loose > 0 {
        reasons.push(format!("{loose} loose segment ends in the organelle graph"));
    }
    // The molecules must be the organelle's: where the target is too shallow to assemble, the
    // reads it recruited through the reference's stretches of the other organelle (a
    // mitochondrion's plastid-derived sequence) assemble the other organelle instead (rice
    // SAMEA115396709 at 15x of mitochondrion: 96 kb of plastid). Genes of the land-plant panel
    // on all molecules: at least `OTHER_ORGANELLE_GENES` of the other organelle and twice the
    // target's fail the reconstruction.
    let (target_genes, other_genes) = pipeline::organelle_genes(organelle, molecules.iter().map(|m| m.1.as_slice()))?;
    let other_organelle = pipeline::is_other_organelle(target_genes, other_genes);
    if other_organelle {
        reasons.push(format!(
            "the molecules hold {other_genes} genes of the other organelle and {target_genes} of the {organelle}: the {organelle} did not assemble"
        ));
    }
    let status = match (reasons.is_empty(), reference_bp) {
        _ if other_organelle => "failed_other_organelle",
        // no k gave molecules explaining half of their graph (the k ladder's acceptance): the
        // run itself calls the assembly NOT TRUSTWORTHY, so it is not the organelle's result
        _ if !k_accepted => "failed_untrustworthy",
        (false, _) => "incomplete",
        (true, 0) => "complete",
        // closed, but with bases a reference walk holds, not the reads
        (true, _) => "complete_with_reference_fill",
    };
    // the reads leave the configuration open: every one the graph allows
    let (configurations_found, chosen) = if should_evaluate_configurations(decisive, pieces.len()) {
        configurations(dir, out, organelle, &gfa_out, walks, walk_names, prior_reads, target_hifi, target_hifi_strength, panel)?
    } else {
        (Value::Null, None)
    };
    let was_incomplete = status == "incomplete" || status.starts_with("failed_");
    let mut status = status.to_string();
    if !decisive && !was_incomplete {
        status = if reference_bp == 0 { "closed_configuration_uncertain" } else { "closed_reference_fill_configuration_uncertain" }.to_string();
        reasons.push("the graph is closed but target reads do not resolve its configuration".to_string());
    }
    let mut representative = Value::Null;
    let (mut lengths, mut circular) = (molecules.iter().map(|m| m.1.len()).collect::<Vec<_>>(), circular);
    // A configuration of circular molecules, when the reads leave one open, is the representative:
    // as `run` gives a circle for a molecule of the graph, not the linear walk that ends on short
    // tips beside a repeat (ZM4: two dead-end tips of 177 and 168 bp at its 360 bp repeat).
    // Keep a read-pair or reference-filled closure intact. The candidate enumeration is
    // reported for closed but unresolved graphs, without replacing their sequence.
    // The configuration the reference panel supports best is the representative of a closed
    // graph too: the de novo molecule there is the first cover a search found among covers the
    // reads rank alike (a held-out Arabidopsis panel of 48: 38% of the junctions the emitted
    // molecules made were not the individual's, against 2.4% of the panel's), and the panel's
    // cover is built from the same graph, sequence for sequence. Where the graph stops at two ends the panel's
    // molecule is linear between them, as the de novo molecule was before read pairs joined
    // its ends: the same join closes it (it lies between the same two ends). A reference-filled
    // closure is kept as it is, and so is any result whose join does not fit the panel's
    // molecule.
    let mut join_note = String::new();
    let chosen = match chosen {
        Some(mut r) if r.panel.is_some() => {
            let major: Vec<usize> = (0..r.molecules.len()).filter(|&i| r.molecules[i].1.len() as u64 >= pipeline::MIN_PIECE).collect();
            let linear: Vec<usize> = major.iter().copied().filter(|&i| !r.molecules[i].2).collect();
            match (&applied_join, linear.as_slice()) {
                (None, _) => Some(r),
                (Some((before, fill, note, true, trim)), [i]) if major.len() == 1 => {
                    // an overlap closure cuts bases at both ends: those must be the de novo molecule's too
                    let k = (31 + trim.0.max(trim.1)).min(before.len());
                    let same = |s: &[u8]| s.len() >= k && s[..k] == before[..k] && s[s.len() - k..] == before[before.len() - k..];
                    let seq = r.molecules[*i].1.clone();
                    let turned = revcomp(&seq);
                    match if same(&seq) { Some(seq) } else if same(&turned) { Some(turned) } else { None } {
                        Some(joined) => {
                            let mut joined = joined[trim.0..joined.len() - trim.1].to_vec();
                            joined.extend_from_slice(fill);
                            r.molecules[*i].1 = joined;
                            r.molecules[*i].2 = true;
                            join_note = format!(" {note}");
                            Some(r)
                        }
                        None => None,
                    }
                }
                _ => None,
            }
        }
        other => other.filter(|_| was_incomplete),
    };
    if let Some(r) = chosen.as_ref() {
        let total = configurations_found["configurations"].as_u64().unwrap_or(0);
        let by_panel = r.panel.as_ref().map(|p| {
            format!(
                " expected_junction_accuracy={:.3} open_junction_ends={} panel_decided_ends={}{join_note}",
                p.expected_fraction, p.open_ends, p.decided_ends
            )
        });
        let mut text = String::new();
        for (i, (name, seq, circ)) in r.molecules.iter().enumerate() {
            let unplaced = (seq.len() as u64) < pipeline::MIN_PIECE;
            writeln!(
                text,
                ">{name} circular={circ} length={} path={} configuration={} of={total} chosen_by={} reads_decide=false{}{}",
                seq.len(),
                r.paths.get(i).map_or("", String::as_str),
                r.configuration,
                if by_panel.is_some() { "pan_posterior" } else { "reported_configuration_ranking" },
                by_panel.as_deref().unwrap_or(""),
                if unplaced { " unplaced=true" } else { "" }
            )?;
            for chunk in seq.chunks(80) {
                writeln!(text, "{}", std::str::from_utf8(chunk)?)?;
            }
        }
        fs::write(&fasta_out, text)?;
        lengths = r.molecules.iter().map(|m| m.1.len()).collect();
        circular = r.molecules.iter().map(|m| m.2).collect();
        let small = r.molecules.iter().filter(|m| (m.1.len() as u64) < pipeline::MIN_PIECE).count();
        let earlier = std::mem::take(&mut reasons);
        reasons = vec![match &r.panel {
            Some(p) => format!(
                "the reads leave the repeat pairings open: configuration {} of {total} ({} molecules), the one the reference panel supports best among those the reads rank alike, is the representative (expected share of correctly joined anchor ends {:.3}; the panel tells the bridges apart at {} of {} open ends; {} configurations rank as well); all are in {organelle}.configurations.fasta",
                r.configuration, r.pieces, p.expected_fraction, p.decided_ends, p.open_ends, p.equally_good
            ),
            None => format!(
                "the reads leave the repeat pairings open: configuration {} of {total}, tied for the best reported configuration ranking ({} molecules), is the representative; {} candidates share that score and tiebreak; all are in {organelle}.configurations.fasta",
                r.configuration, r.pieces, r.equally_ranked
            ),
        }];
        if small > 0 {
            reasons.push(format!("{small} piece(s) under {} bp not placed: the graph's short dead-end tips", pipeline::MIN_PIECE));
        }
        if !k_accepted {
            reasons.push("no short-read k attempt met its assembly acceptance and read-covered reference retry floor".to_string());
        }
        let closed = r.molecules.iter().filter(|m| m.1.len() as u64 >= pipeline::MIN_PIECE).all(|m| m.2);
        status = match (&r.panel, closed) {
            (Some(_), true) => "pan_configuration_chosen",
            // the graph stops at ends no bridge leaves and no read pair joins: the panel's
            // molecule is as incomplete as the de novo one, for the same reasons
            (Some(_), false) => {
                for reason in earlier {
                    if !reasons.contains(&reason) {
                        reasons.push(reason);
                    }
                }
                "incomplete"
            }
            (None, _) => "circular_configuration_chosen",
        }
        .to_string();
        representative = match &r.panel {
            Some(p) => json!({"configuration": r.configuration, "circular_molecules": r.pieces, "equally_ranked_candidates": r.equally_ranked,
                "chosen_by": "pan_posterior: the configuration the reference panel supports best among those the target's reads rank alike",
                "expected_junction_accuracy": p.expected_fraction, "open_junction_ends": p.open_ends, "panel_decided_ends": p.decided_ends,
                "replaced_closed_de_novo_molecule": !was_incomplete}),
            None => json!({"configuration": r.configuration, "circular_molecules": r.pieces, "equally_ranked_candidates": r.equally_ranked,
                "chosen_by": "best reported configuration ranking, with circular major molecules"}),
        };
    }
    // Every join a molecule makes through a repeat must be crossed by the target's own reads
    // when its library could cross it (`junction_support`); a join they could cross and do not
    // is cut, one they cannot reach is reported as undetermined, and segments whose depth says
    // more (or fewer) copies than the walk visits are reported.
    let assembly_gfa = de_novo_graph(&dir.join("de-novo"));
    let junctions = if fasta_out.exists() && assembly_gfa.exists() {
        use crate::junction_support as js;
        let records = read_fasta(&fasta_out)?;
        let molecules: Vec<js::Molecule> = records
            .iter()
            .map(|(h, s)| js::Molecule {
                name: h.split(' ').next().unwrap_or("").to_string(),
                sequence: s.clone(),
                circular: h.split(' ').any(|w| w == "circular=true"),
                path: js::header_path(h),
            })
            .collect();
        let segs = js::read_segments(&assembly_gfa)?;
        // the other organelle's reference: segments sharing its sequence take its reads too
        let other = if organelle == "mitochondrion" { "plastid" } else { "mitochondrion" };
        let other_reference = out.join("reference").join(format!("{other}.fasta"));
        let other_sequences: Vec<Vec<u8>> = if other_reference.exists() {
            read_fasta(&other_reference)?.into_iter().map(|(_, s)| s.to_ascii_uppercase()).collect()
        } else {
            Vec::new()
        };
        let (mut report, all_steps) = js::analyse(&molecules, &segs, reads, &other_sequences)?;
        // the panel's view of each join: its bridge from the left anchor to the right one, read
        // either way, in the panel report of the configurations
        let pan = &configurations_found["pan_posterior"];
        let mode = js::panel_mode(pan.is_object(), pan["panel_runs"].as_u64().unwrap_or(0));
        if mode == js::PanelMode::NoUsableRuns {
            eprintln!("[ovasm] reconstruct {organelle}: WARNING no run of the panel is usable evidence (a panel graph merged before source boundaries were recorded?): no join is attributed to the panel; merge the panel again with `ovasm pan merge` of this version");
        }
        let flip_name = |s: &str| -> String {
            let (n, o) = s.split_at(s.len().saturating_sub(1));
            format!("{n}{}", if o == "+" { "-" } else { "+" })
        };
        let mut bridge_p: BTreeMap<(String, String), (f64, bool, bool)> = BTreeMap::new();
        for b in pan["junctions"].as_array().into_iter().flatten() {
            let steps: Vec<&str> = b["bridge"].as_str().unwrap_or("").split_whitespace().collect();
            let (Some(first), Some(last)) = (steps.first(), steps.last()) else { continue };
            let v = (
                b["probability"].as_f64().unwrap_or(f64::NAN),
                b["runs_informative"].as_u64().unwrap_or(0) > 0,
                b["taken"].as_bool().unwrap_or(false),
            );
            for key in [(first.to_string(), last.to_string()), (flip_name(last), flip_name(first))] {
                let e = bridge_p.entry(key).or_insert(v);
                if (v.2 && !e.2) || (v.2 == e.2 && v.0 > e.0) {
                    *e = v;
                }
            }
        }
        let adopted: BTreeSet<String> = records
            .iter()
            .filter(|(h, _)| h.split(' ').any(|w| w == "chosen_by=pan_posterior"))
            .map(|(h, _)| h.split(' ').next().unwrap_or("").to_string())
            .collect();
        let short = |s: &str| s.rsplit('.').next().unwrap_or(s).to_string();
        // every pairing the graph allows at each anchor end with more than one (the panel
        // report's bridges, taken or not), crossed by the target's reads and pairs against what
        // its library gives: which repeats rearrange shows across a population (`pan cohort`
        // keys the rows by panel segments), and whether a join the reads do not cross is crossed
        // another way (`require_alternative`)
        let pairings = {
            let mut bridges: Vec<Vec<(String, bool)>> = Vec::new();
            let mut meta: Vec<&Value> = Vec::new();
            for b in pan["junctions"].as_array().into_iter().flatten() {
                let steps: Option<Vec<(String, bool)>> = b["bridge"]
                    .as_str()
                    .unwrap_or("")
                    .split_whitespace()
                    .map(|t| {
                        let (n, o) = t.split_at(t.len().checked_sub(1)?);
                        let n = if segs.contains_key(n) { n.to_string() } else { short(n) };
                        match o {
                            "+" => Some((n, true)),
                            "-" => Some((n, false)),
                            _ => None,
                        }
                    })
                    .collect();
                if let Some(s) = steps {
                    bridges.push(s);
                    meta.push(b);
                }
            }
            let overlaps = js::read_overlaps(&assembly_gfa)?;
            let pairings = js::pairing_support(&bridges, &segs, &overlaps, reads, &report)?;
            let mut t = String::from("left\trepeat\tright\trepeat_bp\tanchor_gap_bp\treads_crossing\tpairs_crossing\tcrossing_fragments\texpected\tp_at_most_observed\tclass\tpanel_probability\truns_holding\truns_informative\tpanel_takes\n");
            for x in &pairings {
                let b = meta[x.bridge];
                writeln!(t, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.3e}\t{}\t{:.4}\t{}\t{}\t{}", x.left, x.repeat.join(","), x.right, x.repeat_bp, x.anchor_gap_bp, x.reads_crossing, x.pairs_crossing, x.crossing_fragments, x.expected, x.p_at_most_observed, x.class,
                    b["probability"].as_f64().unwrap_or(f64::NAN), b["runs_holding"], b["runs_informative"], if b["taken"] == true { "yes" } else { "no" })?;
            }
            fs::write(dir.join("pairings.tsv"), t)?;
            pairings
        };
        // without a panel no other pairing is listed: the joins are cut as the reads alone say
        if mode != js::PanelMode::NoPanel {
            js::require_alternative(&mut report, &pairings);
        }
        let mut tsv = String::from("molecule\tleft\trepeat\tright\tx\ty\trepeat_bp\tcrossing_fragments\texpected\tp_at_most_observed\tclass\tpanel_probability\tpanel_takes\tsource\tanchor_gap_bp\n");
        let mut sources: BTreeMap<&str, usize> = BTreeMap::new();
        for j in &report.joins {
            let p = bridge_p.get(&(short(&j.left), short(&j.right))).copied();
            let source = js::join_source(j.class, p, adopted.contains(&j.molecule), mode);
            *sources.entry(source).or_default() += 1;
            writeln!(tsv, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.3e}\t{}\t{}\t{}\t{}\t{}", j.molecule, j.left, j.repeat.join(","), j.right, j.x, j.y, j.repeat_bp, j.crossing_fragments, j.expected, j.p_at_most_observed, j.class,
                p.map_or("NA".to_string(), |x| format!("{:.4}", x.0)), p.map_or("NA", |x| if x.2 { "yes" } else { "no" }), source, j.anchor_gap_bp)?;
        }
        fs::write(dir.join("junctions.tsv"), tsv)?;
        // reads layer: the molecules cut at every join the target's reads do not decide
        let headers_all: BTreeMap<String, String> = records
            .iter()
            .map(|(h, _)| (h.split(' ').next().unwrap_or("").to_string(), h.clone()))
            .collect();
        let reads_joins: Vec<js::Join> = report
            .joins
            .iter()
            .cloned()
            .map(|mut j| {
                if j.class != "supported" {
                    j.class = "unsupported";
                }
                j
            })
            .collect();
        // each piece's walk, in the order `cut` gives the pieces (molecule by molecule)
        let piece_walks: Vec<String> = molecules
            .iter()
            .zip(&all_steps)
            .flat_map(|(m, st)| {
                let p = js::piece_paths(m, st, &reads_joins);
                if p.is_empty() { vec![String::new(); js::cut(std::slice::from_ref(m), &reads_joins).len()] } else { p }
            })
            .collect();
        let mut reads_text = String::new();
        for (k, (name, seq, circ, note)) in js::cut(&molecules, &reads_joins).iter().enumerate() {
            let parent = &headers_all[name.rsplit_once(".j").map_or(name.as_str(), |p| p.0)];
            let rest: Vec<&str> = parent
                .split(' ')
                .skip(1)
                .filter(|w| !w.starts_with("circular=") && !w.starts_with("length=") && !w.starts_with("path=") && !w.starts_with("chosen_by="))
                .collect();
            let note = note.replace("cut_at=unsupported_join", "cut_at=join_not_decided_by_reads");
            let walk = piece_walks.get(k).filter(|w| !w.is_empty()).map_or(String::new(), |w| format!(" path={w}"));
            writeln!(reads_text, ">{name} circular={circ} length={}{walk} layer=reads {} {note}", seq.len(), rest.join(" "))?;
            for chunk in seq.chunks(80) {
                writeln!(reads_text, "{}", std::str::from_utf8(chunk)?)?;
            }
        }
        fs::write(out.join(format!("{organelle}.reads.fasta")), reads_text)?;
        let mut ctsv = String::from("segment\tlength\tdepth\tcopy_estimate\tci95_low\tci95_high\tvisits\tclass\n");
        for c in &report.copies {
            writeln!(ctsv, "{}\t{}\t{:.1}\t{:.2}\t{:.2}\t{:.2}\t{}\t{}", c.segment, c.length, c.depth, c.copy_estimate, c.copy_ci95.0, c.copy_ci95.1, c.visits, c.class)?;
        }
        fs::write(dir.join("copy_numbers.tsv"), ctsv)?;
        eprintln!(
            "[ovasm] reconstruct {organelle}: joins through repeats {} supported, {} unsupported (cut: the reads cross another pairing there), {} undetermined (too few reads cross, none another way), {} undetermined (repeat beyond the library); segments under-traversed {}, over-traversed {}",
            report.supported, report.unsupported, report.undetermined_low_support, report.undetermined_long_repeat, report.under_traversed, report.over_traversed
        );
        let panel_cuts = if organelle == "mitochondrion" && k_accepted && !adopted.is_empty() {
            let native: Value = serde_json::from_reader(fs::File::open(dir.join("de-novo/linearization.json"))?)?;
            let unplaced = native["components"].as_array().into_iter().flatten()
                .filter(|c| c["ranking_model"] == "unplaced_repeat")
                .filter_map(|c| c["anchors"][0].as_str())
                .collect();
            let paths = molecules.iter().zip(&all_steps).map(|(molecule, steps)| {
                (molecule.name.as_str(), (molecule, steps.as_slice()))
            }).collect();
            cuts_beside_unplaced_repeats(&report.joins, &adopted, &unplaced, &paths)
        } else {
            Vec::new()
        };
        if report.unsupported > 0 || !panel_cuts.is_empty() {
            let headers: BTreeMap<String, String> = records
                .iter()
                .map(|(h, _)| (h.split(' ').next().unwrap_or("").to_string(), h.clone()))
                .collect();
            let cuts: Vec<_> = report.joins.iter().chain(&panel_cuts).cloned().collect();
            let pieces = js::cut(&molecules, &cuts);
            let final_paths: Vec<_> = molecules.iter().zip(&all_steps).flat_map(|(m, st)| {
                let paths = js::piece_paths(m, st, &cuts);
                if paths.is_empty() {
                    vec![String::new(); js::cut(std::slice::from_ref(m), &cuts).len()]
                } else {
                    paths
                }
            }).collect();
            let split_by_panel: BTreeSet<_> = panel_cuts.iter().map(|j| j.molecule.as_str()).collect();
            let mut text = String::new();
            for (i, (name, seq, circ, note)) in pieces.iter().enumerate() {
                let header = if note.is_empty() {
                    headers[name].clone()
                } else {
                    let original = name.rsplit_once(".j").map_or(name.as_str(), |p| p.0);
                    let parent = &headers[original];
                    let rest: Vec<&str> = parent
                        .split(' ')
                        .skip(1)
                        .filter(|w| !w.starts_with("circular=") && !w.starts_with("length=") && !w.starts_with("path="))
                        .collect();
                    let note = if split_by_panel.contains(original) {
                        note.replace("cut_at=unsupported_join", "cut_at=unverified_placement_or_unsupported_join")
                    } else {
                        note.clone()
                    };
                    let walk = if split_by_panel.contains(original) {
                        final_paths.get(i).filter(|w| !w.is_empty())
                            .map_or(String::new(), |w| format!(" path={w}"))
                    } else {
                        String::new()
                    };
                    format!("{name} circular={circ} length={}{walk} {} {note}", seq.len(), rest.join(" "))
                };
                writeln!(text, ">{header}")?;
                for chunk in seq.chunks(80) {
                    writeln!(text, "{}", std::str::from_utf8(chunk)?)?;
                }
            }
            fs::write(&fasta_out, text)?;
            lengths = pieces.iter().map(|p| p.1.len()).collect();
            circular = pieces.iter().map(|p| p.2).collect();
            status = "incomplete".to_string();
            if report.unsupported > 0 {
                reasons.push(format!(
                    "{} join(s) through repeats that the target's reads could cross but do not: the molecule is cut there",
                    report.unsupported
                ));
            }
            if !panel_cuts.is_empty() {
                reasons.push("standalone de novo pieces embedded by the panel across unspanned repeats are split at their native boundaries".to_string());
            }
        }
        if report.undetermined_long_repeat > 0 {
            reasons.push(format!(
                "{} join(s) through repeats longer than the read library spans: their pairing is undetermined",
                report.undetermined_long_repeat
            ));
        }
        if report.under_traversed + report.over_traversed + report.uncertain_copy_calls > 0 {
            reasons.push(format!(
                "{} segment(s) visited fewer and {} more times than their read depth says; {} more whose depth suggests a different copy number without settling it",
                report.under_traversed, report.over_traversed, report.uncertain_copy_calls
            ));
        }
        let mut value = serde_json::to_value(&report)?;
        value["sources"] = json!(sources);
        value["panel_mode"] = json!(mode);
        value["reads_layer_fasta"] = json!(out.join(format!("{organelle}.reads.fasta")));
        if !panel_cuts.is_empty() {
            value["native_unplaced_piece_cuts"] = json!(panel_cuts.iter().map(|j| {
                json!({"molecule": j.molecule, "left": j.left, "right": j.right, "cut_at": j.y})
            }).collect::<Vec<_>>());
        }
        value
    } else {
        Value::Null
    };
    // A plastid the reads leave in pieces: laid onto the panel walk most like it, the walk's
    // bases between them (`close::panel_scaffold`). The reads layer keeps the pieces; the joins
    // across the walk's bases are the panel's (junctions.tsv source=panel, scaffold.tsv).
    let mut scaffold = Value::Null;
    if organelle == "plastid" && fasta_out.exists() && !status.starts_with("failed_") {
        // the pieces the reads decided (the reads layer, cut at every join they do not
        // decide), else the final molecules
        let reads_layer = out.join(format!("{organelle}.reads.fasta"));
        let records = read_fasta(if reads_layer.exists() { &reads_layer } else { &fasta_out })?;
        let big: Vec<&(String, Vec<u8>)> = records.iter().filter(|(_, s)| s.len() as u64 >= pipeline::MIN_PIECE).collect();
        if big.len() >= 2 && !big.iter().any(|(h, _)| h.split(' ').any(|w| w == "circular=true")) {
            let seqs: Vec<Vec<u8>> = big.iter().map(|(_, s)| s.clone()).collect();
            // the reference walks, and the panel runs' walks (a merged panel's P lines; the
            // reference walks can be empty where they are)
            let mut cand: Vec<(Vec<u8>, bool)> = walks.to_vec();
            let mut cand_names: Vec<String> = walk_names.to_vec();
            for w in panel {
                cand.push((w.sequence.clone(), w.circular));
                cand_names.push(w.run.clone());
            }
            eprintln!("[ovasm] reconstruct {organelle}: {} pieces the reads decided; laying them onto {} reference and panel walks", seqs.len(), cand.len());
            if let Some(sc) = crate::close::panel_scaffold(&seqs, &cand) {
                let name = |i: usize| big[i].0.split(' ').next().unwrap_or("").to_string();
                // the path step a piece ends (or starts) with, read the way it was placed
                let end_step = |i: usize, reverse: bool, last: bool| -> String {
                    let steps: Vec<String> = crate::junction_support::header_path(&big[i].0)
                        .unwrap_or_default()
                        .into_iter()
                        .map(|(s, f)| format!("{s}{}", if f { '+' } else { '-' }))
                        .collect();
                    let flip = |s: &str| {
                        let (n, o) = s.split_at(s.len().saturating_sub(1));
                        format!("{n}{}", if o == "+" { '-' } else { '+' })
                    };
                    match (reverse, last) {
                        (false, true) => steps.last().cloned(),
                        (false, false) => steps.first().cloned(),
                        (true, true) => steps.first().map(|s| flip(s)),
                        (true, false) => steps.last().map(|s| flip(s)),
                    }
                    .unwrap_or_else(|| name(i))
                };
                let walk_name = cand_names.get(sc.walk).cloned().unwrap_or_default();
                let mut fa = format!(
                    ">scaffold.1 circular=true length={} closed_by=panel_scaffold panel_walk={walk_name} panel_similarity={:.4} pieces_placed={}/{} panel_fill_bp={} inverted_copy_bp={} panel_joins={}\n",
                    sc.sequence.len(), sc.similarity, seqs.len() - sc.unplaced.len(), seqs.len(), sc.fill_bp, sc.mirrored_bp, sc.gaps.len()
                );
                for chunk in sc.sequence.chunks(80) {
                    writeln!(fa, "{}", std::str::from_utf8(chunk)?)?;
                }
                fs::write(&fasta_out, fa)?;
                let jt = dir.join("junctions.tsv");
                let mut jtext = if jt.exists() {
                    fs::read_to_string(&jt)?
                } else {
                    String::from("molecule\tleft\trepeat\tright\tx\ty\trepeat_bp\tcrossing_fragments\texpected\tp_at_most_observed\tclass\tpanel_probability\tpanel_takes\tsource\tanchor_gap_bp\n")
                };
                let mut st = String::from("gap\tleft_piece\tleft\tright_piece\tright\tscaffold_start\tbp\tfilled_with\twalk\twalk_start\n");
                for (k, g) in sc.gaps.iter().enumerate() {
                    let (a, b) = (&sc.placements[g.after], &sc.placements[g.before]);
                    let (left, right) = (end_step(a.piece, a.reverse, true), end_step(b.piece, b.reverse, false));
                    writeln!(jtext, "scaffold.1\t{left}\t-\t{right}\t{}\t{}\t{}\t0\tNA\tNA\tpanel_scaffold\tNA\tyes\tpanel\tNA", g.start, g.start + g.length, g.length)?;
                    writeln!(st, "{k}\t{}\t{left}\t{}\t{right}\t{}\t{}\t{}\t{walk_name}\t{}", name(a.piece), name(b.piece), g.start, g.length, if g.mirrored { "inverted_copy" } else { "panel_walk" }, g.walk_start)?;
                }
                fs::write(&jt, jtext)?;
                fs::write(dir.join("scaffold.tsv"), st)?;
                eprintln!(
                    "[ovasm] reconstruct {organelle}: {} pieces laid onto panel walk {walk_name} (similarity {:.3}): one circle of {} bp; {} bp the walk's, {} bp the individual's inverted copy, in {} gap(s)",
                    seqs.len() - sc.unplaced.len(), sc.similarity, sc.sequence.len(), sc.fill_bp, sc.mirrored_bp, sc.gaps.len()
                );
                reasons.push(format!("pieces laid onto the panel walk most like them: {} bp are the walk's, not the reads', and {} bp copy the individual's own inverted repeat, in {} gap(s)", sc.fill_bp, sc.mirrored_bp, sc.gaps.len()));
                lengths = vec![sc.sequence.len()];
                circular = vec![true];
                reference_bp += sc.fill_bp;
                status = "panel_scaffold".to_string();
                scaffold = serde_json::to_value(&sc)?;
                scaffold["walk_name"] = json!(walk_name);
                scaffold["piece_names"] = json!((0..seqs.len()).map(name).collect::<Vec<_>>());
            }
        }
    }
    // stretches whose length the reads do not fix (collapsed tandem arrays, microsatellites)
    let uncertain = if fasta_out.exists() {
        let final_molecules: Vec<(String, Vec<u8>, bool)> = read_fasta(&fasta_out)?
            .into_iter()
            .map(|(h, s)| (h.split(' ').next().unwrap_or("").to_string(), s, h.contains("circular=true")))
            .collect();
        let u = crate::uncertain::run(&final_molecules, reads, pipeline::MIN_PIECE as usize, dir)?;
        eprintln!("[ovasm] reconstruct {organelle}: {} stretch(es) of uncertain length", u["marked"]);
        u
    } else {
        Value::Null
    };
    if uncertain["marked"].as_u64().unwrap_or(0) > 0 {
        if status == "complete" {
            status = "closed_length_uncertain".to_string();
        } else if status == "closed_configuration_uncertain" {
            status = "closed_configuration_and_length_uncertain".to_string();
        } else if status == "pan_configuration_chosen" {
            status = "pan_configuration_chosen_length_uncertain".to_string();
        }
        reasons.push("reads do not establish lengths of all repeat regions".to_string());
        // Keep uncertainty when a FASTA, rather than its JSON sidecar, is passed to
        // an external pan builder. No sequence bases or ordering are changed.
        let text = fs::read_to_string(&fasta_out)?;
        let annotated = text.lines().map(|line| {
            if line.starts_with('>') && !line.split_whitespace().any(|f| f == "length_uncertain=true") {
                format!("{line} length_uncertain=true\n")
            } else { format!("{line}\n") }
        }).collect::<String>();
        fs::write(&fasta_out, annotated)?;
    }
    if status != "complete" || !decisive {
        let text = fs::read_to_string(&gfa_out)?;
        fs::write(&gfa_out, mark_paths_untrusted(&text))?;
    }
    // A failed reconstruction delivers no sequence as the organelle's: its molecules (and the
    // reads layer's and the configurations') are kept beside, as `*.failed.fasta`, for
    // inspection only (rice SAMEA115396709 at 15x: 21 kb of plastid among them).
    let failed = status.starts_with("failed_");
    let mut withheld = Vec::new();
    if failed {
        for (from, to) in [
            (fasta_out.clone(), out.join(format!("{organelle}.failed.fasta"))),
            (out.join(format!("{organelle}.reads.fasta")), out.join(format!("{organelle}.reads.failed.fasta"))),
            (
                out.join(format!("{organelle}.configurations.fasta")),
                out.join(format!("{organelle}.configurations.failed.fasta")),
            ),
        ] {
            if from.exists() {
                fs::rename(&from, &to)?;
                withheld.push(to);
            }
        }
        eprintln!("[ovasm] reconstruct {organelle}: FAILED ({status}); its sequences are withheld as *.failed.fasta");
    }
    Ok(json!({"gfa": gfa_out, "fasta": (!molecules.is_empty() && !failed).then_some(fasta_out),
        "withheld_fasta": withheld,
        "molecules": lengths.len(), "lengths": lengths, "circular": circular,
        "pieces_of_at_least_1kb": pieces.len(), "closure": closure,
        "reference_fill": reference_fill, "reference_fill_bp": reference_bp, "panel_scaffold": scaffold,
        "configurations": configurations_found, "representative": representative,
        "uncertain_regions": uncertain,
        "junctions": junctions,
        "graph_loose_ends": loose, "status": status,
        "reasons": reasons, "decisive": decisive, "graph_solver_decisive": solver_decisive, "k_attempt_accepted": k_accepted,
        "repeats": if decisive {"every pairing decided by reads"} else {
            "some repeat pairings not decided by reads (a repeat longer than the fragments, or too few spanning reads): the molecule is one configuration the graph allows"}}))
}

/// The individual written back into the species graph: the reference graph and the
/// individual's organelle graph (`<organelle>.gfa`, its segments and links with only its
/// representative molecules' walks, PanSN haplotype 1, renamed to the sample; neither the
/// unresolved configurations nor other conformations) merged by `pan` into
/// `<organelle>.pan.gfa`. Bases the reference holds are shared; the rest is the individual's
/// new sequence, added as segments of its own.
fn write_back(
    reference: &Path,
    organelle_gfa: &Path,
    sample: &str,
    organelle: &str,
    configuration: Option<u64>,
    out: &Path,
    dir: &Path,
) -> Result<Value> {
    let text = fs::read_to_string(organelle_gfa)?;
    // the representative's walks: a chosen configuration's, else haplotype 1's
    let from = match configuration {
        Some(n) => format!("{sample}_denovo_configuration{n}#"),
        None => format!("{sample}_denovo#"),
    };
    let mut kept = format!("H\tVN:Z:1.0\tov:Z:organelleverse.graph.v1\tsn:Z:{sample}\n");
    let mut paths = Vec::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "S" | "L" => writeln!(kept, "{line}")?,
            "P" if f.len() > 2 => {
                if !f[1].starts_with(&from) || f[1].split('#').nth(1) != Some("1") {
                    continue;
                }
                let name = f[1].replacen(&from, &format!("{sample}#"), 1);
                writeln!(kept, "P\t{name}\t{}", f[2..].join("\t"))?;
                paths.push(name);
            }
            _ => {}
        }
    }
    let input = dir.join("individual.for-pan.gfa");
    fs::write(&input, kept)?;
    let pan_gfa = out.join(format!("{organelle}.pan.gfa"));
    let rep = pan::run(
        &[reference.to_path_buf(), input],
        &pan::PanParams { k: 63 },
        &pan_gfa,
        &dir.join("pan.json"),
    )?;
    let reference_bases: usize = parse_gfa(reference)?.seqs.iter().map(Vec::len).sum();
    Ok(json!({"pan_gfa": pan_gfa, "individual_paths": paths, "pan_bases": rep.pan_bases,
        "reference_bases": reference_bases,
        "individual_new_bases": rep.pan_bases.saturating_sub(reference_bases),
        "pieces": rep.pieces, "links": rep.links,
        "basis": "pan merge (k 63) of the reference graph and the individual's representative molecules"}))
}

// Compare actual files on Unix, so aliases and hard links cannot bypass target/prior
// separation. Other platforms use canonical paths and cannot detect hard links.
#[derive(Clone, Eq, PartialEq, Ord, PartialOrd)]
struct ReadFileIdentity {
    #[cfg(unix)] dev: u64,
    #[cfg(unix)] ino: u64,
    #[cfg(not(unix))] path: PathBuf,
}
fn read_file_identity(path: &Path) -> Result<ReadFileIdentity> {
    let metadata = fs::metadata(path)?;
    if !metadata.is_file() { bail!("read input is not a regular file: {}", path.display()); }
    #[cfg(unix)] {
        use std::os::unix::fs::MetadataExt;
        Ok(ReadFileIdentity { dev: metadata.dev(), ino: metadata.ino() })
    }
    #[cfg(not(unix))] {
        Ok(ReadFileIdentity { path: fs::canonicalize(path)? })
    }
}

pub struct Config {
    pub reads: Vec<PathBuf>,
    pub target_reads: BTreeMap<String, Vec<PathBuf>>,
    pub target_hifi: BTreeMap<String, Vec<PathBuf>>,
    pub target_hifi_strength: bool,
    pub experimental_deep_bubble_fraction: BTreeMap<String, f64>,
    pub prior_reads: BTreeMap<String, BTreeMap<String, Vec<PathBuf>>>,
    pub references: BTreeMap<String, PathBuf>,
    pub sample: String,
    pub out: PathBuf,
    pub target_depth: Option<f64>,
    pub salt: u64,
    /// Walk the individual's sequence that no reference path holds before recruitment
    /// (`frontier`); WGS input only.
    pub frontier: Option<frontier::Params>,
    /// Recruit once from the panel and only reach past its edges (`PAN_RECRUIT_PASSES` passes,
    /// `PAN_GROWTH_BOUND`), not twenty passes of open-ended extension (`--iterative-recruitment`).
    /// Leave-one-out on rice (six folds, a panel of five new assemblies) and Arabidopsis (eight):
    /// rice from 30 to 13 minutes a sample, Arabidopsis from 15 to 8, memory the same (6.4 GB);
    /// Arabidopsis unchanged, rice mitochondria no worse and SAMEA115396715 (recall 0.940 to
    /// 0.970) and SAMEA115396717 (0.916 to 0.985) better.
    pub one_shot_recruitment: bool,
}


/// Read depth the recruited reads are downsampled to before assembly, as `run`'s
/// `--recruit-max-depth` default.
const RECRUIT_MAX_READ_DEPTH: f64 = 250.0;

/// Passes of recruitment over the reads: the panel's k-mers recruit in the first, and the rest
/// only reach past its edges (`recruit::RecruitConfig::growth_bound`). Each pass reads every
/// read of the sample; twenty took rice SAMEA115396710's 64.7 M reads through 13 of them.
const PAN_RECRUIT_PASSES: usize = 4;
/// What a target's bait may grow by over the panel, as a share of the panel's k-mers it starts
/// with (`recruit::RecruitConfig::growth_bound`): an individual's sequence the panel lacks is a
/// small share of it, and growth past it is the bait going into the nucleus.
const PAN_GROWTH_BOUND: f64 = 0.25;

pub fn run(cfg: &Config) -> Result<Value> {
    if cfg.sample.is_empty() || cfg.sample.contains(['#', '\t', '\n', ' ']) {
        bail!("sample must be a nonempty PanSN field");
    }
    for (organelle, &fraction) in &cfg.experimental_deep_bubble_fraction {
        if !["mitochondrion", "plastid"].contains(&organelle.as_str()) || !(fraction > 0.0 && fraction <= 1.0) { bail!("invalid experimental deep bubble organelle or fraction"); }
    }
    if cfg.target_hifi_strength && cfg.target_hifi.is_empty() { bail!("target HiFi strength scoring needs target HiFi reads"); }
    let direct_hifi: BTreeSet<ReadFileIdentity> = cfg.target_hifi.values().flatten().map(|p| read_file_identity(p)).collect::<Result<_>>()?;
    let short_inputs: BTreeSet<ReadFileIdentity> = cfg.reads.iter().chain(cfg.target_reads.values().flatten()).map(|p| read_file_identity(p)).collect::<Result<_>>()?;
    if !direct_hifi.is_disjoint(&short_inputs) { bail!("target HiFi cannot reuse a short-read input file"); }
    if !cfg.prior_reads.is_empty() {
        // Reject direct reuse of a read file as target or as two differently labelled samples.
        // Renamed/copy-identical files and related samples cannot be detected this way.
        let mut prior_paths = BTreeMap::<ReadFileIdentity, String>::new();
        let targets: BTreeSet<ReadFileIdentity> = cfg.reads.iter().chain(cfg.target_reads.values().flatten()).map(|p| read_file_identity(p)).collect::<Result<_>>()?;
        for (organelle, samples) in &cfg.prior_reads {
            for (sample, paths) in samples {
                if sample == &cfg.sample { bail!("target sample cannot be its own read prior"); }
                for path in paths {
                    let resolved = read_file_identity(path).with_context(|| format!("prior reads not accessible: {}", path.display()))?;
                    if targets.contains(&resolved) || direct_hifi.contains(&resolved) { bail!("target reads cannot be reused as independent prior reads"); }
                    if prior_paths.insert(resolved, format!("{organelle}={sample}")).is_some() {
                        bail!("same prior read file supplied more than once");
                    }
                }
            }
        }
    }
    let targeted = !cfg.target_reads.is_empty();
    if targeted {
        if !cfg.reads.is_empty()
            || cfg.target_depth.is_some()
            || cfg.target_reads.len() != 2
            || ["mitochondrion", "plastid"]
                .iter()
                .any(|&o| cfg.target_reads.get(o).map_or(true, |p| p.is_empty()))
        {
            bail!("target mode needs both labelled organelle read sets, no raw WGS input or depth sampling");
        }
    } else if cfg.reads.is_empty() {
        bail!("give target WGS reads");
    }
    if let Some(d) = cfg.target_depth {
        if !d.is_finite() || d <= 0.0 {
            bail!("target depth must be positive and finite");
        }
    }
    if cfg.out.exists() && fs::read_dir(&cfg.out)?.next().is_some() {
        bail!("output directory is nonempty; preserve the previous run");
    }
    let start = Instant::now();
    // Validate all references before creating output or scanning large inputs.
    let mut references = BTreeMap::new();
    for o in ["mitochondrion", "plastid"] {
        references.insert(
            o,
            Reference::read(
                cfg.references
                    .get(o)
                    .with_context(|| format!("missing {o} reference graph"))?,
            )?,
        );
    }
    fs::create_dir_all(cfg.out.join("reference"))?;
    let mut bait = BaitSet::new(K);
    let mut reference_info = BTreeMap::new();
    for (&o, r) in &references {
        let mut info = r.add_bait(
            &mut bait,
            o,
            &cfg.out.join("reference").join(format!("{o}.fasta")),
        )?;
        info["same_sample_paths_excluded_from_prior"] = json!(r.walks.iter().filter(|w| w.name.split('#').next() == Some(cfg.sample.as_str())).count());
        info["prior_identity_limit"] = json!("PanSN sample labels identify exact matches only; renamed samples and shared reads cannot be detected");
        reference_info.insert(o, info);
    }
    fs::write(
        cfg.out.join("reference.json"),
        serde_json::to_string_pretty(&reference_info)?,
    )?;
    // The individual's sequence that no reference path holds joins the bait: recruitment alone
    // reaches only a fifth of a read past the reference each pass (`frontier`).
    let frontier_info = match (&cfg.frontier, targeted) {
        (Some(p), false) => {
            eprintln!(
                "[ovasm] reconstruct: counting {}-mers of the WGS reads ({} GiB table)",
                frontier::K,
                (2u64 << p.slots_log2) >> 30
            );
            let counts = frontier::KmerCounts::from_reads(&cfg.reads, p.slots_log2)?;
            let mut targets = BTreeMap::new();
            let mut plastid_scope = None;
            for o in ["plastid", "mitochondrion"] {
                let r = &references[o];
                let sequences: Vec<Vec<u8>> = r
                    .bait_sequences(frontier::K)
                    .into_iter()
                    .map(|(_, s)| s)
                    .collect();
                let ext = if let Some((words, depth)) = &plastid_scope {
                    frontier::extend_with_plastid(
                        &counts, &sequences, r.stored_bases(), p,
                        Some(frontier::PlastidCompetitor { words, depth: *depth }),
                    )
                } else {
                    frontier::extend(&counts, &sequences, r.stored_bases(), p)
                };
                if o == "plastid" && ext.depth > 0.0 {
                    let words = sequences.iter().chain(&ext.sequences)
                        .flat_map(|seq| CanonicalKmers::new(seq, frontier::K).map(|(_, key)| key))
                        .collect();
                    plastid_scope = Some((words, ext.depth));
                }
                if ext.plastid_steps_held > 0 {
                    eprintln!("[ovasm] reconstruct {o}: held {} frontier steps at plastid depth", ext.plastid_steps_held);
                }
                let t = bait.target(o)?;
                for s in &ext.sequences {
                    bait.add_sequence(t, s);
                }
                frontier::write_fasta(
                    &cfg.out.join("reference").join(format!("{o}.frontier.fasta")),
                    o,
                    &ext,
                )?;
                eprintln!(
                    "[ovasm] reconstruct {o}: depth {:.0}, {} ends, {} extended, {} new {}-mers in {} pieces{}{}",
                    ext.depth,
                    ext.ends,
                    ext.ends_extended,
                    ext.new_kmers,
                    frontier::K,
                    ext.unitigs,
                    if ext.budget_reached { " (budget reached)" } else { "" },
                    ext.unbridged_walk_kmers
                        .map(|a| format!(
                            " (bridges only: a walk keeping all it reached took {a}, against {} reference k-mers present)",
                            ext.present_reference_kmers
                        ))
                        .unwrap_or_default()
                );
                targets.insert(o, ext);
            }
            json!({"status":"run","params":p,"counted_reads":counts.reads,"counted_bases":counts.bases,
                "counting_seconds":counts.seconds,"table_bytes":2u64 << p.slots_log2,"targets":targets,
                "role":"bait_only_never_emitted_as_sequence"})
        }
        (Some(_), true) => json!({"status":"not_run_explicit_target_inputs"}),
        (None, _) => json!({"status":"disabled"}),
    };
    let recruitment = if targeted {
        json!({"status":"not_run_explicit_target_inputs","inputs":cfg.target_reads,
            "upstream_recruitment_certified":false})
    } else {
        serde_json::to_value(recruit::run(
            bait,
            recruit::RecruitConfig {
                replay_dir: None,
                inputs: cfg.reads.clone(),
                params: recruit::ClassifyParams {
                    min_distinct: 0.0,
                    min_cover: 0.8,
                    min_hit_frac: 0.2,
                    numt_min_block: usize::MAX,
                    block_gap: 40,
                },
                iterations: if cfg.one_shot_recruitment { PAN_RECRUIT_PASSES } else { 20 },
                extend_min_count: 3,
                auto_shallow_edge_support: false,
                extend_depth: 200.0,
                saturation: 0.05,
                target_depth: cfg.target_depth,
                salt: cfg.salt,
                out_dir: cfg.out.join("recruit"),
                bootstrap: false,
                extend_gate: false,
                // Short reads are recruited as `run short` recruits them: the k-mer gate keeps
                // extension at the organelle's depth and the read depth caps what goes on to
                // assembly. Ungated, the rice mitochondria of a five-sample leave-one-out took in
                // the nucleus around their NUMTs until the growth guard stopped them, and their
                // own assembly, at ~1,550x on the plastid-derived stretches and ~100x elsewhere,
                // explained 0-9% of its graph in four of five folds; `run short` on the same reads
                // reached 76-94% of the held-out molecules in three of those four.
                max_read_depth: Some(RECRUIT_MAX_READ_DEPTH),
                max_bases: None,
                // read pairs close the circles (`close`)
                mates_together: true,
                kmer_gate: true,
                bait_growth_guard: true,
                gate_fold: None,
                nuclear_depth: None,
                genome_size: None,
                growth_bound: cfg.one_shot_recruitment.then_some(PAN_GROWTH_BOUND),
                precomputed_gate: None,
                prebuilt_replay: None,
                restore_qualities: true,
            },
        )?)?
    };
    let mut organelles: BTreeMap<&str, Value> = BTreeMap::new();
    for o in ["plastid", "mitochondrion"] {
        let r = &references[o];
        let dir = cfg.out.join(o);
        fs::create_dir_all(&dir)?;
        let reads = if targeted {
            cfg.target_reads[o].clone()
        } else {
            vec![cfg.out.join("recruit").join(format!("{o}.fastq"))]
        };
        eprintln!("[ovasm] reconstruct {o}: projecting exact target read contexts on all {} reference paths",r.walks.len());
        let projection = project(r, &reads, &cfg.sample, &dir)?;
        // the individual's allele at every known site of the reference graph
        eprintln!("[ovasm] reconstruct {o}: genotyping the reference graph's sites");
        let walk_steps: Vec<(String, Vec<Oriented>)> =
            r.walks.iter().map(|w| (w.name.clone(), w.steps.clone())).collect();
        let genotypes = crate::genotype::run(&r.graph, &walk_steps, &reads, &dir)?;
        eprintln!(
            "[ovasm] reconstruct {o}: {} sites, {} called, {} heteroplasmic; segments {}",
            genotypes["sites"], genotypes["called"], genotypes["heteroplasmic_sites"], genotypes["segments"]
        );
        // Complete target reads cover these reference graph bases directly. This is
        // only a conservative k-ladder retry guard: it does not add reference bases,
        // certify organelle origin, or define the target's genome size.
        let retry_floor = projection["certain_exact_reference_bases"].as_u64().filter(|&n| n > 0);
        let plastid_competition = if o == "mitochondrion" {
            let mito = r.bait_sequences(frontier::K);
            let plastid = references["plastid"].bait_sequences(frontier::K);
            let observed_plastid = cfg.out.join("plastid.reads.fasta");
            let observed = if observed_plastid.is_file() && organelles.get("plastid").is_some_and(|report| {
                report["de_novo"]["k_accepted"] == true
                    && report["final"]["status"].as_str().is_some_and(|status| !status.starts_with("failed_"))
            }) {
                // The reads layer excludes sequence filled from the pan reference.
                read_fasta(&observed_plastid)?
            } else {
                Vec::new()
            };
            Some(crate::components::PanPlastid::new(
                mito.iter().map(|(_, seq)| seq.as_slice()),
                plastid.iter().chain(&observed).map(|(_, seq)| seq.as_slice()),
            ).with_observed_plastid(observed.iter().map(|(_, seq)| seq.as_slice())))
        } else {
            None
        };
        let assembly = pipeline::run_with_experimental_deep_bubble(&pipeline::RunConfig {
            recover_small_mitochondrion: false,
            reads: reads.clone(),
            high_error: false,
            organelle: if o == "mitochondrion" {
                pipeline::OrganelleChoice::Mitochondrion
            } else {
                pipeline::OrganelleChoice::Plastid
            },
            out: dir.join("de-novo"),
            read_type: pipeline::ReadType::Sr,
            read_set: pipeline::ReadSet::Target,
            seeds: BTreeMap::new(),
            ovseed: None,
            ovseed_protein: Default::default(),
            builtin_seeds: BTreeSet::new(),
            seed_source_audits: Default::default(),
            read_admission_manifest: None,
            read_source_exclusions: None,
            seed_lineage: crate::seeddb::Lineage::Landplants,
            recruit: pipeline::RecruitBy::Seeds,
            recruit_depth: None,
            recruit_cache: None,
            auto_recruit_cache: false,
            gated_recruit: false,
            recruit_gate_fold: None,
            recruit_nuclear_depth: None,
            recruit_genome_size: None,
            assemble_k: None,
            recruit_max_depth: None,
            recruit_max_bases: None,
            recruit_iterations: None,
            read_context: None,
            single_seed: false,
            mode: pipeline::Mode::Fast,
            replicates: 3,
            max_replicates: 5,
            replicate_depth: None,
            salt: cfg.salt,
            sample: format!("{}_denovo", cfg.sample),
            component_panel: None,
            prune_gene_free: false,
            other_organelle_filter: true,
            shallow_seeds: false,
            // the reference's own sequence sets the node depth: the target reads hold nuclear
            // reads beside the organelle's, which stand for more sequence at their own depth
            // (rice SAMEA115396709 from 100 bp reads: 1.75 M reads, node depth ~22 against the
            // mitochondrion's ~70, 2,618 unitigs, recall 0.02)
            depth_reference: BTreeMap::from([(
                o.to_string(),
                cfg.out.join("reference").join(format!("{o}.fasta")),
            )]),
            methylation: false,
            methylation_bam: Vec::new(),
            max_read_methylation: None,
            recover_mito_paths: false,
            shared_depth_gate: None,
            shared_replay: None,
            placeholder_recruit_qualities: false,
        }, retry_floor, cfg.experimental_deep_bubble_fraction.get(o).copied(), plastid_competition);
        let denovo_path = dir.join("de-novo/organelle.gfa");
        let integration = export_individual(
            &dir.join("observed-reference.gfa"),
            denovo_path.exists().then_some(denovo_path.as_path()),
            &cfg.sample,
            &dir,
        )?;
        let de_novo = match assembly {
            Ok(s) => s,
            Err(e) => json!({"error":format!("{e:#}")}),
        };
        let final_output = if de_novo.get("error").is_none() {
            let walks: Vec<(Vec<u8>, bool)> =
                r.walks.iter().filter(|w| independent_prior(w, &cfg.sample)).map(|w| (w.sequence.clone(), w.circular)).collect();
            let names: Vec<String> = r.walks.iter().filter(|w| independent_prior(w, &cfg.sample)).map(|w| w.name.clone()).collect();
            final_outputs(&dir, &cfg.out, o, &de_novo, &reads, &walks, &names, cfg.prior_reads.get(o).unwrap_or(&BTreeMap::new()), cfg.target_hifi.get(o).map(Vec::as_slice).unwrap_or(&[]), cfg.target_hifi_strength, &r.panel(&cfg.sample))?
        } else {
            json!({"status":"failed","reasons":["de novo assembly failed"]})
        };
        let pan = if de_novo.get("error").is_none() && final_output["status"] == "complete" && final_output["decisive"] == true {
            let chosen = final_output["representative"]["configuration"].as_u64();
            let p = write_back(&r.input, &cfg.out.join(format!("{o}.gfa")), &cfg.sample, o, chosen, &cfg.out, &dir)?;
            eprintln!(
                "[ovasm] reconstruct {o}: written back into the reference graph, {} new bases",
                p["individual_new_bases"]
            );
            p
        } else {
            json!({"status":"withheld_uncertain", "reason":"Automatic pan write-back requires complete, read-decided sequence without reference fill or uncertain lengths; individual outputs remain available."})
        };
        eprintln!(
            "[ovasm] reconstruct {o}: {} ({})",
            final_output["status"].as_str().unwrap_or("?"),
            final_output["reasons"]
                .as_array()
                .map(|r| r.iter().filter_map(Value::as_str).collect::<Vec<_>>().join("; "))
                .unwrap_or_default()
        );
        organelles.insert(
            o,
            json!({"reference":reference_info[o],"projection":projection,"individual":integration,
            "de_novo":de_novo,"final":final_output,"genotypes":genotypes,"pan":pan}),
        );
    }
    // circular plastid molecules of both layers in the conventional layout (`plastid_layout`)
    let mut plastid_layout = serde_json::Map::new();
    for name in ["plastid.fasta", "plastid.reads.fasta"] {
        let f = cfg.out.join(name);
        if f.exists() {
            let panel = crate::panel::Panel::embedded(6, &[])?;
            plastid_layout.insert(name.into(), json!(crate::plastid_layout::rewrite_fasta(&f, &panel)?));
        }
    }
    let workflow_completed = organelles
        .values()
        .all(|s| s["de_novo"].get("error").is_none());
    let result = json!({"tool":"ovasm pan reconstruct","format":"organelleverse.reference-reconstruction.v1","sample":cfg.sample,
        "workflow_completed":workflow_completed,
        "inputs":cfg.reads,"target_read_inputs":cfg.target_reads,
        "input_scope":if targeted {"explicit_target_reads"} else {"whole_genome_recruitment"},
        "experimental_deep_bubble_fraction":cfg.experimental_deep_bubble_fraction,
        "reference_graphs":cfg.references,"frontier":frontier_info,"recruitment":recruitment,
        // how recruitment ran (`Config::one_shot_recruitment`)
        "recruitment_mode":if targeted {
            json!({"mode":"not_run"})
        } else if cfg.one_shot_recruitment {
            json!({"mode":"panel_once","passes":PAN_RECRUIT_PASSES,"growth_bound":PAN_GROWTH_BOUND,
                "anchor_share_of_read":2.0 / 3.0,"anchor_from_pass":2})
        } else {
            json!({"mode":"iterative","passes":20,"growth_bound":null})
        },
        // the library the reads come from: read length (recruitment) and fragment span (pairs
        // and reads within long unique steps of each organelle's molecules, `junction_support`)
        "library":json!({"read_length":recruitment["read_length"],
            "fragment_span_median":organelles.iter().map(|(o, s)| (o.to_string(), s["final"]["junctions"]["span_median"].clone())).collect::<serde_json::Map<_, _>>(),
            "fragment_span_max":organelles.iter().map(|(o, s)| (o.to_string(), s["final"]["junctions"]["span_max"].clone())).collect::<serde_json::Map<_, _>>()}),
        "organelles":organelles,"plastid_layout":plastid_layout,
        "elapsed_seconds":start.elapsed().as_secs_f64(),"peak_rss_mb":recruit::peak_rss_mb(),
        "strict_score":null,"relaxed_score":null,"independent_truth_evaluated":false,
        "physical_molecule_count":null,"physical_topology_identified":false});
    fs::write(
        cfg.out.join("reconstruction.json"),
        serde_json::to_string_pretty(&result)?,
    )?;
    if !workflow_completed {
        bail!("de novo target assembly failed; reconstruction.json preserves errors and partial graph evidence");
    }
    Ok(result)
}

/// `ovasm solve pan-configuration`: an assembly graph, its evidence report and a reference
/// graph, without the reads.
pub struct ChooseConfig {
    pub gfa: PathBuf,
    pub evidence: PathBuf,
    pub reference: PathBuf,
    /// `genotypes.tsv` of the individual against the reference graph; without it the panel's
    /// runs count alike.
    pub genotypes: Option<PathBuf>,
    pub sample: String,
    pub out_fasta: PathBuf,
    pub out_json: PathBuf,
}

/// The configuration of an assembly graph that the reference graph's panel supports best among
/// those the reads rank alike (`pan_posterior`), as `pan reconstruct` takes it, from files a
/// reconstruction left: its molecules as FASTA and the panel's posterior as JSON. A component
/// the panel says nothing about keeps the cover `linearize` ranks first.
pub fn choose_configuration(cfg: &ChooseConfig) -> Result<Value> {
    if cfg.sample.is_empty() || cfg.sample.contains(['#', '\t', '\n', ' ']) {
        bail!("sample must be a nonempty PanSN field");
    }
    let reference = Reference::read(&cfg.reference)?;
    let panel = reference.panel(&cfg.sample);
    let (g, repeat, views) = crate::linearize::open_bridges(&cfg.gfa, &cfg.evidence, 2)?;
    let walks: Vec<Vec<Oriented>> = views.iter().map(|b| b.walk.clone()).collect();
    let sites = match &cfg.genotypes {
        Some(p) => crate::pan_posterior::read_genotypes(p)?,
        None => Vec::new(),
    };
    let post = crate::pan_posterior::posterior(&g, &walks, &panel, &sites);
    let prior = crate::linearize::BridgePrior {
        probability: walks.iter().cloned().zip(post.probability.iter().copied()).collect(),
    };
    let beside = |ext: &str| PathBuf::from(format!("{}.{ext}", cfg.out_json.with_extension("").display()));
    // the panel's cover is built from the bridges: the search beside it needs no large budget
    let rep = crate::linearize::run_with_prior(
        &cfg.gfa,
        &cfg.evidence,
        crate::linearize::LinearizeParams { min_reads: 2, max_steps: 200_000, adaptive_steps: false, max_molecules: 0, max_alternatives: 0, optional_below: 0.5, master_circle: false },
        &beside("search.fasta"),
        Some(&beside("search.partial.fasta")),
        &beside("search.json"),
        &prior,
    )?;
    let names: BTreeMap<&str, usize> = g.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    let (mut fasta, mut components, mut n) = (String::new(), Vec::new(), 0usize);
    // segments the covers taken lay down: a repeat reported as a piece of its own because the
    // first-ranked covers lay it down nowhere is left out where these do
    let laid: BTreeSet<&str> = rep
        .components
        .iter()
        .filter(|c| c.ranking_model != "unplaced_repeat")
        .filter_map(component_choice)
        .flat_map(|(cover, _)| cover.molecules.iter())
        .flat_map(|m| m.path.split_whitespace().map(|t| &t[..t.len() - 1]))
        .collect();
    for c in &rep.components {
        let Some((cover, by)) = component_choice(c) else { continue };
        if c.ranking_model == "unplaced_repeat" && c.anchors.first().is_some_and(|a| laid.contains(a.as_str())) {
            continue;
        }
        for m in &cover.molecules {
            n += 1;
            let walk: Vec<Oriented> = m
                .path
                .split_whitespace()
                .map(|t| {
                    let (name, sign) = t.split_at(t.len() - 1);
                    names.get(name).map(|&i| (i, sign == "+")).with_context(|| format!("unknown segment {name}"))
                })
                .collect::<Result<_>>()?;
            let seq = crate::linearize::spell(&g, &walk, m.circular)?;
            writeln!(
                fasta,
                ">{}#1#{n} circular={} length={} path={} chosen_by={by} reads_decide=false",
                cfg.sample,
                m.circular,
                seq.len(),
                m.path.replace(' ', ",")
            )?;
            for chunk in seq.chunks(80) {
                writeln!(fasta, "{}", std::str::from_utf8(chunk)?)?;
            }
        }
        components.push(json!({"anchors": c.anchors.len(), "chosen_by": by, "molecules": cover.molecules.len(),
            "search_truncated": c.search_truncated, "covers_searched": c.candidates,
            "panel_cover": c.prior_cover.as_ref().map(|p| json!({"anchor_ends": p.ends, "open_ends": p.open_ends,
                "ends_decided_by_panel": p.decided_ends, "expected_correct_ends": p.expected_correct_ends,
                "equally_good_configurations": p.equally_good, "matchings_examined": p.matchings_examined}))}));
    }
    fs::write(&cfg.out_fasta, fasta)?;
    let largest = rep.components.iter().filter_map(|c| c.prior_cover.as_ref()).max_by_key(|p| p.ends);
    let report = json!({"tool": "ovasm solve pan-configuration", "sample": cfg.sample, "graph": cfg.gfa, "evidence": cfg.evidence,
        "reference": cfg.reference, "genotypes": cfg.genotypes, "panel_walks": panel.len(),
        "reference_walks_without_junction_evidence": reference.walks.iter()
            .filter(|w| w.cuts.is_none() && w.name.split('#').next() != Some(cfg.sample.as_str())).count(),
        "bridges": views.len(), "components": components, "fasta": cfg.out_fasta,
        "pan_posterior": pan_posterior_report(&g, &repeat, &walks, &views, &post, largest)});
    fs::write(&cfg.out_json, serde_json::to_string_pretty(&report)?)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    #[test]
    fn rejected_k_attempt_cannot_make_the_reconstruction_decisive() {
        assert!(!assembly_is_decisive(true, false));
        assert!(!assembly_is_decisive(false, true));
        assert!(!assembly_is_decisive(false, false));
        assert!(assembly_is_decisive(true, true));
    }

    #[test]
    fn joint_tiebreak_counts_each_sample_only_once() {
        let a = [("s1".to_string(), 20), ("s2".to_string(), 3)].into();
        let b = [("s1".to_string(), 50), ("s3".to_string(), 4)].into();
        assert_eq!(distinct_joint_samples([&a, &b].into_iter()), 3);
    }

    #[test]
    fn target_strength_deduplicates_pairings_and_handles_missing_support() {
        let a = (("a".into(), true), ("r".into(), true), ("b".into(), true));
        let b = (("c".into(), true), ("r".into(), true), ("d".into(), true));
        let mut support = BTreeMap::new();
        support.insert(a.clone(), BTreeMap::from([("target".to_string(), 99)]));
        let score = target_log_strength(&[a.clone(), a.clone(), b], &support);
        assert!((score - 100f64.ln()/2.0).abs() < 1e-12);
        assert_eq!(target_log_strength(&[], &support), 0.0);
    }

    #[test]
    fn direct_target_link_precedes_panel_but_preserves_short_score() {
        let direct = candidate_rank_key(0.0, 0.8, 0.1, 0, true);
        let panel = candidate_rank_key(0.0, 0.5, 3.0, 10, true);
        assert!(direct > panel);
        assert!(candidate_rank_key(1.0, 0.0, 0.0, 0, true) > direct);
        assert!(candidate_rank_key(0.0, 0.8, 0.1, 0, false) < candidate_rank_key(0.0, 0.5, 3.0, 10, false));
    }

    #[test]
    fn circular_representative_must_tie_the_best_candidate() {
        let best = (10, 0, 0, 0);
        let lower = (9, 0, 0, 0);
        assert_eq!(best_ranked_circular(&[0, 1], &[best, lower], &[false, true]), None);
        assert_eq!(best_ranked_circular(&[0, 1], &[best, best], &[false, true]), Some(1));
        assert_eq!(best_ranked_circular(&[0, 1], &[best, lower], &[true, true]), Some(0));
        assert_eq!(best_ranked_circular(&[], &[], &[]), None);
    }

    #[test]
    fn score_bucket_does_not_break_a_tie_on_float_noise() {
        assert_eq!(score_bucket(-6.0), score_bucket(-6.0 + 1e-15));
        assert_ne!(score_bucket(-6.0), score_bucket(-6.0 + 2e-9));
    }

    #[test]
    fn joint_walk_matches_both_strands_and_wraps_only_for_circular_paths() {
        let n = |s: &str| (s.to_string(), true);
        let path = vec![n("a"), n("r1"), n("b"), n("r2")];
        let forward = walk_key(&[n("r2"), n("a"), n("r1")], false);
        assert!(contains_joint_walk(&path, true, &forward));
        assert!(!contains_joint_walk(&path, false, &forward));
        let reversed = walk_key(&[("r1".into(), false), ("a".into(), false), ("r2".into(), false)], false);
        assert_eq!(forward, reversed);
        assert!(contains_joint_walk(&path, true, &reversed));
    }

    #[test]
    fn closed_nondecisive_graph_still_evaluates_configurations() {
        assert!(should_evaluate_configurations(false, 1));
        assert!(should_evaluate_configurations(false, 2));
        assert!(!should_evaluate_configurations(true, 1));
        assert!(!should_evaluate_configurations(false, 0));
    }

    #[cfg(unix)]
    #[test]
    fn input_identity_detects_hardlinks() {
        let dir = std::env::temp_dir().join(format!("ovasm-prior-identity-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let a = dir.join("original"); let b = dir.join("hardlink");
        fs::write(&a, b"test").unwrap();
        if b.exists() { fs::remove_file(&b).unwrap(); }
        fs::hard_link(&a, &b).unwrap();
        assert!(read_file_identity(&a).unwrap() == read_file_identity(&b).unwrap());
        fs::remove_file(a).unwrap(); fs::remove_file(b).unwrap(); fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn prior_traversal_uses_target_repeat_even_without_prior_sample_repeat_classification() {
        let traversals = vec![crate::evidence::Traversal { path: "u6- u13- u11-".into(), reads: 124 }];
        let repeats = ["u13".to_string()].into();
        let mut counts = BTreeMap::new();
        add_prior_traversals("prior", &traversals, &repeats, &mut counts);
        let walk = vec![("u11".to_string(), true), ("u13".to_string(), true), ("u6".to_string(), true)];
        let key = pairings_of(&walk, false, &repeats);
        assert_eq!(counts[&key[0]]["prior"], 124);
    }

    #[test]
    fn prior_read_samples_are_excluded_from_path_priors_but_other_paths_remain() {
        let names = vec!["a#1#mt".into(), "a#2#mt".into(), "b#1#mt".into()];
        let reads = [("a".to_string(), vec![PathBuf::from("reads.fq")])].into();
        assert_eq!(eligible_path_prior_indices(&names, &reads), vec![2]);
        assert_eq!(eligible_path_prior_indices(&names, &BTreeMap::new()), vec![0, 1, 2]);
    }

    #[test]
    fn read_backed_prior_counts_samples_not_read_depth_and_ignores_weak_support() {
        let node = |s: &str| (s.to_string(), true);
        let a = (node("a"), node("r"), node("b"));
        let b = (node("a"), node("r"), node("c"));
        let mut support = BTreeMap::new();
        support.insert(a.clone(), [("s1".to_string(), 100), ("s2".to_string(), 2)].into());
        support.insert(b.clone(), [("s2".to_string(), 3)].into());
        assert_eq!(read_backed_score(&[a.clone()], &support, 2), 0.5);
        assert_eq!(read_backed_score(&[b], &support, 2), 0.5);
        assert_eq!(read_backed_score(&[a.clone(), a.clone()], &support, 2), 0.5);
        assert_eq!(read_backed_score(&[a], &support, 0), 0.0);
        assert_eq!(read_backed_score(&[], &support, 2), 0.0);
    }

    #[test]
    fn relative_weights_are_stable_and_normalized() {
        let w = super::relative_weights(&[-1001.0, -1000.0]);
        assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!((w[1] / w[0] - std::f64::consts::E).abs() < 1e-12);
        assert!(super::relative_weights(&[]).is_empty());
    }
    use super::*;
    fn reference(text: &str) -> Reference {
        let p = std::env::temp_dir().join(format!(
            "ovasm-reconstruct-{}-{:?}.gfa",
            std::process::id(),
            std::thread::current().id()
        ));
        fs::write(&p, text).unwrap();
        let r = Reference::read(&p).unwrap();
        fs::remove_file(p).unwrap();
        r
    }
    #[test]
    fn an_unresolved_walk_is_junction_evidence_only_with_its_own_branch_offsets() {
        let g = reference(
            "S\ta\tACGTACGTACGT\nL\ta\t+\ta\t+\t0M\n\
             P\tknown#1#pt\ta+\t*\n\
             P\tguess#1#pt\ta+\t*\tst:Z:unresolved_configuration\n\
             P\tcut#1#pt\ta+\t*\tTP:Z:circular\tst:Z:unresolved_configuration\tup:Z:unresolved\tCF:i:2\tuj:Z:0,7\n\
             P\tnone#1#pt\ta+\t*\tst:Z:unresolved_configuration\tuj:Z:-\n\
             P\tfilled#1#pt\ta+\t*\trf:Z:source\tuj:Z:3\n\
             P\tsample#1#pt\ta+\t*\n",
        );
        let cuts: Vec<Option<Vec<usize>>> = g.walks.iter().map(|w| w.cuts.clone()).collect();
        assert_eq!(cuts, vec![Some(vec![]), None, Some(vec![0, 7]), Some(vec![]), None, Some(vec![])]);
        // the path prior of the searched covers is as it was: walks the reads decided throughout
        assert_eq!(g.walks.iter().filter(|w| w.trusted_prior).count(), 2);
        // the panel: every walk with evidence, never the sample's own
        let panel = g.panel("sample");
        assert_eq!(panel.iter().map(|w| w.run.as_str()).collect::<Vec<_>>(), ["known", "cut", "none"]);
        assert_eq!((panel[1].cuts.clone(), panel[1].circular), (vec![0, 7], true));
        assert!(parse_cuts("3,x").is_err());
    }

    #[test]
    fn the_panels_configuration_is_chosen_from_a_reconstructions_files() {
        fn seq(n: usize, seed: u64) -> String {
            let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x % 4) as usize] as char
                })
                .collect()
        }
        let dir = std::env::temp_dir().join(format!("ovasm-pan-configuration-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        // A and C enter repeat R, B and D leave it, B leads on to C and D back to A: one circle
        // A R B C R D or two circles A R D and C R B; no read crosses R
        let (a, b, c, d, r) = (seq(400, 1), seq(300, 2), seq(350, 3), seq(250, 4), seq(120, 5));
        fs::write(
            dir.join("assembly.gfa"),
            format!(
                "H\tVN:Z:1.0\nS\tA\t{a}\nS\tB\t{b}\nS\tC\t{c}\nS\tD\t{d}\nS\tR\t{r}\n\
                 L\tA\t+\tR\t+\t0M\nL\tC\t+\tR\t+\t0M\nL\tR\t+\tB\t+\t0M\nL\tR\t+\tD\t+\t0M\nL\tB\t+\tC\t+\t0M\nL\tD\t+\tA\t+\t0M\n"
            ),
        )
        .unwrap();
        fs::write(
            dir.join("evidence.json"),
            json!({"repeat_segments": ["R"], "segment_depths": {"A": 50.0, "B": 50.0, "C": 50.0, "D": 50.0, "R": 100.0},
                "median_depth": 50.0, "phased_paths": [],
                "links": [{"from": "B+", "to": "C+", "reads": 20}, {"from": "D+", "to": "A+", "reads": 20}]})
            .to_string(),
        )
        .unwrap();
        // three other individuals, each with the two circles; the target's own walk says otherwise and is left out
        let mut reference = String::from("H\tVN:Z:1.0\n");
        for run in ["x", "y", "z"] {
            reference += &format!(
                "S\t{run}1\t{a}{r}{d}\nS\t{run}2\t{c}{r}{b}\nL\t{run}1\t+\t{run}1\t+\t0M\nL\t{run}2\t+\t{run}2\t+\t0M\n\
                 P\t{run}#1#mt.1\t{run}1+\t*\tTP:Z:circular\nP\t{run}#1#mt.2\t{run}2+\t*\tTP:Z:circular\n"
            );
        }
        reference += &format!("S\tt1\t{a}{r}{b}{c}{r}{d}\nL\tt1\t+\tt1\t+\t0M\nP\ttarget#1#mt\tt1+\t*\tTP:Z:circular\n");
        fs::write(dir.join("reference.gfa"), reference).unwrap();
        let report = choose_configuration(&ChooseConfig {
            gfa: dir.join("assembly.gfa"),
            evidence: dir.join("evidence.json"),
            reference: dir.join("reference.gfa"),
            genotypes: None,
            sample: "target".into(),
            out_fasta: dir.join("chosen.fasta"),
            out_json: dir.join("chosen.json"),
        })
        .unwrap();
        let fasta = fs::read_to_string(dir.join("chosen.fasta")).unwrap();
        let headers: Vec<&str> = fasta.lines().filter(|l| l.starts_with('>')).collect();
        assert_eq!(headers.len(), 2, "{headers:?}");
        assert!(headers.iter().all(|h| h.contains("circular=true length=770") && h.contains("chosen_by=pan_posterior")), "{headers:?}");
        let post = &report["pan_posterior"];
        assert_eq!(post["panel_runs"], 3);
        assert_eq!(post["cover"]["molecules"], 2);
        assert_eq!(post["cover"]["open_ends"], 4);
        assert_eq!(post["cover"]["ends_decided_by_panel"], 4);
        assert_eq!(post["cover"]["equally_good_configurations"], 1);
        // every run holds A-R-D and C-R-B: taken, with three of three runs
        let taken: Vec<&Value> = post["junctions"].as_array().unwrap().iter().filter(|j| j["taken"] == true).collect();
        assert_eq!(taken.len(), 4);
        assert!(taken.iter().all(|j| j["runs_holding"] == 3 && j["probability"].as_f64().unwrap() > 0.85), "{taken:?}");
        // without a panel that tells bridges apart the search's cover stands: one circle
        fs::write(dir.join("reference.gfa"), format!("H\tVN:Z:1.0\nS\tt1\t{a}{r}{b}{c}{r}{d}\nL\tt1\t+\tt1\t+\t0M\nP\ttarget#1#mt\tt1+\t*\tTP:Z:circular\n")).unwrap();
        let report = choose_configuration(&ChooseConfig {
            gfa: dir.join("assembly.gfa"),
            evidence: dir.join("evidence.json"),
            reference: dir.join("reference.gfa"),
            genotypes: None,
            sample: "target".into(),
            out_fasta: dir.join("alone.fasta"),
            out_json: dir.join("alone.json"),
        })
        .unwrap();
        assert_eq!(report["panel_walks"], 0);
        let fasta = fs::read_to_string(dir.join("alone.fasta")).unwrap();
        let headers: Vec<&str> = fasta.lines().filter(|l| l.starts_with('>')).collect();
        assert_eq!(headers.len(), 1);
        assert!(headers[0].contains("length=1540") && headers[0].contains("chosen_by=reads_then_search_order"), "{headers:?}");
        fs::remove_dir_all(&dir).unwrap();
    }

    fn random(n: usize) -> String {
        let mut x = 811u64;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x % 4) as usize] as char
            })
            .collect()
    }
    #[test]
    fn same_sample_never_contributes_a_reference_prior() {
        let r = reference("S\ta\tACGTACGTACGT\nP\tsample#1#pt\ta+\t*\nP\tother#1#pt\ta+\t*\n");
        let eligible: Vec<_> = r.walks.iter().filter(|w| independent_prior(w, "sample")).map(|w| w.name.as_str()).collect();
        assert_eq!(eligible, vec!["other#1#pt"]);
        assert_eq!(r.walks.len(), 2); // same-sample sequence remains available as bait
    }

    #[test]
    fn unresolved_paths_remain_bait_but_are_not_reference_priors() {
        let g = reference("S\ta\tACGTACGTACGT\nP\tknown#1#pt\ta+\t*\nP\tguess#1#pt\ta+\t*\tst:Z:unresolved_configuration\nP\tfilled#1#pt\ta+\t*\trf:Z:source\n");
        assert_eq!(g.walks.len(), 3);
        assert_eq!(g.walks.iter().filter(|w| w.trusted_prior).count(), 1);
        assert!(g.bait_sequences(5).len() >= 3);
        let filled_segment = reference("S\ta\tACGT\trf:Z:source\nP\tsample#1#pt\ta+\t*\n");
        assert!(!filled_segment.walks[0].trusted_prior);
    }

    #[test]
    fn imported_rgfa_is_directly_readable_but_not_a_sample_configuration_prior() {
        let dir = std::env::temp_dir().join(format!("ovasm-import-reference-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let input = dir.join("input.gfa");
        fs::write(&input, "S\ta\tACGT\tSN:Z:ref\tSO:i:0\tSR:i:0\nS\tb\tTTAA\tSN:Z:ref\tSO:i:4\tSR:i:0\nL\ta\t+\tb\t+\t0M\n").unwrap();
        let out = dir.join("imported");
        crate::pan_external::run(&crate::pan_external::Config { input, extra_paths: None, out: out.clone(), sample: "external".into() }).unwrap();
        let r = Reference::read(&out.join("normalized.gfa")).unwrap();
        assert_eq!(r.walks.len(), 1);
        assert_eq!(r.walks[0].sequence, b"ACGTTTAA");
        assert!(!r.walks[0].trusted_prior);
        fs::remove_dir_all(dir).unwrap();
    }

    fn provenance_dir(label: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("ovasm-provenance-{label}-{}-{:?}", std::process::id(), std::thread::current().id()));
        fs::create_dir_all(&d).unwrap(); d
    }
    #[test]
    fn uncertain_final_graph_stays_untrusted_after_merge() {
        let d = provenance_dir("graph");
        let input = d.join("input.gfa");
        let g = format!("H\tVN:Z:1.0\tsn:Z:sample\nS\ta\t{}\nP\tsample#1#pt\ta+\t*\n", random(200));
        fs::write(&input, mark_paths_untrusted(&g)).unwrap();
        let out = d.join("merged.gfa");
        crate::pan::run(&[input], &crate::pan::PanParams {k:31}, &out, &d.join("report.json")).unwrap();
        assert!(!Reference::read(&out).unwrap().walks[0].trusted_prior);
        fs::remove_dir_all(d).unwrap();
    }
    #[test]
    fn unresolved_segment_stays_untrusted_after_merge() {
        let d = provenance_dir("segment");
        let input = d.join("input.gfa");
        let g = format!("H\tVN:Z:1.0\tsn:Z:sample\nS\ta\t{}\tst:Z:unresolved_configuration\nP\tsample#1#pt\ta+\t*\n", random(200));
        fs::write(&input, g).unwrap();
        assert!(!Reference::read(&input).unwrap().walks[0].trusted_prior);
        let out = d.join("merged.gfa");
        crate::pan::run(&[input], &crate::pan::PanParams {k:31}, &out, &d.join("report.json")).unwrap();
        assert!(!Reference::read(&out).unwrap().walks[0].trusted_prior);
        fs::remove_dir_all(d).unwrap();
    }
    #[test]
    fn external_walk_with_other_status_stays_untrusted_after_import_and_merge() {
        let d = provenance_dir("walk");
        let input = d.join("input.gfa");
        let g = format!("S\ta\t{}\nW\tsample\t1\tpt\t0\t200\t>a\tst:Z:other\n", random(200));
        fs::write(&input, g).unwrap();
        let imported = d.join("imported");
        crate::pan_external::run(&crate::pan_external::Config {input, extra_paths:None, out:imported.clone(), sample:"panel".into()}).unwrap();
        let normalized = imported.join("normalized.gfa");
        assert!(!Reference::read(&normalized).unwrap().walks[0].trusted_prior);
        let merged = d.join("merged.gfa");
        crate::pan::run(&[normalized], &crate::pan::PanParams {k:31}, &merged, &d.join("report.json")).unwrap();
        assert!(!Reference::read(&merged).unwrap().walks[0].trusted_prior);
        fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn threads_across_tiny_variant_nodes_and_reverse_complement() {
        let s = random(120);
        let g=format!("S\ta\t{}\nS\tb\t{}\nS\tc\t{}\nL\ta\t+\tb\t+\t0M\nL\tb\t+\tc\t+\t0M\nP\tone#1#pt\ta+,b+,c+\t*\n",&s[..60],&s[60..61],&s[61..]);
        let r = reference(&g);
        let m = Mapper::new(&r);
        let seq = &s.as_bytes()[20..100];
        let hits = m.map(seq);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits, m.map(&revcomp(seq)));
        assert_eq!(hits.first().unwrap().edges.len(), 2);
    }
    #[test]
    fn duplicate_source_paths_do_not_multiply_read_support() {
        let s = random(90);
        let r = reference(&format!(
            "S\ta\t{s}\nP\tone#1#pt\ta+\t*\nP\ttwo#1#pt\ta+\t*\n"
        ));
        assert_eq!(r.sources.len(), 2);
        assert_eq!(Mapper::new(&r).map(&s.as_bytes()[10..70]).len(), 1);
    }
    #[test]
    fn ambiguous_repeat_coordinates_are_not_selected() {
        let s = random(90);
        let r = reference(&format!(
            "S\ta\t{s}\nS\tb\t{s}\nP\tone#1#pt\ta+\t*\nP\ttwo#1#pt\tb+\t*\n"
        ));
        let hits = Mapper::new(&r).map(&s.as_bytes()[10..70]);
        assert_eq!(hits.len(), 2);
        assert!(intersect(hits.first().unwrap(), hits.last().unwrap())
            .intervals
            .is_empty());
    }
    #[test]
    fn circular_boundary_and_unsupported_reference_bases() {
        let s = random(90);
        let r = reference(&format!(
            "S\ta\t{s}\nL\ta\t+\ta\t+\t0M\nP\tone#1#pt\ta+\t*\tTP:Z:circular\n"
        ));
        let seq = [&s.as_bytes()[70..], &s.as_bytes()[..30]].concat();
        let hits = Mapper::new(&r).map(&seq);
        let fp = hits.first().unwrap();
        assert_eq!(fp.intervals, vec![(0, 0, 30), (0, 70, 90)]);
        assert_eq!(fp.edges.len(), 1);
        let mut c = vec![vec![0; 90]];
        count_ranges(&mut c, fp);
        assert_eq!(covered_ranges(&c[0]), vec![(0, 30), (70, 90)]);
    }
    #[test]
    fn second_source_allele_is_used_and_novel_sequence_is_unmatched() {
        let s = random(90);
        let mut variant = s.as_bytes().to_vec();
        variant[45] = if variant[45] == b'A' { b'C' } else { b'A' };
        let r = reference(&format!(
            "S\ta\t{s}\nS\tb\t{}\nP\tone#1#pt\ta+\t*\nP\ttwo#1#pt\tb+\t*\n",
            std::str::from_utf8(&variant).unwrap()
        ));
        let hits = Mapper::new(&r).map(&variant[15..75]);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits.first().unwrap().intervals[0].0, 1);
        variant[35] = if variant[35] == b'A' { b'C' } else { b'A' };
        assert!(Mapper::new(&r).map(&variant[15..75]).is_empty());
    }
    #[test]
    fn reverse_match_with_central_rarest_anchor_is_not_suppressed() {
        let s = random(81);
        let r = reference(&format!("S\ta\t{s}\nP\tone#1#pt\ta+\t*\n"));
        let m = Mapper::new(&r);
        assert_eq!(m.map(&revcomp(s.as_bytes())).len(), 1);
    }
    #[test]
    fn projection_excludes_uncovered_dna_and_integration_preserves_novel_dna() {
        let s = random(160);
        let r = reference(&format!(
            "S\ta\t{s}\nP\tone#1#pt\ta+\t*\nP\ttwo#1#pt\ta+\t*\n"
        ));
        let dir = std::env::temp_dir().join(format!("ovasm-project-test-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let reads = dir.join("reads.fa");
        fs::write(&reads, format!(">r\n{}\n", &s[30..100])).unwrap();
        let report = project(&r, &[reads], "target", &dir).unwrap();
        assert_eq!(report["exact_matching_records"], 1);
        assert_eq!(report["certain_exact_reference_bases"], 70);
        let observed = parse_gfa(&dir.join("observed-reference.gfa")).unwrap();
        assert_eq!(observed.seqs, vec![s.as_bytes()[30..100].to_vec()]);
        let novel = dir.join("novel.gfa");
        let n = revcomp(&s.as_bytes()[100..]);
        fs::write(
            &novel,
            format!(
                "H\tVN:Z:1.0\tsn:Z:target_denovo\nS\tn\t{}\nP\ttarget_denovo#1#pt\tn+\t*\n",
                std::str::from_utf8(&n).unwrap()
            ),
        )
        .unwrap();
        let integrated = export_individual(
            &dir.join("observed-reference.gfa"),
            Some(&novel),
            "target",
            &dir,
        )
        .unwrap();
        assert_eq!(integrated["stored_bases"], 130);
        assert_eq!(integrated["verified_input_paths"], 1);
        assert_eq!(integrated["complete_assembly"], false);
        fs::remove_dir_all(&dir).unwrap();
    }
    #[test]
    fn loose_ends_are_segment_ends_without_a_link() {
        let chain = reference("S\ta\tACGT\nS\tb\tGG\nL\ta\t+\tb\t-\t0M\nP\tone#1#pt\ta+,b-\t*\n");
        assert_eq!(dead_ends(&chain.graph), 2);
        let circle = reference(
            "S\ta\tACGT\nS\tb\tGG\nL\ta\t+\tb\t-\t0M\nL\tb\t-\ta\t+\t0M\nP\tone#1#pt\ta+,b-\t*\tTP:Z:circular\n",
        );
        assert_eq!(dead_ends(&circle.graph), 0);
    }

    #[test]
    fn a_closed_molecule_gets_its_join_segment_and_a_circular_walk() {
        let gfa = "H\tVN:Z:1.0\nS\ts.u0\tAAAACCCC\nS\ts.u1\tGGGTT\nL\ts.u0\t+\ts.u1\t-\t0M\nP\ts#1#pt.1\ts.u0+,s.u1-\t0M\tCH:i:1\n";
        let molecule = b"AAAACCCCAACCC";
        let closed = close_gfa(gfa, molecule, b"TGT", "read_pairs", "", 0).unwrap().unwrap();
        assert!(closed.contains("S\ts.read_pairs_join\tTGT"));
        assert!(closed.contains("P\ts#1#pt.1\ts.u0+,s.u1-,s.read_pairs_join+\t0M,0M\tCH:i:1\tTP:Z:circular\tcj:Z:read_pairs"));
        let p = std::env::temp_dir().join(format!("ovasm-closed-{}.gfa", std::process::id()));
        fs::write(&p, &closed).unwrap();
        assert_eq!(dead_ends(&parse_gfa(&p).unwrap()), 0);
        fs::remove_file(p).unwrap();
        // no walk spells another sequence
        assert!(close_gfa(gfa, b"AAAACCCC", b"T", "read_pairs", "", 0).unwrap().is_none());
    }

    #[test]
    fn reference_runs_rank_the_pairings_they_hold() {
        let (a, r, b, c) = (random(200), &random(400)[300..], &random(700)[400..], &random(1000)[700..]);
        let g = reference(&format!(
            "S\tA\t{a}\nS\tR\t{r}\nS\tB\t{b}\nS\tC\t{c}\nL\tA\t+\tR\t+\t0M\nL\tR\t+\tB\t+\t0M\nL\tR\t+\tC\t+\t0M\nP\tx#1#mt\tA+,R+,B+\t*\n"
        ));
        let index: BTreeMap<&str, usize> = g.graph.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
        let s = |n: &str| (n.to_string(), true);
        let steps_b = vec![s("A"), s("R"), s("B")];
        let steps_c = vec![s("A"), s("R"), s("C")];
        let repeats: BTreeSet<String> = [String::from("R")].into();
        let mut pairings = vec![pairings_of(&steps_b, false, &repeats), pairings_of(&steps_c, false, &repeats)];
        assert_eq!(pairings[0].len(), 1);
        // two runs: one holds A R B, one A R C reversed; a third holds A R B again
        let walks = vec![
            ([a.as_bytes(), r.as_bytes(), b.as_bytes()].concat(), false),
            (revcomp(&[a.as_bytes(), r.as_bytes(), c.as_bytes()].concat()), false),
            ([a.as_bytes(), r.as_bytes(), b.as_bytes()].concat(), false),
        ];
        let names = vec!["one#1#mt".to_string(), "two#1#mt".to_string(), "three#1#mt".to_string()];
        // A third distinct pairing sharing both probes must not reuse IDs from the
        // previous pairing's exit. This occurs at repeated flanks in real panels.
        pairings.push(vec![(s("A"), s("R"), s("A"))]);
        let p = reference_prior(&g.graph, &index, &BTreeMap::new(), &pairings, &walks, &names);
        assert_eq!(p.runs, 3);
        assert_eq!(p.runs_with_all[0], vec!["one", "three"]);
        assert_eq!(p.runs_with_all[1], vec!["two"]);
        assert!(p.scores[0] > p.scores[1]);
        assert!(p.runs_with_all[2].is_empty());
        let without_independent_prior = reference_prior(&g.graph, &index, &BTreeMap::new(), &pairings, &[], &[]);
        assert_eq!(without_independent_prior.runs, 0);
        assert!(without_independent_prior.scores.iter().all(|&score| score == 0.0));
    }

    #[test]
    fn a_molecule_has_one_key_however_it_is_written() {
        let s = |v: &[(&str, bool)]| v.iter().map(|(n, o)| (n.to_string(), *o)).collect::<Vec<_>>();
        let a = s(&[("u0", true), ("u9", true), ("u1", false)]);
        let rotated = s(&[("u9", true), ("u1", false), ("u0", true)]);
        let reversed = s(&[("u1", true), ("u9", false), ("u0", false)]);
        assert_eq!(walk_key(&a, true), walk_key(&rotated, true));
        assert_eq!(walk_key(&a, true), walk_key(&reversed, true));
        // a linear walk is the same backwards, not from another step
        assert_eq!(walk_key(&a, false), walk_key(&reversed, false));
        assert_ne!(walk_key(&a, false), walk_key(&rotated, false));
    }

    #[test]
    fn compaction_keeps_branches_and_all_bases() {
        let r=reference("S\ta\tAAAA\nS\tb\tC\nS\tc\tG\nS\td\tTTTT\nL\ta\t+\tb\t+\t0M\nL\ta\t+\tc\t+\t0M\nL\tb\t+\td\t+\t0M\nL\tc\t+\td\t+\t0M\nP\tone#1#pt\ta+,b+,d+\t*\nP\ttwo#1#pt\ta+,c+,d+\t*\n");
        let walks = unitigs(&r.graph);
        assert_eq!(walks.len(), 4);
        assert_eq!(walks.iter().map(|(w, _)| w.len()).sum::<usize>(), 4);
    }
    #[test]
    fn parallel_exact_alleles_merge_but_distinct_alleles_and_isolates_do_not() {
        let p = std::env::temp_dir().join(format!("ovasm-context-test-{}.gfa", std::process::id()));
        fs::write(&p,"H\tVN:Z:1.0\nS\tl\tAAAA\nS\tx\tC\nS\ty\tG\nS\ta\tA\nS\tr\tTTTT\nS\tisolated\tC\nL\tl\t+\tx\t+\t0M\nL\tx\t+\tr\t+\t0M\nL\tl\t+\ty\t-\t0M\nL\ty\t-\tr\t+\t0M\nL\tl\t+\ta\t+\t0M\nL\ta\t+\tr\t+\t0M\nP\tfirst#1#pt\tl+,x+,r+\t*\nP\tsecond#1#pt\tl+,y-,r+\t*\n").unwrap();
        assert_eq!(coalesce_parallel(&p).unwrap(), 1);
        let g = parse_gfa(&p).unwrap();
        assert_eq!(g.names.len(), 5);
        assert_eq!(g.links.len(), 4);
        assert!(g.names.iter().any(|n| n == "isolated"));
        let paths: Vec<_> = fs::read_to_string(&p)
            .unwrap()
            .lines()
            .filter(|s| s.starts_with("P\t"))
            .map(|s| s.split('\t').nth(2).unwrap().to_string())
            .collect();
        assert_eq!(paths[0], paths[1]);
        fs::remove_file(p.with_extension("parallel-nodes.tsv")).unwrap();
        fs::remove_file(p).unwrap();
    }
}
