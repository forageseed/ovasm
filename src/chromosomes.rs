//! How many chromosomes an organelle's molecules are, and which molecules are conformations of
//! the same one (what recombination across a repeat turns into each other).
//!
//! `linearize` writes the fewest molecules that explain the graph, and that count is no count of
//! chromosomes: the Trifolium striatum mitochondrion is two circles (242,524 and 41,849 bp) that
//! two repeats with reads for both of their pairings (134:140 and 147:161) turn into each other,
//! one chromosome; Nipponbare's three molecules are one chromosome too. The calls:
//!
//! 1. sequences joined by a read-supported link are one chromosome;
//! 2. the molecules of one chromosome are its conformations; each has a share, the reads of the
//!    pairing it takes at the least supported repeat it crosses;
//! 3. molecules are different chromosomes when no read-supported link joins them, or when every
//!    read across a repeat they share takes the pairing that keeps them apart, enough reads for
//!    the other pairing's share to be below `MAX_MISSING_SHARE` at 95%;
//! 4. a repeat they share that no read crosses, or too few, leaves a range of counts;
//! 5. a component far shallower than the main one (`SHALLOW`) without sequence of the organelle's
//!    seeds is possibly nuclear or contamination, and not counted, when its depth is the whole
//!    library's (`--depths`);
//! 6. any other component (none is joined to the main one) at `SOURCE_FOLD` times the main one's
//!    depth or more, or at that share of it or less, is of a source still to be found
//!    (`source_pending`: another mitochondrial type, a high-copy molecule of its own, or
//!    contamination): not counted, only in the range's maximum. In the kept reads' depth this also
//!    takes a component an incomplete recruitment left shallow: Glycine max's 59.5 kb component is
//!    at 37% of the main one's depth in the kept reads, and at 1,253x against 536x in the whole
//!    library; its 62,661 bp circle (442x) is counted.
//!
//! The molecules and the graph do not change; their FASTA headers and GFA paths are annotated.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

use anyhow::{Context, Result};
use rustc_hash::FxHashSet;
use serde::Serialize;
use serde_json::Value;

use crate::kmer::CanonicalKmers;

/// Fewest reads on a link for it to join sequences (`solve linearize --min-reads`).
const MIN_LINK_READS: u64 = 2;
/// A repeat whose reads all take one pairing keeps apart the molecules that pairing separates
/// when the missing pairing's share is below this at 95%: 1 - 0.05^(1/n) for n reads, so from 59
/// reads on (Nipponbare's u29 and u30, 139 and 187 reads; its u10, 10 reads, would not do).
pub const MAX_MISSING_SHARE: f64 = 0.05;
/// A component under this share of the main component's depth (rule 5).
pub const SHALLOW: f64 = 0.5;
/// A component unjoined to the main one at this many times its depth, or this share of it, is of
/// a source still to be found (rule 6).
pub const SOURCE_FOLD: f64 = 2.0;
/// Seed sequence a component must hold, in bp of reads-free seed k-mer blocks, to count as the
/// organelle's own (rule 5): a gene or two of the land-plant seeds.
const MIN_SEED_BP: usize = 300;
const SEED_K: usize = 21;
/// A short-read run does not deliver a molecule whose every component is free of the main one,
/// holds under `MIN_SEED_BP` of seed sequence, closes no circle and has no segment as long as
/// this many reads (`withhold`): pieces of a nuclear family the reads could not join into longer
/// sequence, whatever they add up to (in the whole ZM4 library two such components of 2,009 and
/// 2,016 bp, of segments of 60-402 bp). Not five: JN-L's graph holds unplaced pieces of its
/// mitochondrion's own repeats of 532-698 bp, on its reference at 97-99% of their length. An
/// empirical bound from these two samples alone (`WITHHOLD_RULE`): the pieces' sequence does not
/// tell them apart, JN-L's sharing 0-15% of their 21-mers with its delivered molecules (the other
/// copy of each repeat is not assembled) and ZM4's none. ZM4's read-pair recruitment left 175 pieces of 60-683 bp (20.9 kb, 166 of
/// them on the alfalfa nuclear genome, 155 at five copies or more) in two components unjoined to
/// its mitochondrion, at 28-141x against its 123x, and five molecules of 226-583 bp of them were
/// delivered beside its 306,690 bp one. Depth does not tell them: a nuclear family in the
/// organelle's depth band stands at its depth. A small circle of a multipartite mitochondrion
/// without seed genes is kept (it closes), as is any free component of a few reads' length.
pub const WITHHOLD_READS: usize = 3;
/// Reads a subcircle's closing junction must hold to be delivered apart (`withhold_subcircles`).
pub const SUBCIRCLE_MIN_CLOSING_READS: u64 = 3;
/// What `withhold_subcircles` rests on, written to chromosomes.json (`subcircle_rule`).
pub const SUBCIRCLE_RULE: &str = "two tiers for a circle sharing its component with a longer molecule. Shorter than one \
median read: never a molecule of its own (the reads cannot tell it from a tandem unit or variant of the longer molecule); \
it moves to molecules.withheld.fasta as a short recombination unit or variant, and any segment only it walks stays in \
organelle.gfa and is named with its bp. At least one median read long: withheld only when every segment of it is on the \
longer molecule's path and fewer than 3 reads cross its closing junction; one with a segment of its own is delivered";
/// What `withhold` rests on, written to chromosomes.json (`withhold_rule`).
pub const WITHHOLD_RULE: &str = "a free component without seed sequence (under 300 bp), with no circle and no segment of 3 median read lengths is not delivered; the length bound is empirical, from two samples: ZM4 (nuclear pieces up to 402 bp brought in by read pairs) and JN-L (unplaced pieces of the mitochondrion's own repeats of 532-698 bp, kept)";

/// One-sided 95% upper bound of a share seen 0 times in `n`.
pub fn missing_share_upper(n: u64) -> f64 {
    if n == 0 {
        1.0
    } else {
        1.0 - 0.05f64.powf(1.0 / n as f64)
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct RepeatCall {
    pub segment: String,
    pub length: usize,
    /// Reads for (entry0 -> exit0 + entry1 -> exit1) and (entry0 -> exit1 + entry1 -> exit0);
    /// none when no read crosses it.
    pub pairings: Option<(u64, u64)>,
    /// interconvertible, apart, too_few_reads or not_crossed
    pub call: &'static str,
    /// 95% upper bound of the missing pairing's share, when one pairing has no reads.
    pub missing_share_upper: Option<f64>,
    /// The molecules (FASTA order, from 1) that cross it.
    pub molecules: Vec<usize>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Conformation {
    /// Its molecule in molecules.fasta (from 1) and its name there.
    pub molecule: usize,
    pub name: String,
    pub length: usize,
    pub circular: bool,
    /// Per-molecule chromosome status: `counted`, `source_pending`, or `fragment_unresolved`.
    pub status: &'static str,
    /// Reads of the pairing it takes at the least supported repeat it crosses, over the reads of
    /// both pairings there; 1 when it crosses none with reads.
    pub share: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct Chromosome {
    pub index: usize,
    pub conformations: Vec<Conformation>,
    pub segments: usize,
    pub bp: usize,
    pub depth: f64,
    pub seed_bp: Option<usize>,
    /// Its segments in the assembly graph (`withhold`).
    #[serde(skip)]
    pub segment_names: Vec<String>,
    /// Its longest segment (`withhold`).
    #[serde(skip)]
    pub longest_segment: usize,
    /// counted, or source_pending (rule 6)
    pub status: &'static str,
    /// Why it is source_pending.
    pub reason: Option<String>,
    pub repeats: Vec<RepeatCall>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Excluded {
    pub segments: Vec<String>,
    pub bp: usize,
    pub depth: f64,
    pub seed_bp: Option<usize>,
    /// Its longest segment (`withhold`).
    pub longest_segment: usize,
    /// Taken out of the organelle graph (`withhold`): without seed sequence and no segment as
    /// long as the bound, as the withheld molecules' components.
    pub withheld: bool,
    /// possibly_nuclear_or_contamination (rule 5), or unplaced (no molecule)
    pub reason: &'static str,
}

/// Length of the GFA segment record split into `f` (`S name seq tags...`): its `LN:i` tag when it
/// has one, else its sequence's length; a sequence of `*` (not stored) without `LN` is 0, not 1.
fn gfa_segment_length(f: &[&str]) -> usize {
    if let Some(n) = f.iter().skip(3).find_map(|t| t.strip_prefix("LN:i:")?.parse::<usize>().ok()) {
        return n;
    }
    match f.get(2) {
        Some(&"*") | None => 0,
        Some(s) => s.len(),
    }
}

/// What a withheld circle shorter than a read is taken for (`withhold_subcircles`).
#[derive(Debug, Clone, Serialize)]
pub struct SubcircleNote {
    /// `short_recombination_unit_or_variant`: a tandem unit, a recombination product or the
    /// other side of a variant or bubble on the longer molecule, not a molecule of its own.
    pub kind: &'static str,
    /// Segments it walks that the longer molecule's path does not; they stay in organelle.gfa.
    pub own_segments: Vec<String>,
    /// Their bases in the assembly graph (segment lengths, overlaps included).
    pub own_segment_bp: usize,
}

/// A molecule not delivered (`withhold`), written to molecules.withheld.fasta.
#[derive(Debug, Clone, Serialize)]
pub struct Withheld {
    /// Its place in molecules.fasta before (from 1), its name and length.
    pub molecule: usize,
    pub name: String,
    pub length: usize,
    /// The components holding it (chromosome indices of chromosomes.json) and their segments
    /// in the assembly graph (assembly.gfa; their sequence in components.withheld.fasta).
    pub components: Vec<usize>,
    pub segments: Vec<String>,
    /// The four criteria, each as it stands: joined to the main component (no), seed sequence
    /// against `min_seed_bp`, a circle among its molecules (no), bases against `max_bp`.
    pub joined_to_main: bool,
    pub seed_bp: Option<usize>,
    pub min_seed_bp: usize,
    pub circular: bool,
    pub components_bp: usize,
    /// Its components' longest segment, against `max_bp`.
    pub longest_segment: usize,
    pub max_bp: usize,
    pub reason: &'static str,
    /// A circle shorter than a read (`withhold_subcircles`): what it is taken for and the
    /// sequence only it holds, which stays in the graph.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub subcircle: Option<SubcircleNote>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ChromosomeReport {
    /// An estimate for the represented graph, not a certified physical chromosome count.
    pub count: Option<usize>,
    /// Bounds for represented graph groups, not bounds on unobserved biological molecules.
    pub range: (usize, usize),
    /// Disconnected components contain linear paths that may be assembly fragments.
    pub fragmented_components: bool,
    /// Components of a source still to be found (rule 6), in `range`'s maximum only.
    pub source_pending: usize,
    pub reasons: Vec<String>,
    /// "library" (`--depths`, whole-library k-mer depth) or "kept_reads" (assembly dp)
    pub depth_source: &'static str,
    pub max_missing_share: f64,
    pub shallow: f64,
    pub source_fold: f64,
    pub chromosomes: Vec<Chromosome>,
    pub excluded: Vec<Excluded>,
    /// Molecules not delivered (`withhold`); none unless a run asks.
    pub withheld: Vec<Withheld>,
    /// The rule `withhold` applied (`WITHHOLD_RULE`), when a run asked for it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub withhold_rule: Option<&'static str>,
    /// The rule `withhold_subcircles` applied (`SUBCIRCLE_RULE`), when a run asked for it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub subcircle_rule: Option<&'static str>,
    pub elapsed_seconds: f64,
    pub cpu_seconds: Option<f64>,
    pub stage_peak_rss_mb: Option<f64>,
    pub peak_rss_mb: Option<f64>,
}

struct Molecule {
    name: String,
    /// Its record in molecules.fasta (from 1): `molecule_records`.
    number: usize,
    path: Vec<(String, bool)>,
    length: usize,
    circular: bool,
}

fn oriented(s: &str) -> (String, bool) {
    let forward = !s.ends_with('-');
    (s.trim_end_matches(['+', '-']).to_string(), forward)
}

fn flip(o: &(String, bool)) -> (String, bool) {
    (o.0.clone(), !o.1)
}

/// Which pairing (0 or 1) a molecule takes at `repeat` (in the orientation evidence reports it)
/// at each place its path crosses it.
fn pairings_taken(m: &Molecule, repeat: &(String, bool), entries: &[(String, bool)], exits: &[(String, bool)]) -> Vec<usize> {
    let n = m.path.len();
    let mut out = Vec::new();
    for i in 0..n {
        if m.path[i].0 != repeat.0 || (!m.circular && (i == 0 || i + 1 == n)) {
            continue;
        }
        let (prev, next) = (&m.path[(i + n - 1) % n], &m.path[(i + 1) % n]);
        let (entry, exit) = if m.path[i].1 == repeat.1 {
            (prev.clone(), next.clone())
        } else {
            (flip(next), flip(prev))
        };
        let e = entries.iter().position(|x| *x == entry);
        let x = exits.iter().position(|y| *y == exit);
        if let (Some(e), Some(x)) = (e, x) {
            out.push(usize::from(e != x));
        }
    }
    out
}

/// Bp of `seq` in runs of k-mers found in `seeds`.
fn seed_bp(seq: &[u8], seeds: &FxHashSet<u64>) -> usize {
    let (mut bp, mut run_end) = (0usize, 0usize);
    for (pos, kmer) in CanonicalKmers::new(seq, SEED_K) {
        if seeds.contains(&kmer) {
            let end = pos + SEED_K;
            bp += end - run_end.max(pos);
            run_end = end;
        }
    }
    bp
}

/// The calls of one organelle's output: its graph, evidence and linearization (FASTA order of
/// molecules), optional whole-library depths per segment and optional seed k-mers.
/// The record (from 1) and name in molecules.fasta of each molecule entry of the components'
/// best covers, in the components' order. linearize names every entry after its record
/// (`linear` when it is the only one, else `linear.N`, numbered by length, not by component);
/// a report without names keeps the components' order, as before names were written.
/// The molecule number a record name in molecules.fasta stands for, of `n` molecules: `linear`
/// (the only one) is 1, `linear.N` is N. Shared by chromosomes.json, the FASTA and GFA labels
/// and the PanSN path names `assemble unify` writes, so all of them number a molecule alike.
pub(crate) fn record_number(name: &str, n: usize) -> Option<usize> {
    match name {
        "linear" if n == 1 => Some(1),
        _ => name.strip_prefix("linear.").and_then(|x| x.parse::<usize>().ok()).filter(|&x| (1..=n).contains(&x)),
    }
}

fn molecule_records(linearization: &Value) -> Vec<(usize, String)> {
    let entries: Vec<&Value> = linearization["components"]
        .as_array()
        .into_iter()
        .flatten()
        .flat_map(|c| c["best"]["molecules"].as_array().into_iter().flatten())
        .collect();
    let n = entries.len();
    entries
        .iter()
        .enumerate()
        .map(|(k, m)| {
            let named = m["name"].as_str().and_then(|s| record_number(s, n));
            match named {
                Some(x) => (x, m["name"].as_str().unwrap_or_default().to_string()),
                None => (k + 1, if n == 1 { "linear".to_string() } else { format!("linear.{}", k + 1) }),
            }
        })
        .collect()
}

pub fn call(
    gfa: &Path,
    evidence: &Value,
    linearization: &Value,
    depths: Option<&BTreeMap<String, f64>>,
    seeds: Option<&FxHashSet<u64>>,
) -> Result<ChromosomeReport> {
    let stage_guard = crate::metrics::StageGuard::start("chromosomes");
    crate::repeat_depth::validate_report_graph(gfa, evidence)?;
    let text = fs::read_to_string(gfa).with_context(|| format!("cannot read {}", gfa.display()))?;
    let mut length = BTreeMap::new();
    let mut dp = BTreeMap::new();
    let mut seq_seed = BTreeMap::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.first() != Some(&"S") || f.len() < 3 {
            continue;
        }
        length.insert(f[1].to_string(), f[2].len());
        if let Some(d) = f[3..].iter().find_map(|t| t.strip_prefix("dp:f:")?.parse::<f64>().ok()) {
            dp.insert(f[1].to_string(), d);
        }
        if let Some(s) = seeds {
            seq_seed.insert(f[1].to_string(), seed_bp(f[2].as_bytes(), s));
        }
    }
    let depth_of = |s: &str| match depths {
        Some(d) => d.get(s).copied(),
        None => dp.get(s).copied(),
    };
    // rule 1: components of read-supported links
    let names: Vec<String> = length.keys().cloned().collect();
    let index: BTreeMap<&str, usize> = names.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
    let mut parent: Vec<usize> = (0..names.len()).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for l in evidence["links"].as_array().into_iter().flatten() {
        if l["reads"].as_u64().unwrap_or(0) < MIN_LINK_READS {
            continue;
        }
        let a = oriented(l["from"].as_str().unwrap_or_default()).0;
        let b = oriented(l["to"].as_str().unwrap_or_default()).0;
        if let (Some(&a), Some(&b)) = (index.get(a.as_str()), index.get(b.as_str())) {
            let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
            parent[ra] = rb;
        }
    }
    let mut members: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    for (i, s) in names.iter().enumerate() {
        members.entry(find(&mut parent, i)).or_default().push(s.clone());
    }
    let mut molecules = Vec::new();
    let records = molecule_records(linearization);
    for c in linearization["components"].as_array().into_iter().flatten() {
        for m in c["best"]["molecules"].as_array().into_iter().flatten() {
            let (number, name) = records[molecules.len()].clone();
            molecules.push(Molecule {
                name,
                number,
                path: m["path"].as_str().unwrap_or_default().split_whitespace().map(oriented).collect(),
                length: m["length"].as_u64().unwrap_or(0) as usize,
                circular: m["circular"].as_bool().unwrap_or(false),
            });
        }
    }
    let repeats: BTreeMap<String, &Value> = evidence["repeats"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|r| (oriented(r["repeat"].as_str().unwrap_or_default()).0, r))
        .collect();
    let repeat_segments: BTreeSet<String> = evidence["repeat_segments"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|s| s.as_str().map(|s| oriented(s).0))
        .chain(repeats.keys().cloned())
        .collect();
    // the components, largest first; the main one is the largest with molecules
    let mut comps: Vec<Vec<String>> = members.into_values().collect();
    comps.sort_by_key(|c| std::cmp::Reverse(c.iter().map(|s| length[s]).sum::<usize>()));
    let weighted = |c: &[String]| {
        let (mut sum, mut bp) = (0.0, 0usize);
        for s in c {
            if let Some(d) = depth_of(s) {
                sum += d * length[s] as f64;
                bp += length[s];
            }
        }
        (bp > 0).then(|| sum / bp as f64)
    };
    let uses = |m: &Molecule, c: &BTreeSet<&str>| m.path.iter().any(|o| c.contains(o.0.as_str()));
    let main_depth = comps
        .iter()
        .find(|c| {
            let set: BTreeSet<&str> = c.iter().map(String::as_str).collect();
            molecules.iter().any(|m| uses(m, &set))
        })
        .and_then(|c| weighted(c));
    let mut report = ChromosomeReport {
        count: None,
        range: (0, 0),
        fragmented_components: false,
        source_pending: 0,
        reasons: Vec::new(),
        depth_source: if depths.is_some() { "library" } else { "kept_reads" },
        max_missing_share: MAX_MISSING_SHARE,
        shallow: SHALLOW,
        source_fold: SOURCE_FOLD,
        chromosomes: Vec::new(),
        excluded: Vec::new(),
        withheld: Vec::new(),
        withhold_rule: None,
        subcircle_rule: None,
        elapsed_seconds: 0.0,
        cpu_seconds: None,
        stage_peak_rss_mb: None,
        peak_rss_mb: None,
    };
    let (mut lo, mut hi, mut counted_circular_lo) = (0usize, 0usize, 0usize);
    let mut main_seen = false;
    for c in &comps {
        let set: BTreeSet<&str> = c.iter().map(String::as_str).collect();
        let bp: usize = c.iter().map(|s| length[s]).sum();
        let depth = weighted(c).unwrap_or(0.0);
        let seed: Option<usize> = seeds.map(|_| c.iter().map(|s| seq_seed[s]).sum());
        let mine: Vec<usize> = (0..molecules.len()).filter(|&i| uses(&molecules[i], &set)).collect();
        if mine.is_empty() {
            report.excluded.push(Excluded {
                segments: c.clone(),
                bp,
                depth,
                seed_bp: seed,
                longest_segment: c.iter().map(|s| length[s]).max().unwrap_or(0),
                withheld: false,
                reason: "unplaced",
            });
            continue;
        }
        let is_main = !main_seen;
        main_seen = true;
        let shallow = main_depth.is_some_and(|m| depth < SHALLOW * m);
        let no_seed = seed.is_some_and(|b| b < MIN_SEED_BP);
        if shallow && no_seed && depths.is_some() {
            report.excluded.push(Excluded {
                segments: c.clone(),
                bp,
                depth,
                seed_bp: seed,
                longest_segment: c.iter().map(|s| length[s]).max().unwrap_or(0),
                withheld: false,
                reason: "possibly_nuclear_or_contamination",
            });
            continue;
        }
        // rules 2-4 over the repeats its molecules share: molecules sharing a repeat with reads for
        // both pairings are one chromosome; one with too few reads, or none, joins them only at the
        // range's minimum; one read for one pairing alone, enough of them, keeps them apart. A
        // molecule sharing no repeat with the others is one chromosome with them (rule 1).
        let mut calls = Vec::new();
        let mut share = vec![1.0f64; molecules.len()];
        let slot: BTreeMap<usize, usize> = mine.iter().enumerate().map(|(j, &i)| (i, j)).collect();
        let mut joined: Vec<usize> = (0..mine.len()).collect();
        let mut joined_or_open = joined.clone();
        let mut involved = vec![false; mine.len()];
        let mut open = 0usize;
        for s in c.iter().filter(|s| repeat_segments.contains(*s)) {
            let crossing: Vec<usize> = mine
                .iter()
                .copied()
                .filter(|&i| molecules[i].path.iter().any(|o| &o.0 == s))
                .collect();
            let shared = crossing.len() > 1;
            let unite = |sets: &mut [&mut Vec<usize>]| {
                for w in crossing.windows(2) {
                    let (a, b) = (slot[&w[0]], slot[&w[1]]);
                    for p in sets.iter_mut() {
                        let (ra, rb) = (find(p, a), find(p, b));
                        p[ra] = rb;
                    }
                }
            };
            if shared {
                for i in &crossing {
                    involved[slot[i]] = true;
                }
            }
            let Some(r) = repeats.get(s) else {
                if shared {
                    open += 1;
                    unite(&mut [&mut joined_or_open]);
                }
                calls.push(RepeatCall {
                    segment: s.clone(),
                    length: length[s],
                    pairings: None,
                    call: "not_crossed",
                    missing_share_upper: None,
                    molecules: crossing.iter().map(|&i| molecules[i].number).collect(),
                });
                continue;
            };
            let p = r["pairing_reads"].as_array().map_or((0, 0), |v| {
                (v[0].as_u64().unwrap_or(0), v.get(1).and_then(Value::as_u64).unwrap_or(0))
            });
            let n = p.0 + p.1;
            let upper = (p.0.min(p.1) == 0).then(|| missing_share_upper(n));
            let call = match upper {
                None => "interconvertible",
                Some(_) if n == 0 => "not_crossed",
                Some(u) if u < MAX_MISSING_SHARE => "apart",
                Some(_) => "too_few_reads",
            };
            if shared {
                match call {
                    "apart" => {}
                    "interconvertible" => unite(&mut [&mut joined, &mut joined_or_open]),
                    _ => {
                        open += 1;
                        unite(&mut [&mut joined_or_open]);
                    }
                }
            }
            let rep = oriented(r["repeat"].as_str().unwrap_or_default());
            let side = |key: &str| -> Vec<(String, bool)> {
                r[key].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(oriented)).collect()
            };
            let (entries, exits) = (side("entries"), side("exits"));
            for &i in &crossing {
                for k in pairings_taken(&molecules[i], &rep, &entries, &exits) {
                    let reads = if k == 0 { p.0 } else { p.1 };
                    if n > 0 {
                        share[i] = share[i].min(reads as f64 / n as f64);
                    }
                }
            }
            calls.push(RepeatCall {
                segment: s.clone(),
                length: length[s],
                pairings: Some(p),
                call,
                missing_share_upper: upper,
                molecules: crossing.iter().map(|&i| molecules[i].number).collect(),
            });
        }
        // groups of the molecules that share repeats (the others join any of them): with the
        // open repeats joining, the fewest chromosomes; without, the most
        let groups = |p: &mut Vec<usize>| {
            let roots: BTreeSet<usize> =
                (0..mine.len()).filter(|&j| involved[j]).map(|j| find(p, j)).collect();
            roots.len().max(1)
        };
        let at_least = groups(&mut joined_or_open);
        let at_most = groups(&mut joined);
        // rule 6: how far its depth is from the main one's, either way
        let fold = main_depth
            .filter(|&m| m > 0.0 && depth > 0.0)
            .map(|m| (depth / m).max(m / depth));
        let (status, reason) = if !is_main && fold.is_some_and(|f| f >= SOURCE_FOLD) {
            let main = main_depth.unwrap_or(0.0);
            let why = format!(
                "a component of {bp} bp unjoined to the main one is at {depth:.1} against its {main:.1} \
                 ({} depth, {:.2} times): its source is to be found (another mitochondrial type, a \
                 high-copy molecule of its own, or contamination)",
                report.depth_source,
                depth / main,
            );
            report.reasons.push(why.clone());
            report.source_pending += 1;
            ("source_pending", Some(why))
        } else {
            lo += at_least;
            if mine.iter().all(|&i| molecules[i].circular) {
                counted_circular_lo += at_least;
            }
            ("counted", None)
        };
        hi += at_most;
        if at_most > at_least {
            report.reasons.push(format!(
                "{} repeat(s) shared by molecules {:?} without enough reads across them",
                open,
                mine.iter().map(|&i| molecules[i].number).collect::<Vec<_>>()
            ));
        }
        report.chromosomes.push(Chromosome {
            index: report.chromosomes.len() + 1,
            conformations: mine
                .iter()
                .map(|&i| Conformation {
                    molecule: molecules[i].number,
                    name: molecules[i].name.clone(),
                    length: molecules[i].length,
                    circular: molecules[i].circular,
                    status,
                    share: share[i],
                })
                .collect(),
            segments: c.len(),
            segment_names: c.clone(),
            longest_segment: c.iter().map(|s| length[s]).max().unwrap_or(0),
            bp,
            depth,
            seed_bp: seed,
            status,
            reason,
            repeats: calls,
        });
    }
    // A disconnected linear path may be a piece of a chromosome shared with another component.
    // No edge is not evidence of biological separation: do not count these as established
    // chromosomes merely because incomplete assembly split them. Preserve components and paths.
    let fragmented = report.chromosomes.len() > 1
        && report.chromosomes.iter().any(|c| c.conformations.iter().any(|m| !m.circular));
    if fragmented {
        let range_lo = if counted_circular_lo > 0 { counted_circular_lo } else { usize::from(lo > 0) };
        report.fragmented_components = true;
        report.reasons.push("Disconnected graph components include linear paths; they may be assembly fragments. The range describes represented graph groups, not biological chromosome-count bounds.".into());
        for c in &mut report.chromosomes {
            if c.conformations.iter().any(|m| !m.circular) {
                let mixed = c.conformations.iter().any(|m| m.circular);
                let why = if mixed {
                    "contains closed circular molecule(s) alongside unconnected linear assembly path; biological separation is unresolved"
                } else {
                    "unconnected linear assembly path; biological separation is unresolved"
                };
                c.reason = Some(match c.reason.take() {
                    Some(previous) => format!("{previous}; {why}"),
                    None => why.into(),
                });
                c.status = "fragment_unresolved";
                for m in &mut c.conformations {
                    if !m.circular {
                        m.status = "fragment_unresolved";
                    }
                }
            }
        }
        report.range = (range_lo, hi);
        report.count = None;
    } else {
        report.range = (lo, hi);
        report.count = (lo == hi).then_some(lo);
    }
    let stage = stage_guard.finish();
    report.elapsed_seconds = stage.elapsed_seconds;
    report.cpu_seconds = stage.cpu_seconds;
    report.stage_peak_rss_mb = stage.stage_peak_rss_mb;
    report.peak_rss_mb = stage.peak_rss_mb;
    Ok(report)
}

/// The chromosome and conformation of each molecule (FASTA order, from 1).
fn labels(report: &ChromosomeReport) -> BTreeMap<usize, (usize, usize, f64, &'static str)> {
    let mut out = BTreeMap::new();
    for c in &report.chromosomes {
        for (j, conf) in c.conformations.iter().enumerate() {
            out.insert(conf.molecule, (c.index, j + 1, conf.share, conf.status));
        }
    }
    out
}

/// The molecules a short-read run does not deliver (`WITHHOLD_READS`): every component holding
/// one is free of the main component (the first), holds seed sequence and under `MIN_SEED_BP` of
/// it, has no circular molecule and no segment of `max_bp` or more. Without seeds nothing is withheld.
pub fn withhold(report: &mut ChromosomeReport, max_bp: usize) {
    report.withhold_rule = Some(WITHHOLD_RULE);
    let mut of: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (ci, c) in report.chromosomes.iter().enumerate() {
        for m in &c.conformations {
            of.entry(m.molecule).or_default().push(ci);
        }
    }
    let fragment = |ci: usize| {
        let c = &report.chromosomes[ci];
        ci > 0
            && c.seed_bp.is_some_and(|b| b < MIN_SEED_BP)
            && c.conformations.iter().all(|m| !m.circular)
            && c.longest_segment < max_bp
    };
    let mut withheld = Vec::new();
    for (&m, cs) in &of {
        if !cs.iter().all(|&ci| fragment(ci)) {
            continue;
        }
        let conf = report.chromosomes[cs[0]].conformations.iter().find(|c| c.molecule == m).unwrap();
        withheld.push(Withheld {
            molecule: m,
            name: conf.name.clone(),
            length: conf.length,
            components: cs.iter().map(|&ci| report.chromosomes[ci].index).collect(),
            segments: cs.iter().flat_map(|&ci| report.chromosomes[ci].segment_names.iter().cloned()).collect(),
            joined_to_main: false,
            seed_bp: cs.iter().map(|&ci| report.chromosomes[ci].seed_bp).sum(),
            min_seed_bp: MIN_SEED_BP,
            circular: false,
            components_bp: cs.iter().map(|&ci| report.chromosomes[ci].bp).sum(),
            longest_segment: cs.iter().map(|&ci| report.chromosomes[ci].longest_segment).max().unwrap_or(0),
            max_bp,
            reason: "free_fragment_without_seed",
            subcircle: None,
        });
    }
    let mut unplaced = (0usize, 0usize);
    for e in report.excluded.iter_mut().filter(|e| e.reason == "unplaced") {
        if e.seed_bp.is_some_and(|b| b < MIN_SEED_BP) && e.longest_segment < max_bp {
            e.withheld = true;
            unplaced = (unplaced.0 + 1, unplaced.1 + e.bp);
        }
    }
    if unplaced.0 > 0 {
        report.reasons.push(format!(
            "{} unplaced component(s) of {} bp in all taken out of the organelle graph: without              seed sequence and no segment of {max_bp} bp (components.withheld.fasta)",
            unplaced.0, unplaced.1
        ));
    }
    if !withheld.is_empty() {
        report.reasons.push(format!(
            "{} molecule(s) of {} bp in all not delivered: free components without seed sequence, \
             no circle and no segment of {max_bp} bp (molecules.withheld.fasta)",
            withheld.len(),
            withheld.iter().map(|w| w.length).sum::<usize>()
        ));
    }
    report.withheld = withheld;
}

/// Subcircles not delivered apart (`SUBCIRCLE_RULE`): in a component holding more than one
/// molecule, a circle other than the longest molecule, every segment of which the longest
/// molecule's path also walks, is withheld when it is shorter than `min_bp` (one median read:
/// the reads cannot tell a circle that short from a tandem copy on the longer molecule) or fewer
/// than `SUBCIRCLE_MIN_CLOSING_READS` reads cross the link that closes it. A circle with a segment
/// the longest molecule does not walk is delivered whatever its length: withholding it would take
/// that segment's sequence out of molecules.fasta. Its segments stay in the graph (`segments` is
/// empty, so `drop_withheld_gfa` and `write_withheld_segments` leave them); only the molecule
/// moves to molecules.withheld.fasta (`split_withheld`, by name). A circle alone in its
/// component (a minicircle) is never touched.
pub fn withhold_subcircles(
    report: &mut ChromosomeReport,
    gfa: &Path,
    evidence: &Value,
    linearization: &Value,
    min_bp: usize,
) -> Result<()> {
    report.subcircle_rule = Some(SUBCIRCLE_RULE);
    let mut seg_len: BTreeMap<String, usize> = BTreeMap::new();
    for line in fs::read_to_string(gfa).with_context(|| format!("cannot read {}", gfa.display()))?.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.first() == Some(&"S") && f.len() >= 3 {
            seg_len.insert(f[1].to_string(), gfa_segment_length(&f));
        }
    }
    // each molecule's path by its record in molecules.fasta (`Conformation::molecule`)
    let paths: BTreeMap<usize, Vec<(String, bool)>> = molecule_records(linearization)
        .into_iter()
        .map(|(number, _)| number)
        .zip(
            linearization["components"]
                .as_array()
                .into_iter()
                .flatten()
                .flat_map(|c| c["best"]["molecules"].as_array().into_iter().flatten())
                .map(|m| m["path"].as_str().unwrap_or_default().split_whitespace().map(oriented).collect()),
        )
        .collect();
    let mut link_reads: BTreeMap<((String, bool), (String, bool)), u64> = BTreeMap::new();
    for l in evidence["links"].as_array().into_iter().flatten() {
        let (a, b) = (oriented(l["from"].as_str().unwrap_or_default()), oriented(l["to"].as_str().unwrap_or_default()));
        let r = l["reads"].as_u64().unwrap_or(0);
        for key in [(a.clone(), b.clone()), (flip(&b), flip(&a))] {
            let e = link_reads.entry(key).or_default();
            *e = (*e).max(r);
        }
    }
    let already: BTreeSet<usize> = report.withheld.iter().map(|w| w.molecule).collect();
    let mut found = Vec::new();
    for c in &report.chromosomes {
        if c.conformations.len() < 2 {
            continue;
        }
        let longest = c.conformations.iter().map(|m| m.length).max().unwrap_or(0);
        let main = c.conformations.iter().position(|m| m.length == longest).unwrap_or(0);
        let on_main: BTreeSet<&str> = paths
            .get(&c.conformations[main].molecule)
            .into_iter()
            .flatten()
            .map(|s| s.0.as_str())
            .collect();
        for (j, m) in c.conformations.iter().enumerate() {
            if j == main || !m.circular || already.contains(&m.molecule) {
                continue;
            }
            let Some(path) = paths.get(&m.molecule) else {
                continue;
            };
            if path.is_empty() {
                continue;
            }
            // segments only this circle walks
            let mut own: Vec<String> = Vec::new();
            for s in path {
                if !on_main.contains(s.0.as_str()) && !own.contains(&s.0) {
                    own.push(s.0.clone());
                }
            }
            let closing = Some((path[path.len() - 1].clone(), path[0].clone()))
                .and_then(|k| link_reads.get(&k).copied())
                .unwrap_or(0);
            // tier 1: shorter than a read, never a molecule of its own; its own segments stay in
            // the graph and are named. Tier 2: as long as a read, withheld only when the longer
            // molecule holds all of it and few reads close it (a segment of its own would leave
            // molecules.fasta with it)
            let (reason, note) = if m.length < min_bp {
                let own_segment_bp = own.iter().map(|s| seg_len.get(s).copied().unwrap_or(0)).sum();
                (
                    "subcircle_shorter_than_a_read",
                    Some(SubcircleNote { kind: "short_recombination_unit_or_variant", own_segments: own, own_segment_bp }),
                )
            } else if own.is_empty() && closing < SUBCIRCLE_MIN_CLOSING_READS {
                ("subcircle_closing_junction_unsupported", None)
            } else {
                continue;
            };
            found.push((c.index, j, closing, reason, Withheld {
                molecule: m.molecule,
                name: m.name.clone(),
                length: m.length,
                components: vec![c.index],
                segments: Vec::new(),
                joined_to_main: true,
                seed_bp: None,
                min_seed_bp: MIN_SEED_BP,
                circular: true,
                components_bp: c.bp,
                longest_segment: c.longest_segment,
                max_bp: min_bp,
                reason,
                subcircle: note,
            }));
        }
    }
    if found.is_empty() {
        return Ok(());
    }
    let short: Vec<&Withheld> = found.iter().map(|f| &f.4).filter(|w| w.subcircle.is_some()).collect();
    if !short.is_empty() {
        report.reasons.push(format!(
            "{} circle(s) of {} bp in all shorter than one median read ({min_bp} bp) not delivered apart: short \
             recombination units or variants of the longer molecule, with {} bp of segments of their own kept in \
             organelle.gfa (molecules.withheld.fasta)",
            short.len(),
            short.iter().map(|w| w.length).sum::<usize>(),
            short.iter().filter_map(|w| w.subcircle.as_ref()).map(|n| n.own_segment_bp).sum::<usize>()
        ));
    }
    let unsupported = found.len() - short.len();
    if unsupported > 0 {
        report.reasons.push(format!(
            "{unsupported} subcircle(s) not delivered apart: every segment on the longer molecule's path and fewer \
             than {SUBCIRCLE_MIN_CLOSING_READS} reads across the closing junction (molecules.withheld.fasta)"
        ));
    }
    for (ci, j, _, _, w) in found {
        if let Some(c) = report.chromosomes.iter_mut().find(|c| c.index == ci) {
            c.conformations[j].status = "withheld_subcircle";
        }
        report.withheld.push(w);
    }
    report.withheld.sort_by_key(|w| w.molecule);
    Ok(())
}

/// Take the withheld molecules' segments (`withhold`) out of the organelle graph at `path`
/// (organelle.gfa, its segments named `<sample>.<segment>[.<piece>]`), with their links and the
/// paths made of them alone; a segment a kept path walks stays. The assembly graph keeps them.
/// The number of segments taken out.
pub fn drop_withheld_gfa(path: &Path, report: &ChromosomeReport) -> Result<usize> {
    let gone: BTreeSet<&str> = report
        .withheld
        .iter()
        .flat_map(|w| w.segments.iter().map(String::as_str))
        .chain(report.excluded.iter().filter(|e| e.withheld).flat_map(|e| e.segments.iter().map(String::as_str)))
        .collect();
    if gone.is_empty() {
        return Ok(0);
    }
    let text = fs::read_to_string(path)?;
    let sample = text
        .lines()
        .find(|l| l.starts_with("H\t"))
        .and_then(|h| h.split('\t').find_map(|f| f.strip_prefix("sn:Z:")))
        .unwrap_or_default()
        .to_string();
    let base = |name: &str| -> String {
        let own = name.strip_prefix(&format!("{sample}.")).unwrap_or(name);
        own.split('.').next().unwrap_or(own).to_string()
    };
    let steps = |walk: &str| -> Vec<String> {
        walk.split(',').map(|s| s.trim_end_matches(['+', '-']).to_string()).collect()
    };
    // segments a path that is not all withheld walks
    let mut walked: BTreeSet<String> = BTreeSet::new();
    for line in text.lines().filter(|l| l.starts_with("P\t")) {
        let segs = steps(line.split('\t').nth(2).unwrap_or_default());
        if !segs.iter().all(|s| gone.contains(base(s).as_str())) {
            walked.extend(segs);
        }
    }
    let drop = |name: &str| gone.contains(base(name).as_str()) && !walked.contains(name);
    let (mut out, mut n) = (String::with_capacity(text.len()), 0);
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let keep = match f.first().copied() {
            Some("S") => {
                let d = drop(f.get(1).copied().unwrap_or_default());
                n += d as usize;
                !d
            }
            Some("L") => !drop(f.get(1).copied().unwrap_or_default()) && !drop(f.get(3).copied().unwrap_or_default()),
            Some("P") => !steps(f.get(2).copied().unwrap_or_default()).iter().all(|s| drop(s)),
            _ => true,
        };
        if keep {
            out.push_str(line);
            out.push('\n');
        }
    }
    fs::write(path, out)?;
    Ok(n)
}

/// The withheld molecules' segments of the assembly graph `gfa`, with their component and molecule.
pub fn write_withheld_segments(gfa: &Path, to: &Path, report: &ChromosomeReport) -> Result<()> {
    let mut of: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
    for w in &report.withheld {
        for s in &w.segments {
            let c = report.chromosomes.iter().find(|c| c.segment_names.contains(s)).map_or(0, |c| c.index);
            of.entry(s.as_str()).or_insert((c, w.molecule));
        }
    }
    // unplaced components hold no molecule: component and molecule 0
    for e in report.excluded.iter().filter(|e| e.withheld) {
        for s in &e.segments {
            of.entry(s.as_str()).or_insert((0, 0));
        }
    }
    let mut out = String::new();
    for line in fs::read_to_string(gfa)?.lines().filter(|l| l.starts_with("S\t")) {
        let f: Vec<&str> = line.split('\t').collect();
        if let (Some(name), Some(seq)) = (f.get(1), f.get(2)) {
            if let Some((c, m)) = of.get(name) {
                out.push_str(&format!(">{name} component={c} molecule={m} length={}\n{seq}\n", seq.len()));
            }
        }
    }
    fs::write(to, out)?;
    Ok(())
}

/// Move the withheld molecules (`withhold`) from `path` to `to`, in their order.
pub fn split_withheld(path: &Path, to: &Path, report: &ChromosomeReport) -> Result<()> {
    let gone_idx: BTreeSet<usize> = report.withheld.iter().map(|w| w.molecule).collect();
    // withheld subcircles keep their segments (`withhold_subcircles`): taken by name
    let gone_names: BTreeSet<&str> = report
        .withheld
        .iter()
        .filter(|w| w.segments.is_empty())
        .map(|w| w.name.as_str())
        .collect();
    let gone_segs: BTreeSet<&str> = report
        .withheld
        .iter()
        .flat_map(|w| w.segments.iter().map(String::as_str))
        .collect();
    // a short circle's header in molecules.withheld.fasta says what it is taken for
    let notes: BTreeMap<&str, String> = report
        .withheld
        .iter()
        .filter_map(|w| {
            let n = w.subcircle.as_ref()?;
            let own = if n.own_segments.is_empty() { "none".to_string() } else { n.own_segments.join(",") };
            Some((w.name.as_str(), format!(" withheld={} own_segments={own} own_segment_bp={}", n.kind, n.own_segment_bp)))
        })
        .collect();
    let text = fs::read_to_string(path)?;
    let (mut kept, mut moved) = (String::with_capacity(text.len()), String::new());
    let mut n = 0usize;
    let mut drop_cur = false;
    for line in text.lines() {
        if let Some(hdr) = line.strip_prefix('>') {
            n += 1;
            if let Some(p_tok) = hdr.split_whitespace().find_map(|f| f.strip_prefix("path=")) {
                let segs: Vec<&str> = p_tok
                    .split(',')
                    .map(|s| s.trim_end_matches(['+', '-']))
                    .filter(|s| !s.is_empty())
                    .collect();
                drop_cur = !segs.is_empty() && segs.iter().all(|s| gone_segs.contains(s));
            } else {
                drop_cur = false;
            }
            if hdr.split_whitespace().next().is_some_and(|name| gone_names.contains(name)) {
                drop_cur = true;
            } else if !hdr.split_whitespace().any(|f| f.starts_with("path=")) {
                drop_cur = gone_idx.contains(&n);
            }
        }
        let out = if drop_cur { &mut moved } else { &mut kept };
        out.push_str(line);
        if drop_cur {
            if let Some(note) = line
                .strip_prefix('>')
                .and_then(|h| h.split_whitespace().next())
                .and_then(|name| notes.get(name))
            {
                out.push_str(note);
            }
        }
        out.push('\n');
    }
    fs::write(path, kept)?;
    fs::write(to, moved)?;
    Ok(())
}

/// Append `chromosome=`, `conformation=` and `share=` to the molecules' FASTA headers.
pub fn annotate_fasta(path: &Path, report: &ChromosomeReport) -> Result<()> {
    let text = fs::read_to_string(path)?;
    let labels = labels(report);
    let mut out = String::with_capacity(text.len() + 64 * labels.len());
    let mut n = 0;
    for line in text.lines() {
        if line.starts_with('>') {
            // Replace our own old annotations when re-running this command, while preserving
            // other header fields and conservative provenance from earlier stages.
            let fragment = labels.get(&(n + 1)).is_some_and(|label| label.3 == "fragment_unresolved");
            let clean = line.split_whitespace().filter(|field| {
                !(fragment && *field == "reads_decide=false")
                    && !["chromosome=", "conformation=", "share=", "chromosome_status=", "graph_component_group="]
                        .iter().any(|prefix| field.starts_with(prefix))
            }).collect::<Vec<_>>().join(" ");
            out.push_str(&clean);
            n += 1;
            if let Some((c, k, share, status)) = labels.get(&n) {
                if *status == "fragment_unresolved" {
                    out.push_str(&format!(" graph_component_group={c} chromosome_status=fragment_unresolved"));
                    out.push_str(" reads_decide=false");
                } else {
                    out.push_str(&format!(" chromosome={c} conformation={k} share={share:.3}"));
                    if *status != "counted" {
                        out.push_str(&format!(" chromosome_status={status}"));
                    }
                }
            }
        } else {
            out.push_str(line);
        }
        out.push('\n');
    }
    fs::write(path, out)?;
    Ok(())
}

/// Tag the paths of the representative solution (`<sample>#1#<prefix>.<n>`, molecule n) in
/// organelle.gfa with `CH:i:` (chromosome) and `CF:i:` (conformation); names stay as they are.
pub fn annotate_gfa(path: &Path, report: &ChromosomeReport) -> Result<()> {
    let text = fs::read_to_string(path)?;
    let labels = labels(report);
    let mut out = String::with_capacity(text.len());
    for line in text.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        let mut new_label = None;
        if fields.first() == Some(&"P") {
            let name = fields.get(1).copied().unwrap_or_default();
            let mut parts = name.rsplitn(2, '#');
            let last = parts.next().unwrap_or_default();
            let solution = parts.next().and_then(|rest| rest.rsplit('#').next());
            let n = last.rsplit('.').next().and_then(|x| x.parse::<usize>().ok());
            if let (Some("1"), Some(n)) = (solution, n) {
                new_label = labels.get(&n);
            }
        }
        if let Some((c, k, _, status)) = new_label {
            let clean: Vec<&str> = fields.iter().copied().enumerate().filter_map(|(i, f)| {
                (i < 4 || (!["CH:", "CF:", "FG:"].iter().any(|prefix| f.starts_with(prefix))
                    && !(*status == "fragment_unresolved" && f == "up:Z:fragment_unresolved"))).then_some(f)
            }).collect();
            out.push_str(&clean.join("\t"));
            if *status == "fragment_unresolved" {
                out.push_str(&format!("\tFG:i:{c}"));
                if !clean.iter().skip(4).any(|f| f.starts_with("up:")) {
                    out.push_str("\tup:Z:fragment_unresolved");
                }
            } else {
                out.push_str(&format!("\tCH:i:{c}\tCF:i:{k}"));
            }
        } else {
            out.push_str(line);
        }
        out.push('\n');
    }
    fs::write(path, out)?;
    Ok(())
}

/// Seed k-mers of the organelle's seed files.
pub fn seed_kmers(paths: &[std::path::PathBuf]) -> Result<FxHashSet<u64>> {
    let mut set = FxHashSet::default();
    for p in paths {
        let mut reader = needletail::parse_fastx_file(p)
            .with_context(|| format!("cannot read seeds {}", p.display()))?;
        while let Some(rec) = reader.next() {
            let rec = rec?;
            for (_, k) in CanonicalKmers::new(&rec.seq(), SEED_K) {
                set.insert(k);
            }
        }
    }
    Ok(set)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn chromosome_labels_follow_molecule_names_not_component_order() {
        // review C24: component A holds a long and a short circle, B one between them; the
        // FASTA (by length) is A long, B, A short. Labels go to the records the names say.
        let d = dir("names");
        let g = gfa(&d, &[("a", 1000, 100.0), ("b", 800, 100.0), ("c", 100, 100.0)]);
        let ev = json!({
            "links": [link("a+", "a+", 40), link("a+", "c+", 40), link("c+", "c+", 40), link("b+", "b+", 40)],
            "repeats": [], "repeat_segments": []});
        let lin = json!({"components": [
            {"best": {"molecules": [
                {"path": "a+", "circular": true, "length": 1000, "name": "linear.1"},
                {"path": "c+", "circular": true, "length": 100, "name": "linear.3"}]}},
            {"best": {"molecules": [{"path": "b+", "circular": true, "length": 800, "name": "linear.2"}]}}]});
        let r = call(&g, &ev, &lin, None, None).unwrap();
        let of = |name: &str| r.chromosomes.iter()
            .find_map(|c| c.conformations.iter().find(|m| m.name == name).map(|m| (c.index, m.molecule, m.length)))
            .unwrap();
        assert_eq!(of("linear.1"), (1, 1, 1000));
        assert_eq!(of("linear.2"), (2, 2, 800));
        assert_eq!(of("linear.3"), (1, 3, 100));
        let fa = d.join("molecules.fasta");
        fs::write(&fa, ">linear.1 circular=true\nACGT\n>linear.2 circular=true\nACGT\n>linear.3 circular=true\nACGT\n").unwrap();
        annotate_fasta(&fa, &r).unwrap();
        let heads: Vec<String> = fs::read_to_string(&fa).unwrap().lines().filter(|l| l.starts_with('>')).map(String::from).collect();
        assert!(heads[0].contains("chromosome=1 "), "{}", heads[0]);
        assert!(heads[1].contains("chromosome=2 "), "{}", heads[1]);
        assert!(heads[2].contains("chromosome=1 "), "{}", heads[2]);
        let paths = d.join("paths.gfa");
        fs::write(&paths, "P\ts#1#mt.1\ta+\t*\nP\ts#1#mt.2\tb+\t*\nP\ts#1#mt.3\tc+\t*\n").unwrap();
        annotate_gfa(&paths, &r).unwrap();
        let p: Vec<String> = fs::read_to_string(&paths).unwrap().lines().map(String::from).collect();
        assert!(p[0].contains("CH:i:1"), "{}", p[0]);
        assert!(p[1].contains("CH:i:2"), "{}", p[1]);
        assert!(p[2].contains("CH:i:1"), "{}", p[2]);
        // a lone molecule is record `linear`
        let one = json!({"components": [{"best": {"molecules": [
            {"path": "b+", "circular": true, "length": 800, "name": "linear"}]}}]});
        assert_eq!(molecule_records(&one), vec![(1, "linear".to_string())]);
        // without names, the components' order (older reports)
        let old = json!({"components": [{"best": {"molecules": [{"path": "a+"}, {"path": "c+"}]}}]});
        assert_eq!(molecule_records(&old), vec![(1, "linear.1".to_string()), (2, "linear.2".to_string())]);
        fs::remove_dir_all(&d).ok();
    }

    /// Review C37: the GFA `assemble unify` writes from the same linearization (A long, A short
    /// in one component, B in another; FASTA A long, B, A short) carries the labels the names
    /// say: unify numbers its paths by the record names, so mt.2 is B and mt.3 is A short.
    #[test]
    fn unify_paths_carry_the_labels_of_their_records() {
        let d = dir("unify-names");
        let g = gfa(&d, &[("a", 1000, 100.0), ("b", 800, 100.0), ("c", 100, 100.0)]);
        let mut text = fs::read_to_string(&g).unwrap();
        text.push_str("L\ta\t+\ta\t+\t0M\nL\tb\t+\tb\t+\t0M\nL\tc\t+\tc\t+\t0M\n");
        fs::write(&g, text).unwrap();
        let ev = json!({
            "links": [link("a+", "a+", 40), link("a+", "c+", 40), link("c+", "c+", 40), link("b+", "b+", 40)],
            "repeats": [], "repeat_segments": []});
        let lin = json!({"components": [
            {"decisive": true, "best": {"molecules": [
                {"path": "a+", "circular": true, "length": 1000, "name": "linear.1"},
                {"path": "c+", "circular": true, "length": 100, "name": "linear.3"}]}},
            {"decisive": true, "best": {"molecules": [{"path": "b+", "circular": true, "length": 800, "name": "linear.2"}]}}]});
        fs::write(d.join("lin.json"), lin.to_string()).unwrap();
        let out = d.join("organelle.gfa");
        crate::unify::run(&g, None, Some(&d.join("lin.json")),
            &crate::unify::UnifyParams { sample: "s", backend: "ovasm", organelle: "mitochondrion", molecule: "mt", max_alternatives: 0 },
            &out, &d.join("unify.json")).unwrap();
        let r = call(&g, &ev, &lin, None, None).unwrap();
        annotate_gfa(&out, &r).unwrap();
        let text = fs::read_to_string(&out).unwrap();
        let seg_len: BTreeMap<&str, usize> = text.lines().filter(|l| l.starts_with("S\t"))
            .map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[1], f[2].len()) }).collect();
        // (path name, length spelled, CH:i: label) of every path
        let paths: Vec<(String, usize, String)> = text.lines().filter(|l| l.starts_with("P\t")).map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let len = f[2].split(',').map(|x| seg_len[&x[..x.len() - 1]]).sum();
            let ch = f.iter().find(|x| x.starts_with("CH:i:")).map_or(String::new(), |x| x.to_string());
            (f[1].to_string(), len, ch)
        }).collect();
        let of = |len: usize| paths.iter().find(|p| p.1 == len).cloned().unwrap();
        assert_eq!(of(1000), ("s#1#mt.1".to_string(), 1000, "CH:i:1".to_string()), "{paths:?}");
        assert_eq!(of(800), ("s#1#mt.2".to_string(), 800, "CH:i:2".to_string()), "{paths:?}");
        assert_eq!(of(100), ("s#1#mt.3".to_string(), 100, "CH:i:1".to_string()), "{paths:?}");
        // without names (older reports) unify keeps the components' order, as molecule_records does
        let old = json!({"components": [
            {"decisive": true, "best": {"molecules": [{"path": "a+", "circular": true}, {"path": "c+", "circular": true}]}},
            {"decisive": true, "best": {"molecules": [{"path": "b+", "circular": true}]}}]});
        fs::write(d.join("old.json"), old.to_string()).unwrap();
        let rep = crate::unify::run(&g, None, Some(&d.join("old.json")),
            &crate::unify::UnifyParams { sample: "s", backend: "ovasm", organelle: "mitochondrion", molecule: "mt", max_alternatives: 0 },
            &d.join("old.gfa"), &d.join("old-unify.json")).unwrap();
        assert_eq!(rep.paths, vec!["s#1#mt.1", "s#1#mt.2", "s#1#mt.3"]);
        let records: Vec<usize> = molecule_records(&old).into_iter().map(|r| r.0).collect();
        assert_eq!(records, vec![1, 2, 3]);
        fs::remove_dir_all(&d).ok();
    }

    fn gfa(dir: &Path, segs: &[(&str, usize, f64)]) -> std::path::PathBuf {
        let mut text = String::from("H\tVN:Z:1.0\n");
        for (i, (name, len, dp)) in segs.iter().enumerate() {
            let seq: String = (0..*len).map(|j| b"ACGT"[(j * 7 + i * 13 + j / 5) % 4] as char).collect();
            text.push_str(&format!("S\t{name}\t{seq}\tdp:f:{dp}\n"));
        }
        let p = dir.join("assembly.gfa");
        fs::write(&p, text).unwrap();
        p
    }

    fn dir(tag: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("ovasm-chrom-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    fn link(a: &str, b: &str, reads: u64) -> Value {
        json!({"from": a, "to": b, "reads": reads})
    }

    #[test]
    fn missing_share_bound_needs_59_reads_for_5_percent() {
        assert!(missing_share_upper(59) < MAX_MISSING_SHARE);
        assert!(missing_share_upper(58) >= MAX_MISSING_SHARE);
        assert!((missing_share_upper(10) - 0.259).abs() < 0.001);
    }

    #[test]
    fn two_circles_a_repeat_turns_into_each_other_are_one_chromosome() {
        // Trifolium striatum's mitochondrion: two circles across repeats u4 and u5, both pairings
        // read (134:140, 147:161)
        let d = dir("trifolium");
        let g = gfa(&d, &[("u0", 900, 150.0), ("u1", 700, 120.0), ("u2", 600, 130.0), ("u3", 600, 130.0), ("u4", 300, 220.0), ("u5", 300, 230.0)]);
        let ev = json!({
            "links": [link("u0+", "u4-", 100), link("u4-", "u3+", 100), link("u3+", "u5-", 100), link("u5-", "u0+", 100),
                      link("u1+", "u5+", 90), link("u5+", "u2-", 90), link("u2-", "u4+", 90), link("u4+", "u1+", 90)],
            "repeats": [
                {"repeat": "u4+", "entries": ["u2-", "u3-"], "exits": ["u0-", "u1+"], "pairing_reads": [134, 140]},
                {"repeat": "u5+", "entries": ["u1+", "u3+"], "exits": ["u0+", "u2-"], "pairing_reads": [147, 161]}],
            "repeat_segments": ["u4", "u5"]});
        let lin = json!({"components": [{"best": {"molecules": [
            {"path": "u0+ u4- u3+ u5-", "circular": true, "length": 242524},
            {"path": "u1+ u5+ u2- u4+", "circular": true, "length": 41849}]}}]});
        let r = call(&g, &ev, &lin, None, None).unwrap();
        assert_eq!(r.count, Some(1));
        assert_eq!(r.chromosomes[0].conformations.len(), 2);
        assert!(r.chromosomes[0].repeats.iter().all(|c| c.call == "interconvertible"));
        fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn unlinked_components_and_a_repeat_read_one_way_only_are_separate() {
        let d = dir("apart");
        let g = gfa(&d, &[("a", 900, 100.0), ("b", 900, 100.0), ("r", 300, 200.0), ("c", 800, 95.0)]);
        // a and b share repeat r, all 120 reads across it close each on itself; c is unlinked
        let base = json!({
            "links": [link("a+", "r+", 60), link("r+", "a+", 60), link("b+", "r+", 60), link("r+", "b+", 60), link("c+", "c+", 40)],
            "repeat_segments": ["r"]});
        let mut ev = base.clone();
        ev["repeats"] = json!([{"repeat": "r+", "entries": ["a+", "b+"], "exits": ["a+", "b+"], "pairing_reads": [120, 0]}]);
        let lin = json!({"components": [
            {"best": {"molecules": [{"path": "a+ r+", "circular": true, "length": 1200}, {"path": "b+ r+", "circular": true, "length": 1200}]}},
            {"best": {"molecules": [{"path": "c+", "circular": true, "length": 800}]}}]});
        let r = call(&g, &ev, &lin, None, None).unwrap();
        assert_eq!(r.count, Some(3));
        // ten reads only: a range
        ev["repeats"][0]["pairing_reads"] = json!([10, 0]);
        let r = call(&g, &ev, &lin, None, None).unwrap();
        assert_eq!((r.count, r.range), (None, (2, 3)));
        // no read across it: a range as well
        let r = call(&g, &base, &lin, None, None).unwrap();
        assert_eq!((r.count, r.range), (None, (2, 3)));
        fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn an_uncrossed_repeat_between_molecules_already_one_chromosome_changes_nothing() {
        // Nipponbare: molecules 1 and 3 share u31 (158:187) and u0, which no read crosses;
        // molecule 2 shares no repeat with them and is one chromosome with them by its links
        let d = dir("nipponbare");
        let g = gfa(&d, &[("a", 900, 70.0), ("b", 900, 70.0), ("c", 900, 70.0), ("r", 300, 140.0), ("q", 300, 140.0)]);
        let ev = json!({
            "links": [link("a+", "r+", 50), link("r+", "c+", 50), link("c+", "q+", 50), link("q+", "a+", 50), link("b+", "a+", 30)],
            "repeats": [{"repeat": "r+", "entries": ["a+", "q+"], "exits": ["c+", "q+"], "pairing_reads": [158, 187]}],
            "repeat_segments": ["r", "q"]});
        let lin = json!({"components": [{"best": {"molecules": [
            {"path": "a+ r+ q+", "circular": true, "length": 1500},
            {"path": "b+", "circular": false, "length": 900},
            {"path": "c+ q+ r+", "circular": true, "length": 1500}]}}]});
        let r = call(&g, &ev, &lin, None, None).unwrap();
        assert_eq!(r.count, Some(1));
        assert_eq!(r.chromosomes[0].conformations.len(), 3);
        fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn disconnected_linear_fragments_are_not_counted_as_chromosomes() {
        let d = dir("fragmented");
        let g = gfa(&d, &[("a", 1200, 100.0), ("b", 1000, 100.0), ("c", 900, 100.0)]);
        let ev = json!({"links": [], "repeats": [], "repeat_segments": []});
        let lin = json!({"components": [
            {"best": {"molecules": [{"path": "a+", "circular": false, "length": 1200}]}},
            {"best": {"molecules": [{"path": "b+", "circular": false, "length": 1000}]}},
            {"best": {"molecules": [{"path": "c+", "circular": false, "length": 900}]}}]});
        let r = call(&g, &ev, &lin, None, None).unwrap();
        assert_eq!(r.count, None);
        assert_eq!(r.range, (1, 3));
        assert!(r.fragmented_components);
        assert!(r.chromosomes.iter().all(|c| c.status == "fragment_unresolved"));
        assert!(r.reasons.iter().any(|s| s.contains("not biological chromosome-count bounds")));
        let fa = d.join("molecules.fa");
        fs::write(&fa, ">one chromosome=7 conformation=2 share=0.500\nACGT\n>two\nACGT\n>three\nACGT\n").unwrap();
        annotate_fasta(&fa, &r).unwrap();
        annotate_fasta(&fa, &r).unwrap();
        let text = fs::read_to_string(fa).unwrap();
        assert!(text.contains("graph_component_group=1 chromosome_status=fragment_unresolved reads_decide=false"));
        assert!(!text.contains(" chromosome="));
        let paths = d.join("paths.gfa");
        fs::write(&paths, "P\tsample#1#mt.1\ta+\t*\tCH:i:7\tCF:i:2\n").unwrap();
        annotate_gfa(&paths, &r).unwrap();
        annotate_gfa(&paths, &r).unwrap();
        let text = fs::read_to_string(paths).unwrap();
        assert!(text.contains("FG:i:1\tup:Z:fragment_unresolved"));
        assert!(!text.contains("CH:i:"));
        assert_eq!(text.matches("up:Z:fragment_unresolved").count(), 1);
        fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_component_far_from_the_main_ones_depth_is_excluded_or_its_source_pending() {
        let d = dir("shallow");
        let g = gfa(&d, &[("m", 2000, 130.0), ("x", 800, 40.0)]);
        let ev = json!({"links": [link("m+", "m+", 50), link("x+", "x+", 20)], "repeats": [], "repeat_segments": []});
        let lin = json!({"components": [
            {"best": {"molecules": [{"path": "m+", "circular": true, "length": 2000}]}},
            {"best": {"molecules": [{"path": "x+", "circular": true, "length": 800}]}}]});
        let seeds = FxHashSet::default();
        // the kept reads' depth (31% of the main one's): its source is pending, a range
        let r = call(&g, &ev, &lin, None, Some(&seeds)).unwrap();
        assert_eq!((r.count, r.range, r.source_pending), (None, (1, 2), 1));
        assert_eq!(r.chromosomes[1].status, "source_pending");
        assert!(r.chromosomes[1].reason.as_deref().is_some_and(|w| w.contains("kept_reads")));
        assert_eq!((r.chromosomes[0].status, r.chromosomes[0].reason.as_deref()), ("counted", None));
        // the whole library's, no seed sequence: not counted
        let lib: BTreeMap<String, f64> = [("m".into(), 480.0), ("x".into(), 60.0)].into();
        let r = call(&g, &ev, &lin, Some(&lib), Some(&seeds)).unwrap();
        assert_eq!(r.count, Some(1));
        assert_eq!(r.excluded[0].reason, "possibly_nuclear_or_contamination");
        // as Glycine max's 59.5 kb component in the library (1,253x against 536x): pending
        let lib: BTreeMap<String, f64> = [("m".into(), 536.0), ("x".into(), 1253.0)].into();
        let r = call(&g, &ev, &lin, Some(&lib), Some(&seeds)).unwrap();
        assert_eq!((r.count, r.range, r.source_pending), (None, (1, 2), 1));
        assert_eq!(r.chromosomes[1].status, "source_pending");
        // as its 62,661 bp circle (442x against 536x): within twice, counted
        let lib: BTreeMap<String, f64> = [("m".into(), 536.0), ("x".into(), 442.0)].into();
        let r = call(&g, &ev, &lin, Some(&lib), Some(&seeds)).unwrap();
        assert_eq!((r.count, r.source_pending), (Some(2), 0));
        fs::remove_dir_all(&d).ok();
    }

    /// The linearizations of the two subcircle tests: the longer molecule walks x (a tandem copy
    /// of the r-x unit) or does not (x only on the circle); y is a free minicircle.
    fn subcircle_case(circle_len: u64) -> (std::path::PathBuf, std::path::PathBuf, Value, Value) {
        // a directory per call: two tests build the 40 bp case at once and must not share (and
        // remove) one directory
        static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let n = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let d = dir(&format!("subcircle-{circle_len}-{n}"));
        let g = gfa(&d, &[("a", 3000, 130.0), ("r", 60, 130.0), ("x", 40, 130.0), ("y", 100, 125.0)]);
        let lin = |main: &str, len: u64| json!({"components": [
            {"best": {"molecules": [{"path": main, "circular": true, "length": len},
                                    {"path": "r+ x+", "circular": true, "length": circle_len}]}},
            {"best": {"molecules": [{"path": "y+", "circular": true, "length": 100}]}}]});
        (d, g, lin("a+ r+ x+ r+", 3100), lin("a+ r+", 3060))
    }

    fn subcircle_ev(closing: u64) -> Value {
        json!({"links": [link("a+", "r+", 50), link("r+", "a+", 50), link("r+", "x+", 20),
            link("x+", "r+", closing), link("y+", "y+", 30)], "repeats": [], "repeat_segments": []})
    }

    /// Tier 1: a circle shorter than one median read is never delivered apart, whether or not
    /// the longer molecule walks all of it; a segment only it walks stays in the graph and is
    /// named, in chromosomes.json and in its molecules.withheld.fasta header. The free
    /// minicircle is kept.
    #[test]
    fn a_circle_shorter_than_a_read_is_withheld_as_a_short_unit_and_its_own_segments_are_named() {
        let (d, g, walks_x, skips_x) = subcircle_case(40);
        for (lin, own, own_bp) in [(&walks_x, vec![], 0), (&skips_x, vec!["x".to_string()], 40)] {
            let mut r = call(&g, &subcircle_ev(20), lin, None, None).unwrap();
            withhold_subcircles(&mut r, &g, &subcircle_ev(20), lin, 150).unwrap();
            assert_eq!(r.withheld.iter().map(|w| (w.molecule, w.reason)).collect::<Vec<_>>(),
                vec![(2, "subcircle_shorter_than_a_read")]);
            let note = r.withheld[0].subcircle.as_ref().unwrap();
            assert_eq!((note.kind, &note.own_segments, note.own_segment_bp), ("short_recombination_unit_or_variant", &own, own_bp));
            // its segments stay in the graph
            assert!(r.withheld[0].segments.is_empty());
        }
        // the molecule leaves molecules.fasta by its name; its header says what it is taken for
        let mut r = call(&g, &subcircle_ev(20), &skips_x, None, None).unwrap();
        withhold_subcircles(&mut r, &g, &subcircle_ev(20), &skips_x, 150).unwrap();
        let fa = d.join("molecules.fasta");
        fs::write(&fa, ">linear.1 circular=true path=a+,r+\nAC\n>linear.2 circular=true path=r+,x+\nGT\n>linear.3 circular=true path=y+\nTT\n").unwrap();
        split_withheld(&fa, &d.join("molecules.withheld.fasta"), &r).unwrap();
        assert_eq!(fs::read_to_string(&fa).unwrap(), ">linear.1 circular=true path=a+,r+\nAC\n>linear.3 circular=true path=y+\nTT\n");
        assert_eq!(fs::read_to_string(d.join("molecules.withheld.fasta")).unwrap(),
            ">linear.2 circular=true path=r+,x+ withheld=short_recombination_unit_or_variant own_segments=x own_segment_bp=40\nGT\n");
        // and x stays in organelle.gfa
        let og = d.join("organelle.gfa");
        fs::write(&og, "H\tVN:Z:1.0\nS\ta\tA\nS\tr\tA\nS\tx\tA\nL\tr\t+\tx\t+\t0M\n").unwrap();
        drop_withheld_gfa(&og, &r).unwrap();
        assert!(fs::read_to_string(&og).unwrap().contains("S\tx\t"));
        fs::remove_dir_all(&d).ok();
    }

    /// A segment stored as `*` is as long as its `LN:i` tag, not 1 bp: the own-segment bases of a
    /// withheld short circle, in chromosomes.json and its withheld header, count it in full.
    #[test]
    fn an_own_segment_stored_as_a_star_counts_its_ln_length() {
        assert_eq!(gfa_segment_length(&["S", "x", "*", "LN:i:400"]), 400);
        assert_eq!(gfa_segment_length(&["S", "x", "ACGT", "LN:i:400"]), 400);
        assert_eq!(gfa_segment_length(&["S", "x", "ACGT"]), 4);
        assert_eq!(gfa_segment_length(&["S", "x", "*"]), 0);
        let (d, _, _, skips_x) = subcircle_case(41);
        // the same graph with x stored as `*` and LN:i:400
        let g = d.join("star.gfa");
        fs::write(&g, "H\tVN:Z:1.0\nS\ta\tACGT\tLN:i:3000\tdp:f:130.0\nS\tr\t*\tLN:i:60\tdp:f:130.0\n\
S\tx\t*\tLN:i:400\tdp:f:130.0\nS\ty\t*\tLN:i:100\tdp:f:125.0\n").unwrap();
        let ev = subcircle_ev(20);
        let mut r = call(&d.join("assembly.gfa"), &ev, &skips_x, None, None).unwrap();
        withhold_subcircles(&mut r, &g, &ev, &skips_x, 150).unwrap();
        let note = r.withheld[0].subcircle.as_ref().unwrap();
        assert_eq!((note.own_segments.clone(), note.own_segment_bp), (vec!["x".to_string()], 400));
        let fa = d.join("molecules.fasta");
        fs::write(&fa, ">linear.1 circular=true path=a+,r+\nAC\n>linear.2 circular=true path=r+,x+\nGT\n>linear.3 circular=true path=y+\nTT\n").unwrap();
        split_withheld(&fa, &d.join("molecules.withheld.fasta"), &r).unwrap();
        assert!(fs::read_to_string(d.join("molecules.withheld.fasta")).unwrap().contains("own_segment_bp=400"));
        fs::remove_dir_all(&d).ok();
    }

    /// Tier 2: a circle at least one median read long is withheld only when the longer molecule
    /// walks every segment of it and fewer than 3 reads close it; with a segment of its own it is
    /// delivered whatever its support.
    #[test]
    fn a_circle_as_long_as_a_read_is_withheld_only_when_the_longer_path_holds_it_and_few_reads_close_it() {
        let (d, g, walks_x, skips_x) = subcircle_case(400);
        // on the longer path, closed by 20 reads: delivered
        let mut r = call(&g, &subcircle_ev(20), &walks_x, None, None).unwrap();
        withhold_subcircles(&mut r, &g, &subcircle_ev(20), &walks_x, 150).unwrap();
        assert!(r.withheld.is_empty());
        // on the longer path, closed by 2 reads: withheld, without a short-unit note
        let mut r = call(&g, &subcircle_ev(2), &walks_x, None, None).unwrap();
        withhold_subcircles(&mut r, &g, &subcircle_ev(2), &walks_x, 150).unwrap();
        assert_eq!(r.withheld.iter().map(|w| (w.molecule, w.reason)).collect::<Vec<_>>(),
            vec![(2, "subcircle_closing_junction_unsupported")]);
        assert!(r.withheld[0].subcircle.is_none());
        // x only on the circle: delivered, closed by 2 reads or 20
        for closing in [2, 20] {
            let mut r = call(&g, &subcircle_ev(closing), &skips_x, None, None).unwrap();
            withhold_subcircles(&mut r, &g, &subcircle_ev(closing), &skips_x, 150).unwrap();
            assert!(r.withheld.is_empty(), "closing {closing}");
        }
        fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_free_fragment_without_seed_is_withheld_and_a_free_circle_is_not() {
        let d = dir("withhold");
        let g = gfa(&d, &[("m", 2000, 130.0), ("x", 300, 120.0), ("y", 5000, 125.0), ("z", 200, 90.0)]);
        let ev = json!({"links": [link("m+", "m+", 50), link("y+", "y+", 30), link("z+", "z+", 20)], "repeats": [], "repeat_segments": []});
        let lin = json!({"components": [
            {"best": {"molecules": [{"path": "m+", "circular": true, "length": 2000}]}},
            {"best": {"molecules": [{"path": "x+", "circular": false, "length": 300}]}},
            {"best": {"molecules": [{"path": "y+", "circular": true, "length": 5000}]}}]});
        let seeds = FxHashSet::default();
        let mut r = call(&g, &ev, &lin, None, Some(&seeds)).unwrap();
        // nothing unless asked
        assert!(r.withheld.is_empty());
        withhold(&mut r, 750);
        assert_eq!(r.withheld.iter().map(|w| w.molecule).collect::<Vec<_>>(), vec![2]);
        assert_eq!(r.withheld[0].reason, "free_fragment_without_seed");
        // a component no molecule holds (z) goes out of the organelle graph too
        assert!(r.excluded.iter().any(|e| e.withheld && e.segments == vec!["z".to_string()]), "{:?}", r.excluded);
        // a fragment longer than the bound is delivered
        let mut r = call(&g, &ev, &lin, None, Some(&seeds)).unwrap();
        withhold(&mut r, 300);
        assert!(r.withheld.is_empty());
        // without seeds nothing is judged
        let mut r = call(&g, &ev, &lin, None, None).unwrap();
        withhold(&mut r, 750);
        assert!(r.withheld.is_empty());
        let fa = d.join("molecules.fasta");
        fs::write(&fa, ">linear.1
AC
>linear.2
GT
>linear.3
TT
").unwrap();
        let mut r = call(&g, &ev, &lin, None, Some(&seeds)).unwrap();
        withhold(&mut r, 750);
        split_withheld(&fa, &d.join("molecules.withheld.fasta"), &r).unwrap();
        assert_eq!(fs::read_to_string(&fa).unwrap(), ">linear.1
AC
>linear.3
TT
");
        assert_eq!(fs::read_to_string(d.join("molecules.withheld.fasta")).unwrap(), ">linear.2
GT
");
        // by their paths where the headers give them: JN-L (`run short`), its report's molecule 4
        // a 150 bp fragment, the file's fourth record a 13.8 kb stretch of the molecule, withheld
        // in its place
        fs::write(&fa, ">linear.1 path=m+
AC
>linear.2 path=y+
GT
>linear.3 path=x+
TT
").unwrap();
        split_withheld(&fa, &d.join("molecules.withheld.fasta"), &r).unwrap();
        assert_eq!(fs::read_to_string(&fa).unwrap(), ">linear.1 path=m+
AC
>linear.2 path=y+
GT
");
        assert_eq!(fs::read_to_string(d.join("molecules.withheld.fasta")).unwrap(), ">linear.3 path=x+
TT
");
        // the organelle graph loses the fragment, its link and its path; the free circle stays
        let og = d.join("organelle.gfa");
        let gfa_text = [
            "H\tVN:Z:1.0\tsn:Z:sample",
            "S\tsample.m\tACGT", "S\tsample.x.1\tACGT", "S\tsample.y\tACGT", "S\tsample.z\tACGT",
            "L\tsample.m\t+\tsample.m\t+\t0M", "L\tsample.x.1\t+\tsample.x.1\t+\t0M", "L\tsample.y\t+\tsample.y\t+\t0M",
            "P\tsample#1#mt.1\tsample.m+\t*", "P\tsample#2#mt.1\tsample.x.1+\t*", "P\tsample#3#mt.1\tsample.y+\t*",
        ]
        .join("\n");
        fs::write(&og, gfa_text + "\n").unwrap();
        assert_eq!(drop_withheld_gfa(&og, &r).unwrap(), 2);
        let text = fs::read_to_string(&og).unwrap();
        assert!(!text.contains("sample.x") && !text.contains("sample.z"), "{text}");
        assert!(text.contains("S\tsample.y") && text.contains("S\tsample.m") && text.contains("sample#3#mt.1"), "{text}");
        let asm = d.join("assembly.gfa");
        fs::write(&asm, "S\tm\tACGT\nS\tx\tGGCC\nS\ty\tTTAA\n").unwrap();
        write_withheld_segments(&asm, &d.join("components.withheld.fasta"), &r).unwrap();
        assert_eq!(
            fs::read_to_string(d.join("components.withheld.fasta")).unwrap(),
            format!(">x component={} molecule=2 length=4
GGCC
", r.withheld[0].components[0])
        );
        fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn mixed_circular_and_fragmented_components_preserve_circular_counts_and_labels() {
        let d = dir("mixed_fragmented");
        let g = d.join("graph.gfa");
        let seq = |n: usize| "ACGT".repeat((n + 3) / 4)[..n].to_string();
        let mut gfa_s = String::from("H	VN:Z:1.0
");
        for (name, len) in [("a", 4000), ("r", 500), ("b", 3000), ("c", 2000), ("d", 1500), ("e", 1200)] {
            gfa_s.push_str(&format!("S	{name}	{}	dp:f:100.0
", seq(len)));
        }
        gfa_s.push_str("L	a	+	r	+	0M
L	r	+	b	+	0M
L	c	+	r	+	0M
L	d	+	d	+	0M
L	e	+	e	+	0M
");
        fs::write(&g, gfa_s).unwrap();
        let ev = json!({
            "links": [
                link("a+", "r+", 50), link("r+", "b+", 50), link("c+", "r+", 40),
                link("c+", "c+", 40), link("d+", "d+", 30), link("e+", "e+", 25),
            ],
            "repeats": [],
            "repeat_segments": ["r"],
        });
        let lin = json!({"components": [
            {"best": {"molecules": [
                {"path": "a+ r+ b+", "circular": false, "length": 7500},
                {"path": "c+", "circular": true, "length": 2000},
            ]}},
            {"best": {"molecules": [{"path": "d+", "circular": true, "length": 1500}]}},
            {"best": {"molecules": [{"path": "e+", "circular": true, "length": 1200}]}},
        ]});
        let r = call(&g, &ev, &lin, None, None).unwrap();
        assert!(r.fragmented_components);
        assert_eq!(r.count, None);
        assert_eq!(r.range, (2, 3));
        assert_eq!(r.chromosomes[0].status, "fragment_unresolved");
        assert_eq!(r.chromosomes[0].conformations[0].status, "fragment_unresolved");
        assert_eq!(r.chromosomes[0].conformations[1].status, "counted");
        assert_eq!(r.chromosomes[1].status, "counted");
        assert_eq!(r.chromosomes[2].status, "counted");

        let fa = d.join("molecules.fa");
        fs::write(&fa, ">linear.1
ACGT
>linear.2
ACGT
>linear.3
ACGT
>linear.4
ACGT
").unwrap();
        annotate_fasta(&fa, &r).unwrap();
        let ftxt = fs::read_to_string(&fa).unwrap();
        let flines: Vec<&str> = ftxt.lines().filter(|l| l.starts_with('>')).collect();
        assert!(flines[0].contains("graph_component_group=1 chromosome_status=fragment_unresolved reads_decide=false"), "{}", flines[0]);
        assert!(flines[1].contains("chromosome=1 conformation=2 share="), "{}", flines[1]);
        assert!(!flines[1].contains("fragment_unresolved"), "{}", flines[1]);
        assert!(flines[2].contains("chromosome=2 conformation=1"), "{}", flines[2]);
        assert!(flines[3].contains("chromosome=3 conformation=1"), "{}", flines[3]);

        let paths = d.join("paths.gfa");
        fs::write(
            &paths,
            "P	sample#1#mt.1	a+,r+,b+	*
P	sample#1#mt.2	c+	*
P	sample#1#mt.3	d+	*
P	sample#1#mt.4	e+	*
",
        ).unwrap();
        annotate_gfa(&paths, &r).unwrap();
        let gtxt = fs::read_to_string(&paths).unwrap();
        let glines: Vec<&str> = gtxt.lines().collect();
        assert!(glines[0].contains("FG:i:1	up:Z:fragment_unresolved"), "{}", glines[0]);
        assert!(glines[1].contains("CH:i:1	CF:i:2") && !glines[1].contains("fragment_unresolved"), "{}", glines[1]);
        assert!(glines[2].contains("CH:i:2	CF:i:1"), "{}", glines[2]);
        assert!(glines[3].contains("CH:i:3	CF:i:1"), "{}", glines[3]);
        fs::remove_dir_all(&d).ok();
    }
}
