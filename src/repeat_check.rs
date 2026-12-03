//! Read evidence for two-copy repeats in spelled organelle configurations.
use std::collections::{btree_map::Entry, BTreeMap};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rustc_hash::FxHashMap;
use serde::Serialize;

use crate::evidence::revcomp;
use crate::junction_support::{self as junction, Molecule, K};
use crate::kmer::CanonicalKmers;

const FLANK: usize = 160;
const MAX_SEED_GAP: usize = 512;
const MAX_SUBSTITUTION_PERCENT: usize = 3;
const EDGE_SUBSTITUTION_COST: i32 = 7;
const EDGE_SCORE_DROP: i32 = 32;

#[derive(clap::Args)]
pub(crate) struct Args {
    /// One organelle's OVASM output directory.
    #[arg(long)]
    assembly: PathBuf,
    /// Original long reads for this sample (FASTA or FASTQ, including .gz).
    #[arg(long = "reads", required = true)]
    reads: Vec<PathBuf>,
    /// Minimum length of a two-copy repeat, independently of the assembly k.
    #[arg(long, default_value_t = 100)]
    min_repeat_bp: usize,
    /// Output JSON with observed and expected repeat crossings.
    #[arg(long)]
    out: PathBuf,
}

pub(crate) fn check(args: Args) -> Result<()> {
    run(&args.assembly, &args.reads, args.min_repeat_bp, &args.out)
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct Position {
    record: usize,
    start: usize,
}

#[derive(Clone, Copy)]
struct Seed {
    position: Position,
    canonical_forward: bool,
}

struct Occurrences {
    first: Seed,
    second: Option<Seed>,
    count: usize,
}

/// The two genomic k-mer starts at the beginning of an ungapped alignment.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct MatchStart {
    first: Position,
    second: Position,
    reverse: bool,
}

impl MatchStart {
    fn aligned_positions(self, offset: i64) -> (i64, i64) {
        let x = self.first.start as i64 + offset;
        let y = self.second.start as i64;
        (x, if self.reverse { y + K as i64 - 1 - offset } else { y + offset })
    }

    fn equal_at(self, molecules: &[Molecule], offset: i64) -> Option<bool> {
        let (x, y) = self.aligned_positions(offset);
        let a = base(&molecules[self.first.record], x)?;
        let b = base(&molecules[self.second.record], y)?;
        let b = if self.reverse {
            match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            }
        } else {
            b
        };
        Some(a == b)
    }

    fn shifted(self, molecules: &[Molecule], offset: i64) -> Option<Self> {
        let (x, y) = self.aligned_positions(offset);
        let y = if self.reverse { y - (K as i64 - 1) } else { y };
        Some(Self {
            first: Position { start: base_index(&molecules[self.first.record], x)?, ..self.first },
            second: Position { start: base_index(&molecules[self.second.record], y)?, ..self.second },
            ..self
        })
    }

    fn max_len(self, molecules: &[Molecule]) -> usize {
        molecules[self.first.record].sequence.len().min(molecules[self.second.record].sequence.len())
    }
}

struct ExactBlock {
    start: MatchStart,
    len: usize,
}

#[derive(Clone, Copy)]
struct Link {
    next: usize,
    gap: usize,
    substitutions: usize,
}

#[derive(Serialize)]
struct Copy {
    record: String,
    start_0based: usize,
    reverse: bool,
}

struct Locus {
    copies: [Copy; 2],
    repeats: [Vec<u8>; 2],
    substitutions: usize,
    left: [Vec<u8>; 2],
    right: [Vec<u8>; 2],
    unique: bool,
}

type LocusKey = ([Vec<u8>; 2], [Vec<u8>; 2], [Vec<u8>; 2]);

impl Locus {
    fn key(&self) -> LocusKey {
        let sorted = |mut pair: [Vec<u8>; 2]| {
            pair.sort();
            pair
        };
        let forward = (sorted(self.repeats.clone()), sorted(self.left.clone()), sorted(self.right.clone()));
        let reverse = (
            sorted(self.repeats.each_ref().map(|s| revcomp(s))),
            sorted(self.right.each_ref().map(|s| revcomp(s))),
            sorted(self.left.each_ref().map(|s| revcomp(s))),
        );
        forward.min(reverse)
    }
}

fn base_index(m: &Molecule, position: i64) -> Option<usize> {
    let i = if m.circular && !m.sequence.is_empty() {
        position.rem_euclid(m.sequence.len() as i64) as usize
    } else {
        usize::try_from(position).ok()?
    };
    (i < m.sequence.len()).then_some(i)
}

fn base(m: &Molecule, position: i64) -> Option<u8> {
    Some(m.sequence[base_index(m, position)?]).filter(|b| b"ACGT".contains(b))
}

fn window(m: &Molecule, start: i64, len: usize) -> Option<Vec<u8>> {
    let n = m.sequence.len();
    if len > n || n == 0 {
        return None;
    }
    if m.circular {
        let start = start.rem_euclid(n as i64) as usize;
        if len > n - start {
            let mut seq = m.sequence[start..].to_vec();
            seq.extend_from_slice(&m.sequence[..len - (n - start)]);
            return Some(seq);
        }
        return Some(m.sequence[start..start + len].to_vec());
    }
    let start = usize::try_from(start).ok()?;
    m.sequence.get(start..start.checked_add(len)?).map(<[u8]>::to_vec)
}

fn occurrences(molecules: &[Molecule]) -> FxHashMap<u64, Occurrences> {
    let mut words = FxHashMap::default();
    for (record, m) in molecules.iter().enumerate() {
        if m.sequence.len() < K {
            continue;
        }
        let mut seq = m.sequence.clone();
        if m.circular {
            seq.extend_from_slice(&m.sequence[..K - 1]);
        }
        let mut kmers = CanonicalKmers::new(&seq, K);
        while let Some((start, key, canonical_forward)) = kmers.next_oriented() {
            let seed = Seed { position: Position { record, start }, canonical_forward };
            words
                .entry(key)
                .and_modify(|o: &mut Occurrences| {
                    o.count += 1;
                    if o.count == 2 {
                        o.second = Some(seed);
                    }
                })
                .or_insert(Occurrences { first: seed, second: None, count: 1 });
        }
    }
    words
}

fn discover(molecules: &[Molecule], min_bp: usize) -> Vec<Locus> {
    let words = occurrences(molecules);
    let mut blocks = Vec::new();
    for word in words.values().filter(|w| w.count == 2) {
        let first = word.first;
        let second = word.second.expect("two occurrences");
        // Position order can change within an inverted copy that crosses a circular origin.
        for (a, b) in [(first, second), (second, first)] {
            let start = MatchStart {
                first: a.position,
                second: b.position,
                reverse: a.canonical_forward != b.canonical_forward,
            };
            if start.equal_at(molecules, -1) == Some(true) {
                continue;
            }
            let mut len = K;
            let limit = start.max_len(molecules);
            while len < limit && start.equal_at(molecules, len as i64) == Some(true) {
                len += 1;
            }
            blocks.push(ExactBlock { start, len });
        }
    }

    let index: FxHashMap<_, _> = blocks.iter().enumerate().map(|(i, b)| (b.start, i)).collect();
    let mut has_previous = vec![false; blocks.len()];
    let links: Vec<_> = blocks.iter().map(|b| {
        let link = next_block(b, molecules, &index);
        if let Some(link) = link {
            has_previous[link.next] = true;
        }
        link
    }).collect();

    let mut loci = BTreeMap::new();
    let mut merged = vec![false; blocks.len()];
    for (i, block) in blocks.iter().enumerate() {
        if has_previous[i] || links[i].is_none() {
            continue;
        }
        let mut chain = vec![i];
        let mut len = block.len;
        let mut substitutions = 0;
        let limit = block.start.max_len(molecules);
        let mut last = i;
        while let Some(link) = links[last] {
            let extension = link.gap + blocks[link.next].len;
            if extension > limit - len {
                break;
            }
            len += extension;
            substitutions += link.substitutions;
            last = link.next;
            chain.push(last);
        }
        if chain.len() > 1 {
            if let Some(locus) = near_exact_locus(molecules, &words, block.start, len, substitutions, min_bp) {
                loci.entry(locus.key()).or_insert(locus);
                for i in chain {
                    merged[i] = true;
                }
            }
        }
    }
    for (i, block) in blocks.into_iter().enumerate() {
        if !merged[i] {
            if let Some(locus) = make_locus(molecules, &words, block.start, block.len, 0, min_bp) {
                loci.entry(locus.key()).or_insert(locus);
            }
        }
    }
    loci.into_values().collect()
}

/// Link only the next exact block on the same strand and diagonal. A bounded gap
/// admits clustered substitutions without chaining distant islands of homology.
fn next_block(
    block: &ExactBlock,
    molecules: &[Molecule],
    index: &FxHashMap<MatchStart, usize>,
) -> Option<Link> {
    let gap_budget = |gap| 4 + gap / 10;
    let mut equal_run = 0;
    let mut substitutions = 0;
    let end = (block.len + MAX_SEED_GAP + K).min(block.start.max_len(molecules));
    for offset in block.len..end {
        if block.start.equal_at(molecules, offset as i64)? {
            equal_run += 1;
            if equal_run == K {
                let next_start = offset + 1 - K;
                let gap = next_start - block.len;
                let seed = block.start.shifted(molecules, next_start as i64)?;
                let &next = index.get(&seed)?;
                return (gap > 0 && substitutions <= gap_budget(gap))
                    .then_some(Link { next, gap, substitutions });
            }
        } else {
            equal_run = 0;
            substitutions += 1;
            if substitutions > gap_budget(end - block.len) {
                break;
            }
        }
    }
    None
}

/// Reclaim homologous ends that contain substitutions too close together to seed.
/// This runs only for a stitched repeat. Pure exact matches keep their endpoints.
fn extend_edge(
    start: MatchStart,
    molecules: &[Molecule],
    offset: i64,
    direction: i64,
) -> (usize, usize) {
    let (mut score, mut best_score) = (0, 0);
    let mut substitutions = 0;
    let mut best = (0, 0);
    for i in 0..FLANK {
        let Some(equal) = start.equal_at(molecules, offset + direction * i as i64) else {
            break;
        };
        if equal {
            score += 1;
        } else {
            score -= EDGE_SUBSTITUTION_COST;
            substitutions += 1;
        }
        if score > best_score {
            best = (i + 1, substitutions);
            best_score = score;
        }
        if best_score - score >= EDGE_SCORE_DROP {
            break;
        }
    }
    best
}

fn near_exact_locus(
    molecules: &[Molecule],
    words: &FxHashMap<u64, Occurrences>,
    start: MatchStart,
    len: usize,
    substitutions: usize,
    min_bp: usize,
) -> Option<Locus> {
    let (left, left_errors) = extend_edge(start, molecules, -1, -1);
    let (right, right_errors) = extend_edge(start, molecules, len as i64, 1);
    let extended_len = len + left + right;
    let extended_errors = substitutions + left_errors + right_errors;
    let within_limit = |bp, errors| errors * 100 <= bp * MAX_SUBSTITUTION_PERCENT;
    if left + right > 0 && within_limit(extended_len, extended_errors) {
        if let Some(locus) = start.shifted(molecules, -(left as i64)).and_then(|shifted| {
            make_locus(molecules, words, shifted, extended_len, extended_errors, min_bp)
        }) {
            return Some(locus);
        }
    }
    if within_limit(len, substitutions) {
        return make_locus(molecules, words, start, len, substitutions, min_bp);
    }
    None
}

fn make_locus(
    molecules: &[Molecule],
    words: &FxHashMap<u64, Occurrences>,
    start: MatchStart,
    len: usize,
    substitutions: usize,
    min_bp: usize,
) -> Option<Locus> {
    let MatchStart { first: a, second: b, reverse } = start;
    let (ma, mb) = (&molecules[a.record], &molecules[b.record]);
    if len < min_bp || len.saturating_add(2 * FLANK) > start.max_len(molecules) {
        return None;
    }
    let (x, y) = start.aligned_positions(0);
    let y = if reverse { y + 1 - len as i64 } else { y };
    let y = base_index(mb, y)? as i64;
    let distance = x.abs_diff(y) as usize;
    if a.record == b.record
        && (distance < len || (ma.circular && ma.sequence.len() - distance < len))
    {
        return None;
    }
    let la = window(ma, x - FLANK as i64, FLANK)?;
    let ra = window(ma, x + len as i64, FLANK)?;
    let lb = window(mb, y - FLANK as i64, FLANK)?;
    let rb = window(mb, y + len as i64, FLANK)?;
    let (lb, rb) = if reverse { (revcomp(&rb), revcomp(&lb)) } else { (lb, rb) };
    let unique = [&la, &ra, &lb, &rb].into_iter().all(|flank| {
        let hits: Vec<_> = CanonicalKmers::new(flank, K).collect();
        hits.len() == FLANK - K + 1
            && hits.iter().all(|(_, key)| words.get(key).is_some_and(|w| w.count == 1))
    });
    let second = window(mb, y, len)?;
    Some(Locus {
        copies: [
            Copy { record: ma.name.clone(), start_0based: a.start, reverse: false },
            Copy { record: mb.name.clone(), start_0based: y as usize, reverse },
        ],
        repeats: [window(ma, x, len)?, if reverse { revcomp(&second) } else { second }],
        substitutions,
        left: [la, lb],
        right: [ra, rb],
        unique,
    })
}

fn load_molecules(path: &Path) -> Result<Vec<Molecule>> {
    Ok(crate::reconstruct::read_fasta(path)
        .with_context(|| format!("cannot read {}", path.display()))?
        .into_iter()
        .filter_map(|(header, sequence)| {
            let name = header.split_whitespace().next()?.to_string();
            Some(Molecule {
                name,
                sequence: sequence.to_ascii_uppercase(),
                circular: header.split_whitespace().any(|t| t == "circular=true"),
                path: junction::header_path(&header),
            })
        })
        .collect())
}

#[derive(Serialize)]
struct Pairing {
    left_copy: usize,
    right_copy: usize,
    anchor_gap_bp: usize,
    reads: u64,
    expected_if_dominant: Option<f64>,
}

#[derive(Serialize)]
struct Measurement {
    copies: [Copy; 2],
    repeat_bp: usize,
    substitutions: usize,
    status: &'static str,
    pairings: Vec<Pairing>,
    original_reads: u64,
    alternate_reads: u64,
    ambiguous_reads: u64,
    minority_fraction: Option<f64>,
    absent_fraction_upper_95: Option<f64>,
}

pub(crate) fn run(
    assembly: &Path,
    reads: &[PathBuf],
    min_bp: usize,
    output: &Path,
) -> Result<()> {
    if min_bp < K {
        bail!("minimum repeat length must be at least {K} bp");
    }
    let primary_path = assembly.join("molecules.fasta");
    let mut primary = load_molecules(&primary_path)?;
    // A master-circle export can append stand-alone alternative records.
    primary.retain(|m| !m.name.starts_with("isoform."));
    if primary.is_empty() {
        bail!("{} has no representative sequences", primary_path.display());
    }
    let mut loci: BTreeMap<_, _> = discover(&primary, min_bp)
        .into_iter()
        .map(|locus| (locus.key(), locus))
        .collect();
    let configurations = assembly.join("molecules.configurations.fasta");
    let mut configurations_by_cover: BTreeMap<String, Vec<Molecule>> = BTreeMap::new();
    if configurations.is_file() {
        for m in load_molecules(&configurations)? {
            let group = m.name.rsplit_once('.').map_or(m.name.as_str(), |(prefix, _)| prefix);
            configurations_by_cover.entry(group.to_string()).or_default().push(m);
        }
        for group in configurations_by_cover.values() {
            for locus in discover(group, min_bp) {
                match loci.entry(locus.key()) {
                    Entry::Vacant(entry) => {
                        entry.insert(locus);
                    }
                    Entry::Occupied(mut entry) if !entry.get().unique && locus.unique => {
                        entry.insert(locus);
                    }
                    Entry::Occupied(_) => {}
                }
            }
        }
    }

    let mut molecules_with_library = junction::Report::default();
    let mut pairings = Vec::new();
    let mut groups = Vec::new();
    let mut segments = BTreeMap::new();
    let mut segment_names = FxHashMap::default();
    let mut offsets = Vec::new();
    for locus in loci.values() {
        offsets.push(locus.unique.then_some(groups.len()));
        if !locus.unique {
            continue;
        }
        let mut names = Vec::new();
        for seq in locus.left.iter().chain(&locus.right).chain(&locus.repeats) {
            let reverse = revcomp(seq);
            let forward = seq <= &reverse;
            let key = if forward { seq.clone() } else { reverse };
            let name = segment_names.entry(key.clone()).or_insert_with(|| {
                let name = format!("repeat_check_{}", segments.len());
                segments.insert(name.clone(), (key, 1.0));
                name
            });
            names.push((name.clone(), forward));
        }
        for (left, right) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            // The two copies have the same length. Crossing evidence uses the
            // outer anchors and span, so the inner sequence need not match a read.
            groups.push([left, left + 4, right + 2].map(|i| names[i].clone()).to_vec());
        }
    }
    let mut hits = FxHashMap::<(usize, usize), u8>::default();
    if !groups.is_empty() {
        let filtered = assembly.join("assembly.filtered.gfa");
        let graph = if filtered.is_file() { filtered } else { assembly.join("assembly.gfa") };
        if graph.is_file() {
            let g = junction::read_segments(&graph)?;
            // Display FASTA records may be rotated at a gene without rotating
            // their path tag. Calibrate from the best matching graph-spelled cover.
            let mut reference = primary.as_slice();
            let spelled_bases = |records: &[Molecule]| {
                records.iter().filter(|m| m.path.as_ref().is_some_and(|p| {
                    junction::locate_steps(&m.sequence, p, &g).is_some()
                })).map(|m| m.sequence.len()).sum::<usize>()
            };
            let mut best = spelled_bases(reference);
            for cover in configurations_by_cover.values() {
                let bases = spelled_bases(cover);
                if bases > best {
                    reference = cover;
                    best = bases;
                }
            }
            (molecules_with_library, _) = junction::analyse(reference, &g, reads, &[])?;
        }
        if let Some(depth) = molecules_with_library.single_copy_depth {
            for (_, dp) in segments.values_mut() {
                *dp = depth;
            }
        }
        pairings = junction::pairing_support_with_hits(
            &groups,
            &segments,
            &BTreeMap::new(),
            reads,
            &molecules_with_library,
            |bridge, read| {
                let pairing = if bridge % 4 == 0 || bridge % 4 == 3 { 1 } else { 2 };
                *hits.entry((bridge / 4, read)).or_default() |= pairing;
            },
        )?;
    }
    let mut counts = vec![[0_u64; 3]; groups.len() / 4];
    for ((group, _), mask) in hits {
        counts[group][mask as usize - 1] += 1;
    }
    let mut measured = Vec::new();
    for (locus, offset) in loci.into_values().zip(offsets) {
        let mut contexts = Vec::new();
        let mut n = [0; 3];
        if let Some(offset) = offset {
            n = counts[offset / 4];
            contexts = pairings.iter().filter(|p| (offset..offset + 4).contains(&p.bridge))
                .map(|p| Pairing {
                    left_copy: (p.bridge % 4) / 2 + 1,
                    right_copy: p.bridge % 2 + 1,
                    anchor_gap_bp: p.anchor_gap_bp,
                    reads: p.reads_crossing,
                    expected_if_dominant: (molecules_with_library.library_positions > 0.0).then_some(p.expected),
                })
                .collect();
        }
        let total = n[0] + n[1];
        let minor = n[0].min(n[1]);
        let callable = contexts.len() == 4 && total > 0;
        let status = if contexts.len() != 4 {
            "ambiguous_anchors"
        } else if total == 0 {
            "not_crossed"
        } else if minor == 0 {
            "one_pairing_observed"
        } else {
            "both_pairings_observed"
        };
        measured.push(Measurement {
            copies: locus.copies,
            repeat_bp: locus.repeats[0].len(),
            substitutions: locus.substitutions,
            status,
            pairings: contexts,
            original_reads: n[0],
            alternate_reads: n[1],
            ambiguous_reads: n[2],
            minority_fraction: callable.then(|| minor as f64 / total as f64),
            absent_fraction_upper_95: (callable && minor == 0)
                .then(|| crate::chromosomes::missing_share_upper(total)),
        });
    }
    let data = serde_json::json!({
        "schema": "ovasm.repeat-check.v1",
        "scope": "local two-copy ungapped repeats with single reads spanning both anchors",
        "assembly": assembly,
        "reads": reads,
        "min_repeat_bp": min_bp,
        "max_substitution_fraction": MAX_SUBSTITUTION_PERCENT as f64 / 100.0,
        "library_span_median": molecules_with_library.span_median,
        "library_span_max": molecules_with_library.span_max,
        "repeats": measured,
    });
    crate::pipeline::write_json(output, &data)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn dna(mut seed: u64, size: usize) -> Vec<u8> {
        (0..size)
            .map(|_| {
                seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                b"ACGT"[(seed >> 62) as usize]
            })
            .collect()
    }

    fn inverted_molecule() -> Molecule {
        let r = dna(5, 137);
        let mut seq = [dna(1, 449), r.clone(), dna(2, 467), revcomp(&r), dna(3, 487)].concat();
        seq.rotate_left(500);
        Molecule { name: "mt".into(), sequence: seq, circular: true, path: None }
    }

    fn imperfect_molecule(reverse: bool) -> (Molecule, usize) {
        let first = dna(5, 2000);
        let mut second = first.clone();
        // The ends have no exact 31-mer and one internal 35-bp gap has six substitutions.
        let substitutions = [9, 20, 31, 43].into_iter().chain((93..=1793).step_by(50)).chain([
            1863, 1868, 1874, 1881, 1894, 1897, 1941, 1952, 1963, 1974, 1985,
        ]);
        let count = substitutions.clone().count();
        for i in substitutions {
            second[i] = if second[i] == b'A' { b'C' } else { b'A' };
        }
        if reverse {
            second = revcomp(&second);
        }
        let mut sequence = [dna(1, 449), first, dna(2, 467), second, dna(3, 487)].concat();
        sequence.rotate_left(850);
        (Molecule { name: "mt".into(), sequence, circular: true, path: None }, count)
    }

    #[test]
    fn discovers_inverted_repeat_even_when_one_copy_crosses_the_origin() {
        let m = inverted_molecule();
        let n = m.sequence.len();
        let r = discover(&[m], 100);
        assert_eq!(r.len(), 1);
        assert!(r[0].unique && r[0].copies[1].reverse);
        assert!(r[0].repeats[0].len() >= 137);
        assert!(r[0].copies.iter().any(|c| c.start_0based + r[0].repeats[0].len() > n));
    }

    #[test]
    fn joins_substituted_copies_in_both_orientations_across_the_origin() {
        for reverse in [false, true] {
            let (m, substitutions) = imperfect_molecule(reverse);
            let n = m.sequence.len();
            let loci = discover(&[m], 100);
            assert_eq!(loci.len(), 1);
            let locus = &loci[0];
            assert!(locus.unique);
            assert_eq!(locus.copies[1].reverse, reverse);
            assert_eq!(locus.substitutions, substitutions);
            assert!(locus.repeats[0].len() >= 2000);
            assert!(locus.copies.iter().any(|c| c.start_0based + locus.repeats[0].len() > n));
        }
    }

    #[test]
    fn does_not_join_collinear_blocks_across_unrelated_sequence() {
        let first = dna(4, 121);
        let second = dna(5, 143);
        let sequence = [
            dna(1, 300), first.clone(), dna(6, 230), second.clone(), dna(2, 300),
            first, dna(7, 230), second, dna(3, 300),
        ].concat();
        let m = Molecule { name: "mt".into(), sequence, circular: false, path: None };
        let loci = discover(&[m], 100);
        assert_eq!(loci.len(), 2);
        assert!(loci.iter().all(|l| l.substitutions == 0 && l.repeats[0].len() < 150));
    }

    #[test]
    fn reads_count_once_and_conflicting_pairings_are_ambiguous() -> Result<()> {
        let (m, substitutions) = imperfect_molecule(true);
        let seq = String::from_utf8(m.sequence.clone())?;
        let records = discover(&[m], 100);
        let r = &records[0];
        let read = |left: usize, right: usize| -> Result<String> {
            Ok(String::from_utf8([&r.left[left][..], &r.repeats[left], &r.right[right][..]].concat())?)
        };
        let dir = std::env::temp_dir().join(format!(
            "ovasm-repeat-check-{}-{}",
            std::process::id(),
            std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH)?.as_nanos()
        ));
        fs::create_dir(&dir)?;
        let molecules = dir.join("molecules.fasta");
        let reads = dir.join("reads.fasta");
        let report = dir.join("report.json");
        fs::write(&molecules, format!(">mt circular=true\n{seq}\n"))?;
        let reference = read(0, 0)?;
        let alternative = read(0, 1)?;
        fs::write(&reads, format!(
            ">reference\n{reference}\n>reference\n{reference}\n>alternative\n{alternative}\n>conflict\n{reference}\n>conflict\n{alternative}\n"
        ))?;
        run(&dir, &[reads.clone()], 100, &report)?;
        let data: serde_json::Value = serde_json::from_slice(&fs::read(&report)?)?;
        for file in [molecules, reads, report] {
            fs::remove_file(file)?;
        }
        fs::remove_dir(dir)?;
        let result = &data["repeats"][0];
        assert_eq!(result["substitutions"], substitutions);
        assert_eq!(result["status"], "both_pairings_observed");
        assert_eq!(result["original_reads"], 1);
        assert_eq!(result["alternate_reads"], 1);
        assert_eq!(result["ambiguous_reads"], 1);
        assert_eq!(result["minority_fraction"], 0.5);
        Ok(())
    }
}
