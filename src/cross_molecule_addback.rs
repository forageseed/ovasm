//! Recover an unrepresented interval linked to two assembled mitochondrial
//! molecules by independent HiFi reads in the partial-read pool.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::Result;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use crate::graph_end_addback::{plastid_words, Words};
use crate::kmer::CanonicalKmers;
use crate::recruit::{for_each_rec, read_batches, sample_name, write_rec, Rec};

const K: usize = 21;
const MIN_FLANK: usize = 1_000;
const MIN_SPAN: usize = 1_000;
const MAX_SPAN: usize = 40_000;
const MIN_WITNESSES: usize = 6;
const ANCHOR_SLOP: usize = 80;
const MAX_OBSERVATIONS: usize = 2_048;
pub(crate) const MAX_POOL_BYTES: u64 = 8 * 1024 * 1024 * 1024;

#[derive(Clone, Copy)]
struct Position {
    molecule: usize,
    offset: usize,
    strand: bool,
}

#[derive(Clone, Copy)]
struct Anchor {
    molecule: usize,
    forward: bool,
    first: (usize, usize),
    last: (usize, usize),
    hits: usize,
}

impl Anchor {
    fn supported(&self) -> bool {
        let length = self.last.0 + K - self.first.0;
        length >= MIN_FLANK && self.hits >= 24 && self.hits * 32 >= length
    }
}

type AnchorPair = ((usize, bool), (usize, bool));

struct Observation {
    pair: AnchorPair,
    departure: usize,
    arrival: usize,
    read: Vec<u8>,
    gap: Vec<u8>,
}

fn sampled(word: u64) -> bool {
    ((word ^ (word >> 21)).wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) == 0
}

fn index(molecules: &[(String, Vec<u8>)], plastid: &Words) -> FxHashMap<u64, Position> {
    let mut index = FxHashMap::default();
    for (molecule, (_, sequence)) in molecules.iter().enumerate() {
        let mut words = CanonicalKmers::new(sequence, K);
        while let Some((offset, word, strand)) = words.next_oriented() {
            if sampled(word) && !plastid.contains(&word) {
                index.entry(word).and_modify(|p| *p = None)
                    .or_insert(Some(Position { molecule, offset, strand }));
            }
        }
    }
    index.into_iter().filter_map(|(word, position)| Some((word, position?))).collect()
}

fn crossing(read: &Rec, index: &FxHashMap<u64, Position>) -> Option<Observation> {
    let mut chains = FxHashMap::default();
    let mut words = CanonicalKmers::new(&read.seq, K);
    while let Some((query, word, strand)) = words.next_oriented() {
        if !sampled(word) { continue; }
        let Some(&Position { molecule, offset, strand: on_reference }) = index.get(&word) else { continue };
        let forward = strand == on_reference;
        let diagonal = if forward { query as i64 - offset as i64 } else { (query + offset) as i64 };
        for shift in [0, 32] {
            let key = (molecule, forward, shift, (diagonal + shift).div_euclid(64));
            let chain = chains.entry(key).or_insert(Anchor {
                molecule, forward, first: (query, offset), last: (query, offset), hits: 0,
            });
            chain.last = (query, offset);
            chain.hits += 1;
        }
    }
    let mut anchors: Vec<_> = chains.into_values().filter(Anchor::supported).collect();
    anchors.sort_unstable_by_key(|a| (a.first, a.last, a.molecule, a.forward));
    let mut best = None;
    for (i, left) in anchors.iter().enumerate() {
        for right in &anchors[i + 1..] {
            let end = left.last.0 + K;
            let start = right.first.0;
            let gap = start.saturating_sub(end);
            if left.molecule == right.molecule || !(MIN_SPAN..=MAX_SPAN).contains(&gap) {
                continue;
            }
            let pair = ((left.molecule, left.forward), (right.molecule, right.forward));
            let score = left.hits.min(right.hits);
            let candidate = (score, left.hits + right.hits, pair, end, start, left.last.1, right.first.1);
            if best.is_none_or(|prior| candidate > prior) {
                best = Some(candidate);
            }
        }
    }
    let (_, _, (a, b), end, start, departure, arrival) = best?;
    let (pair, departure, arrival, gap) = if a.0 < b.0 {
        ((a, b), departure, arrival, read.seq[end..start].to_vec())
    } else {
        (((b.0, !b.1), (a.0, !a.1)), arrival, departure, crate::evidence::revcomp(&read.seq[end..start]))
    };
    Some(Observation { pair, departure, arrival, read: sample_name(&read.id, false).to_vec(), gap })
}

fn witnesses(observations: &[Observation]) -> Vec<&Observation> {
    let mut by_pair = BTreeMap::<_, Vec<_>>::new();
    for row in observations {
        by_pair.entry(row.pair).or_default().push(row);
    }
    let mut best = Vec::new();
    for rows in by_pair.values_mut() {
        rows.sort_unstable_by_key(|&row| (row.departure, row.arrival, row.gap.len(), &row.read));
        for origin in rows.iter() {
            let start = rows.partition_point(|row| row.departure.saturating_add(ANCHOR_SLOP) < origin.departure);
            let end = rows.partition_point(|row| row.departure <= origin.departure + ANCHOR_SLOP);
            let same: Vec<_> = rows[start..end].iter().copied().filter(|row| {
                row.arrival.abs_diff(origin.arrival) <= ANCHOR_SLOP
                    && row.gap.len().abs_diff(origin.gap.len()) <= ANCHOR_SLOP
            }).collect();
            if same.len() > best.len() {
                best = same;
            }
        }
    }
    best
}

fn novel_words(witnesses: &[&Observation], represented: &Words, plastid: &Words) -> Words {
    let mut counts = FxHashMap::<_, usize>::default();
    for row in witnesses {
        let new: Words = CanonicalKmers::new(&row.gap, K).map(|(_, word)| word)
            .filter(|word| !represented.contains(word) && !plastid.contains(word)).collect();
        for word in new {
            *counts.entry(word).or_default() += 1;
        }
    }
    counts.into_iter().filter_map(|(word, n)| (n * 2 > witnesses.len()).then_some(word)).collect()
}

fn supports_gap(sequence: &[u8], novel: &Words) -> bool {
    let (mut start, mut previous, mut hits) = (0, 0, 0);
    for (position, word) in CanonicalKmers::new(sequence, K) {
        if !novel.contains(&word) { continue; }
        if hits == 0 || position - previous > 100 {
            start = position;
            hits = 0;
        }
        previous = position;
        hits += 1;
        let covered = position + K - start;
        if covered >= MIN_SPAN && hits * 2 >= covered {
            return true;
        }
    }
    false
}

pub(crate) struct Selection {
    pub novel: Words,
    pub witnesses: usize,
    pub witness_ids: Vec<String>,
    pub reads: usize,
    pub bases: u64,
    pub span_bp: usize,
}

pub(crate) fn collect(
    molecules: &[(String, Vec<u8>)], plastid: &Words, pool: &Path, already_used: &[PathBuf],
    out: &Path, cap_bases: u64,
) -> Result<Option<Selection>> {
    let index = index(molecules, plastid);
    let (batches, reader) = read_batches(&[pool.to_path_buf()]);
    let mut observations = Vec::new();
    let mut seen = FxHashSet::default();
    for batch in &batches {
        let hits: Vec<_> = batch.par_iter().filter_map(|read| crossing(read, &index)).collect();
        observations.extend(hits.into_iter().filter(|row| seen.insert(row.read.clone())));
        if observations.len() > MAX_OBSERVATIONS { break; }
    }
    drop(batches);
    reader.join().expect("cross-molecule candidate reader panicked")?;
    if observations.len() > MAX_OBSERVATIONS { return Ok(None); }
    let group = witnesses(&observations);
    if group.len() < MIN_WITNESSES { return Ok(None); }
    let mut lengths: Vec<_> = group.iter().map(|row| row.gap.len()).collect();
    let span_bp = *lengths.select_nth_unstable(group.len() / 2).1;
    let represented = plastid_words(molecules);
    let novel = novel_words(&group, &represented, plastid);
    if novel.len() * 2 < span_bp { return Ok(None); }

    seen.clear();
    for path in already_used {
        for_each_rec(path, |r| { seen.insert(sample_name(&r.id, false).to_vec()); })?;
    }
    let mut writer = BufWriter::new(File::create(out)?);
    let (batches, reader) = read_batches(&[pool.to_path_buf()]);
    let (mut reads, mut bases, mut capped) = (0, 0, false);
    'scan: for batch in &batches {
        let matches: Vec<_> = batch.par_iter().map(|r| {
            !seen.contains(sample_name(&r.id, false)) && supports_gap(&r.seq, &novel)
        }).collect();
        for (read, accepted) in batch.iter().zip(matches) {
            if accepted && seen.insert(sample_name(&read.id, false).to_vec()) {
                bases += read.seq.len() as u64;
                if bases > cap_bases {
                    capped = true;
                    break 'scan;
                }
                write_rec(&mut writer, read)?;
                reads += 1;
            }
        }
    }
    drop(batches);
    reader.join().expect("cross-molecule add-back reader panicked")?;
    writer.flush()?;
    if capped || reads < MIN_WITNESSES {
        drop(writer);
        std::fs::remove_file(out)?;
        return Ok(None);
    }
    let witness_ids = group.iter().map(|row| String::from_utf8_lossy(&row.read).into_owned()).collect();
    Ok(Some(Selection { novel, witnesses: group.len(), witness_ids, reads, bases, span_bp }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n).map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(seed >> 35 & 3) as usize]
        }).collect()
    }

    #[test]
    fn witnesses_agree_on_both_mitochondrial_flanks_and_the_missing_span() {
        let (a, b, middle) = (dna(4_000, 1), dna(4_000, 2), dna(2_000, 3));
        let mitochondria = vec![("a".into(), a.clone()), ("b".into(), b.clone())];
        let pt = Words::default();
        let index = index(&mitochondria, &pt);
        let read = [&a[1_000..3_000], &middle, &b[1_000..3_000]].concat();
        let observations: Vec<_> = (0..6).map(|i| {
            let seq = if i % 2 == 0 { read.clone() } else { crate::evidence::revcomp(&read) };
            crossing(&Rec { id: vec![b'a' + i], seq, qual: None }, &index).unwrap()
        }).collect();
        let group = witnesses(&observations);
        assert_eq!(group.len(), 6);
        let novel = novel_words(&group, &plastid_words(&mitochondria), &pt);
        assert!(supports_gap(&middle, &novel));
        assert!(!supports_gap(&a, &novel));
        let unmixed = Rec { id: b"d".to_vec(), seq: [&a[1_000..3_000], &middle, &a[2_000..4_000]].concat(), qual: None };
        assert!(crossing(&unmixed, &index).is_none());
    }
}
