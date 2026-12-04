//! Bounded lineage scoring for the automatic dispatcher.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use anyhow::{Context, Result};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::Serialize;

use super::protein::cross_frame::{MotifPair, Scanner, SuffixIndex};
use super::protein::LineageVerifier;
use crate::kmer::CanonicalKmers;
use crate::seeddb::Lineage;

pub(crate) const V5_NAME: &str = "full-eukaryota.ovseed";
pub(crate) const V5: &[u8] = include_bytes!("../../seeddb/full-eukaryota.ovseed");
const K: usize = 21;
const LINEAGES: usize = Lineage::ALL.len();
const HIFI_MIN_MOTIF_ORF: usize = 50;
const BROAD_SINGLE_READ_FAMILIES: usize = 6;
const BROAD_SINGLE_READ_VERIFIED: usize = 4;

#[derive(Default)]
struct Evidence {
    reads: usize,
    dna_reads: usize,
    dna_marker_reads: usize,
    motif_reads: usize,
    multi_motif_reads: usize,
    multi_family_reads: usize,
    protein_reads: usize,
    verified_multi_motif_reads: usize,
    verified_broad_dna_reads: usize,
    families: BTreeMap<String, usize>,
}

#[derive(Serialize)]
pub(crate) struct Score {
    pub(crate) lineage: &'static str,
    pub(crate) reads: usize,
    pub(crate) score: usize,
    dna_reads: usize,
    dna_marker_reads: usize,
    motif_reads: usize,
    multi_motif_reads: usize,
    multi_family_reads: usize,
    protein_reads: usize,
    verified_multi_motif_reads: usize,
    verified_broad_dna_reads: usize,
    marker_families: usize,
    repeated_families: usize,
}

pub(crate) struct Probe {
    pub(crate) library_sha256: String,
    scanners: Vec<(Scanner, SuffixIndex)>,
    labels: FxHashMap<String, (usize, String)>,
    dna: FxHashMap<u64, u8>,
    min_motif_orf: usize,
    short_reads: bool,
    verifier: Option<LineageVerifier>,
    evidence: [Evidence; LINEAGES],
}

impl Probe {
    pub(crate) fn new(long_reads: bool, hifi: bool) -> Result<Self> {
        let library = super::parse_library(V5, Path::new(V5_NAME), None, false, 0.0)?;
        let profiles = library.protein_profiles.context("the bundled v5 pack has no lineage profiles")?;
        let codes = Lineage::ALL.map(|lineage| profiles.translation_code(lineage, None));
        let codes: Vec<_> = codes.into_iter().collect::<Result<_>>()?;
        let mut by_code = BTreeMap::<u8, Vec<MotifPair>>::new();
        let mut labels = FxHashMap::default();
        for motif in library.protein_motif_pairs {
            // Motifs shared by lineages cannot distinguish those lineages.
            let [name] = motif.lineages.as_slice() else { continue };
            let Some(index) = Lineage::ALL.iter().position(|l| l.name() == name) else { continue };
            let mut pair = motif.pair;
            let mut usable = motif.genetic_codes;
            if usable.is_empty() {
                usable.push(codes[index]);
                // Unrestricted mitochondrial motifs can also occur with the
                // other common translation tables of these groups.
                match Lineage::ALL[index] {
                    Lineage::Metazoa => usable.extend([2, 4]),
                    Lineage::Fungi => usable.extend([1, 3]),
                    _ => {}
                }
            }
            usable.sort_unstable();
            usable.dedup();
            labels.insert(pair.id.clone(), (index, pair.family.clone()));
            // Keep competing lineage hits at the same read locus until they are compared.
            pair.family = format!("{name}/{}", pair.family);
            for code in usable {
                by_code.entry(code).or_default().push(pair.clone());
            }
        }
        let scanners = by_code.into_iter().map(|(code, pairs)| {
            let scanner = Scanner::from_pairs(code, pairs)?;
            let index = scanner.suffix_index();
            Ok((scanner, index))
        }).collect::<Result<Vec<_>>>()?;

        let mut dna = FxHashMap::default();
        for (index, lineage) in Lineage::ALL.into_iter().enumerate() {
            let bit = 1 << index;
            for records in profiles.bootstrap_seeds(lineage)?.values() {
                for record in records {
                    index_bases(&mut dna, record.sequence.as_bytes(), bit);
                }
            }
            for target in ["mitochondrion", "plastid"] {
                if let Some((_, fasta)) = lineage.fasta(target) {
                    let mut reader = needletail::parse_fastx_reader(std::io::Cursor::new(fasta))?;
                    while let Some(record) = reader.next() {
                        index_bases(&mut dna, &record?.seq(), bit);
                    }
                }
            }
        }
        dna.retain(|_, mask| mask.count_ones() == 1);
        let verifier = if long_reads { Some(LineageVerifier::new(profiles)?) } else { None };
        Ok(Self {
            library_sha256: library.sha256, scanners, labels, dna, verifier, short_reads: !long_reads,
            min_motif_orf: if hifi { HIFI_MIN_MOTIF_ORF } else { 0 },
            evidence: Default::default(),
        })
    }

    pub(crate) fn observe(&mut self, batch: &[&[u8]]) {
        let calls: Vec<_> = batch.par_iter().filter_map(|&seq| self.read_vote(seq).map(|vote| (seq, vote))).collect();
        let mut broad = [const { None }; LINEAGES];
        for (seq, (index, dna, motif_loci, protein, families)) in calls {
            let score = &mut self.evidence[index];
            score.reads += 1;
            score.dna_reads += usize::from(dna);
            score.dna_marker_reads += usize::from(dna && motif_loci > 0);
            score.motif_reads += usize::from(motif_loci > 0);
            score.multi_motif_reads += usize::from(motif_loci > 1);
            score.multi_family_reads += usize::from(families.len() > 1);
            score.protein_reads += usize::from(protein);
            score.verified_multi_motif_reads += usize::from(protein && motif_loci > 1);
            if self.verifier.is_some() && dna && motif_loci >= BROAD_SINGLE_READ_VERIFIED
                && families.len() >= BROAD_SINGLE_READ_FAMILIES && broad[index].is_none()
            {
                broad[index] = Some((seq, families.clone()));
            }
            for family in families {
                *score.families.entry(family).or_default() += 1;
            }
        }
        let Some(verifier) = self.verifier.as_ref() else { return };
        for (index, candidate) in broad.into_iter().enumerate() {
            let score = &mut self.evidence[index];
            if score.dna_marker_reads > 2 || score.multi_family_reads > 2 || score.verified_broad_dna_reads > 0 {
                continue;
            }
            if let Some((seq, motifs)) = candidate {
                let verified = verifier.verify(seq);
                if winner(verified.each_ref().map(BTreeSet::len), BROAD_SINGLE_READ_VERIFIED) == Some(index)
                    && verified[index].intersection(&motifs).count() >= BROAD_SINGLE_READ_VERIFIED
                {
                    score.verified_broad_dna_reads = 1;
                }
            }
        }
    }

    fn read_vote(&self, seq: &[u8]) -> Option<(usize, bool, usize, bool, BTreeSet<String>)> {
        let mut counts = [0_usize; LINEAGES];
        let mut chain = [0_usize; LINEAGES];
        let mut next = [0_usize; LINEAGES];
        for (start, word) in CanonicalKmers::new(seq, K).filter(|&(_, word)| keep_word(word)) {
            let Some(&mask) = self.dna.get(&word) else { continue };
            let i = mask.trailing_zeros() as usize;
            if start >= next[i] {
                if start > next[i] + 180 { chain[i] = 0; }
                chain[i] += 1;
                counts[i] = counts[i].max(chain[i]);
                next[i] = start + K;
            }
        }
        let dna = winner(counts, 3);
        let mut motifs: [BTreeSet<String>; LINEAGES] = Default::default();
        let mut intervals: [Vec<[usize; 2]>; LINEAGES] = Default::default();
        for (scanner, suffixes) in &self.scanners {
            let hit_set = scanner.detect_indexed(seq, suffixes, self.min_motif_orf);
            if hit_set.truncated {
                return None;
            }
            for hit in hit_set.hits.into_iter().filter(|h| h.confidence >= 80) {
                let (index, family) = &self.labels[&hit.representative];
                motifs[*index].insert(family.clone());
                intervals[*index].push(hit.read_interval);
            }
        }
        let loci = intervals.each_mut().map(|intervals| count_loci(intervals));
        let mut protein_vote = false;
        let index = if let Some(index) = dna {
            index
        } else if let Some(verifier) = self.verifier.as_ref().filter(|_| seq.len() >= 600) {
            if !loci.iter().any(|&n| n > 1) && !motifs.iter().any(|families| families.len() > 1) {
                return None;
            }
            let mut verified = verifier.verify(seq);
            let index = winner(verified.each_ref().map(BTreeSet::len), 1)?;
            motifs[index] = std::mem::take(&mut verified[index]);
            protein_vote = true;
            index
        } else {
            winner(motifs.each_ref().map(BTreeSet::len), 1)?
        };
        Some((index, dna.is_some(), loci[index], protein_vote, std::mem::take(&mut motifs[index])))
    }

    pub(crate) fn ranking(&self) -> Vec<Score> {
        let mut ranked: Vec<_> = Lineage::ALL.into_iter().zip(&self.evidence).map(|(lineage, e)| {
            let marker_families = e.families.len();
            let repeated_families = e.families.values().filter(|&&n| n >= 2).count();
            // A pile of reads from one exact DNA match can come from prey, host,
            // a symbiont or a nuclear copy. Cap its influence without marker support.
            let dna_only = (e.dna_reads - e.dna_marker_reads).min(8);
            let score = if self.short_reads {
                4 * repeated_families + 2 * marker_families + e.motif_reads.min(2 * marker_families)
                    + 2 * e.dna_marker_reads.min(12) + dna_only
            } else {
                8 * e.dna_marker_reads + dna_only + 4 * e.protein_reads
                    + e.motif_reads + e.multi_motif_reads + 2 * e.multi_family_reads
            };
            Score {
                lineage: lineage.name(), reads: e.reads, score, dna_reads: e.dna_reads,
                dna_marker_reads: e.dna_marker_reads, motif_reads: e.motif_reads,
                multi_motif_reads: e.multi_motif_reads, multi_family_reads: e.multi_family_reads,
                protein_reads: e.protein_reads, verified_multi_motif_reads: e.verified_multi_motif_reads,
                verified_broad_dna_reads: e.verified_broad_dna_reads,
                marker_families, repeated_families,
            }
        }).collect();
        ranked.sort_by_key(|s| (std::cmp::Reverse(s.score), s.lineage));
        ranked
    }

    pub(crate) fn select(&self, early: bool) -> Option<Lineage> {
        let ranked = self.ranking();
        let best = &ranked[0];
        let next = &ranked[1];
        let supported = if self.short_reads {
            // A 150 bp read rarely spans several genes. Require repeated marker
            // families across different reads and score breadth as well as read count.
            let families = if early { 8 } else { 5 };
            let broad_margin = !early && best.multi_motif_reads >= 3
                && ranked[1..].iter().all(|s| {
                    3 * best.repeated_families >= 4 * s.repeated_families
                        && 2 * best.motif_reads >= 3 * s.motif_reads
                        && best.multi_motif_reads > s.multi_motif_reads
                });
            (best.score * 2 >= 3 * next.score || broad_margin)
                && ((best.repeated_families >= families && best.motif_reads >= 2 * families)
                    || (best.dna_marker_reads >= 2 * families && best.marker_families >= 3))
        } else {
            // A shallow library may contain a single long read with many
            // independent organelle markers. Allow it only at the end of
            // probing, after independent DNA and protein verification and
            // with no competing lineage marker evidence.
            let sparse_broad = !early && best.verified_broad_dna_reads > 0
                && best.score >= 4 * next.score
                && ranked[1..].iter().all(|r| r.motif_reads == 0);
            let corroborated = (best.marker_families >= 2
                && (best.dna_marker_reads >= 3 || best.protein_reads >= 4))
                || (best.marker_families >= 4 && best.multi_family_reads >= 2)
                || best.verified_multi_motif_reads >= 10;
            let strong_prefix = !early || best.dna_marker_reads >= 10 || best.protein_reads >= 16
                || (best.verified_multi_motif_reads >= 10 && best.score >= 4 * next.score);
            sparse_broad || (best.score >= 2 * next.score && corroborated && strong_prefix)
        };
        supported.then(|| Lineage::from_name(best.lineage)).flatten()
    }
}

fn count_loci(intervals: &mut [[usize; 2]]) -> usize {
    // Several motif representations or genetic codes can cover one locus.
    intervals.sort_unstable_by_key(|&[start, end]| (end, start));
    let mut previous_end = 0;
    let mut distinct = 0;
    for &[start, end] in intervals.iter() {
        if start >= previous_end {
            distinct += 1;
            previous_end = end;
        }
    }
    distinct
}

fn keep_word(word: u64) -> bool {
    // Coordinate-independent thinning keeps the same word in seeds and reads.
    (word ^ (word >> 13) ^ (word >> 27)) & 7 == 0
}

fn index_bases(index: &mut FxHashMap<u64, u8>, sequence: &[u8], lineage: u8) {
    for (_, word) in CanonicalKmers::new(sequence, K).filter(|&(_, word)| keep_word(word)) {
        if crate::protein_seed::non_low_complexity_21mer(word) {
            *index.entry(word).or_default() |= lineage;
        }
    }
}

fn winner(counts: [usize; LINEAGES], minimum: usize) -> Option<usize> {
    let (index, value) = counts.into_iter().enumerate().max_by_key(|&(_, n)| n)?;
    (value >= minimum && counts.into_iter().enumerate().all(|(i, n)| index == i || value > n))
        .then_some(index)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn isolated_conserved_motifs_do_not_outvote_corroborated_dna() {
        let mut probe = Probe {
            library_sha256: String::new(), scanners: Vec::new(), labels: FxHashMap::default(),
            dna: FxHashMap::default(), min_motif_orf: 0, short_reads: false, verifier: None, evidence: Default::default(),
        };
        let animal = Lineage::ALL.iter().position(|x| *x == Lineage::Metazoa).unwrap();
        let algae = Lineage::ALL.iter().position(|x| *x == Lineage::Rhodophyta).unwrap();
        probe.evidence[algae].reads = 38;
        probe.evidence[algae].motif_reads = 38;
        probe.evidence[algae].families.extend([("cox1".into(), 19), ("nad4".into(), 19)]);
        assert_eq!(probe.select(false), None);
        probe.evidence[animal].reads = 20;
        probe.evidence[animal].dna_reads = 20;
        assert_eq!(probe.select(false), None);
        probe.evidence[animal].dna_marker_reads = 10;
        probe.evidence[animal].families.extend([("cox1".into(), 5), ("nad4".into(), 5)]);
        assert_eq!(probe.select(false), Some(Lineage::Metazoa));
        probe.evidence[algae].dna_reads = 8;
        probe.evidence[algae].dna_marker_reads = 8;
        assert_eq!(probe.select(false), None);
    }

    #[test]
    fn a_single_family_requires_repeated_motif_and_protein_agreement() {
        let mut probe = Probe {
            library_sha256: String::new(), scanners: Vec::new(), labels: FxHashMap::default(),
            dna: FxHashMap::default(), min_motif_orf: 0, short_reads: false, verifier: None, evidence: Default::default(),
        };
        let animal = Lineage::ALL.iter().position(|x| *x == Lineage::Metazoa).unwrap();
        let evidence = &mut probe.evidence[animal];
        evidence.reads = 20;
        evidence.multi_motif_reads = 10;
        evidence.protein_reads = 10;
        evidence.families.insert("cox1".into(), 10);
        assert_eq!(probe.select(false), None);
        probe.evidence[animal].verified_multi_motif_reads = 10;
        assert_eq!(probe.select(false), Some(Lineage::Metazoa));
        assert_eq!(probe.select(true), Some(Lineage::Metazoa));
        let algae = Lineage::ALL.iter().position(|x| *x == Lineage::Rhodophyta).unwrap();
        probe.evidence[algae].dna_reads = 2;
        probe.evidence[algae].dna_marker_reads = 2;
        assert_eq!(probe.select(true), None);
    }

    #[test]
    fn a_broad_verified_dna_read_requires_a_finished_uncontested_probe() {
        let mut probe = Probe {
            library_sha256: String::new(), scanners: Vec::new(), labels: FxHashMap::default(),
            dna: FxHashMap::default(), min_motif_orf: 0, short_reads: false, verifier: None, evidence: Default::default(),
        };
        let fish = Lineage::ALL.iter().position(|x| *x == Lineage::Metazoa).unwrap();
        let plant = Lineage::ALL.iter().position(|x| *x == Lineage::Landplants).unwrap();
        probe.evidence[fish].reads = 1;
        probe.evidence[fish].dna_reads = 1;
        probe.evidence[fish].dna_marker_reads = 1;
        probe.evidence[fish].motif_reads = 1;
        probe.evidence[fish].multi_motif_reads = 1;
        probe.evidence[fish].multi_family_reads = 1;
        assert_eq!(probe.select(false), None);
        probe.evidence[fish].verified_broad_dna_reads = 1;
        assert_eq!(probe.select(true), None);
        assert_eq!(probe.select(false), Some(Lineage::Metazoa));
        probe.evidence[plant].motif_reads = 1;
        assert_eq!(probe.select(false), None);
    }

    #[test]
    fn short_reads_can_resolve_a_close_score_with_concordant_marker_breadth() {
        let mut probe = Probe {
            library_sha256: String::new(), scanners: Vec::new(), labels: FxHashMap::default(),
            dna: FxHashMap::default(), min_motif_orf: 0, short_reads: true, verifier: None,
            evidence: Default::default(),
        };
        let index = |lineage| Lineage::ALL.iter().position(|&x| x == lineage).unwrap();
        let brown = index(Lineage::Stramenopiles);
        let red = index(Lineage::Rhodophyta);
        probe.evidence[brown].families.extend((0..32).map(|i| (format!("g{i}"), if i < 30 { 3 } else { 1 })));
        probe.evidence[red].families.extend((0..25).map(|i| (format!("g{i}"), if i < 22 { 3 } else { 1 })));
        probe.evidence[brown].motif_reads = 310;
        probe.evidence[red].motif_reads = 180;
        probe.evidence[brown].multi_motif_reads = 5;
        assert_eq!(probe.select(true), None);
        assert_eq!(probe.select(false), Some(Lineage::Stramenopiles));
        probe.evidence[brown].motif_reads = 240;
        assert_eq!(probe.select(false), None);
    }
}
