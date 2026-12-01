//! Candidate nomination and verification for the v4 plant long-read prescan.

use std::time::Instant;

use serde::Serialize;

use super::translate::Frames;
use super::{
    cross_frame, sparse, Budget, Detection, Detector, Hits, Orf, ReverseDedupWork, WindowDpWork,
    MIN_ORF, PATTERN_WIDTH, REDUCED,
};

pub(super) struct Index {
    full: FullKeyFilter,
    motifs: cross_frame::SuffixIndex,
    sparse: Option<sparse::Planner>,
}

impl Index {
    pub(super) fn new(full: &Detector, motifs: &cross_frame::Scanner) -> Self {
        let full = FullKeyFilter::new(full.index.len(), full.index.keys().copied());
        Self { full, motifs: motifs.suffix_index(), sparse: None }
    }

    pub(super) fn set_targets(&mut self, full: &Detector, targets: &[&str]) {
        self.sparse = Some(sparse::Planner::new(full, targets));
    }

    pub(super) fn has_family_refinement(&self) -> bool {
        self.sparse.is_some()
    }

    pub(super) fn scan(
        &self,
        read: &[u8],
        full: &Detector,
        motifs: &cross_frame::Scanner,
    ) -> (Option<Detection>, cross_frame::Evidence, Work) {
        let scan_started = self.sparse.is_some().then(Instant::now);
        let frames = Frames::new(&full.codons, read);
        let lookup_started = scan_started.map(|_| Instant::now());
        let motifs = motifs.detect_translated(&frames, &self.motifs);
        let mut work = Work {
            motif_candidate: !motifs.hits.is_empty(),
            incomplete: motifs.truncated,
            ..Work::default()
        };
        if let Some((start, translated)) = scan_started.zip(lookup_started) {
            work.profile = Some(Profile {
                translation_ns: translated.duration_since(start).as_nanos() as u64,
                short_word_index_ns: translated.elapsed().as_nanos() as u64,
                ..Profile::default()
            });
        }

        let full = (read.len() >= 3 * MIN_ORF).then(|| {
            let mut budget = Budget {
                rank_only_reverse: true,
                reverse_dedup: self.sparse.as_ref().map(|_| ReverseDedupWork::default()),
                ..Budget::default()
            };
            let mut nominated = Vec::new();
            let mut truncated = false;
            'strands: for reverse in [false, true] {
                for (frame, start, residues) in frames.orfs(reverse, MIN_ORF) {
                    let Some(nominations) = full.nominate(self.full.keys(residues), &mut budget) else {
                        truncated = true;
                        work.incomplete = true;
                        break 'strands;
                    };
                    if !nominations.is_empty() {
                        let orf = Orf { residues, start, frame, reverse, read_len: read.len() };
                        work.nominated_donors += nominations.values().map(Vec::len).sum::<usize>();
                        nominated.push((orf, nominations));
                    }
                }
            }
            work.nominated_orfs = nominated.len();

            if let Some((profile, started)) = work.profile.as_mut().zip(lookup_started) {
                profile.short_word_index_ns = started.elapsed().as_nanos() as u64;
                budget.alignment.enable_simd();
            }

            let mut hits = Hits::new();
            if let Some(plan) = self.sparse.as_ref().filter(|_| !work.incomplete) {
                let mut counts = sparse::Counts::default();
                if plan.calibrate(full, nominated, &motifs, &mut hits, &mut budget, &mut counts).is_none() {
                    truncated = true;
                }
                work.family_refinement = Some(counts);
            } else {
                for (orf, nominations) in nominated {
                    if full.verify_nominations(orf, nominations, &mut hits, &mut budget).is_none() {
                        truncated = true;
                        break;
                    }
                }
            }
            work.verified_donors = budget.verified_donors;
            work.forward_cells = budget.forward_computed_cells;
            work.bounded_cells_saved = budget.bounded_cells_saved;
            work.reverse_cells = budget.reversed_cells;
            if let Some(profile) = &mut work.profile {
                profile.short_word_index_ns += budget.seed_lookup_ns;
                profile.simd_backend = budget.alignment.backend_name();
                profile.simd_forward_cells = budget.alignment.simd_forward_cells;
                profile.simd_reverse_cells = budget.alignment.simd_reverse_cells;
                profile.windows = budget.window_dp;
            }
            work.reverse_dedup = budget.reverse_dedup.map(|mut dedup| {
                // Exact control output for each retained family/ORF hit costs
                // this many cells with one full call per hit and no memoization.
                dedup.retained_hit_reverse_cells = hits.values()
                    .filter(|hit| hit.composition_control.is_some())
                    .map(|hit| (hit.family_length * (hit.read_interval[1] - hit.read_interval[0]) / 3) as u64)
                    .sum();
                dedup
            });
            Detector::summarize_hits(hits, truncated)
        });

        if let Some((profile, start)) = work.profile.as_mut().zip(scan_started) {
            profile.read_scan_ns = start.elapsed().as_nanos() as u64;
        }
        (full, motifs, work)
    }
}

/// A set of occupied fingerprints. Positives still need the exact indexed key.
struct FullKeyFilter {
    words: Vec<u64>,
    shift: u32,
}

impl FullKeyFilter {
    fn new(key_count: usize, keys: impl Iterator<Item = u32>) -> Self {
        let bits = (key_count * 8).next_power_of_two().clamp(1 << 16, 1 << 21);
        let shift = u32::BITS - bits.trailing_zeros();
        let mut filter = Self { words: vec![0; bits / 64], shift };
        for key in keys {
            let bit = filter.position(key);
            filter.words[bit / 64] |= 1 << (bit % 64);
        }
        filter
    }

    fn position(&self, key: u32) -> usize {
        (key.wrapping_mul(0x9e37_79b9) >> self.shift) as usize
    }

    fn allows(&self, key: u32) -> bool {
        let bit = self.position(key);
        self.words[bit / 64] & (1 << (bit % 64)) != 0
    }

    fn keys<'a>(&'a self, residues: &'a [u8]) -> impl Iterator<Item = (usize, u32)> + 'a {
        residues.iter().scan(0u64, |word, &aa| {
            *word = (*word << 4) | u64::from(REDUCED[aa as usize]);
            Some(spaced_key(*word))
        }).enumerate().skip(PATTERN_WIDTH - 1).filter_map(|(end, key)| {
            // Low-diversity keys were already omitted when making the index.
            self.allows(key).then_some((end + 1 - PATTERN_WIDTH, key))
        })
    }
}

fn spaced_key(word: u64) -> u32 {
    // Compress the ten latest groups at offsets 0, 1, 3, 4, 6, 7, 9.
    (((word >> 12) & 0x0ff0_0000)
        | ((word >> 8) & 0x000f_f000)
        | ((word >> 4) & 0x0000_0ff0)
        | (word & 0xf)) as u32
}

/// Summed per-read time, with parallel reads overlapping in wall-clock time.
#[derive(Default, Serialize)]
struct Profile {
    read_scan_ns: u64,
    translation_ns: u64,
    short_word_index_ns: u64,
    simd_backend: &'static str,
    simd_forward_cells: u64,
    simd_reverse_cells: u64,
    windows: WindowDpWork,
}

impl Profile {
    fn add(&mut self, other: Self) {
        self.read_scan_ns += other.read_scan_ns;
        self.translation_ns += other.translation_ns;
        self.short_word_index_ns += other.short_word_index_ns;
        if !other.simd_backend.is_empty() {
            self.simd_backend = other.simd_backend;
        }
        self.simd_forward_cells += other.simd_forward_cells;
        self.simd_reverse_cells += other.simd_reverse_cells;
        self.windows.add(other.windows);
    }
}

#[derive(Default)]
pub(super) struct Work {
    motif_candidate: bool,
    incomplete: bool,
    nominated_orfs: usize,
    nominated_donors: usize,
    verified_donors: usize,
    forward_cells: usize,
    bounded_cells_saved: usize,
    reverse_cells: usize,
    reverse_dedup: Option<ReverseDedupWork>,
    family_refinement: Option<sparse::Counts>,
    profile: Option<Profile>,
}

#[derive(Default, Serialize)]
pub(super) struct Counts {
    shared_translation_reads: usize,
    no_candidates: usize,
    full_protein_only_reads: usize,
    strict_motif_only_reads: usize,
    both_methods_reads: usize,
    incomplete_nomination_reads: usize,
    full_protein_nominated_orfs: usize,
    full_protein_nominated_donors: usize,
    full_protein_donors_aligned: usize,
    forward_alignment_cells: u64,
    certified_forward_cells_avoided: u64,
    reverse_control_alignment_cells: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    reverse_dedup: Option<ReverseDedupWork>,
    #[serde(skip_serializing_if = "Option::is_none")]
    family_refinement: Option<sparse::Counts>,
    #[serde(skip_serializing_if = "Option::is_none")]
    profile: Option<Profile>,
}

impl Counts {
    pub(super) fn observe(&mut self, work: Work) {
        self.shared_translation_reads += 1;
        match (work.incomplete, work.nominated_orfs > 0, work.motif_candidate) {
            (true, _, _) => self.incomplete_nomination_reads += 1,
            (false, false, false) => self.no_candidates += 1,
            (false, true, false) => self.full_protein_only_reads += 1,
            (false, false, true) => self.strict_motif_only_reads += 1,
            (false, true, true) => self.both_methods_reads += 1,
        }
        self.full_protein_nominated_orfs += work.nominated_orfs;
        self.full_protein_nominated_donors += work.nominated_donors;
        self.full_protein_donors_aligned += work.verified_donors;
        self.forward_alignment_cells += work.forward_cells as u64;
        self.certified_forward_cells_avoided += work.bounded_cells_saved as u64;
        self.reverse_control_alignment_cells += work.reverse_cells as u64;
        if let Some(dedup) = work.reverse_dedup {
            self.reverse_dedup.get_or_insert_with(ReverseDedupWork::default).add(dedup);
        }
        if let Some(counts) = work.family_refinement {
            self.family_refinement.get_or_insert_with(sparse::Counts::default).add(counts);
        }
        if let Some(profile) = work.profile {
            self.profile.get_or_insert_with(Profile::default).add(profile);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::panel::residue_code;

    #[test]
    fn rolling_spaced_keys_never_hide_an_indexed_posting() {
        let residues = b"WYFLIACEDVGPMRKQNDHVKTASFEGSGGGGGGGGGGGGGGGGGYYYYYVDF"
            .iter().map(|&aa| residue_code(aa).unwrap()).collect::<Vec<_>>();
        let expected = super::super::motifs(&residues).collect::<Vec<_>>();
        let filter = FullKeyFilter::new(expected.len(), expected.iter().map(|&(_, key)| key));
        let exact = expected.iter().map(|&(_, key)| key).collect::<std::collections::BTreeSet<_>>();
        let got = filter.keys(&residues).filter(|&(_, key)| exact.contains(&key)).collect::<Vec<_>>();
        assert_eq!(got, expected);
    }
}
