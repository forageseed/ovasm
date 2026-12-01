//! Translate original read frames with a prepared genetic code.

use crate::panel::{residue_code, STOP};

const fn base_codes() -> [usize; 256] {
    let mut codes = [4; 256];
    codes[b'A' as usize] = 0;
    codes[b'a' as usize] = 0;
    codes[b'C' as usize] = 1;
    codes[b'c' as usize] = 1;
    codes[b'G' as usize] = 2;
    codes[b'g' as usize] = 2;
    codes[b'T' as usize] = 3;
    codes[b't' as usize] = 3;
    codes
}

const BASE_CODES: [usize; 256] = base_codes();
// Three bits per base leave room for the ambiguous-base code in each position.
const CODON_TABLE_SIZE: usize = 1 << 9;

fn codon_index(first: usize, second: usize, third: usize) -> usize {
    (first << 6) | (second << 3) | third
}

fn encoded_codon(codon: &[u8]) -> usize {
    codon_index(
        BASE_CODES[codon[0] as usize],
        BASE_CODES[codon[1] as usize],
        BASE_CODES[codon[2] as usize],
    )
}

pub(super) struct Codons {
    forward: [u8; CODON_TABLE_SIZE],
    reverse: [u8; CODON_TABLE_SIZE],
}

impl Codons {
    pub(super) fn new(code: [u8; 64]) -> Self {
        let mut forward = [STOP; CODON_TABLE_SIZE];
        let mut reverse = [STOP; CODON_TABLE_SIZE];
        for (index, residue) in code.into_iter().enumerate() {
            let first = index / 16;
            let second = index / 4 % 4;
            let third = index % 4;
            let residue = residue_code(residue).unwrap_or(STOP);
            forward[codon_index(first, second, third)] = residue;
            reverse[codon_index(3 - third, 3 - second, 3 - first)] = residue;
        }
        Self { forward, reverse }
    }

    pub(super) fn frame<'a>(
        &'a self,
        read: &'a [u8],
        frame: usize,
        reverse: bool,
    ) -> impl Iterator<Item = u8> + 'a {
        let (sequence, table) = if reverse {
            let end = read.len() - frame;
            // Drop the incomplete codon at the low end of the original read.
            (&read[end % 3..end], &self.reverse)
        } else {
            (&read[frame..], &self.forward)
        };
        let mut chunks = sequence.chunks_exact(3);
        std::iter::from_fn(move || {
            let codon = if reverse { chunks.next_back() } else { chunks.next() }?;
            Some(table[encoded_codon(codon)])
        })
    }
}

#[cfg(test)]
mod ncbi_tests {
    use super::*;
    use crate::evidence::revcomp;
    use crate::panel::{genetic_code, genetic_code_annotations, NCBI_GENETIC_CODES};

    #[test]
    fn every_ncbi_codon_matches_both_strands_and_start_stop_annotations() {
        let mut tables = Vec::new();
        for row in NCBI_GENETIC_CODES.lines().filter(|row| !row.starts_with('#')) {
            let parts: Vec<_> = row.split('\t').collect();
            let [id, aas, starts, b1, b2, b3] = parts.as_slice() else {
                panic!("invalid NCBI genetic code fixture: {row}");
            };
            let id: u8 = id.parse().unwrap();
            tables.push(id);
            let codons = Codons::new(genetic_code(id).unwrap());
            let (amino, annotations) = genetic_code_annotations(id).unwrap();
            let mut seen = std::collections::BTreeSet::new();
            let index = |base| b"ACGT".iter().position(|&b| b == base).unwrap();
            for position in 0..64 {
                let triplet = [b1.as_bytes()[position], b2.as_bytes()[position], b3.as_bytes()[position]];
                assert!(seen.insert(triplet));
                let at = 16 * index(triplet[0]) + 4 * index(triplet[1]) + index(triplet[2]);
                let aa = aas.as_bytes()[position];
                let annotation = starts.as_bytes()[position];
                let expected = residue_code(aa).unwrap_or(STOP);
                assert_eq!(amino[at], aa, "table {id}, codon {triplet:?}");
                assert_eq!(annotations[at], annotation, "table {id}, start/stop {triplet:?}");
                assert_eq!(expected == STOP, annotation == b'*');
                assert_eq!(codons.frame(&triplet, 0, false).collect::<Vec<_>>(), [expected]);
                assert_eq!(codons.frame(&revcomp(&triplet), 0, true).collect::<Vec<_>>(), [expected]);
            }
        }
        assert_eq!(tables, [1, 2, 3, 4, 5, 6, 9, 11, 13, 14, 16, 21, 22, 23, 24, 32, 33]);
    }
}

/// The same six oriented frames for both plant long-read detectors.
pub(super) struct Frames {
    residues: Vec<u8>,
    ends: [usize; 4],
    pub(super) read_len: usize,
}

impl Frames {
    pub(super) fn new(codons: &Codons, read: &[u8]) -> Self {
        let read_len = read.len();
        let mut ends = [0; 4];
        for frame in 0..3 {
            ends[frame + 1] = ends[frame] + read_len.saturating_sub(frame) / 3;
        }
        let mut residues = vec![STOP; 2 * ends[3]];
        let (forward, reverse) = residues.split_at_mut(ends[3]);
        for frame in 0..3.min(read_len) {
            // The trailing raw bases of this frame are the leading bases
            // skipped in its reverse-complement frame.
            let opposite = (read_len - frame) % 3;
            let forward = &mut forward[ends[frame]..ends[frame + 1]];
            let reverse = &mut reverse[ends[opposite]..ends[opposite + 1]];
            for ((codon, forward), reverse) in read[frame..].chunks_exact(3)
                .zip(forward)
                .zip(reverse.iter_mut().rev())
            {
                let index = encoded_codon(codon);
                *forward = codons.forward[index];
                *reverse = codons.reverse[index];
            }
        }
        Self { residues, ends, read_len }
    }

    pub(super) fn orfs(&self, reverse: bool, min_len: usize) -> impl Iterator<Item = (usize, usize, &[u8])> {
        let offset = usize::from(reverse) * self.ends[3];
        (0..3.min(self.read_len)).flat_map(move |frame| {
            let mut start = frame;
            self.residues[offset + self.ends[frame]..offset + self.ends[frame + 1]]
                .split(|&aa| aa == STOP)
                .filter_map(move |residues| {
                    let begin = start;
                    start += 3 * (residues.len() + 1);
                    (residues.len() >= min_len).then_some((frame, begin, residues))
                })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{Codons, Frames};
    use crate::evidence::revcomp;
    use crate::panel::{genetic_code, translate_with, STOP};

    #[test]
    fn cached_codons_match_panel_codes_and_reverse_frame_boundaries() {
        let dna = b"aCaGTTGANatatagAAGGtcTNCYR-UGT";
        for table in [1, 2, 3, 4, 5, 9] {
            let code = genetic_code(table).unwrap();
            let codons = Codons::new(code);
            for &first in b"ACGTacgtN" {
                for &second in b"ACGTacgtN" {
                    for &third in b"ACGTacgtN" {
                        let read = [first, second, third];
                        for reverse in [false, true] {
                            let rev = revcomp(&read);
                            let source = if reverse { rev.as_slice() } else { &read };
                            let expected = translate_with(&code, source).unwrap_or(STOP);
                            assert_eq!(codons.frame(&read, 0, reverse).next(), Some(expected));
                        }
                    }
                }
            }
            for len in 0..=dna.len() {
                let read = &dna[..len];
                let rev = revcomp(read);
                for (reverse, source) in [(false, read), (true, rev.as_slice())] {
                    for frame in 0..3.min(len) {
                        let expected: Vec<_> = source[frame..]
                            .chunks_exact(3)
                            .map(|codon| translate_with(&code, codon).unwrap_or(STOP))
                            .collect();
                        assert_eq!(codons.frame(read, frame, reverse).collect::<Vec<_>>(), expected);
                    }
                }
            }
        }
    }

    #[test]
    fn shared_translation_preserves_stop_boundaries_and_reverse_coordinates() {
        let dna = b"aCaGTTGANatatagAAGGtcTNCYR-UGTAAACTGCTGTAAAAGT";
        for table in [1, 2, 3, 4, 5, 9] {
            let codons = Codons::new(genetic_code(table).unwrap());
            for len in 0..=dna.len() {
                let read = &dna[..len];
                let frames = Frames::new(&codons, read);
                for reverse in [false, true] {
                    let mut expected = Vec::new();
                    for frame in 0..3.min(len) {
                        let raw: Vec<_> = codons.frame(read, frame, reverse).collect();
                        let mut start = frame;
                        for orf in raw.split(|&aa| aa == STOP) {
                            if !orf.is_empty() {
                                expected.push((frame, start, orf.to_vec()));
                            }
                            start += 3 * (orf.len() + 1);
                        }
                    }
                    let got: Vec<_> = frames.orfs(reverse, 1)
                        .map(|(frame, start, residues)| (frame, start, residues.to_vec()))
                        .collect();
                    assert_eq!(got, expected);
                }
            }
        }
    }
}
