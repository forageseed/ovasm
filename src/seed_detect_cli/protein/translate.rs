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
            let index = codon_index(
                BASE_CODES[codon[0] as usize],
                BASE_CODES[codon[1] as usize],
                BASE_CODES[codon[2] as usize],
            );
            Some(table[index])
        })
    }
}

#[cfg(test)]
mod tests {
    use super::Codons;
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
}
