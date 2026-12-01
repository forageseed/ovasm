//! Recover a mitochondrial motif pair when a codon's single-base indel
//! interrupts an otherwise supported anchor.

use std::cmp::Reverse;

use anyhow::{ensure, Result};

use crate::evidence::revcomp;
use crate::panel::residue_code;

use super::{
    reduce, reduced_key, Anchor, Anchors, Budget, ClrIndelEvidence, Evidence, Orientation,
    PreparedPair, Scanner, BLOSUM62, MAX_KEY_POSTINGS, MIN_MOTIF_WIDTH, REDUCED, STOP,
};

const MIN_FRAGMENT: usize = 3;
const MAX_FRAGMENT: usize = 4;
const EDIT_PENALTY: i32 = 6;

#[derive(Clone, Copy)]
struct Fragment {
    pair: usize,
    side: usize,
    edit_site: usize,
    offset: usize,
    fixed: u16,
}

pub(super) struct Index {
    fragments: [Box<[Vec<Fragment>]>; 2],
    repairs: CodonRepairs,
}

impl Index {
    pub(super) fn new(code: [u8; 64], pairs: &[PreparedPair]) -> Result<Self> {
        let mut fragments = [vec![Vec::new(); 1 << 12], vec![Vec::new(); 1 << 16]];
        for (id, pair) in pairs.iter().enumerate() {
            if pair.marker.target != "mitochondrion" {
                continue;
            }
            for (side, window) in pair.windows.iter().enumerate() {
                let fixed = pair.fixed(side).iter().fold(0u16, |mask, &site| mask | (1 << site));
                // Require translated support on both sides of the changed codon.
                for edit_site in 1..window.len() - 1 {
                    let after = window.len() - edit_site - 1;
                    let width = edit_site.max(after).min(MAX_FRAGMENT);
                    let offset = if edit_site >= after { edit_site - width } else { edit_site + 1 };
                    let word = reduced_key(&window[offset..offset + width]) as usize;
                    fragments[width - MIN_FRAGMENT][word].push(Fragment { pair: id, side, edit_site, offset, fixed });
                }
            }
        }
        let mut n = 0;
        for table in &mut fragments {
            for bucket in table {
                if bucket.len() > MAX_KEY_POSTINGS {
                    *bucket = Vec::new();
                }
                n += bucket.len();
            }
        }
        ensure!(n > 0, "CLR indel rescue needs informative mitochondrial motif fragments");
        Ok(Self { fragments: fragments.map(Vec::into_boxed_slice), repairs: CodonRepairs::new(code) })
    }

    pub(super) fn rescue(&self, scanner: &Scanner, read: &[u8], anchors: [Anchors; 2]) -> Evidence {
        let mut stats = ClrIndelEvidence::default();
        let mut budget = Budget::default();
        let mut hits = Vec::new();
        if read.len() >= 6 * MIN_MOTIF_WIDTH - 2 {
            for (direction, mut found) in anchors.into_iter().enumerate() {
                let orientation = Orientation { reverse: direction == 1, read_len: read.len() };
                let reversed;
                let oriented = if orientation.reverse {
                    reversed = revcomp(read);
                    &reversed[..]
                } else {
                    read
                };
                found.retain(|&id, _| scanner.pairs[id].marker.target == "mitochondrion");
                if self.collect(scanner, oriented, &mut found, &mut budget, &mut stats).is_none()
                    || scanner.pair_anchors(&mut found, orientation, true, &mut budget, &mut hits).is_none()
                {
                    stats.saturated = true;
                    break;
                }
            }
        }
        stats.fragment_postings = budget.postings;
        stats.pair_checks = budget.pairs;
        let mut evidence = if stats.saturated { Evidence::default() } else { reduce(hits) };
        if evidence.truncated {
            stats.saturated = true;
            evidence = Evidence::default();
        }
        evidence.clr_indel = Some(stats);
        evidence
    }

    fn collect(
        &self,
        scanner: &Scanner,
        oriented: &[u8],
        found: &mut Anchors,
        budget: &mut Budget,
        stats: &mut ClrIndelEvidence,
    ) -> Option<()> {
        let mut residues = vec![STOP; oriented.len()];
        for phase in 0..3 {
            for (i, aa) in scanner.codons.frame(oriented, phase, false).enumerate() {
                residues[phase + 3 * i] = aa;
            }
        }
        for phase in 0..3 {
            let mut word = 0u16;
            let mut run = 0;
            for position in (phase..residues.len()).step_by(3) {
                let aa = residues[position];
                if aa == STOP {
                    word = 0;
                    run = 0;
                    continue;
                }
                run += 1;
                word = (word << 4) | u16::from(REDUCED[aa as usize]);
                if run < MIN_FRAGMENT {
                    continue;
                }
                let probes = [(MIN_FRAGMENT, word & 0x0fff), (MAX_FRAGMENT, word)];
                for (width, key) in probes.into_iter().filter(|(width, _)| *width <= run) {
                    let postings = &self.fragments[width - MIN_FRAGMENT][key as usize];
                    if postings.is_empty() {
                        continue;
                    }
                    budget.postings(postings.len())?;
                    let fragment_start = position - 3 * (width - 1);
                    for &fragment in postings {
                        let expected = &scanner.pairs[fragment.pair].windows[fragment.side];
                        for consumed in [2, 4] {
                            let delta = consumed as i8 - 3;
                            let shift = if fragment.offset > fragment.edit_site { isize::from(delta) } else { 0 };
                            let offset = (3 * fragment.offset).saturating_add_signed(shift);
                            let Some(start) = fragment_start.checked_sub(offset) else { continue };
                            let expected_span = (3 * expected.len()).saturating_add_signed(isize::from(delta));
                            if start + expected_span > oriented.len() {
                                continue;
                            }
                            stats.checked_anchors += 1;
                            if let Some(score) = self.score(oriented, &residues, expected, fragment, start, consumed) {
                                found.entry(fragment.pair).or_default()[fragment.side].push(Anchor {
                                    query: start, width: expected.len(), score, indel_bases: delta,
                                });
                            }
                        }
                    }
                }
            }
        }
        for sides in found.values_mut() {
            for anchors in sides {
                // Different homopolymer repairs can explain the same anchor interval.
                anchors.sort_unstable_by_key(|a| (a.query, a.end(), Reverse(a.score)));
                anchors.dedup_by_key(|a| (a.query, a.end()));
                stats.repaired_anchors += anchors.iter().filter(|a| a.indel_bases != 0).count();
            }
        }
        Some(())
    }

    fn score(
        &self,
        read: &[u8],
        residues: &[u8],
        expected: &[u8],
        fragment: Fragment,
        start: usize,
        consumed: usize,
    ) -> Option<i32> {
        let edit = fragment.edit_site;
        let prefix = 0..edit;
        let suffix = edit + 1..expected.len();
        // Check the flank that was not used as the index key first.
        let (first, second) = if fragment.offset > edit { (prefix, suffix) } else { (suffix, prefix) };
        let mut score = 0;
        for site in first.chain(second) {
            let position = if site < edit { start + 3 * site } else { start + 3 * site + consumed - 3 };
            let observed = residues[position];
            let donor = expected[site];
            if observed == STOP || !fits(observed, donor, fragment.fixed & (1 << site) != 0) {
                return None;
            }
            score += i32::from(BLOSUM62[observed as usize][donor as usize]);
        }
        let edit_start = start + 3 * edit;
        let donor = expected[edit];
        let fixed = fragment.fixed & (1 << edit) != 0;
        let mut possible = self.repairs.mask(&read[edit_start..edit_start + consumed])?;
        let mut best = None;
        while possible != 0 {
            let observed = possible.trailing_zeros() as u8;
            possible &= possible - 1;
            if fits(observed, donor, fixed) {
                best = best.max(Some(i32::from(BLOSUM62[observed as usize][donor as usize])));
            }
        }
        best.map(|edit_score| score + edit_score - EDIT_PENALTY)
    }
}

fn fits(observed: u8, donor: u8, fixed: bool) -> bool {
    if fixed {
        observed == donor
    } else {
        REDUCED[observed as usize] == REDUCED[donor as usize]
    }
}

/// Each entry is the set of residues that a 2- or 4-base read fragment
/// could represent after exactly one base insertion or deletion.
struct CodonRepairs {
    missing: [u32; 16],
    extra: [u32; 256],
}

impl CodonRepairs {
    fn new(code: [u8; 64]) -> Self {
        let mut table = Self { missing: [0; 16], extra: [0; 256] };
        for (index, aa) in code.into_iter().enumerate() {
            let Some(residue) = residue_code(aa) else { continue };
            let mask = 1 << residue;
            let codon = [index / 16, index / 4 % 4, index % 4];
            for skip in 0..3 {
                let reduced = codon.iter().enumerate()
                    .filter(|(i, _)| *i != skip)
                    .fold(0, |word, (_, &base)| (word << 2) | base);
                table.missing[reduced] |= mask;
            }
            for position in 0..=3 {
                let mut inserted = [0; 4];
                inserted[..position].copy_from_slice(&codon[..position]);
                inserted[position + 1..].copy_from_slice(&codon[position..]);
                for base in 0..4 {
                    inserted[position] = base;
                    let key = inserted.into_iter().fold(0, |word, base| (word << 2) | base);
                    table.extra[key] |= mask;
                }
            }
        }
        table
    }

    fn mask(&self, raw: &[u8]) -> Option<u32> {
        let key = raw.iter().try_fold(0, |word, base| {
            let base = match base {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => return None,
            };
            Some((word << 2) | base)
        })?;
        match raw.len() {
            2 => Some(self.missing[key]),
            4 => Some(self.extra[key]),
            _ => None,
        }
    }
}
