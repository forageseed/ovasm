//! Decide whether independently verified loci support a whole original read.

use std::collections::BTreeSet;

use serde::Serialize;

use super::super::super::Record;
use super::super::{cross_frame, staged, Detection, Detector, Hit, MIN_ORF};

pub(super) struct Scanner {
    full: Option<Detector>,
    motifs: Option<cross_frame::Scanner>,
    staged: Option<staged::Index>,
}

impl Scanner {
    pub(super) fn new(
        full: Option<Detector>,
        motifs: Option<cross_frame::Scanner>,
        use_staged: bool,
    ) -> Self {
        let staged = full.as_ref().zip(motifs.as_ref())
            .filter(|_| use_staged)
            .map(|(full, motifs)| staged::Index::new(full, motifs));
        Self { full, motifs, staged }
    }

    pub(super) fn staged(&self) -> bool {
        self.staged.is_some()
    }

    pub(super) fn with_targets(mut self, allowed: &[&str]) -> Self {
        if let Some((staged, full)) = self.staged.as_mut().zip(self.full.as_ref()) {
            staged.set_targets(full, allowed);
        }
        self
    }

    pub(super) fn algorithm(&self) -> &'static str {
        match &self.staged {
            Some(index) if index.has_family_refinement() => "sparse_family_calibration",
            Some(_) => "shared_six_frame_two_stage",
            None => "independent_detectors",
        }
    }

    pub(super) fn detect(&self, bases: &[u8]) -> Evidence {
        if let (Some(staged), Some(full), Some(motifs)) = (&self.staged, &self.full, &self.motifs) {
            let (full, motifs, work) = staged.scan(bases, full, motifs);
            return Evidence { full, motifs: Some(motifs), staged_work: Some(work) };
        }
        Evidence {
            full: self.full.as_ref()
                .filter(|_| bases.len() >= 3 * MIN_ORF)
                .map(|detector| detector.detect(bases, MIN_ORF)),
            motifs: self.motifs.as_ref().map(|scanner| scanner.detect(bases)),
            staged_work: None,
        }
    }
}

pub(super) struct Evidence {
    full: Option<Detection>,
    motifs: Option<cross_frame::Evidence>,
    pub(super) staged_work: Option<staged::Work>,
}

impl Evidence {
    pub(super) fn has_full_candidates(&self) -> bool {
        self.full.as_ref().is_some_and(|scan| scan.truncated || !scan.hits.is_empty())
    }

    pub(super) fn has_motif_candidates(&self) -> bool {
        self.motifs.as_ref().is_some_and(|scan| scan.truncated || !scan.hits.is_empty())
    }

    pub(super) fn truncated(&self) -> bool {
        self.full.as_ref().is_some_and(|scan| scan.truncated)
            || self.motifs.as_ref().is_some_and(|scan| scan.truncated)
    }

    pub(super) fn composition_rejected(&self) -> bool {
        self.full.as_ref().is_some_and(|scan| scan.hits.iter().any(Hit::rejected_by_composition))
    }

    pub(super) fn into_call(self, source: Record, require_corroboration: bool) -> Call {
        let full = self.full.map_or_else(Vec::new, |scan| scan.hits);
        let motifs = self.motifs.map_or_else(Vec::new, |scan| scan.hits);
        let full_winners: Vec<_> = full.iter().map(|hit| hit.wins_locally(&full)).collect();
        let mut conflicts = false;
        let motif_winners: Vec<_> = motifs.iter().map(|hit| {
            let local_full = full.iter().zip(&full_winners)
                .filter(|(other, _)| same_locus(hit.read_interval, other.read_interval));
            for (other, winner) in local_full {
                if hit.target == other.target
                    && ((hit.family == other.family && other.rejected_by_composition())
                        || (hit.family != other.family && *winner))
                {
                    return false;
                }
            }
            let overlaps_rival = motifs.iter().any(|other| {
                (hit.target != other.target || hit.family != other.family)
                    && same_locus(hit.read_interval, other.read_interval)
            });
            conflicts |= motifs.iter().any(|other| {
                hit.target != other.target && same_locus(hit.read_interval, other.read_interval)
            });
            !overlaps_rival
        }).collect();
        let anchors: Vec<_> = full.into_iter().zip(full_winners)
            .filter_map(|(hit, winner)| winner.then_some(Anchor::Full(hit)))
            .chain(motifs.into_iter().zip(motif_winners).filter_map(|(hit, winner)| {
                winner.then_some(Anchor::Motif { hit, method: "cross_frame", qualifies: true })
            }))
            .collect();
        let Some(first) = anchors.first() else {
            return if conflicts { Call::Ambiguous } else { Call::NoSupport };
        };
        if anchors.iter().any(|anchor| anchor.target() != first.target()) {
            return Call::Ambiguous;
        }

        let mut reliable_families = BTreeSet::new();
        let mut distributed_support = false;
        for hit in &anchors {
            let distributed = anchors.iter().any(|other| {
                hit.family() != other.family() && disjoint(hit.interval(), other.interval())
            });
            let corroborated = anchors.iter().any(|other| {
                hit.is_motif() != other.is_motif() && hit.family() == other.family()
                    && same_locus(hit.interval(), other.interval())
            });
            distributed_support |= distributed;
            if !require_corroboration || distributed || corroborated {
                reliable_families.insert(hit.family().to_owned());
            }
        }
        Call::Support(SupportedRead { source, anchors, reliable_families, distributed_support })
    }
}

#[derive(Serialize)]
#[serde(untagged)]
pub(super) enum Anchor {
    Full(Hit),
    Motif {
        #[serde(flatten)]
        hit: cross_frame::Hit,
        method: &'static str,
        qualifies: bool,
    },
}

impl Anchor {
    pub(super) fn family(&self) -> &str {
        match self {
            Self::Full(hit) => &hit.family,
            Self::Motif { hit, .. } => &hit.family,
        }
    }

    pub(super) fn target(&self) -> &str {
        match self {
            Self::Full(hit) => &hit.target,
            Self::Motif { hit, .. } => &hit.target,
        }
    }

    fn interval(&self) -> [usize; 2] {
        match self {
            Self::Full(hit) => hit.read_interval,
            Self::Motif { hit, .. } => hit.read_interval,
        }
    }

    pub(super) fn is_motif(&self) -> bool {
        matches!(self, Self::Motif { .. })
    }
}

pub(super) enum Call {
    Support(SupportedRead),
    Ambiguous,
    NoSupport,
}

pub(super) struct SupportedRead {
    pub(super) source: Record,
    pub(super) anchors: Vec<Anchor>,
    pub(super) reliable_families: BTreeSet<String>,
    pub(super) distributed_support: bool,
}

fn same_locus([left, right]: [usize; 2], [other_left, other_right]: [usize; 2]) -> bool {
    let overlap = right.min(other_right).saturating_sub(left.max(other_left));
    overlap > 0 && overlap >= (right - left).min(other_right - other_left).div_ceil(2)
}

fn disjoint([left, right]: [usize; 2], [other_left, other_right]: [usize; 2]) -> bool {
    right <= other_left || other_right <= left
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::revcomp;
    use crate::panel::genetic_code;
    use crate::seed_detect_cli::protein::{motifs, Family, Pack, Representative, MAX_READ_POSTINGS};

    const DONOR: &str = concat!(
        "MIKWFQTPGADNVHSLERYCWQFLPGDRSNHYVATIEKMCHVQREQPKALD",
        "TNFGLMQVCAKEIRPLYNWDSHTVGRFQMGSKIAYRECHTDVNPASLMKQ",
    );
    const LEFT: usize = 1;
    const RIGHT: usize = 38;

    fn dna(protein: &[u8]) -> Vec<u8> {
        let code = genetic_code(1).unwrap();
        let bases = b"ACGT";
        protein.iter().flat_map(|&aa| {
            let codon = code.iter().position(|&residue| residue == aa).unwrap();
            [bases[codon / 16], bases[codon / 4 % 4], bases[codon % 4]]
        }).collect()
    }

    fn detectors(weak_sources: bool) -> (Detector, cross_frame::Scanner) {
        let family = |id: &str, target: &str, sequence: String| Family {
            id: id.to_owned(), target: target.to_owned(),
            representatives: vec![Representative { id: "donor".to_owned(), sequence, _role: Default::default() }],
            _role: Default::default(),
        };
        let mut families = vec![family("test", "mitochondrion", DONOR.to_owned())];
        if weak_sources {
            let longer = format!("{DONOR}{}", "C".repeat(3 * DONOR.len()));
            families.push(family("weak_pt", "plastid", longer.clone()));
            families.push(family("weak_nuclear", "nucleus", longer));
        }
        let full = Detector::new(Pack { genetic_code: 1, families }).unwrap();
        let short = cross_frame::Scanner::from_pairs(1, vec![cross_frame::MotifPair {
            target: "mitochondrion".into(), family: "test".into(), id: "pair".into(),
            left: DONOR[LEFT..LEFT + 6].into(), right: DONOR[RIGHT..RIGHT + 8].into(),
            left_fixed: vec![0], right_fixed: vec![1],
            left_allowed: None, right_allowed: None,
            gap_min_aa: RIGHT - LEFT, gap_max_aa: RIGHT - LEFT, layer: "lineage_core".into(),
        }]).unwrap();
        (full, short)
    }

    fn assert_same_evidence(independent: &Evidence, shared: &Evidence) {
        assert_eq!(serde_json::to_value(&independent.full).unwrap(), serde_json::to_value(&shared.full).unwrap());
        let independent = independent.motifs.as_ref().unwrap();
        let shared = shared.motifs.as_ref().unwrap();
        assert_eq!(serde_json::to_value(independent).unwrap(), serde_json::to_value(shared).unwrap());
        for (left, right) in independent.hits.iter().zip(&shared.hits) {
            assert_eq!(left.confidence, right.confidence);
        }
    }

    #[test]
    fn two_stage_prescan_matches_both_independent_routes_and_keeps_weak_rivals() {
        let mut variant = DONOR.as_bytes().to_vec();
        // Keep the reduced spaced words but violate a fixed motif position.
        variant[LEFT] = b'L';
        let mut motif_only = dna(DONOR[LEFT..LEFT + 6].as_bytes());
        motif_only.resize(3 * (RIGHT - LEFT) + 1, b'N');
        motif_only.extend(dna(DONOR[RIGHT..RIGHT + 8].as_bytes()));
        motif_only.resize(3 * MIN_ORF + 1, b'N');
        let reads = [
            (dna(DONOR.as_bytes()), (true, true)),
            (dna(&variant), (true, false)),
            (motif_only, (false, true)),
            (vec![b'N'; 3 * MIN_ORF], (false, false)),
        ];

        let (full, motifs) = detectors(true);
        let old = Scanner::new(Some(full), Some(motifs), false);
        let (full, motifs) = detectors(true);
        let new = Scanner::new(Some(full), Some(motifs), true);
        for (bases, candidates) in &reads {
            for bases in [bases.clone(), revcomp(bases)] {
                let independent = old.detect(&bases);
                let shared = new.detect(&bases);
                assert_same_evidence(&independent, &shared);
                assert_eq!((shared.has_full_candidates(), shared.has_motif_candidates()), *candidates);
            }
        }
        let result = new.detect(&reads[0].0).full.unwrap();
        let mt = result.hits.iter().find(|hit| hit.target == "mitochondrion" && hit.qualifies).unwrap();
        for target in ["nucleus", "plastid"] {
            assert!(result.hits.iter().any(|hit| hit.target == target && !hit.qualifies && mt.at_same_locus(hit)));
        }
        assert!(!mt.wins_locally(&result.hits));
    }

    #[test]
    fn two_stage_prescan_preserves_budget_truncation() {
        let scan = |staged| {
            let (mut full, short) = detectors(false);
            let key = motifs(&full.donors[0].sequence).next().unwrap().1;
            full.index.insert(key, vec![(0, 0); MAX_READ_POSTINGS + 1]);
            Scanner::new(Some(full), Some(short), staged).detect(&dna(DONOR.as_bytes()))
        };
        let independent = scan(false);
        let shared = scan(true);
        assert!(shared.full.as_ref().unwrap().truncated);
        assert_same_evidence(&independent, &shared);
    }

    #[test]
    fn sparse_family_calibration_skips_reads_without_a_reachable_target() {
        let (full, motifs) = detectors(false);
        let scanner = Scanner::new(Some(full), Some(motifs), true).with_targets(&["plastid"]);
        let hit = scanner.detect(&dna(DONOR.as_bytes()));
        assert!(!hit.has_full_candidates());
        assert!(hit.has_motif_candidates());
        assert!(hit.motifs.unwrap().hits.iter().all(|h| h.target == "mitochondrion"));
    }

    #[test]
    fn sparse_family_calibration_keeps_motifless_hits_and_weak_local_competitors() {
        let mut variant = DONOR.as_bytes().to_vec();
        variant[LEFT] = b'L';
        let read = dna(&variant);
        let (full, motifs) = detectors(true);
        let baseline = Scanner::new(Some(full), Some(motifs), true).detect(&read);
        let (full, motifs) = detectors(true);
        let scanner = Scanner::new(Some(full), Some(motifs), true).with_targets(&["mitochondrion"]);
        let refined = scanner.detect(&read);
        assert!(refined.has_full_candidates());
        assert!(!refined.has_motif_candidates());
        assert_same_evidence(&baseline, &refined);
        let hits = &refined.full.as_ref().unwrap().hits;
        let mt = hits.iter().find(|hit| hit.target == "mitochondrion" && hit.qualifies).unwrap();
        assert!(!mt.wins_locally(hits));
    }
}
