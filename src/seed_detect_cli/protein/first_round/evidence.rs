//! Decide whether independently verified loci support a whole original read.

use std::collections::BTreeSet;

use serde::Serialize;

use super::super::super::Record;
use super::super::{cross_frame, Detection, Detector, Hit, MIN_ORF};

pub(super) struct Scanner {
    pub(super) full: Option<Detector>,
    pub(super) motifs: Option<cross_frame::Scanner>,
}

impl Scanner {
    pub(super) fn detect(&self, bases: &[u8]) -> Evidence {
        Evidence {
            full: self.full.as_ref()
                .filter(|_| bases.len() >= 3 * MIN_ORF)
                .map(|detector| detector.detect(bases, MIN_ORF)),
            motifs: self.motifs.as_ref().map(|scanner| scanner.detect(bases)),
        }
    }
}

pub(super) struct Evidence {
    full: Option<Detection>,
    motifs: Option<cross_frame::Evidence>,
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
