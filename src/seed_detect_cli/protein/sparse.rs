//! Reduce full-protein verification in the plant v4 long-read prescan.

use std::cmp::Reverse;
use std::collections::BTreeSet;
use std::time::Instant;

use rustc_hash::FxHashMap;
use serde::Serialize;

use crate::panel::BLOSUM62;

use super::{
    cross_frame, nomination_window, required_pairs, score_lead, Anchor, Budget, Detector, Hit,
    Hits, Nomination, Nominations, Orf, RankCutoff, Verification, MAX_ALIGNMENT_CELLS, MIN_SCORE, REDUCED,
};

const SHORT_WORD: usize = 4;
const LONG_WORD: usize = 5;
const DIAGONAL_SLOP: usize = 12;

fn words<const WIDTH: usize>(residues: &[u8]) -> impl Iterator<Item = (usize, u32)> + '_ {
    let mask = (1u32 << (4 * WIDTH)) - 1;
    let sample_shift = if WIDTH == SHORT_WORD { 31 } else { 30 };
    residues.iter().scan(0u32, move |key, &aa| {
        *key = ((*key << 4) | u32::from(REDUCED[aa as usize])) & mask;
        Some(*key)
    }).enumerate().skip(WIDTH - 1).filter_map(move |(end, key)| {
        // Retain half the shorter words and a quarter of the longer words.
        if key.wrapping_mul(0x9e37_79b9) >> sample_shift != 0 {
            return None;
        }
        let groups = (0..WIDTH).fold(0u16, |bits, i| bits | (1 << ((key >> (4 * i)) & 15)));
        (groups.count_ones() >= 3).then_some((end + 1 - WIDTH, key))
    })
}

#[derive(Default)]
struct Sketch {
    short: FxHashMap<u32, Vec<u16>>,
    long: FxHashMap<u32, Vec<u16>>,
    composition: [usize; 20],
}

#[derive(Clone, Copy, Default)]
struct PositionSupport {
    count: usize,
    query: [usize; 2],
}

#[derive(Clone, Copy, Default)]
struct Support {
    short: PositionSupport,
    long: PositionSupport,
    spaced_blocks: usize,
    diagonal: isize,
    coherent: bool,
}

impl Support {
    fn informative(self) -> bool {
        self.coherent && ((self.short.count >= 3 && span(self.short.query) >= 18)
            || (self.long.count >= 3 && span(self.long.query) >= 20))
    }

    fn has_distant_support(self) -> bool {
        !self.coherent || self.spaced_blocks >= 3 || self.short.count >= 2 || self.long.count >= 1
    }
}

fn diagonal(anchor: Anchor) -> isize {
    anchor.query as isize - anchor.donor as isize
}

type QuerySketch = (Vec<(usize, u32)>, Vec<(usize, u32)>);

impl Sketch {
    fn new(donor: &[u8]) -> Self {
        let collect = |words: &mut dyn Iterator<Item = (usize, u32)>| {
            let mut index = FxHashMap::<_, Vec<_>>::default();
            for (pos, key) in words {
                // Representative lengths fit in u16.
                index.entry(key).or_default().push(pos as u16);
            }
            index
        };
        Self {
            short: collect(&mut words::<SHORT_WORD>(donor)),
            long: collect(&mut words::<LONG_WORD>(donor)),
            composition: composition(donor),
        }
    }

    fn support(&self, queries: &QuerySketch, pairs: &[(Anchor, Anchor)]) -> Support {
        let mut sample = [diagonal(pairs[0].0), diagonal(pairs[pairs.len() / 2].1),
            diagonal(pairs[pairs.len() - 1].1)];
        sample.sort_unstable();
        let center = sample[1];
        let coherent = pairs.iter().all(|&(left, right)| {
            diagonal(left).abs_diff(center) <= DIAGONAL_SLOP
                && diagonal(right).abs_diff(center) <= DIAGONAL_SLOP
        });
        let mut spaced_blocks = 0;
        let mut next = 0;
        // Three independent blocks suffice to send a weak sketch to exact verification.
        for _ in 0..3 {
            let Some(position) = pairs.iter().flat_map(|&(left, right)| [left.query, right.query])
                .filter(|&position| position >= next).min() else { break };
            spaced_blocks += 1;
            next = position + super::PATTERN_WIDTH;
        }
        Support {
            short: Self::read_support(&self.short, &queries.0, center, SHORT_WORD),
            long: Self::read_support(&self.long, &queries.1, center, LONG_WORD),
            spaced_blocks, diagonal: center, coherent,
        }
    }

    fn read_support(
        index: &FxHashMap<u32, Vec<u16>>,
        queries: &[(usize, u32)],
        center: isize,
        width: usize,
    ) -> PositionSupport {
        let mut support = PositionSupport::default();
        let mut next_donor = 0;
        for &(query, key) in queries {
            if query < support.query[1] { continue; }
            let Some(positions) = index.get(&key) else { continue };
            let expected = query as isize - center;
            let lo = next_donor.max(expected.saturating_sub(DIAGONAL_SLOP as isize).max(0) as usize);
            let hi = expected + DIAGONAL_SLOP as isize;
            let nearest = positions[positions.partition_point(|&p| usize::from(p) < lo)..]
                .iter().copied().take_while(|&p| (p as isize) <= hi)
                .min_by_key(|&p| (p as isize).abs_diff(expected));
            if let Some(pos) = nearest {
                if support.count == 0 { support.query[0] = query; }
                support.count += 1;
                support.query[1] = query + width;
                next_donor = usize::from(pos) + width;
            }
        }
        support
    }
}

struct Candidate {
    nomination: Nomination,
    window: [usize; 2],
    can_qualify: bool,
    order: usize,
    cells: u64,
    support: Support,
}

impl Candidate {
    fn new(orf: &Orf<'_>, full: &Detector, order: usize, nomination: Nomination) -> Self {
        let len = full.donors[nomination.donor].sequence.len();
        let window = nomination_window(orf.residues.len(), len, &nomination.pairs);
        let query_len = window[1] - window[0];
        Self {
            nomination, window, order,
            can_qualify: query_len >= required_pairs(len),
            cells: query_len as u64 * len as u64,
            support: Support::default(),
        }
    }

    fn rank(&self) -> (bool, bool, usize, usize, usize, usize) {
        (self.can_qualify, self.support.informative(), self.support.long.count, self.support.short.count,
         self.support.spaced_blocks, self.nomination.anchor_span_permyriad)
    }

    fn exact_duplicate(&self, original: &Self, full: &Detector) -> bool {
        self.window == original.window
            && self.nomination.pairs == original.nomination.pairs
            && full.donors[self.nomination.donor].sequence == full.donors[original.nomination.donor].sequence
    }
}

struct Group {
    family: usize,
    donors: Vec<Candidate>,
}

struct Location {
    family: usize,
    interval: [usize; 2],
    can_qualify: bool,
}

pub(super) struct Planner {
    targets: BTreeSet<String>,
    allowed_families: Vec<bool>,
    sketches: Vec<Sketch>,
}

impl Planner {
    pub(super) fn new(full: &Detector, allowed: &[&str]) -> Self {
        Self {
            targets: allowed.iter().map(|target| (*target).to_owned()).collect(),
            allowed_families: full.families.iter().map(|(_, target)| allowed.contains(&target.as_str())).collect(),
            sketches: full.donors.iter().map(|donor| Sketch::new(&donor.sequence)).collect(),
        }
    }

    pub(super) fn calibrate(
        &self,
        full: &Detector,
        nominated: Vec<(Orf<'_>, Nominations)>,
        motifs: &cross_frame::Evidence,
        hits: &mut Hits,
        budget: &mut Budget,
        counts: &mut Counts,
    ) -> Option<()> {
        let loci: Vec<_> = nominated.into_iter().map(|(orf, families)| {
            let groups: Vec<_> = families.into_iter().map(|(family, donors)| Group {
                family,
                donors: donors.into_iter().enumerate()
                    .map(|(order, nomination)| Candidate::new(&orf, full, order, nomination)).collect(),
            }).collect();
            (orf, groups)
        }).collect();

        let has_requested_motif = motifs.hits.iter().any(|hit| self.targets.contains(&hit.target));
        let mut reachable = has_requested_motif;
        let mut planned_cells = 0u64;
        let mut locations = Vec::new();
        for (orf, groups) in &loci {
            for group in groups {
                for donor in &group.donors {
                    planned_cells = planned_cells.saturating_add(donor.cells);
                    reachable |= self.allowed_families[group.family] && donor.can_qualify;
                    locations.push(Location {
                        family: group.family,
                        interval: orf.interval(donor.window[0], donor.window[1]),
                        can_qualify: donor.can_qualify,
                    });
                }
            }
        }
        counts.nominated_forward_cells = planned_cells;

        // No possible positive anchor in a requested source can lead to bait.
        // Other sources remain mandatory competitors on every reachable read.
        if !reachable {
            counts.unreachable_target_reads = usize::from(!locations.is_empty() || !motifs.hits.is_empty());
            counts.unreachable_target_forward_cells = planned_cells;
            return Some(());
        }

        // Keep the old cap and ORF/family/donor order on unusually costly
        // reads. Skipping some cells must not turn a capped read into a vote.
        if planned_cells > MAX_ALIGNMENT_CELLS as u64 {
            counts.legacy_budget_fallback_reads = 1;
            for (orf, groups) in loci {
                let originals = groups.into_iter().map(|group| {
                    (group.family, group.donors.into_iter().map(|candidate| candidate.nomination).collect())
                }).collect();
                full.verify_nominations(orf, originals, hits, budget)?;
            }
            return Some(());
        }

        let mut calibrate_loci = |loci: Vec<(Orf<'_>, Vec<Group>)>, hits: &mut Hits, counts: &mut Counts| {
            for (orf, groups) in loci {
                let mut queries = None;
                for group in groups {
                    let near_motif = |interval| motifs.hits.iter().any(|hit| overlaps(interval, hit.read_interval));
                    let (mut touches_winner, mut touches_rival) = (false, false);
                    for donor in &group.donors {
                        let interval = orf.interval(donor.window[0], donor.window[1]);
                        let motif = near_motif(interval);
                        touches_winner |= motif || locations.iter().any(|other| {
                            other.can_qualify && overlaps(interval, other.interval)
                        });
                        touches_rival |= motif || locations.iter().any(|other| {
                            other.family != group.family
                                && (other.can_qualify || full.families[other.family].1 != full.families[group.family].1)
                                && overlaps(interval, other.interval)
                        });
                    }
                    let qualified_possible = group.donors.iter().any(|donor| donor.can_qualify);
                    let single_family = motifs.hits.is_empty()
                        && locations.iter().all(|other| other.family == group.family);
                    // A whole group of partial hits can be omitted only if none
                    // could affect a possible winning group or motif. Otherwise
                    // keep its old one-hit ranking, including weaker rivals.
                    if !qualified_possible && !touches_winner {
                        counts.isolated_partial_forward_cells += group.donors.iter().map(|candidate| candidate.cells).sum::<u64>();
                        continue;
                    }

                    let mut donors = Vec::<Candidate>::with_capacity(group.donors.len());
                    for mut donor in group.donors {
                        if donors.iter().any(|previous| donor.exact_duplicate(previous, full)) {
                            counts.duplicate_forward_cells += donor.cells;
                            continue;
                        }
                        if !touches_rival && qualified_possible {
                            let seed_started = Instant::now();
                            let queries = queries.get_or_insert_with(|| (
                                words::<SHORT_WORD>(orf.residues).collect(),
                                words::<LONG_WORD>(orf.residues).collect(),
                            ));
                            donor.support = self.sketches[donor.nomination.donor].support(queries, &donor.nomination.pairs);
                            budget.seed_lookup_ns += seed_started.elapsed().as_nanos() as u64;
                        }
                        donors.push(donor);
                    }
                    if !touches_rival {
                        donors.sort_by_key(|donor| Reverse(donor.rank()));
                    }

                    let mut best: Option<(Hit, &Candidate)> = None;
                    for (position, donor) in donors.iter().enumerate() {
                        if let Some((hit, previous)) = &best {
                            if hit.qualifies && !donor.can_qualify {
                                counts.dominated_partial_forward_cells += donor.cells;
                                continue;
                            }
                            if hit.qualifies {
                                let [lo, hi] = donor.window;
                                let sequence = &full.donors[donor.nomination.donor].sequence;
                                let query = &orf.residues[lo..hi];
                                if score_ceiling(query, &self.sketches[donor.nomination.donor].composition) < hit.score {
                                    counts.score_bound_forward_cells += donor.cells;
                                    continue;
                                }
                                if single_family && !touches_rival && secure(hit) && previous.support.informative() {
                                    if !donor.support.has_distant_support()
                                        && best_ungapped_score(query, sequence, &donor.nomination.pairs, lo) < MIN_SCORE
                                    {
                                        counts.incoherent_alternative_forward_cells += donor.cells;
                                        continue;
                                    }
                                    if equivalent_locus(previous, donor, full) {
                                        counts.near_redundant_forward_cells += donor.cells;
                                        continue;
                                    }
                                }
                            }
                        }

                        counts.secondary_calibrations += usize::from(position > 0);
                        let sequence = &full.donors[donor.nomination.donor].sequence;
                        let [lo, hi] = donor.window;
                        let seed_started = Instant::now();
                        let lower_bound = if donor.cells >= 20_000 {
                            best_ungapped_score(&orf.residues[lo..hi], sequence, &donor.nomination.pairs, lo)
                        } else {
                            0
                        };
                        let local_windows = if touches_rival {
                            Vec::new()
                        } else {
                            super::seed_extend::windows(&donor.nomination.pairs, sequence.len(), lo..hi)
                        };
                        budget.seed_lookup_ns += seed_started.elapsed().as_nanos() as u64;
                        let cutoff = best.as_ref().map(|(hit, earlier)| RankCutoff {
                            incumbent: hit.rank(),
                            candidate_wins_tie: donor.order < earlier.order,
                        });
                        let Verification::Scored(hit) = full.verify(
                            &orf, &full.donors[donor.nomination.donor], &donor.nomination.pairs,
                            donor.window, lower_bound, &local_windows, cutoff, budget,
                        )? else {
                            continue;
                        };
                        if best.as_ref().is_none_or(|(old, old_donor)| {
                            hit.rank() > old.rank() || (hit.rank() == old.rank() && donor.order < old_donor.order)
                        }) {
                            best = Some((hit, donor));
                        }
                    }
                    if let Some((hit, _)) = best {
                        hits.insert((group.family, orf.reverse, orf.start), hit);
                    }
                }
            }
            Some(())
        };

        if has_requested_motif {
            return calibrate_loci(loci, hits, counts);
        }

        let mut requested = Vec::new();
        let mut competing = Vec::new();
        for (orf, groups) in loci {
            let (inside, outside): (Vec<_>, Vec<_>) = groups.into_iter()
                .partition(|group| self.allowed_families[group.family]);
            if !inside.is_empty() {
                requested.push((orf, inside));
            }
            if !outside.is_empty() {
                competing.push((orf, outside));
            }
        }
        calibrate_loci(requested, hits, counts)?;
        // Full-protein candidates from another source can only oppose
        // qualified requested hits. They cannot supply a requested vote.
        if hits.values().any(|hit| hit.wins_locally(hits.values())) {
            return calibrate_loci(competing, hits, counts);
        }
        counts.no_requested_winner_reads = usize::from(!competing.is_empty());
        counts.non_target_forward_cells_avoided = competing.iter().flat_map(|(_, groups)| groups)
            .flat_map(|group| &group.donors).map(|donor| donor.cells).sum();
        Some(())
    }
}

fn span(interval: [usize; 2]) -> usize {
    interval[1] - interval[0]
}

fn overlaps(left: [usize; 2], right: [usize; 2]) -> bool {
    left[0].max(right[0]) < left[1].min(right[1])
}

fn secure(hit: &Hit) -> bool {
    hit.qualifies && hit.anchor_blocks >= 3 && hit.score >= MIN_SCORE + score_lead(hit.score)
        && hit.family_coverage >= 0.45 && 100 * hit.identical_residues >= 40 * hit.paired_residues
        && hit.composition_control.as_ref().is_some_and(|control| {
            hit.score - control.reversed_score >= 2 * score_lead(hit.score)
        })
}

fn equivalent_locus(first: &Candidate, second: &Candidate, full: &Detector) -> bool {
    let (a, b) = (first.support.short, second.support.short);
    if !first.support.coherent || !second.support.coherent || a.count.min(b.count) < 4 {
        return false;
    }
    let begin = a.query[0].max(b.query[0]);
    let end = a.query[1].min(b.query[1]);
    let common = end.saturating_sub(begin);
    if common < 30 || 100 * common < 85 * span(a.query).max(span(b.query)) {
        return false;
    }
    let representative = |candidate: &Candidate| -> Option<&[u8]> {
        let start = begin.checked_add_signed(-candidate.support.diagonal)?;
        let end = start.checked_add(common)?;
        full.donors[candidate.nomination.donor].sequence.get(start..end)
    };
    let (Some(a), Some(b)) = (representative(first), representative(second)) else {
        return false;
    };
    100 * a.iter().zip(b).filter(|(a, b)| a == b).count() >= 90 * common
}

fn composition(residues: &[u8]) -> [usize; 20] {
    let mut counts = [0; 20];
    for &aa in residues {
        counts[aa as usize] += 1;
    }
    counts
}

const fn mismatch_scores() -> [i32; 20] {
    let mut scores = [0; 20];
    let mut i = 0;
    while i < scores.len() {
        let mut j = 0;
        while j < scores.len() {
            let score = BLOSUM62[i][j] as i32;
            if i != j && score > scores[i] {
                scores[i] = score;
            }
            j += 1;
        }
        i += 1;
    }
    scores
}

const MISMATCH: [i32; 20] = mismatch_scores();

fn score_ceiling(query: &[u8], donor: &[usize; 20]) -> i32 {
    let query = composition(query);
    let (mut q, mut d) = (0, 0);
    for i in 0..MISMATCH.len() {
        let matched = query[i].min(donor[i]) as i32;
        let bonus = (i32::from(BLOSUM62[i][i]) - MISMATCH[i]).max(0) * matched;
        q += MISMATCH[i] * query[i] as i32 + bonus;
        d += MISMATCH[i] * donor[i] as i32 + bonus;
    }
    // Gaps do not contribute positive score. Each match consumes one
    // occurrence on each side, and each mismatch is bounded on either side.
    q.min(d)
}

pub(super) fn best_ungapped_score(query: &[u8], donor: &[u8], pairs: &[(Anchor, Anchor)], origin: usize) -> i32 {
    let mut offsets = [diagonal(pairs[0].0), diagonal(pairs[pairs.len() / 2].1),
        diagonal(pairs[pairs.len() - 1].1)];
    offsets.sort_unstable();
    let mut best = 0;
    for (index, &offset) in offsets.iter().enumerate() {
        if index > 0 && offset == offsets[index - 1] { continue; }
        let offset = offset - origin as isize;
        let q_start = offset.max(0) as usize;
        let d_start = (-offset).max(0) as usize;
        let (Some(query), Some(donor)) = (query.get(q_start..), donor.get(d_start..)) else {
            continue;
        };
        let mut running = 0;
        for (&a, &b) in query.iter().zip(donor) {
            running = (running + i32::from(BLOSUM62[a as usize][b as usize])).max(0);
            best = best.max(running);
        }
    }
    best
}

#[derive(Default, Serialize)]
pub(super) struct Counts {
    nominated_forward_cells: u64,
    unreachable_target_reads: usize,
    unreachable_target_forward_cells: u64,
    isolated_partial_forward_cells: u64,
    dominated_partial_forward_cells: u64,
    duplicate_forward_cells: u64,
    near_redundant_forward_cells: u64,
    score_bound_forward_cells: u64,
    incoherent_alternative_forward_cells: u64,
    secondary_calibrations: usize,
    legacy_budget_fallback_reads: usize,
    no_requested_winner_reads: usize,
    non_target_forward_cells_avoided: u64,
}

impl Counts {
    pub(super) fn add(&mut self, other: Self) {
        self.nominated_forward_cells += other.nominated_forward_cells;
        self.unreachable_target_reads += other.unreachable_target_reads;
        self.unreachable_target_forward_cells += other.unreachable_target_forward_cells;
        self.isolated_partial_forward_cells += other.isolated_partial_forward_cells;
        self.dominated_partial_forward_cells += other.dominated_partial_forward_cells;
        self.duplicate_forward_cells += other.duplicate_forward_cells;
        self.near_redundant_forward_cells += other.near_redundant_forward_cells;
        self.score_bound_forward_cells += other.score_bound_forward_cells;
        self.incoherent_alternative_forward_cells += other.incoherent_alternative_forward_cells;
        self.secondary_calibrations += other.secondary_calibrations;
        self.legacy_budget_fallback_reads += other.legacy_budget_fallback_reads;
        self.no_requested_winner_reads += other.no_requested_winner_reads;
        self.non_target_forward_cells_avoided += other.non_target_forward_cells_avoided;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::panel::residue_code;
    use super::super::{motifs, Family, Pack, Representative};

    #[test]
    fn composition_score_ceiling_bounds_exact_affine_alignment() {
        let peptides = ["", "AAAAA", "VVVII", "DEQND", "WCAASNHYGCLL", "WALIGVVYGCTR", "AAPTTNNQTAWW"];
        let peptides: Vec<Vec<_>> = peptides.iter().map(|sequence| {
            sequence.bytes().map(|aa| residue_code(aa).unwrap()).collect()
        }).collect();
        let mut alignment = super::super::align::Workspace::default();
        for query in &peptides {
            for reference in &peptides {
                assert!(score_ceiling(query, &composition(reference)) >= alignment.local(query, reference).score);
            }
        }
    }

    #[test]
    fn no_qualified_requested_locus_means_competitors_need_no_alignment() {
        let prefix = "MIKWFQTPGADNVHSLERYCWQFLPGDRSNHYV";
        let query = format!("{prefix}{}", "C".repeat(64));
        let distant = format!("{prefix}{}", "W".repeat(190));
        let family = |id: &str, target: &str, sequence: String| Family {
            id: id.into(), target: target.into(),
            representatives: vec![Representative { id: "reference".into(), sequence, _role: Default::default() }],
            _role: Default::default(),
        };
        let detector = Detector::new(Pack {
            genetic_code: 1,
            families: vec![
                family("distant", "mitochondrion", distant),
                family("exact", "plastid", query.clone()),
            ],
        }).unwrap();
        let residues: Vec<_> = query.bytes().map(|aa| residue_code(aa).unwrap()).collect();
        let orf = Orf { residues: &residues, start: 0, frame: 0, reverse: false, read_len: residues.len() * 3 };

        let full_scan = |budget: &mut Budget| detector.nominate(motifs(&residues), budget).unwrap();
        let mut baseline_budget = Budget::default();
        let baseline_plan = full_scan(&mut baseline_budget);
        let mut baseline_hits = Hits::new();
        detector.verify_nominations(orf, baseline_plan, &mut baseline_hits, &mut baseline_budget).unwrap();
        assert!(baseline_hits.values().any(|hit| hit.target == "plastid" && hit.qualifies));
        assert!(baseline_hits.values().any(|hit| hit.target == "mitochondrion" && !hit.qualifies));

        let mut budget = Budget::default();
        let plan = full_scan(&mut budget);
        let mut hits = Hits::new();
        let mut counts = Counts::default();
        Planner::new(&detector, &["mitochondrion"]).calibrate(
            &detector, vec![(orf, plan)], &cross_frame::Evidence::default(),
            &mut hits, &mut budget, &mut counts,
        ).unwrap();
        assert_eq!(counts.unreachable_target_reads, 0);
        assert_eq!(counts.no_requested_winner_reads, 1);
        assert!(counts.non_target_forward_cells_avoided > 0);
        assert_eq!(hits.len(), 1);
        assert!(hits.values().all(|hit| hit.target == "mitochondrion" && !hit.qualifies));
        assert!(budget.cells < baseline_budget.cells);
    }
}
