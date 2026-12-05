//! Find protein-family candidates with spaced anchors and verify family coverage.

mod align;
pub(super) mod cross_frame;
mod sparse;
mod seed_extend;
mod staged;
mod translate;
pub(crate) mod first_round;

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::ops::Range;
use std::time::Instant;

use anyhow::{ensure, Context, Result};
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
use serde_json::value::RawValue;

use crate::panel::{genetic_code, residue_code, LINEAGE_MAX_EVALUE, STOP};
use crate::seeddb::Lineage;

use super::{scan_with, DetectArgs};

const OFFSETS: [usize; 7] = [0, 1, 3, 4, 6, 7, 9];
const PATTERN_WIDTH: usize = 10;
const AA_GROUPS: [&str; 10] = ["A", "C", "DENQ", "FWY", "G", "H", "ILMV", "KR", "P", "ST"];
// In the panel's ACDEFGHIKLMNPQRSTVWY residue-code order.
const REDUCED: [u8; 20] = [0, 1, 2, 2, 3, 4, 5, 6, 7, 6, 6, 2, 8, 2, 7, 9, 9, 6, 3, 3];
const MIN_GAP: usize = 12;
const MAX_GAP: usize = 80;
pub(super) const MIN_ORF: usize = 80;
const MIN_COVERAGE: usize = 35;
const MIN_IDENTITY: usize = 25;
const MIN_SCORE: i32 = 45;
const MAX_REPRESENTATIVE_LEN: usize = 4_096;
const MAX_INDEX_RESIDUES: usize = 2_000_000;
const MAX_KEY_FAMILIES: usize = 4;
const MAX_KEY_POSTINGS: usize = 128;
const MAX_READ_POSTINGS: usize = 65_536;
const MAX_READ_PAIR_CHECKS: usize = 1_048_576;
const MAX_ALIGNMENT_CELLS: usize = 16_000_000;
const VERIFY_DONORS_PER_FAMILY: usize = 4;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Pack {
    genetic_code: u8,
    families: Vec<Family>,
}

impl Pack {
    pub(super) fn check_fixed_code(&self, requested: Option<u8>) -> Result<()> {
        if let Some(code) = requested {
            ensure!(
                code == self.genetic_code,
                "the format 2 protein section uses genetic code {}, not {}",
                self.genetic_code,
                code
            );
        }
        Ok(())
    }
}

#[derive(Deserialize)]
#[serde(transparent)]
pub(super) struct Profiles(BTreeMap<String, Profile>);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Profile {
    default_genetic_code: u8,
    genetic_codes: Vec<u8>,
    families: Vec<Family>,
    #[serde(default)]
    core_families: BTreeMap<String, BTreeSet<String>>,
    #[serde(default)]
    bootstrap_seeds: BTreeMap<String, Vec<BootstrapSeed>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct BootstrapSeed {
    pub(super) accession: String,
    pub(super) sequence: String,
}

impl Profiles {
    pub(super) fn decode(raw: BTreeMap<String, &RawValue>) -> Result<Self> {
        let profiles = raw.into_iter().map(|(name, raw)| {
            let profile = serde_json::from_str(raw.get())
                .with_context(|| format!("parsing the {name} protein profile"))?;
            Ok((name, profile))
        }).collect::<Result<_>>()?;
        Ok(Self(profiles))
    }

    pub(super) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub(super) fn bootstrap_seeds(&self, lineage: Lineage) -> Result<&BTreeMap<String, Vec<BootstrapSeed>>> {
        Ok(&self.0.get(lineage.name()).with_context(|| format!("no protein profile for {}", lineage.name()))?.bootstrap_seeds)
    }

    pub(super) fn translation_code(&self, lineage: Lineage, requested: Option<u8>) -> Result<u8> {
        let name = lineage.name();
        let profile = self.0.get(name).with_context(|| format!("no protein profile for {name}"))?;
        let code = requested.unwrap_or(profile.default_genetic_code);
        ensure!(profile.genetic_codes.contains(&code), "{name}: genetic code {code} is not listed in the profile");
        Ok(code)
    }

    pub(super) fn validate(&self) -> Result<()> {
        ensure!(!self.0.is_empty(), "format 3 requires a protein profile");
        for (name, profile) in &self.0 {
            let lineage = Lineage::from_name(name)
                .with_context(|| format!("unknown protein lineage {name:?}"))?;
            let codes: BTreeSet<_> = profile.genetic_codes.iter().copied().collect();
            ensure!(
                codes.len() == profile.genetic_codes.len() && codes.contains(&profile.default_genetic_code),
                "{name}: genetic_codes must be unique and include default_genetic_code"
            );
            for code in codes {
                genetic_code(code).with_context(|| format!("{name}: validating genetic_codes"))?;
            }
            ensure!(!profile.families.is_empty(), "{name}: no protein families");
            let mut present = BTreeSet::new();
            for family in &profile.families {
                ensure!(family._role == ProteinRole::Seed && family.representatives.iter().all(|r| r._role == ProteinRole::Seed),
                    "{name}: protein decoys belong in the bacterial_decoys section");
                ensure!(
                    matches!(family.target.as_str(), "mitochondrion" | "plastid" | "nucleus")
                        && (family.target != "plastid" || lineage.has_plastid()),
                    "{name}: incompatible protein target {:?}", family.target
                );
                ensure!(
                    !family.id.trim().is_empty() && present.insert((family.target.as_str(), family.id.as_str())),
                    "{name}: empty or duplicate protein family {:?} for {:?}", family.id, family.target
                );
            }
            for (target, ids) in &profile.core_families {
                ensure!(matches!(target.as_str(), "mitochondrion" | "plastid") && !ids.is_empty(),
                    "{name}: a core family group needs an organelle target and at least one family");
                for id in ids {
                    ensure!(present.contains(&(target.as_str(), id.as_str())),
                        "{name}: unknown {target} core family {id:?}");
                }
            }
            for (target, seeds) in &profile.bootstrap_seeds {
                ensure!(
                    !seeds.is_empty() && present.iter().any(|(value, _)| *value == target.as_str()),
                    "{name}: bootstrap seeds need a matching organelle protein profile"
                );
                ensure!(matches!(target.as_str(), "mitochondrion" | "plastid"),
                        "{name}: invalid bootstrap target {target:?}");
                let mut accessions = BTreeSet::new();
                for seed in seeds {
                    ensure!(
                        !seed.accession.is_empty()
                            && seed.accession.bytes().all(|byte| byte.is_ascii_alphanumeric() || b"._:-".contains(&byte))
                            && accessions.insert(seed.accession.as_str())
                            && seed.sequence.len() >= 31 && seed.sequence.bytes().all(|byte| b"ACGT".contains(&byte)),
                        "{name}: invalid or duplicate {target} bootstrap seed {:?}", seed.accession
                    );
                }
            }
        }
        Ok(())
    }

    pub(super) fn select(
        mut self,
        lineage: Lineage,
        requested: Option<u8>,
    ) -> Result<(Pack, BTreeMap<String, BTreeSet<String>>)> {
        let code = self.translation_code(lineage, requested)?;
        let name = lineage.name();
        let profile = self.0.remove(name).with_context(|| format!("no protein profile for {name}"))?;
        Ok((Pack { genetic_code: code, families: profile.families }, profile.core_families))
    }
}

#[derive(Clone, Copy, Default, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
enum ProteinRole {
    #[default]
    Seed,
    Decoy,
}

#[derive(Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct Family {
    id: String,
    target: String,
    representatives: Vec<Representative>,
    #[serde(default, rename = "role")]
    _role: ProteinRole,
}

#[derive(Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct Representative {
    id: String,
    sequence: String,
    #[serde(default, rename = "role")]
    _role: ProteinRole,
}

struct Donor {
    family: usize,
    id: String,
    sequence: Vec<u8>,
}

struct Detector {
    codons: translate::Codons,
    families: Vec<(String, String)>,
    donors: Vec<Donor>,
    index: FxHashMap<u32, Vec<(usize, usize)>>,
    indexed_residues: usize,
    require_significance: bool,
}

/// Compare long-read motif nominations against the complete v5 representatives.
pub(super) struct LineageVerifier(Vec<(usize, Detector)>);

impl LineageVerifier {
    pub(super) fn new(profiles: Profiles) -> Result<Self> {
        let mut verifiers = Vec::new();
        for (i, lineage) in Lineage::ALL.into_iter().enumerate() {
            let profile = &profiles.0[lineage.name()];
            let mut codes = vec![profile.default_genetic_code];
            if lineage == Lineage::Metazoa {
                codes.extend([2, 4].into_iter().filter(|code| profile.genetic_codes.contains(code)));
            }
            codes.sort_unstable();
            codes.dedup();
            for genetic_code in codes {
                let pack = Pack { genetic_code, families: profile.families.clone() };
                verifiers.push((i, Detector::new(pack)?.with_lineage(Some(lineage))));
            }
        }
        Ok(Self(verifiers))
    }

    fn qualifying_hits(&self, read: &[u8]) -> Vec<(usize, Hit)> {
        let mut hits = Vec::new();
        for (i, detector) in &self.0 {
            let found = detector.detect(read, 80);
            if !found.truncated {
                hits.extend(found.hits.into_iter().filter(|hit| {
                    hit.qualifies && hit.paired_residues >= 80 && hit.target != "nucleus"
                }).map(|hit| (*i, hit)));
            }
        }
        hits
    }

    pub(super) fn verify(&self, read: &[u8]) -> [BTreeSet<String>; Lineage::ALL.len()] {
        let hits = self.qualifying_hits(read);
        let mut families: [BTreeSet<String>; Lineage::ALL.len()] = Default::default();
        let identity = |h: &Hit| h.identical_residues as f64 / h.paired_residues as f64;
        for (i, hit) in &hits {
            let id = identity(hit);
            // A conserved gene may align to several eukaryotic groups. Use
            // the identity lead at the same part of the read as evidence.
            if id >= 0.65 && !hits.iter().any(|(j, other)| i != j && hit.at_same_locus(other)
                && identity(other) + 0.05 > id)
            {
                families[*i].insert(hit.family.clone());
            }
        }
        families
    }

    /// On a long DNA-supported read with many independent motif loci,
    /// require the full protein alignment of each counted family to beat
    /// competing lineages at the same locus.
    pub(super) fn verify_broad_dna(&self, read: &[u8], lineage: usize, nominated: &BTreeSet<String>) -> usize {
        let hits = self.qualifying_hits(read);
        let mut families = BTreeSet::new();
        for (index, hit) in &hits {
            if *index == lineage && nominated.contains(&hit.family)
                && !hits.iter().any(|(other, competitor)| other != index && hit.at_same_locus(competitor)
                    && competitor.score * 3 >= hit.score * 2)
            {
                families.insert(&hit.family);
            }
        }
        families.len()
    }
}

fn motifs(sequence: &[u8]) -> impl Iterator<Item = (usize, u32)> + '_ {
    sequence.windows(PATTERN_WIDTH).enumerate().filter_map(|(position, window)| {
        let mut key = 0;
        let mut groups = 0u16;
        for offset in OFFSETS {
            let group = REDUCED[window[offset] as usize];
            key = (key << 4) | u32::from(group);
            groups |= 1 << group;
        }
        (groups.count_ones() >= 4).then_some((position, key))
    })
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct Anchor {
    query: usize,
    donor: usize,
    key: u32,
}

struct Nomination {
    donor: usize,
    pairs: Vec<(Anchor, Anchor)>,
    anchor_span_permyriad: usize,
}

type Nominations = BTreeMap<usize, Vec<Nomination>>;
type Hits = BTreeMap<(usize, bool, usize), Hit>;

#[derive(Default)]
struct Budget {
    postings: usize,
    pairs: usize,
    cells: usize,
    bounded_cells_saved: usize,
    forward_computed_cells: usize,
    verified_donors: usize,
    reversed_cells: usize,
    rank_only_reverse: bool,
    reverse_dedup: Option<ReverseDedupWork>,
    seed_lookup_ns: u64,
    window_dp: WindowDpWork,
    alignment: align::Workspace,
}

#[derive(Default, Serialize)]
struct WindowDpWork {
    local_attempts: u64,
    local_accepted: u64,
    local_windows_aligned: u64,
    fallback_extra_forward_cells: u64,
}

impl WindowDpWork {
    fn add(&mut self, other: Self) {
        self.local_attempts += other.local_attempts;
        self.local_accepted += other.local_accepted;
        self.local_windows_aligned += other.local_windows_aligned;
        self.fallback_extra_forward_cells += other.fallback_extra_forward_cells;
    }
}

#[derive(Default, Serialize)]
struct ReverseDedupWork {
    forward_dp_ns: u64,
    reverse_dp_ns: u64,
    reverse_controls_run: u64,
    reverse_controls_skipped: u64,
    reverse_cells_avoided: u64,
    retained_hit_reverse_cells: u64,
}

impl ReverseDedupWork {
    fn add(&mut self, other: Self) {
        self.forward_dp_ns += other.forward_dp_ns;
        self.reverse_dp_ns += other.reverse_dp_ns;
        self.reverse_controls_run += other.reverse_controls_run;
        self.reverse_controls_skipped += other.reverse_controls_skipped;
        self.reverse_cells_avoided += other.reverse_cells_avoided;
        self.retained_hit_reverse_cells += other.retained_hit_reverse_cells;
    }
}

#[derive(Clone, Copy)]
struct Orf<'a> {
    residues: &'a [u8],
    start: usize,
    frame: usize,
    reverse: bool,
    read_len: usize,
}

fn nomination_window(orf_len: usize, family_len: usize, pairs: &[(Anchor, Anchor)]) -> [usize; 2] {
    let flank = family_len + 64;
    let lo = pairs.iter().map(|(left, _)| left.query).min().unwrap().saturating_sub(flank);
    let hi = (pairs.iter().map(|(_, right)| right.query).max().unwrap() + PATTERN_WIDTH + flank).min(orf_len);
    [lo, hi]
}

fn required_pairs(family_len: usize) -> usize {
    (MIN_COVERAGE * family_len).div_ceil(100)
}

impl Orf<'_> {
    fn interval(&self, begin: usize, end: usize) -> [usize; 2] {
        let start = self.start + 3 * begin;
        let end = self.start + 3 * end;
        if self.reverse { [self.read_len - end, self.read_len - start] } else { [start, end] }
    }
}

#[derive(Serialize)]
struct Hit {
    family: String,
    target: String,
    representative: String,
    strand: char,
    frame: usize,
    read_interval: [usize; 2],
    family_interval_aa: [usize; 2],
    family_length: usize,
    paired_residues: usize,
    identical_residues: usize,
    family_coverage: f64,
    /// Span and number of non-overlapping anchor windows on the same aligned representative.
    anchor_span_aa: usize,
    anchor_blocks: usize,
    score: i32,
    composition_control: Option<CompositionControl>,
    qualifies: bool,
}

#[derive(Serialize)]
struct CompositionControl {
    reversed_score: i32,
    reversed_paired_residues: usize,
    reversed_identical_residues: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    significance: Option<Significance>,
    rejects: bool,
}

#[derive(Serialize)]
struct Significance {
    orf_residues: usize,
    indexed_residues: usize,
    forward_bits: f64,
    reversed_bits: f64,
    expected_bits: f64,
    required_bits: f64,
    corrected_bits: f64,
    passes: bool,
}

impl Significance {
    fn estimate(forward: i32, reversed: i32, orf_residues: usize, indexed_residues: usize) -> Self {
        let forward_bits = align::bit_score(forward);
        let reversed_bits = align::bit_score(reversed);
        // Use the entire ORF and lineage panel even though the verifier was
        // nominated in a smaller window on one representative.
        let expected_bits = (orf_residues as f64 * indexed_residues as f64).log2();
        let required_bits = expected_bits - LINEAGE_MAX_EVALUE.log2();
        let corrected_bits = forward_bits - (reversed_bits - expected_bits).max(0.0);
        Self {
            orf_residues, indexed_residues, forward_bits, reversed_bits, expected_bits,
            required_bits, corrected_bits, passes: corrected_bits >= required_bits,
        }
    }
}

fn score_lead(score: i32) -> i32 {
    (score / 10).max(12)
}

type HitRank = (bool, i32, usize, usize, usize);

fn hit_rank(
    qualifies: bool, score: i32, paired: usize, family_len: usize, blocks: usize, span: usize,
) -> HitRank {
    (qualifies, score, 10_000 * paired / family_len, blocks, span)
}

impl Hit {
    fn rank(&self) -> HitRank {
        hit_rank(self.qualifies, self.score, self.paired_residues, self.family_length,
                 self.anchor_blocks, self.anchor_span_aa)
    }

    fn at_same_locus(&self, other: &Hit) -> bool {
        let [a, b] = self.read_interval;
        let [c, d] = other.read_interval;
        let overlap = b.min(d).saturating_sub(a.max(c));
        overlap > 0 && 2 * overlap >= (b - a).min(d - c)
    }

    fn rejected_by_composition(&self) -> bool {
        self.composition_control.as_ref().is_some_and(|control| control.rejects)
    }

    fn wins_locally<'a>(&self, hits: impl IntoIterator<Item = &'a Hit>) -> bool {
        self.qualifies && !hits.into_iter().any(|other| {
            let different_source = self.target != other.target;
            let partial_source_rival = different_source && other.anchor_blocks >= 2
                && other.paired_residues > 0
                && 100 * other.identical_residues >= MIN_IDENTITY * other.paired_residues
                && other.composition_control.as_ref().is_none_or(|control| {
                    !control.rejects && control.significance.as_ref().is_none_or(|e| e.passes)
                });
            (different_source || self.family != other.family)
                && (other.qualifies || partial_source_rival)
                && self.at_same_locus(other)
                && self.score - other.score < score_lead(self.score)
        })
    }
}

#[derive(Clone, Copy)]
struct RankCutoff {
    incumbent: HitRank,
    candidate_wins_tie: bool,
}

impl RankCutoff {
    fn excludes(self, upper: HitRank) -> bool {
        upper < self.incumbent || (upper == self.incumbent && !self.candidate_wins_tie)
    }
}

enum Verification {
    Scored(Hit),
    Dominated,
}

#[derive(Serialize)]
struct Detection {
    best_family: Option<String>,
    best_target: Option<String>,
    truncated: bool,
    hits: Vec<Hit>,
}

impl Detector {
    fn new(pack: Pack) -> Result<Self> {
        let codons = translate::Codons::new(genetic_code(pack.genetic_code)?);
        ensure!(!pack.families.is_empty(), "the protein section needs at least one family");
        let mut family_ids = BTreeSet::new();
        let mut families = Vec::new();
        let mut donors = Vec::new();
        let mut residues = 0;
        for family in pack.families {
            ensure!(family._role == ProteinRole::Seed && family.representatives.iter().all(|r| r._role == ProteinRole::Seed),
                "protein decoys belong in the bacterial_decoys section");
            ensure!(!family.id.trim().is_empty(), "empty protein family ID");
            ensure!(matches!(family.target.as_str(), "mitochondrion" | "plastid" | "nucleus"),
                "invalid protein target {:?}", family.target);
            ensure!(family_ids.insert((family.target.clone(), family.id.clone())),
                "duplicate protein family {:?} for {:?}", family.id, family.target);
            ensure!(!family.representatives.is_empty(), "protein family {:?} needs a representative", family.id);
            let mut donor_ids = BTreeSet::new();
            for representative in family.representatives {
                ensure!(!representative.id.trim().is_empty() && donor_ids.insert(representative.id.clone()),
                    "missing or duplicate representative ID {:?} in {:?}", representative.id, family.id);
                ensure!((MIN_GAP + PATTERN_WIDTH..=MAX_REPRESENTATIVE_LEN).contains(&representative.sequence.len()),
                    "invalid length for representative {:?}", representative.id);
                residues += representative.sequence.len();
                ensure!(residues <= MAX_INDEX_RESIDUES, "protein pack exceeds the residue limit");
                let sequence = representative.sequence.bytes().map(residue_code).collect::<Option<Vec<_>>>()
                    .with_context(|| format!("nonstandard residue in representative {:?}", representative.id))?;
                donors.push(Donor { family: families.len(), id: representative.id, sequence });
            }
            families.push((family.id, family.target));
        }
        let mut index = FxHashMap::<_, Vec<_>>::default();
        for (i, donor) in donors.iter().enumerate() {
            for (position, key) in motifs(&donor.sequence) {
                index.entry(key).or_default().push((i, position));
            }
        }
        index.retain(|_, postings| {
            if postings.len() > MAX_KEY_POSTINGS { return false; }
            let mut last = None;
            let mut families = 0;
            for &(i, _) in postings.iter() {
                let family = Some(donors[i].family);
                families += usize::from(last != family);
                last = family;
            }
            families <= MAX_KEY_FAMILIES
        });
        Ok(Self {
            codons, families, donors, index, indexed_residues: residues, require_significance: false,
        })
    }

    fn with_lineage(mut self, lineage: Option<Lineage>) -> Self {
        self.require_significance = lineage.is_some_and(|value| value != Lineage::Landplants);
        self
    }

    fn detect(&self, read: &[u8], min_orf: usize) -> Detection {
        let mut budget = Budget::default();
        let mut hits = BTreeMap::new();
        let mut truncated = false;
        let mut residues = Vec::new();
        'strands: for reverse in [false, true] {
            for frame in 0..3.min(read.len()) {
                let mut start = frame;
                // A sentinel stop flushes the final ORF even if the read ends inside a gene.
                let codons = self.codons.frame(read, frame, reverse);
                for (position, aa) in codons.chain(std::iter::once(STOP)).enumerate() {
                    if aa != STOP {
                        residues.push(aa);
                        continue;
                    }
                    if residues.len() >= min_orf {
                        let orf = Orf { residues: &residues, start, frame, reverse, read_len: read.len() };
                        if self.scan_orf(orf, &mut hits, &mut budget).is_none() {
                            truncated = true;
                            break 'strands;
                        }
                    }
                    start = frame + 3 * (position + 1);
                    residues.clear();
                }
            }
        }
        Self::summarize_hits(hits, truncated)
    }

    fn summarize_hits(hits: Hits, truncated: bool) -> Detection {
        let mut hits: Vec<_> = hits.into_values().collect();
        hits.sort_by_key(|hit| Reverse(hit.rank()));
        let best = if truncated { None } else { unique_family(&hits) };
        Detection { best_family: best.map(|h| h.family.clone()), best_target: best.map(|h| h.target.clone()), truncated, hits }
    }

    fn scan_orf(
        &self,
        orf: Orf<'_>,
        hits: &mut Hits,
        budget: &mut Budget,
    ) -> Option<()> {
        let nominations = self.nominate(motifs(orf.residues), budget)?;
        self.verify_nominations(orf, nominations, hits, budget)
    }

    fn nominate(
        &self,
        keys: impl Iterator<Item = (usize, u32)>,
        budget: &mut Budget,
    ) -> Option<Nominations> {
        let mut by_donor: BTreeMap<usize, Vec<Anchor>> = BTreeMap::new();
        for (query, key) in keys {
            if let Some(postings) = self.index.get(&key) {
                budget.postings += postings.len();
                if budget.postings > MAX_READ_POSTINGS { return None; }
                for &(i, donor) in postings {
                    by_donor.entry(i).or_default().push(Anchor { query, donor, key });
                }
            }
        }
        let mut by_family = Nominations::new();
        for (i, anchors) in by_donor {
            let pairs = linked_pairs(&anchors, budget)?;
            if pairs.is_empty() { continue; }
            let donor = &self.donors[i];
            let first = pairs.iter().map(|(left, _)| left.donor).min().unwrap();
            let last = pairs.iter().map(|(_, right)| right.donor).max().unwrap();
            let coverage = 10_000 * (last - first + PATTERN_WIDTH) / donor.sequence.len();
            by_family.entry(donor.family).or_default().push(Nomination {
                donor: i, pairs, anchor_span_permyriad: coverage,
            });
        }
        for nominations in by_family.values_mut() {
            nominations.sort_by_key(|item| Reverse((item.anchor_span_permyriad, item.pairs.len())));
            nominations.truncate(VERIFY_DONORS_PER_FAMILY);
        }
        Some(by_family)
    }

    fn verify_nominations(
        &self,
        orf: Orf<'_>,
        by_family: Nominations,
        hits: &mut Hits,
        budget: &mut Budget,
    ) -> Option<()> {
        for (family, nominations) in by_family {
            for item in nominations {
                let donor = &self.donors[item.donor];
                let window = nomination_window(orf.residues.len(), donor.sequence.len(), &item.pairs);
                let key = (family, orf.reverse, orf.start);
                let cutoff = budget.reverse_dedup.as_ref().and_then(|_| hits.get(&key)).map(|hit| RankCutoff {
                    incumbent: hit.rank(),
                    candidate_wins_tie: false,
                });
                let Verification::Scored(hit) = self.verify(&orf, donor, &item.pairs, window, 0, &[], cutoff, budget)? else {
                    continue;
                };
                if hits.get(&key).map_or(true, |old| hit.rank() > old.rank()) {
                    hits.insert(key, hit);
                }
            }
        }
        Some(())
    }

    fn verify(
        &self,
        orf: &Orf<'_>,
        donor: &Donor,
        pairs: &[(Anchor, Anchor)],
        [lo, hi]: [usize; 2],
        lower_bound: i32,
        local_windows: &[Range<usize>],
        cutoff: Option<RankCutoff>,
        budget: &mut Budget,
    ) -> Option<Verification> {
        let family_length = donor.sequence.len();
        let cells = budget.cells.saturating_add((hi - lo).saturating_mul(family_length));
        if cells > MAX_ALIGNMENT_CELLS { return None; }
        budget.cells = cells;
        budget.verified_donors += 1;
        let interval = &orf.residues[lo..hi];
        let forward_started = budget.reverse_dedup.is_some().then(Instant::now);
        let seed_lookup_before = budget.seed_lookup_ns;
        let local = if local_windows.is_empty() {
            None
        } else {
            let trial = seed_extend::align_clusters(
                &mut budget.alignment, orf.residues, &donor.sequence, pairs, lo..hi, local_windows,
            );
            budget.window_dp.local_attempts += 1;
            budget.window_dp.local_windows_aligned += trial.windows_aligned;
            budget.bounded_cells_saved += trial.bounded_cells_avoided;
            budget.forward_computed_cells += trial.cells;
            budget.seed_lookup_ns += trial.seed_lookup_ns;
            if trial.hit.is_some() {
                budget.window_dp.local_accepted += 1;
            } else {
                budget.window_dp.fallback_extra_forward_cells += trial.cells as u64;
            }
            trial.hit
        };
        let alignment = local.unwrap_or_else(|| {
            let (alignment, actual) = budget.alignment.local_bounded(interval, &donor.sequence, lower_bound);
            budget.forward_computed_cells += actual;
            budget.bounded_cells_saved += interval.len() * family_length - actual;
            alignment
        });
        let local_seed_ns = budget.seed_lookup_ns - seed_lookup_before;
        if let Some((work, start)) = budget.reverse_dedup.as_mut().zip(forward_started) {
            work.forward_dp_ns += (start.elapsed().as_nanos() as u64).saturating_sub(local_seed_ns);
        }
        let query_start = lo + alignment.query_start;
        let query_end = lo + alignment.query_end;
        let supported = |a: Anchor| {
            (query_start..query_end).contains(&(a.query + PATTERN_WIDTH / 2))
                && (alignment.family_start..alignment.family_end).contains(&(a.donor + PATTERN_WIDTH / 2))
        };
        let mut positions = BTreeSet::new();
        for &(left, right) in pairs.iter().filter(|&&(a, b)| supported(a) && supported(b)) {
            positions.extend([left.donor, right.donor]);
        }
        let mut anchor_blocks = 0;
        let mut next = 0;
        for &position in &positions {
            if position >= next {
                anchor_blocks += 1;
                next = position + PATTERN_WIDTH;
            }
        }
        let anchor_span_aa = positions.first().zip(positions.last()).map_or(0,
            |(first, last)| last - first + PATTERN_WIDTH);
        let credible = anchor_blocks >= 2 && alignment.score >= MIN_SCORE
            && 100 * alignment.identical >= MIN_IDENTITY * alignment.paired;
        let required_pairs = required_pairs(family_length);
        if let Some((work, cutoff)) = budget.reverse_dedup.as_mut().zip(cutoff.filter(|_| credible)) {
            // The reverse control can only remove qualification. It cannot
            // raise the forward score, coverage or anchor counts. Only the
            // winning representative in this family and ORF reaches competition.
            let can_qualify = alignment.paired >= required_pairs && (!self.require_significance
                || Significance::estimate(alignment.score, 0, orf.residues.len(), self.indexed_residues).passes);
            let upper = hit_rank(can_qualify, alignment.score, alignment.paired, family_length,
                                 anchor_blocks, anchor_span_aa);
            if cutoff.excludes(upper) {
                work.reverse_controls_skipped += 1;
                work.reverse_cells_avoided += ((query_end - query_start) * family_length) as u64;
                return Some(Verification::Dominated);
            }
        }
        // Reverse only the translated interval that supplied the forward score.
        // Its residue composition remains intact, including low-complexity runs,
        // and the control cannot borrow a different gene elsewhere on the read.
        let composition_control = credible.then(|| {
            let interval = &orf.residues[query_start..query_end];
            budget.reversed_cells += interval.len() * family_length;
            let reverse_started = budget.reverse_dedup.is_some().then(Instant::now);
            let reversed = if budget.rank_only_reverse {
                budget.alignment.reversed_counts(interval, &donor.sequence)
            } else {
                budget.alignment.reversed_local(interval, &donor.sequence).into()
            };
            if let Some((work, start)) = budget.reverse_dedup.as_mut().zip(reverse_started) {
                work.reverse_dp_ns += start.elapsed().as_nanos() as u64;
                work.reverse_controls_run += 1;
            }
            let plausible = reversed.score >= MIN_SCORE
                && reversed.paired >= required_pairs.min(alignment.paired)
                && 100 * reversed.identical >= MIN_IDENTITY * reversed.paired;
            let significance = self.require_significance.then(|| Significance::estimate(
                alignment.score, reversed.score, orf.residues.len(), self.indexed_residues,
            ));
            let lost_to_composition = significance.as_ref().is_some_and(|estimate| {
                estimate.forward_bits >= estimate.required_bits && !estimate.passes
            });
            CompositionControl {
                reversed_score: reversed.score,
                reversed_paired_residues: reversed.paired,
                reversed_identical_residues: reversed.identical,
                significance,
                rejects: lost_to_composition || (plausible
                    && alignment.score - reversed.score < score_lead(alignment.score)),
            }
        });
        let qualifies = alignment.paired >= required_pairs
            && composition_control.as_ref().is_some_and(|control| {
                !control.rejects && control.significance.as_ref().is_none_or(|e| e.passes)
            });
        let (family, target) = &self.families[donor.family];
        Some(Verification::Scored(Hit {
            family: family.clone(), target: target.clone(), representative: donor.id.clone(),
            strand: if orf.reverse { '-' } else { '+' }, frame: orf.frame,
            read_interval: orf.interval(query_start, query_end),
            family_interval_aa: [alignment.family_start, alignment.family_end], family_length,
            paired_residues: alignment.paired, identical_residues: alignment.identical,
            family_coverage: alignment.paired as f64 / family_length as f64,
            anchor_blocks, anchor_span_aa, score: alignment.score, composition_control, qualifies,
        }))
    }
}

fn linked_pairs(anchors: &[Anchor], budget: &mut Budget) -> Option<Vec<(Anchor, Anchor)>> {
    let mut pairs = Vec::new();
    for (i, &right) in anchors.iter().enumerate() {
        for &left in anchors[..i].iter().rev() {
            let gap = right.query - left.query;
            if gap > MAX_GAP { break; }
            budget.pairs += 1;
            if budget.pairs > MAX_READ_PAIR_CHECKS { return None; }
            let family_gap = right.donor.saturating_sub(left.donor);
            if gap >= MIN_GAP && family_gap >= PATTERN_WIDTH && left.key != right.key
                && gap.abs_diff(family_gap) <= (gap / 10).max(3)
            {
                pairs.push((left, right));
                break;
            }
        }
    }
    Some(pairs)
}

fn unique_family(hits: &[Hit]) -> Option<&Hit> {
    let mut winners = hits.iter().filter(|hit| hit.wins_locally(hits));
    let best = winners.next()?;
    winners.all(|other| other.target == best.target).then_some(best)
}

pub(super) fn run(args: DetectArgs, name: String, sha256: String, pack: Pack, started: Instant) -> Result<()> {
    let min_orf = args.min_protein_orf.unwrap_or(MIN_ORF);
    ensure!(min_orf >= MIN_GAP + PATTERN_WIDTH, "--min-protein-orf must allow two separate anchors");
    let code = pack.genetic_code;
    let detector = Detector::new(pack)?.with_lineage(args.lineage);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(args.threads).build()?;
    fs::create_dir(&args.out).with_context(|| format!("creating new directory {}", args.out.display()))?;
    let part = args.out.join("candidates.jsonl.part");
    let mut output = BufWriter::new(File::create(&part)?);
    let mut reads = 0;
    let mut candidates = 0;
    let mut calls = 0;
    let mut truncated = 0;
    pool.install(|| scan_with(&args.reads, |bases| detector.detect(bases, min_orf), |record, hit| {
        reads += 1;
        truncated += u64::from(hit.truncated);
        if hit.hits.is_empty() && !hit.truncated { return Ok(()); }
        candidates += 1;
        calls += u64::from(hit.best_family.is_some());
        serde_json::to_writer(&mut output, &serde_json::json!({
            "file_index": record.file_index, "ordinal": record.ordinal, "read_id": record.id,
            "protein": hit,
        }))?;
        writeln!(output)?;
        Ok(())
    }))?;
    output.flush()?;
    drop(output);
    fs::rename(part, args.out.join("candidates.jsonl"))?;
    let report_path = args.out.join("report.json");
    let mut report = serde_json::json!({
        "format_version": 2, "tool": "ovasm seedlib detect", "detector": "protein",
        "library": name, "library_path": args.library, "library_sha256": sha256,
        "reads": args.reads, "profile": args.profile, "genetic_code": code, "threads": args.threads,
        "families": detector.families.len(), "representatives": detector.donors.len(), "index_keys": detector.index.len(),
        "anchor_offsets": OFFSETS, "substitution_groups": AA_GROUPS, "anchor_gap_aa": [MIN_GAP, MAX_GAP],
        "min_orf_aa": min_orf, "min_family_coverage_percent": MIN_COVERAGE, "min_identity_percent": MIN_IDENTITY,
        "min_alignment_score": MIN_SCORE, "verified_representatives_per_family_per_orf": VERIFY_DONORS_PER_FAMILY,
        "composition_control": "local_alignment_of_reversed_residues_at_the_same_locus",
        "composition_significance_max_evalue": detector.require_significance.then_some(LINEAGE_MAX_EVALUE),
        "indexed_representative_residues": detector.indexed_residues,
        "counts": {"reads_scanned": reads, "candidate_reads": candidates, "assigned_reads": calls, "truncated_reads": truncated},
        "elapsed_seconds": started.elapsed().as_secs_f64(), "peak_rss_mb": crate::recruit::peak_rss_mb(),
    });
    if let Some(lineage) = args.lineage {
        report["selected_lineage"] = serde_json::json!(lineage.name());
    }
    let mut output = BufWriter::new(File::create(&report_path)?);
    serde_json::to_writer_pretty(&mut output, &report)?;
    writeln!(output)?;
    output.flush()?;
    println!("{}", report_path.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::revcomp;

    const DONOR: &str = concat!(
        "MIKWFQTPGADNVHSLERYCWQFLPGDRSNHYVATIEKMCHVQREQPKALD",
        "TNFGLMQVCAKEIRPLYNWDSHTVGRFQMGSKIAYRECHTDVNPASLMKQ",
    );

    #[test]
    fn defaults_seed_role_for_legacy_representatives_and_reads_decoy_role() {
        let legacy = r#"{"id":"p","sequence":"ACDEFGHIKLMNPQRSTVWY"}"#;
        let explicit = r#"{"id":"p","sequence":"ACDEFGHIKLMNPQRSTVWY","role":"seed"}"#;
        assert!(serde_json::from_str::<Representative>(legacy).is_ok());
        assert!(serde_json::from_str::<Representative>(explicit).is_ok());
        let reserved = explicit.replace("\"seed\"", "\"decoy\"");
        assert!(serde_json::from_str::<Representative>(&reserved).unwrap()._role == ProteinRole::Decoy);
    }

    fn family(id: &str) -> Family {
        Family {
            id: id.into(), target: "mitochondrion".into(),
            representatives: vec![Representative { id: "donor".into(), sequence: DONOR.into(), _role: ProteinRole::Seed }],
            _role: ProteinRole::Seed,
        }
    }

    #[test]
    fn lineage_profiles_select_only_their_declared_translation_tables() {
        let source = serde_json::json!({
            "metazoa": {
                "default_genetic_code": 5,
                "genetic_codes": [2, 5],
                "families": [{"id": "cox1", "target": "mitochondrion",
                              "representatives": [{"id": "donor", "sequence": DONOR}]}],
                "core_families": {"mitochondrion": ["cox1"]}
            },
            "fungi": {
                "default_genetic_code": 4,
                "genetic_codes": [3, 4],
                "families": [{"id": "cox1", "target": "mitochondrion",
                              "representatives": [{"id": "donor", "sequence": DONOR}]}]
            }
        });
        let load = || serde_json::from_value::<Profiles>(source.clone()).unwrap();
        load().validate().unwrap();
        let (default, core) = load().select(Lineage::Metazoa, None).unwrap();
        assert_eq!(default.genetic_code, 5);
        assert!(core["mitochondrion"].contains("cox1"));
        assert_eq!(load().select(Lineage::Fungi, Some(3)).unwrap().0.genetic_code, 3);
        assert!(load().select(Lineage::Metazoa, Some(4)).is_err());
        assert!(load().select(Lineage::Landplants, None).is_err());
        let mut invalid = source.clone();
        invalid["metazoa"]["core_families"]["mitochondrion"] = serde_json::json!(["other"]);
        assert!(serde_json::from_value::<Profiles>(invalid).unwrap().validate().is_err());
    }

    #[test]
    fn alveolate_v4_profile_accepts_three_core_families_and_organelle_seeds() {
        let families = ["cob", "cox1", "cox3"].map(|id| serde_json::json!({
            "id": id, "target": "mitochondrion",
            "representatives": [{"id": "donor", "sequence": DONOR}]
        }));
        let source = serde_json::json!({
            "alveolata": {
                "default_genetic_code": 4,
                "genetic_codes": [1, 4, 11],
                "families": families,
                "core_families": {"mitochondrion": ["cob", "cox1", "cox3"]},
                "bootstrap_seeds": {"mitochondrion": [{
                    "accession": "test.1:cob", "sequence": "ACGT".repeat(20)
                }]}
            }
        });
        let profiles: Profiles = serde_json::from_value(source).unwrap();
        profiles.validate().unwrap();
        assert!(profiles.bootstrap_seeds(Lineage::Alveolata).unwrap().contains_key("mitochondrion"));
        let (pack, core) = profiles.select(Lineage::Alveolata, None).unwrap();
        assert_eq!(pack.genetic_code, 4);
        assert_eq!(core["mitochondrion"], BTreeSet::from(["cob".into(), "cox1".into(), "cox3".into()]));
    }

    fn dna(protein: impl IntoIterator<Item = u8>) -> Vec<u8> {
        let code = genetic_code(1).unwrap();
        let bases = b"ACGT";
        protein.into_iter().flat_map(|aa| {
            let codon = code.iter().position(|&residue| residue == aa).unwrap();
            [bases[codon / 16], bases[codon / 4 % 4], bases[codon % 4]]
        }).collect()
    }

    #[test]
    fn conservative_substitutions_and_reverse_frame_keep_the_family() {
        let detector = Detector::new(Pack { genetic_code: 1, families: vec![family("test")] }).unwrap();
        let read = dna(DONOR.bytes().map(|aa| match aa {
            b'I' => b'L', b'D' => b'E', b'K' => b'R', _ => aa,
        }));
        let reverse = revcomp(&read);
        let detection = detector.detect(&reverse, MIN_ORF);
        assert_eq!(detection.best_family.as_deref(), Some("test"));
        let hit = &detection.hits[0];
        assert_eq!(hit.read_interval, [0, read.len()]);
        assert_eq!(hit.strand, '-');
        assert_eq!(hit.family_coverage, 1.0);
        assert!(hit.anchor_blocks >= 2 && hit.identical_residues < hit.paired_residues);
    }

    #[test]
    fn a_short_shared_region_remains_a_candidate_only() {
        let detector = Detector::new(Pack { genetic_code: 1, families: vec![family("test")] }).unwrap();
        let read = dna(DONOR.bytes().take(27));
        let detection = detector.detect(&read, MIN_GAP + PATTERN_WIDTH);
        assert!(detection.best_family.is_none());
        assert!(detection.hits[0].anchor_blocks >= 2);
        assert_eq!(detection.hits[0].paired_residues, 27);
        assert!(!detection.hits[0].qualifies);
    }

    #[test]
    fn equal_competing_families_remain_unassigned() {
        let detector = Detector::new(Pack { genetic_code: 1, families: vec![family("one"), family("two")] }).unwrap();
        let detection = detector.detect(&dna(DONOR.bytes()), MIN_ORF);
        assert!(detection.best_family.is_none());
        assert_eq!(detection.hits.len(), 2);
        assert!(detection.hits.iter().all(|hit| hit.qualifies));
    }

    #[test]
    fn reverse_dedup_preserves_winner_and_cross_source_competition() {
        let mut mitochondrial = family("mitochondrial");
        mitochondrial.representatives.extend([
            Representative { id: "weaker".into(), sequence: format!("{}CWWWC", &DONOR[..DONOR.len() - 5]), _role: ProteinRole::Seed },
            Representative { id: "equal".into(), sequence: DONOR.into(), _role: ProteinRole::Seed },
        ]);
        let mut plastid = family("plastid");
        plastid.target = "plastid".into();
        let detector = Detector::new(Pack {
            genetic_code: 1,
            families: vec![mitochondrial, plastid],
        }).unwrap();
        let residues: Vec<_> = DONOR.bytes().map(|aa| residue_code(aa).unwrap()).collect();
        let orf = Orf { residues: &residues, start: 0, frame: 0, reverse: false, read_len: 3 * residues.len() };
        let nominate = |donor| Nomination {
            donor,
            pairs: vec![(Anchor { query: 0, donor: 0, key: 1 },
                         Anchor { query: 20, donor: 20, key: 2 })],
            anchor_span_permyriad: 0,
        };
        let scan = |dedup: bool| {
            let nominations = Nominations::from([
                (0, (0..3).map(nominate).collect()),
                (1, vec![nominate(3)]),
            ]);
            let mut budget = Budget {
                rank_only_reverse: true,
                reverse_dedup: dedup.then(ReverseDedupWork::default),
                ..Budget::default()
            };
            let mut hits = Hits::new();
            detector.verify_nominations(orf, nominations, &mut hits, &mut budget).unwrap();
            (Detector::summarize_hits(hits, false), budget)
        };
        let (baseline, full) = scan(false);
        let (deduped, work) = scan(true);
        assert_eq!(serde_json::to_value(&deduped).unwrap(), serde_json::to_value(&baseline).unwrap());
        assert_eq!(deduped.hits.len(), 2);
        assert!(deduped.hits.iter().all(|hit| hit.qualifies));
        assert!(deduped.best_target.is_none());
        let counts = work.reverse_dedup.unwrap();
        assert_eq!((counts.reverse_controls_run, counts.reverse_controls_skipped), (2, 2));
        assert_eq!(work.cells, full.cells);
        assert_eq!(work.reversed_cells as u64 + counts.reverse_cells_avoided, full.reversed_cells as u64);

        let same = deduped.hits[0].rank();
        assert!(!RankCutoff { incumbent: same, candidate_wins_tie: true }.excludes(same));
    }

    #[test]
    fn reversed_composition_tie_is_visible_but_not_assigned() {
        // A residue palindrome supplies genuine forward anchors but the same
        // alignment is available after undoing sequence order in the control.
        let half = b"LVFIATSNCGPVWQILFPTVARGSLPMIYNFLFFLTGVPSLAKC";
        let sequence: Vec<_> = half.iter().chain(half.iter().rev()).copied().collect();
        let mut biased = family("biased");
        biased.representatives[0].sequence = String::from_utf8(sequence.clone()).unwrap();
        let detector = Detector::new(Pack { genetic_code: 1, families: vec![biased] }).unwrap();
        let detection = detector.detect(&dna(sequence), MIN_ORF);
        assert!(detection.best_family.is_none());
        assert!(detection.hits.iter().any(|hit| {
            !hit.qualifies && hit.composition_control.as_ref().is_some_and(|control| {
                control.rejects && control.reversed_score == hit.score
            })
        }));
    }

    #[test]
    fn full_panel_search_space_requires_significance_beyond_reverse_order() {
        let biased = Significance::estimate(150, 145, 120, 14_400);
        assert!(biased.forward_bits >= biased.required_bits && !biased.passes);
        assert!(Significance::estimate(350, 75, 120, 14_400).passes);

        let weak = Significance::estimate(45, 0, 120, 14_400);
        assert_eq!(weak.forward_bits, weak.corrected_bits);
        assert!(!weak.passes);
    }

    #[test]
    fn independent_equal_scoring_genes_on_both_real_strands_keep_the_target() {
        let second: Vec<_> = DONOR.bytes().step_by(2).chain(DONOR.bytes().skip(1).step_by(2)).collect();
        let mut second_family = family("second");
        second_family.representatives[0].sequence = String::from_utf8(second.clone()).unwrap();
        let detector = Detector::new(Pack {
            genetic_code: 1,
            families: vec![family("first"), second_family],
        }).unwrap();
        let mut read = dna(DONOR.bytes());
        read.extend(b"NNNNNN");
        read.extend(revcomp(&dna(second)));
        let detection = detector.detect(&read, MIN_ORF);
        let first = detection.hits.iter().find(|hit| hit.family == "first" && hit.qualifies).unwrap();
        let second = detection.hits.iter().find(|hit| hit.family == "second" && hit.qualifies).unwrap();
        assert_eq!((first.strand, second.strand), ('+', '-'));
        assert_eq!(first.score, second.score);
        assert!(!first.at_same_locus(second));
        assert_eq!(detection.best_target.as_deref(), Some("mitochondrion"));
    }
}
