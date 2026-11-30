//! Optional seed-candidate detection. Observed A/C/G/T anchors nominate local windows;
//! the selected method decides how much of each candidate must agree with the library.

use std::cmp::Reverse;
use std::collections::{BTreeMap, HashSet};

use anyhow::{ensure, Result};
use clap::ValueEnum;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::evidence::revcomp;
use crate::kmer::{CanonicalKmers, MAX_K};

const MAX_MARKER_LEN: usize = 512;
const MAX_VARIANTS: usize = 64;
const MAX_EDIT: usize = 32;
const MAX_KEY_POSTINGS: usize = 128;
const MAX_READ_POSTINGS: usize = 8_192;
const MAX_READ_VERIFICATIONS: usize = 256;
const MAX_READ_PAIR_CHECKS: usize = 65_536;
const MAX_INDEX_POSTINGS: usize = 2_000_000;
const MAX_FILTER_BITS: usize = 1 << 19;

#[derive(Clone, Copy, Debug, ValueEnum, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Profile {
    Hifi,
    Ont,
    Clr,
    Short,
}

impl Profile {
    fn edit_budget(self, len: usize) -> usize {
        let percent = match self {
            Self::Hifi | Self::Short => 2,
            Self::Ont => 12,
            Self::Clr => 18,
        };
        (len * percent).div_ceil(100).min(MAX_EDIT)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, ValueEnum, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    /// Match a complete observed variant exactly.
    Exact,
    /// Allow any observed nucleotide at each position of a same-length variant.
    Iupac,
    /// Require two compatible non-overlapping anchors and verify with substitutions.
    Linked,
    /// Allow drift between two compatible anchors and verify with insertions and deletions.
    Gapped,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Role {
    Seed,
    Shared,
    Decoy,
}

#[derive(Debug)]
pub struct Marker {
    pub id: String,
    pub target: String,
    pub family: String,
    pub role: Role,
    pub variants: Vec<Vec<u8>>,
}

#[derive(Clone, Debug, Serialize)]
pub struct Hit {
    pub marker_id: String,
    pub family: String,
    pub target: String,
    pub role: Role,
    /// Zero-based start on the original read, even on the reverse strand.
    pub start: usize,
    /// Exclusive end on the original read.
    pub end: usize,
    pub strand: char,
    pub edits: usize,
}

#[derive(Debug, Default, Serialize)]
pub struct Detection {
    pub hits: Vec<Hit>,
    /// A single target has qualified seed hits and the candidate scan finished.
    pub target: Option<String>,
    pub truncated: bool,
    /// Read windows containing a key retained in the index.
    pub anchor_hits: usize,
    pub verifications: usize,
    pub pair_checks: usize,
}

impl Detection {
    fn verify(&mut self) -> bool {
        if self.verifications == MAX_READ_VERIFICATIONS {
            self.truncated = true;
            return false;
        }
        self.verifications += 1;
        true
    }
}

struct PreparedMarker {
    id: String,
    target: String,
    family: String,
    role: Role,
    variants: [Vec<Vec<u8>>; 2],
    masks_by_len: [BTreeMap<usize, Vec<u8>>; 2],
    max_len: usize,
}

impl PreparedMarker {
    fn hit(&self, reverse: usize, start: usize, end: usize, edits: usize) -> Hit {
        Hit {
            marker_id: self.id.clone(),
            family: self.family.clone(),
            target: self.target.clone(),
            role: self.role,
            start,
            end,
            strand: if reverse == 0 { '+' } else { '-' },
            edits,
        }
    }
}

#[derive(Clone, Copy)]
struct Posting {
    marker: usize,
    reverse: usize,
    offset: usize,
    canonical_forward: bool,
    variants: u64,
}

#[derive(Clone, Copy)]
struct Anchor {
    read_pos: usize,
    offset: usize,
    variants: u64,
}

#[derive(Clone, Copy)]
struct AnchorPair {
    left: Anchor,
    right: Anchor,
    variants: u64,
}

impl AnchorPair {
    fn span(self) -> usize {
        self.right.read_pos - self.left.read_pos
    }

    fn drift(self) -> usize {
        self.span().abs_diff(self.right.offset - self.left.offset)
    }
}

pub struct Detector {
    markers: Vec<PreparedMarker>,
    index: FxHashMap<u64, Vec<Posting>>,
    key_filter: Vec<u64>,
    dropped_keys: usize,
    k: usize,
    profile: Profile,
    method: Method,
}

impl Detector {
    pub fn new(markers: Vec<Marker>, profile: Profile, method: Method, k: usize) -> Result<Self> {
        ensure!((5..=MAX_K).contains(&k), "anchor k must be in 5..={MAX_K}");
        ensure!(!markers.is_empty(), "seed library contains no markers");
        let mut ids = HashSet::new();
        let mut prepared = Vec::with_capacity(markers.len());
        let mut index: FxHashMap<u64, Vec<Posting>> = FxHashMap::default();
        let stride = (k / 3).max(1);
        let mut index_postings = 0;
        for mut marker in markers {
            ensure!(
                !marker.id.is_empty() && !marker.target.is_empty() && !marker.family.is_empty(),
                "marker id, target and family must be nonempty"
            );
            ensure!(ids.insert(marker.id.clone()), "duplicate marker id {}", marker.id);
            ensure!(!marker.variants.is_empty(), "marker {} has no observed variants", marker.id);
            for variant in &mut marker.variants {
                ensure!(
                    (2 * k..=MAX_MARKER_LEN).contains(&variant.len()),
                    "marker {} variants must be {} to {MAX_MARKER_LEN} nt for k={k}",
                    marker.id,
                    2 * k
                );
                variant.make_ascii_uppercase();
                ensure!(
                    variant.iter().all(|&b| base_mask(b) != 0),
                    "marker {} observed variants must contain only A/C/G/T",
                    marker.id
                );
            }
            marker.variants.sort_unstable();
            marker.variants.dedup();
            ensure!(
                marker.variants.len() <= MAX_VARIANTS,
                "marker {} exceeds {MAX_VARIANTS} distinct variants",
                marker.id
            );
            let reverse_variants = marker.variants.iter().map(|v| revcomp(v)).collect();
            let variants = [marker.variants, reverse_variants];
            let mut masks_by_len: [BTreeMap<usize, Vec<u8>>; 2] = Default::default();
            let marker_index = prepared.len();
            for (reverse, sequences) in variants.iter().enumerate() {
                // Merge postings from distinct real variants at the same marker offset.
                let mut postings: BTreeMap<(u64, usize, bool), u64> = BTreeMap::new();
                for (variant_id, variant) in sequences.iter().enumerate() {
                    if method == Method::Iupac {
                        let masks = masks_by_len[reverse]
                            .entry(variant.len())
                            .or_insert_with(|| vec![0; variant.len()]);
                        for (mask, &base) in masks.iter_mut().zip(variant) {
                            *mask |= base_mask(base);
                        }
                    }
                    for (offset, key) in CanonicalKmers::new(variant, k) {
                        if offset % stride != 0 && offset + k != variant.len() {
                            continue;
                        }
                        if low_complexity(key, k) {
                            continue;
                        }
                        let forward = canonical_forward(&variant[offset..offset + k]);
                        *postings.entry((key, offset, forward)).or_default() |= 1u64 << variant_id;
                    }
                }
                for ((key, offset, canonical_forward), variants) in postings {
                    let bucket = index.entry(key).or_default();
                    // A sentinel posting beyond the limit keeps the build bounded for repeats.
                    if bucket.len() <= MAX_KEY_POSTINGS {
                        index_postings += 1;
                        ensure!(
                            index_postings <= MAX_INDEX_POSTINGS,
                            "seed library exceeds the prototype's {MAX_INDEX_POSTINGS} anchor postings"
                        );
                        bucket.push(Posting {
                            marker: marker_index,
                            reverse,
                            offset,
                            canonical_forward,
                            variants,
                        });
                    }
                }
            }
            let max_len = variants[0].iter().map(Vec::len).max().unwrap_or(0);
            prepared.push(PreparedMarker {
                id: marker.id,
                target: marker.target,
                family: marker.family,
                role: marker.role,
                variants,
                masks_by_len,
                max_len,
            });
        }
        let initial_keys = index.len();
        index.retain(|_, postings| postings.len() <= MAX_KEY_POSTINGS);
        ensure!(!index.is_empty(), "no usable anchor keys after repeat filtering");
        // A suffix bit set cheaply rejects absent keys before hashing. Its
        // positives still use the full key and the original posting order.
        let filter_bits = (index.len() * 32).next_power_of_two().clamp(64, MAX_FILTER_BITS);
        let mut key_filter = vec![0u64; filter_bits / 64];
        for &key in index.keys() {
            let bit = (key as usize) & (filter_bits - 1);
            key_filter[bit / 64] |= 1 << (bit % 64);
        }
        let occupied: usize = key_filter.iter().map(|word| word.count_ones() as usize).sum();
        if occupied > filter_bits / 2 {
            key_filter.clear();
        }
        Ok(Self {
            markers: prepared,
            dropped_keys: initial_keys - index.len(),
            index,
            key_filter,
            k,
            profile,
            method,
        })
    }

    pub fn key_count(&self) -> usize {
        self.index.len()
    }

    pub fn dropped_keys(&self) -> usize {
        self.dropped_keys
    }

    pub fn detect(&self, read: &[u8]) -> Detection {
        let mut result = Detection::default();
        let mut by_marker: FxHashMap<(usize, usize), Vec<Anchor>> = FxHashMap::default();
        let mut posting_count = 0;
        for (read_pos, key) in CanonicalKmers::new(read, self.k) {
            if !self.key_filter.is_empty() {
                let bit = (key as usize) & (self.key_filter.len() * 64 - 1);
                if self.key_filter[bit / 64] & (1 << (bit % 64)) == 0 {
                    continue;
                }
            }
            let Some(postings) = self.index.get(&key) else {
                continue;
            };
            result.anchor_hits += 1;
            let forward = canonical_forward(&read[read_pos..read_pos + self.k]);
            for posting in postings.iter().filter(|p| p.canonical_forward == forward) {
                posting_count += 1;
                if posting_count > MAX_READ_POSTINGS {
                    result.truncated = true;
                    return result;
                }
                by_marker
                    .entry((posting.marker, posting.reverse))
                    .or_default()
                    .push(Anchor {
                        read_pos,
                        offset: posting.offset,
                        variants: posting.variants,
                    });
            }
        }
        let mut groups: Vec<_> = by_marker.into_iter().collect();
        groups.sort_unstable_by_key(|((marker, reverse), anchors)| {
            (Reverse(anchors.len()), *marker, *reverse)
        });
        for ((marker_index, reverse), anchors) in groups {
            let marker = &self.markers[marker_index];
            let hit = match self.method {
                Method::Exact | Method::Iupac => {
                    self.verify_single(read, marker, reverse, &anchors, &mut result)
                }
                Method::Linked | Method::Gapped => {
                    self.verify_pairs(read, marker, reverse, &anchors, &mut result)
                }
            };
            if let Some(hit) = hit {
                result.hits.push(hit);
            }
            if result.truncated {
                break;
            }
        }
        result.hits.sort_unstable_by(|a, b| {
            (a.start, a.end, &a.marker_id, a.strand).cmp(&(b.start, b.end, &b.marker_id, b.strand))
        });
        if !result.truncated {
            result.target = assign_target(&result.hits);
        }
        result
    }

    fn verify_single(
        &self,
        read: &[u8],
        marker: &PreparedMarker,
        reverse: usize,
        anchors: &[Anchor],
        result: &mut Detection,
    ) -> Option<Hit> {
        let mut starts: BTreeMap<usize, (usize, u64)> = BTreeMap::new();
        for anchor in anchors {
            if let Some(start) = anchor.read_pos.checked_sub(anchor.offset) {
                let info = starts.entry(start).or_default();
                info.0 += 1;
                info.1 |= anchor.variants;
            }
        }
        let mut starts: Vec<_> = starts.into_iter().collect();
        starts.sort_unstable_by_key(|&(start, (count, _))| (Reverse(count), start));
        for (start, (_, variants)) in starts {
            if self.method == Method::Iupac {
                for (&len, mask) in &marker.masks_by_len[reverse] {
                    let Some(window) = read.get(start..start + len) else {
                        continue;
                    };
                    if !result.verify() {
                        return None;
                    }
                    if window.iter().zip(mask).all(|(&base, &set)| base_mask(base) & set != 0) {
                        return Some(marker.hit(reverse, start, start + len, 0));
                    }
                }
            } else {
                for index in set_bits(variants) {
                    let variant = &marker.variants[reverse][index];
                    let Some(window) = read.get(start..start + variant.len()) else {
                        continue;
                    };
                    if !result.verify() {
                        return None;
                    }
                    if window.eq_ignore_ascii_case(variant) {
                        return Some(marker.hit(reverse, start, start + variant.len(), 0));
                    }
                }
            }
        }
        None
    }

    fn verify_pairs(
        &self,
        read: &[u8],
        marker: &PreparedMarker,
        reverse: usize,
        anchors: &[Anchor],
        result: &mut Detection,
    ) -> Option<Hit> {
        let max_drift = if self.method == Method::Gapped {
            self.profile.edit_budget(marker.max_len)
        } else {
            0
        };
        let mut by_diagonal = FxHashMap::default();
        for (i, &right) in anchors.iter().enumerate() {
            for &left in anchors[..i].iter().rev() {
                let span = right.read_pos - left.read_pos;
                if span > marker.max_len + max_drift {
                    break;
                }
                if result.pair_checks == MAX_READ_PAIR_CHECKS {
                    result.truncated = true;
                    return None;
                }
                result.pair_checks += 1;
                if span < self.k || right.offset < left.offset + self.k {
                    continue;
                }
                let variants = left.variants & right.variants;
                if variants == 0 || span.abs_diff(right.offset - left.offset) > max_drift {
                    continue;
                }
                let diag = (
                    left.read_pos as i64 - left.offset as i64,
                    right.read_pos as i64 - right.offset as i64,
                    variants,
                );
                let pair = AnchorPair { left, right, variants };
                let existing = by_diagonal.entry(diag).or_insert(pair);
                if span > existing.span() {
                    *existing = pair;
                }
                // The number of distinct candidate windows is independently bounded.
                if by_diagonal.len() > MAX_READ_VERIFICATIONS {
                    result.truncated = true;
                    return None;
                }
            }
        }
        let mut pairs: Vec<_> = by_diagonal.into_values().collect();
        pairs.sort_unstable_by_key(|p| {
            (
                Reverse(p.span()),
                p.drift(),
                p.left.read_pos,
                p.left.offset,
                p.right.offset,
                p.variants,
            )
        });
        let mut best: Option<Hit> = None;
        for pair in pairs {
            for index in set_bits(pair.variants) {
                let variant = &marker.variants[reverse][index];

                if !result.verify() {
                    return best;
                }
                let limit = self.profile.edit_budget(variant.len());
                let verified = if self.method == Method::Gapped {
                    verify_gapped(read, variant, pair, self.k, limit)
                } else {
                    verify_linked(read, variant, pair, limit)
                };
                if let Some((start, end, edits)) = verified {
                    if edits == 0 {
                        return Some(marker.hit(reverse, start, end, edits));
                    }
                    if best.as_ref().map_or(true, |b| (edits, start, end) < (b.edits, b.start, b.end)) {
                        best = Some(marker.hit(reverse, start, end, edits));
                    }
                }
            }
        }
        best
    }
}

/// A positive can support an assignment or seed export if it is not explained
/// equally well by a decoy covering at least half of its interval.
pub(crate) fn is_unvetoed_seed(hit: &Hit, hits: &[Hit]) -> bool {
    hit.role == Role::Seed
        && !hits.iter().any(|other| {
            if other.role != Role::Decoy {
                return false;
            }
            let overlap = hit.end.min(other.end).saturating_sub(hit.start.max(other.start));
            overlap * 2 >= hit.end - hit.start && other.edits <= hit.edits
        })
}

fn assign_target(hits: &[Hit]) -> Option<String> {
    let mut target = None;
    for hit in hits.iter().filter(|hit| is_unvetoed_seed(hit, hits)) {
        match target {
            None => target = Some(hit.target.as_str()),
            Some(previous) if previous != hit.target => return None,
            Some(_) => {}
        }
    }
    target.map(str::to_owned)
}

fn base_mask(base: u8) -> u8 {
    match base {
        b'A' | b'a' => 1,
        b'C' | b'c' => 2,
        b'G' | b'g' => 4,
        b'T' | b't' => 8,
        _ => 0,
    }
}

/// Given a valid A/C/G/T word, determine which orientation has the canonical key.
/// A palindromic word returns forward in both templates and reads.
fn canonical_forward(word: &[u8]) -> bool {
    for (&left, &right) in word.iter().zip(word.iter().rev()) {
        let forward = base_mask(left);
        let reverse = base_mask(right).reverse_bits() >> 4;
        if forward != reverse {
            return forward < reverse;
        }
    }
    true
}

fn low_complexity(mut key: u64, k: usize) -> bool {
    let mut counts = [0; 4];
    for _ in 0..k {
        counts[(key & 3) as usize] += 1;
        key >>= 2;
    }
    counts.into_iter().any(|count| count * 5 >= 4 * k)
}

fn set_bits(mut bits: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if bits == 0 {
            return None;
        }
        let index = bits.trailing_zeros() as usize;
        bits &= bits - 1;
        Some(index)
    })
}


fn verify_linked(
    read: &[u8],
    variant: &[u8],
    pair: AnchorPair,
    limit: usize,
) -> Option<(usize, usize, usize)> {
    let start = pair.left.read_pos.checked_sub(pair.left.offset)?;
    let end = start + variant.len();
    let window = read.get(start..end)?;
    let edits = window
        .iter()
        .zip(variant)
        .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
        .take(limit + 1)
        .count();
    (edits <= limit).then_some((start, end, edits))
}

fn verify_gapped(
    read: &[u8],
    variant: &[u8],
    pair: AnchorPair,
    k: usize,
    limit: usize,
) -> Option<(usize, usize, usize)> {
    let left = pair.left;
    let right = pair.right;
    // Both anchor words already match exactly. The middle must end at the
    // second anchor; the outer alignments may end within the edit band.
    let (middle_edits, _) = edit_prefix(
        &variant[left.offset + k..right.offset],
        &read[left.read_pos + k..right.read_pos],
        limit,
        false,
        true,
    )?;
    let before = &variant[..left.offset];
    let prefix_start = left.read_pos.saturating_sub(before.len() + limit - middle_edits);
    let (prefix_edits, prefix_bases) = edit_prefix(
        before,
        &read[prefix_start..left.read_pos],
        limit - middle_edits,
        true,
        false,
    )?;
    let suffix_template = &variant[right.offset + k..];
    let suffix_start = right.read_pos + k;
    let remaining = limit - middle_edits - prefix_edits;
    let suffix_end = read.len().min(suffix_start + suffix_template.len() + remaining);
    let (suffix_edits, suffix_bases) = edit_prefix(
        suffix_template,
        &read[suffix_start..suffix_end],
        remaining,
        false,
        false,
    )?;
    Some((
        left.read_pos - prefix_bases,
        suffix_start + suffix_bases,
        middle_edits + prefix_edits + suffix_edits,
    ))
}

/// Banded edit distance against a read prefix. Both sequences may be traversed
/// from the other end to pin a right anchor without copying the read slice.
fn edit_prefix(
    template: &[u8],
    read: &[u8],
    limit: usize,
    reverse: bool,
    exact_end: bool,
) -> Option<(usize, usize)> {
    const INF: u8 = u8::MAX;
    let n = template.len();
    let m = read.len();
    if m < n.saturating_sub(limit) || (exact_end && m > n + limit) {
        return None;
    }
    if m >= n && (!exact_end || m == n) {
        let exact = if reverse { &read[m - n..] } else { &read[..n] };
        if template.eq_ignore_ascii_case(exact) {
            return Some((0, n));
        }
    }
    debug_assert!(m <= MAX_MARKER_LEN + MAX_EDIT);
    let mut prev = [INF; MAX_MARKER_LEN + MAX_EDIT + 2];
    let mut curr = prev;
    for (j, item) in prev.iter_mut().enumerate().take(m.min(limit) + 1) {
        *item = j as u8;
    }
    for i in 1..=n {
        let lo = i.saturating_sub(limit).max(1);
        let hi = (i + limit).min(m);
        curr[lo - 1] = if lo == 1 && i <= limit { i as u8 } else { INF };
        curr[hi + 1] = INF;
        let a = template[if reverse { n - i } else { i - 1 }];
        let mut best = curr[lo - 1];
        for j in lo..=hi {
            let b = read[if reverse { m - j } else { j - 1 }];
            let substitution = u8::from(!a.eq_ignore_ascii_case(&b));
            curr[j] = prev[j - 1]
                .saturating_add(substitution)
                .min(prev[j].saturating_add(1))
                .min(curr[j - 1].saturating_add(1));
            best = best.min(curr[j]);
        }
        if usize::from(best) > limit {
            return None;
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    let end = if exact_end {
        m
    } else {
        (n.saturating_sub(limit)..=(n + limit).min(m))
            .min_by_key(|&j| (prev[j], j.abs_diff(n), j))?
    };
    let edits = usize::from(prev[end]);
    (edits <= limit).then_some((edits, end))
}

#[cfg(test)]
mod tests {
    use super::*;

    const SEQ: &[u8] = b"GATCTACGAAGTATCGTCCTGTACTGATCACA";

    fn marker(id: &str, target: &str, role: Role) -> Marker {
        Marker {
            id: id.into(),
            target: target.into(),
            family: id.into(),
            role,
            variants: vec![SEQ.to_vec()],
        }
    }

    #[test]
    fn detects_the_reverse_strand_at_original_read_coordinates() {
        let detector = Detector::new(
            vec![marker("orf", "mitochondrion", Role::Seed)],
            Profile::Short,
            Method::Exact,
            7,
        ).unwrap();
        let read = [b"NC".as_slice(), &revcomp(SEQ), b"TNN"].concat();
        let out = detector.detect(&read);
        assert_eq!(out.target.as_deref(), Some("mitochondrion"));
        let hit = &out.hits[0];
        assert_eq!((hit.start, hit.end, hit.strand), (2, 2 + SEQ.len(), '-'));
    }

    #[test]
    fn a_collinear_insertion_needs_gapped_verification() {
        let read = [&SEQ[..15], b"GGG", &SEQ[15..]].concat();
        let detector = |method| Detector::new(
            vec![marker("orf", "mitochondrion", Role::Seed)],
            Profile::Ont,
            method,
            7,
        ).unwrap();
        let exact = detector(Method::Exact).detect(&read);
        assert!(exact.target.is_none());
        let gapped = detector(Method::Gapped).detect(&read);
        assert_eq!(gapped.target.as_deref(), Some("mitochondrion"));
        assert_eq!((gapped.hits[0].start, gapped.hits[0].end, gapped.hits[0].edits), (0, read.len(), 3));
    }

    #[test]
    fn another_positive_can_assign_the_read_without_unvetoing_the_decoy_overlap() {
        let clean = b"CTGGGTATAACAGCTCGTAACCCTTCATCTG";
        let detector = Detector::new(
            vec![
                marker("orf", "mitochondrion", Role::Seed),
                marker("insert", "nucleus", Role::Decoy),
                Marker {
                    variants: vec![clean.to_vec()],
                    ..marker("clean", "mitochondrion", Role::Seed)
                },
            ],
            Profile::Hifi,
            Method::Exact,
            7,
        ).unwrap();
        let read = [SEQ, b"NNNN", clean].concat();
        let out = detector.detect(&read);
        assert_eq!(out.target.as_deref(), Some("mitochondrion"));
        let blocked = out.hits.iter().find(|hit| hit.marker_id == "orf").unwrap();
        let allowed = out.hits.iter().find(|hit| hit.marker_id == "clean").unwrap();
        assert!(!is_unvetoed_seed(blocked, &out.hits));
        assert!(is_unvetoed_seed(allowed, &out.hits));
    }

    #[test]
    fn a_tied_overlapping_decoy_cannot_be_used_as_an_assigned_seed() {
        let detector = Detector::new(
            vec![
                marker("orf", "mitochondrion", Role::Seed),
                marker("insert", "nucleus", Role::Decoy),
            ],
            Profile::Hifi,
            Method::Linked,
            7,
        ).unwrap();
        let out = detector.detect(SEQ);
        assert!(out.hits.iter().any(|h| h.role == Role::Seed));
        assert!(out.hits.iter().any(|h| h.role == Role::Decoy));
        assert!(out.target.is_none());
    }
}
