//! One HiFi rescue from the original recruited pools, after plastid assembly.
//! Plastid negative evidence includes delivered molecules, bait, deep unitigs and pool coverage.

use crate::evidence::{flip, revcomp, Graph, Oriented};
use crate::kmer::CanonicalKmers;
use crate::recruit::{for_each_rec, read_batches, sample_name, write_rec};
use anyhow::Result;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;
use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::fs::{self, File};
use sha2::{Digest, Sha256};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

pub(crate) const K: usize = 21;
const TIP_BP: usize = crate::tip_rescue::TIP_WINDOW;
const ANCHOR_BP: usize = 1_000;
const MIN_EXTENSION_BP: usize = 200;
// Independent original records. Legacy (mt-specific anchor) junctions keep the absolute floor
// of open-end rescue. MTPT junctions rest on a plastid-like suffix that a recent NUMT can also
// hold exactly, so they need `mtpt_min_reads` as well: `mtpt_min_reads(nuclear_depth)`, the
// rule of `tip_rescue::collect` (more reads than `SUPPORT_NUCLEAR_FOLD` times the nuclear depth).
const MIN_READS: usize = crate::tip_rescue::MIN_SUPPORT as usize;

/// Reads an MTPT junction needs: `MIN_READS`, and with a known nuclear depth more than
/// `tip_rescue::SUPPORT_NUCLEAR_FOLD` times it, as open-end rescue asks of a new k-mer.
pub(crate) fn mtpt_min_reads(nuclear_depth: Option<f64>) -> usize {
    nuclear_depth.map_or(MIN_READS, |d| {
        MIN_READS.max((crate::tip_rescue::SUPPORT_NUCLEAR_FOLD * d).floor() as usize + 1)
    })
}
// Bridge small HiFi errors; longer interruptions cannot count as one exclusive block.
const MAX_ANCHOR_GAP: usize = 50;
const END_SLOP: usize = 50;
const DIAGONAL_BIN: isize = 64;
const MAX_WORD_PLACEMENTS: usize = 32;
// Count the whole proximal path, not words on a downstream repeat.
const PATH_BP: usize = MIN_EXTENSION_BP;
// Whole records include the anchored flank as well as the missing sequence.
const WHOLE_READ_OVERHEAD: f64 = 2.0;
const MIN_RETAINED_MT_SHARE: f64 = 0.99;
const MTPT_MARKERS: usize = 3;
// One substitution changes the K words that overlap it; markers at least K apart
// therefore come from different differing sites.
const MTPT_MARKER_SPACING: usize = K;
// A segment whose words are mostly in the representatives already (a minor
// configuration's junction) is not missing sequence.
const UNPLACED_MAX_REPRESENTED: f64 = 0.9;
const MTPT_MARKER_SPAN: usize = 200;
const MTPT_SHARED_PERCENT: usize = 80;
const MTPT_ANCHOR_STEP: usize = 500;
const MTPT_MAX_ANCHOR_BP: usize = 2_000;
pub(crate) const MIN_UNPLACED_SEGMENT_BP: usize = 1_000;

pub(crate) type Words = FxHashSet<u64>;
type Junction = (usize, [u8; PATH_BP]); // oriented graph end, proximal outward path

/// The plastid's 21-mers from the plastid reads a mitochondrion-only run recruits beside the
/// mitochondrion (`recruit/plastid.fastq`), for the component filter when no plastid was
/// assembled (`components::run_with_other`). A word counts once per read; the words kept are
/// those in at least a quarter of the reads at the typical word (and `MIN_READS`), so the
/// mitochondrial flanks of MTPT reads that came along at the mitochondrion's far lower depth
/// stay out. Carex laevigata (`run hifi --organelle mitochondrion`, freeze-1124-v8): without the
/// plastid's words a 176,829 bp MTPT-rich mitochondrial component was removed as
/// "other_organelle_copy" and the run covered 0.93 of the reference.
/// At most `PLASTID_READ_WORDS_MAX_BASES` are read, which bounds the word table whatever the
/// recruitment kept (`--recruit-max-bases`).
pub(crate) fn plastid_read_words(path: &std::path::Path) -> Result<Words> {
    if fs::metadata(path)?.len() == 0 {
        return Ok(Words::default());
    }
    let (batches, reader) = read_batches(&[path.to_path_buf()]);
    let mut counter = ReadWordCounter::default();
    for batch in &batches {
        if !counter.add(&batch) {
            break;
        }
    }
    // a dropped receiver stops the readers without an error (`recruit::read_batches`)
    drop(batches);
    reader.join().expect("plastid read reader panicked")?;
    Ok(counter.solid())
}

/// Bases of plastid reads `plastid_read_words` reads at most: 50 Mb is over 300x of a 150 kb
/// plastome, and a word table of at most 50 M words (HiFi plastid reads hold a few hundred
/// thousand distinct ones).
pub(crate) const PLASTID_READ_WORDS_MAX_BASES: u64 = 50_000_000;

/// Per-read word counts for `plastid_read_words`.
#[derive(Default)]
struct ReadWordCounter {
    counts: FxHashMap<u64, u32>,
    bases: u64,
}

impl ReadWordCounter {
    /// Counts a batch; false once `PLASTID_READ_WORDS_MAX_BASES` are counted.
    fn add(&mut self, batch: &[crate::recruit::Rec]) -> bool {
        let per_read: Vec<Vec<u64>> = batch.par_iter().map(|r| {
            let mut w: Vec<_> = CanonicalKmers::new(&r.seq, K).map(|(_, km)| km).collect();
            w.sort_unstable();
            w.dedup();
            w
        }).collect();
        for (r, w) in batch.iter().zip(per_read) {
            if self.bases >= PLASTID_READ_WORDS_MAX_BASES {
                return false;
            }
            self.bases += r.seq.len() as u64;
            for km in w {
                let c = self.counts.entry(km).or_insert(0);
                *c = c.saturating_add(1);
            }
        }
        self.bases < PLASTID_READ_WORDS_MAX_BASES
    }

    /// The words in at least a quarter of the reads at the typical solid word (`MIN_READS` at
    /// least); none when no word reaches `MIN_READS`.
    fn solid(self) -> Words {
        let minimum = MIN_READS as u32;
        let cutoff = match solid_word_cutoff(self.counts.values().copied(), minimum) {
            Some(c) => c,
            None => return Words::default(),
        };
        self.counts.into_iter().filter(|&(_, c)| c >= cutoff).map(|(k, _)| k).collect()
    }
}

/// The read count a word needs in `ReadWordCounter::solid`: a quarter of the median count of the
/// words seen in at least `minimum` reads, and `minimum` at least; `None` when no word is.
fn solid_word_cutoff(counts: impl Iterator<Item = u32>, minimum: u32) -> Option<u32> {
    let mut solid: Vec<u32> = counts.filter(|&c| c >= minimum).collect();
    if solid.is_empty() {
        return None;
    }
    let mid = solid.len() / 2;
    let typical = *solid.select_nth_unstable(mid).1;
    Some((typical / 4).max(minimum))
}

pub(crate) fn plastid_words(molecules: &[(String, Vec<u8>)]) -> Words {
    let mut words = Words::default();
    for (header, seq) in molecules {
        words.extend(CanonicalKmers::new(seq, K).map(|(_, k)| k));
        if seq.len() >= K && header.split_whitespace().any(|field| field == "circular=true") {
            let seam = [&seq[seq.len() - (K - 1)..], &seq[..K - 1]].concat();
            words.extend(CanonicalKmers::new(&seam, K).map(|(_, k)| k));
        }
    }
    words
}

/// Calibrate against the delivered plastid in the same undownsampled pool. Count
/// a word at most once per read. Shallow carryover must not mask true mt flanks.
pub(crate) fn mask_plastid_pool(
    graph: &Graph, ends: &[Oriented], blocked: &mut Words, bait: &Words,
    calibration: &Words, pool: &Path,
) -> Result<()> {
    let tips = Tips::with_mode(graph, ends, blocked, true);
    if tips.words.is_empty() && tips.mtpt.is_empty() { return Ok(()); }
    if fs::metadata(pool)?.len() == 0 {
        blocked.extend(bait.iter().copied());
        return Ok(());
    }
    let mut depths: FxHashMap<_, u32> = tips.words.into_keys().chain(tips.calibration_words)
        .filter(|k| !blocked.contains(k)).chain(calibration.iter().copied())
        .map(|k| (k, 0)).collect();
    let (batches, reader) = read_batches(&[pool.to_path_buf()]);
    for batch in batches {
        let hits: Vec<_> = batch.par_iter().map(|r| {
            let mut words: Vec<_> = CanonicalKmers::new(&r.seq, K).map(|(_, km)| km)
                .filter(|km| depths.contains_key(km)).collect();
            words.sort_unstable();
            words.dedup();
            words
        }).collect();
        for words in hits {
            for km in words {
                let d = depths.get_mut(&km).expect("counting indexed plastid-pool words");
                *d = d.saturating_add(1);
            }
        }
    }
    reader.join().expect("plastid pool reader panicked")?;
    let mut reference: Vec<_> = calibration.iter().map(|km| depths[km]).collect();
    let mid = reference.len() / 2;
    let typical = if reference.is_empty() { 0 } else { *reference.select_nth_unstable(mid).1 };
    let minimum = MIN_READS as u32;
    let pool_cutoff = (typical / 2).max(minimum);
    let bait_cutoff = ((typical as f64 * crate::bait::SEED_PEAK_FRACTION) as u32).max(minimum);
    // Multi-target seed construction can label genuine mt sequence as plastid bait.
    // Bait plus plastid-pool coverage is stronger evidence than the pool alone;
    // use a lower cutoff, and do not discount the bait when depth is uncalibrated.
    blocked.extend(depths.into_iter().filter_map(|(km, d)| {
        let in_bait = bait.contains(&km);
        let veto = d >= pool_cutoff || (in_bait && (typical < minimum || d >= bait_cutoff));
        veto.then_some(km)
    }));
    Ok(())
}

/// Thin the reference-depth calibration, but test every tip word.
pub(crate) fn pool_calibration(molecules: &[(String, Vec<u8>)]) -> Words {
    molecules.iter().flat_map(|(_, seq)| CanonicalKmers::new(seq, K).step_by(127))
        .map(|(_, k)| k).collect()
}

/// Whether any open end is an MTPT candidate (a plastid-like tip with spaced mitochondrial
/// variants): without one an MTPT-only round has nothing to collect.
pub(crate) fn has_mtpt_tips(g: &Graph, open_ends: &[Oriented], plastid: &Words) -> bool {
    !Tips::with_mode(g, open_ends, plastid, false).mtpt.is_empty()
}

/// Only physical graph ends. A linear representative can stop at an existing
/// continuation because of phasing or copy choice; that is not an absent flank.
pub(crate) fn ends(g: &Graph) -> Vec<Oriented> {
    let mut outgoing = vec![[false; 2]; g.seqs.len()];
    for &(from, to) in &g.links {
        outgoing[from.0][usize::from(from.1)] = true;
        outgoing[to.0][usize::from(!to.1)] = true;
    }
    let mut ends = std::collections::BTreeSet::new();
    for (i, directions) in outgoing.into_iter().enumerate() {
        for (j, linked) in directions.into_iter().enumerate() {
            if !linked { ends.insert((i, j != 0)); }
        }
    }
    ends.into_iter().collect()
}

#[derive(Clone, Copy)]
struct Placement { end: usize, pos: usize, strand: bool, exclusive: bool }

struct MtptTip {
    end: usize,
    strand: bool,
    suffix: Vec<u8>,
}

struct Tips {
    lengths: Vec<usize>,
    words: FxHashMap<u64, Vec<Placement>>,
    mtpt: FxHashMap<u64, Vec<MtptTip>>,
    calibration_words: Words,
}

// The tip is assembled, so these variants have read support. Markers are taken
// at least K apart, so each comes from a different differing site: three sites
// spread over >= MTPT_MARKER_SPAN bp, never one or two.
pub(crate) fn diagnostic_markers(seq: &[u8], plastid: &Words) -> bool {
    let mut words = Words::default();
    let mut first = 0;
    let mut last = None;
    for (pos, key) in CanonicalKmers::new(seq, K) {
        if plastid.contains(&key) || last.is_some_and(|p| pos - p < MTPT_MARKER_SPACING) {
            continue;
        }
        if words.insert(key) {
            if last.is_none() { first = pos; }
            last = Some(pos);
            if words.len() >= MTPT_MARKERS && pos - first >= MTPT_MARKER_SPAN {
                return true;
            }
        }
    }
    false
}

pub(crate) fn mostly_plastid(seq: &[u8], plastid: &Words) -> bool {
    let mut total = 0;
    let mut shared = 0;
    for (_, key) in CanonicalKmers::new(seq, K) {
        total += 1;
        shared += usize::from(plastid.contains(&key));
    }
    total > 0 && shared * 100 >= total * MTPT_SHARED_PERCENT
}

impl Tips {
    #[cfg(test)]
    fn new(g: &Graph, open_ends: &[Oriented], plastid: &Words) -> Self {
        Self::build(g, open_ends, plastid, true, false)
    }

    fn with_mode(g: &Graph, open_ends: &[Oriented], plastid: &Words, legacy: bool) -> Self {
        Self::build(g, open_ends, plastid, legacy, true)
    }

    fn build(g: &Graph, open_ends: &[Oriented], plastid: &Words, legacy: bool, mtpt: bool) -> Self {
        let mut tips = Self { lengths: vec![0; open_ends.len()], words: FxHashMap::default(),
            mtpt: FxHashMap::default(), calibration_words: Words::default() };

        for (end, &(node, forward)) in open_ends.iter().enumerate() {
            let seq = &g.seqs[node];
            let n = seq.len().min(TIP_BP);
            if n < ANCHOR_BP { continue; }
            let reverse;
            let tip = if forward { &seq[seq.len() - n..] } else { reverse = revcomp(&seq[..n]); &reverse };
            let candidate = (mtpt && mostly_plastid(&tip[n - ANCHOR_BP..], plastid)).then(|| {
                (ANCHOR_BP..=n.min(MTPT_MAX_ANCHOR_BP)).step_by(MTPT_ANCHOR_STEP)
                    .map(|length| &tip[n - length..]).find(|seq| diagnostic_markers(seq, plastid))
            }).flatten();
            if let Some(suffix) = candidate {
                let mut terminal = CanonicalKmers::new(&suffix[suffix.len() - K..], K);
                if let Some((_, key, strand)) = terminal.next_oriented() {
                    tips.mtpt.entry(key).or_default().push(MtptTip { end, strand, suffix: suffix.to_vec() });
                    tips.calibration_words.extend(CanonicalKmers::new(suffix, K).map(|(_, key)| key));
                }
            }
            if !legacy || !has_anchor(tip, |k| !plastid.contains(&k)) { continue; }
            tips.lengths[end] = n;
            let mut it = CanonicalKmers::new(tip, K);
            while let Some((pos, key, strand)) = it.next_oriented() {
                let hits = tips.words.entry(key).or_default();
                if hits.len() <= MAX_WORD_PLACEMENTS {
                    hits.push(Placement { end, pos, strand, exclusive: !plastid.contains(&key) });
                }
            }
        }
        tips.words.retain(|_, p| p.len() <= MAX_WORD_PLACEMENTS);
        tips
    }

    fn crossings(&self, seq: &[u8]) -> Vec<Crossing> {
        let mut bands = FxHashMap::<_, Vec<(usize, Placement)>>::default();
        let mut crossings = Vec::new();
        let mut it = CanonicalKmers::new(seq, K);
        while let Some((q, key, strand)) = it.next_oriented() {
            if let Some(ends) = self.mtpt.get(&key) {
                for tip in ends {
                    let same = strand == tip.strand;
                    let boundary = if same { q + K } else { seq.len() - q };
                    let n = tip.suffix.len();
                    if boundary < n || seq.len() - boundary < PATH_BP { continue; }
                    let matches = if same {
                        &seq[boundary - n..boundary] == tip.suffix.as_slice()
                    } else {
                        let start = seq.len() - boundary;
                        seq[start..start + n].iter().rev().zip(&tip.suffix)
                            .all(|(&read, &target)| matches!((read, target), (b'A', b'T') | (b'T', b'A') | (b'C', b'G') | (b'G', b'C')))
                    };
                    if matches {
                        // Exact agreement includes every diagnostic site, not just
                        // the seed at the boundary. Pure donor reads fail this check.
                        if let Some(c) = crossing(seq, tip.end, same, boundary, true) { crossings.push(c); }
                    }
                }
            }
            let Some(hits) = self.words.get(&key) else { continue };
            for &p in hits {
                let same = strand == p.strand;
                let q = if same { q } else { seq.len() - q - K };
                let boundary = q + self.lengths[p.end] - p.pos;
                if boundary + MIN_EXTENSION_BP > seq.len() { continue; }
                let d = q as isize - p.pos as isize;
                // Offset bands avoid splitting a placement across a bin boundary.
                for shift in [0, DIAGONAL_BIN / 2] {
                    let band = (d + shift).div_euclid(DIAGONAL_BIN);
                    bands.entry((p.end, same, shift, band)).or_default().push((q, p));
                }
            }
        }
        let mut best = FxHashMap::<(usize, bool), (usize, usize)>::default();
        for ((end, same, _, _), mut hits) in bands {
            if !same { hits.reverse(); }
            let Some(key) = crossing_boundary(&hits, self.lengths[end]) else { continue };
            best.entry((end, same)).and_modify(|x| *x = (*x).max(key)).or_insert(key);
        }
        for ((end, same), (_, boundary)) in best {
            if let Some(c) = crossing(seq, end, same, boundary, false) { crossings.push(c); }
        }
        crossings.sort_unstable_by_key(|c| (c.key, Reverse(c.extension), !c.mtpt));
        crossings
    }
}

// The anchor must span a kilobase in both the read and the oriented tip.
struct Anchor(Option<(usize, usize, usize, usize)>);
impl Anchor {
    fn push(&mut self, q: usize, t: usize, exclusive: bool) -> bool {
        if !exclusive { self.0 = None; return false; }
        let first = match self.0 {
            Some((a, b, last_q, last_t)) if q <= last_q + K + MAX_ANCHOR_GAP
                && t <= last_t + K + MAX_ANCHOR_GAP => (a, b),
            _ => (q, t),
        };
        self.0 = Some((first.0, first.1, q, t));
        q + K - first.0 >= ANCHOR_BP && t + K - first.1 >= ANCHOR_BP
    }
}

fn has_anchor(seq: &[u8], mut exclusive: impl FnMut(u64) -> bool) -> bool {
    let mut anchor = Anchor(None);
    CanonicalKmers::new(seq, K).any(|(i, k)| anchor.push(i, i, exclusive(k)))
}

fn crossing_boundary(hits: &[(usize, Placement)], tip_len: usize) -> Option<(usize, usize)> {
    let mut anchor = Anchor(None);
    let mut supported = false;
    let mut last: Option<(usize, usize)> = None;
    let mut best = None;
    for &(q, p) in hits {
        if let Some((prev_q, prev_t)) = last {
            if q <= prev_q || p.pos <= prev_t { continue; }
            if q > prev_q + K + MAX_ANCHOR_GAP || p.pos > prev_t + K + MAX_ANCHOR_GAP {
                anchor = Anchor(None);
                supported = false;
            }
        }
        last = Some((q, p.pos));
        supported |= anchor.push(q, p.pos, p.exclusive);
        if supported && p.pos + K + END_SLOP >= tip_len {
            best = best.max(Some((p.pos, q + tip_len - p.pos)));
        }
    }
    best
}

struct Crossing { key: Junction, extension: usize, mtpt: bool }

fn crossing(seq: &[u8], end: usize, same: bool, boundary: usize, mtpt: bool) -> Option<Crossing> {
    let available = seq.len() - boundary;
    let reverse;
    let outward = if same { &seq[boundary..boundary + PATH_BP] } else {
        reverse = revcomp(&seq[available - PATH_BP..available]);
        &reverse
    };
    outward.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')).then(|| Crossing {
        key: (end, outward.try_into().unwrap()), extension: available, mtpt,
    })
}
struct Candidate {
    pool: usize,
    row: usize,
    len: usize,
    name: Vec<u8>,
    digest: [u8; 32],
    crossings: Vec<Crossing>,
}

impl Candidate {
    fn extension(&self) -> usize {
        self.crossings.iter().map(|h| h.extension).max().unwrap_or(0)
    }
}


fn is_zero_ends(n: &usize) -> bool { *n == 0 }

#[derive(Debug, Default, Serialize)]
pub(crate) struct Report {
    pub open_ends: usize,
    pub anchored_reads: usize,
    pub supported_reads: usize,
    pub supported_ends: usize,
    pub reads: usize,
    pub bases: u64,
    pub cap_bases: u64,
    pub missing_bp_estimate: usize,
    /// Written only for a selection with MTPT ends, so runs without one keep their audit as it was.
    #[serde(skip_serializing_if = "is_zero_ends")]
    pub mtpt_supported_ends: usize,
    /// The read floor those MTPT ends had to reach (`mtpt_min_reads`); with MTPT ends only.
    #[serde(rename = "mtpt_min_reads", skip_serializing_if = "Option::is_none")]
    pub mtpt_min_reads_used: Option<usize>,
    #[serde(skip)]
    mtpt_only: bool,
    #[serde(skip)]
    mtpt_min_reads: usize,
    #[serde(skip)]
    supported_junctions: FxHashSet<Junction>,
}

type PathVotes = Vec<usize>;

/// Fund a group atomically. A read crossing both ends is charged only once.
fn fund_paths(
    paths: &[(Junction, PathVotes)], ext: &BTreeMap<usize, usize>, candidates: &[Candidate],
    chosen: &mut FxHashSet<usize>, room: &mut u64,
) {
    let mut eligible = FxHashSet::default();
    for (_, votes) in paths {
        let need = MIN_READS.saturating_sub(votes.iter().filter(|i| chosen.contains(*i)).count());
        let mut missing: Vec<_> = votes.iter().copied().filter(|i| !chosen.contains(i)).collect();
        let cost = |ids: &[usize]| ids.iter().map(|&i| candidates[i].len as u64).sum::<u64>();
        if cost(&missing[..need]) > *room {
            // Try the cheapest quorum if the top ranked reads do not fit.
            missing.sort_unstable_by_key(|&i| (candidates[i].len, Reverse(ext[&i]), i));
        }
        let seed = &missing[..need];
        let cost = cost(seed);
        if cost <= *room {
            chosen.extend(seed.iter().copied());
            *room -= cost;
            eligible.extend(votes.iter().copied());
        }
    }
    let mut ranked: Vec<_> = eligible.into_iter().collect();
    ranked.sort_unstable_by_key(|i| (Reverse(ext[i]), *i));
    for i in ranked {
        let len = candidates[i].len as u64;
        if len <= *room && chosen.insert(i) { *room -= len; }
    }
}

fn select<'a>(candidates: &'a [Candidate], depth: f64, recruited_bases: u64, report: &mut Report) -> Vec<&'a Candidate> {
    let mut votes = BTreeMap::<Junction, PathVotes>::new();
    for (i, c) in candidates.iter().enumerate() {
        for k in c.crossings.iter().map(|hit| hit.key).collect::<FxHashSet<_>>() {
            votes.entry(k).or_default().push(i);
        }
    }
    // A junction stands on MIN_READS reads anchored in mt-specific sequence, or, when its reads
    // are anchored by an MTPT suffix only, on `mtpt_min_reads` of them.
    let mtpt_floor = report.mtpt_min_reads.max(MIN_READS);
    let mut anchored = FxHashMap::<Junction, usize>::default();
    for c in candidates {
        for k in c.crossings.iter().filter(|hit| !hit.mtpt).map(|hit| hit.key).collect::<FxHashSet<_>>() {
            *anchored.entry(k).or_default() += 1;
        }
    }
    votes.retain(|k, ids| {
        anchored.get(k).is_some_and(|&n| n >= MIN_READS) || ids.len() >= mtpt_floor
    });
    let mut mtpt_pool_votes = FxHashMap::<Junction, usize>::default();
    for c in candidates {
        for k in c.crossings.iter().filter(|hit| hit.mtpt).map(|hit| hit.key).collect::<FxHashSet<_>>() {
            *mtpt_pool_votes.entry(k).or_default() += 1;
        }
    }
    let mut by_end = (0..report.open_ends).map(|_| Vec::new()).collect::<Vec<_>>();
    let mut extensions = vec![BTreeMap::<usize, usize>::new(); report.open_ends];
    let mut supported = FxHashSet::default();
    for (key, ids) in votes {
        for &i in &ids {
            supported.insert(i);
            let ext = candidates[i].crossings.iter().filter(|c| c.key == key).map(|c| c.extension).max().unwrap();
            extensions[key.0].entry(i).and_modify(|e| *e = (*e).max(ext)).or_insert(ext);
        }
        by_end[key.0].push((key, ids));
    }
    report.supported_reads = supported.len();
    let mut ends: Vec<_> = by_end.into_iter().zip(extensions).filter_map(|(mut paths, ext)| {
        if paths.is_empty() { return None; }
        paths.sort_by_key(|(key, ids)| (Reverse(ids.len()), *key));
        for (_, ids) in &mut paths { ids.sort_unstable_by_key(|i| (Reverse(ext[i]), *i)); }
        let mut lengths: Vec<_> = ext.values().copied().collect();
        let median = *lengths.select_nth_unstable(ext.len() / 2).1;
        Some((median, paths, ext))
    }).collect();
    // Stable within equal support: graph ends are already ordered.
    ends.sort_by_key(|(median, _, ext)| (Reverse(ext.len()), Reverse(*median)));
    report.missing_bp_estimate = ends.iter().map(|(median, _, _)| median).sum();
    report.cap_bases = ((depth * report.missing_bp_estimate as f64 * WHOLE_READ_OVERHEAD) as u64)
        .min((recruited_bases as f64 * crate::tip_rescue::MAX_SHARE) as u64);
    let mut chosen = FxHashSet::default();
    let mut available = report.cap_bases;
    for (median, paths, ext) in &ends {
        let share = (u128::from(report.cap_bases) * *median as u128 / report.missing_bp_estimate as u128) as u64;
        let mut room = share;
        fund_paths(paths, ext, candidates, &mut chosen, &mut room);
        available -= share - room;
    }
    // Reallocate unspent shares deterministically, without buying partial quorums.
    for (_, paths, ext) in &ends { fund_paths(paths, ext, candidates, &mut chosen, &mut available); }
    for (_, paths, _) in ends {
        for (key, ids) in paths {
            if ids.iter().filter(|i| chosen.contains(*i)).count() >= MIN_READS {
                report.supported_junctions.insert(key);
            }
        }
    }
    report.supported_ends = report.supported_junctions.iter().map(|k| k.0).collect::<FxHashSet<_>>().len();
    let selected: Vec<_> = candidates.iter().enumerate()
        .filter_map(|(i, c)| chosen.contains(&i).then_some(c)).collect();
    let mut mtpt_votes = FxHashMap::<_, usize>::default();
    for c in &selected {
        for key in c.crossings.iter().filter(|h| h.mtpt).map(|h| h.key).collect::<FxHashSet<_>>() {
            *mtpt_votes.entry(key).or_default() += 1;
        }
    }
    report.mtpt_supported_ends = mtpt_votes.into_iter().filter_map(|(key, count)| {
        // the pool holds `mtpt_floor` such reads; the budget may have taken fewer of them
        (count >= MIN_READS && mtpt_pool_votes.get(&key).is_some_and(|&n| n >= mtpt_floor)).then_some(key.0)
    }).collect::<FxHashSet<_>>().len();
    report.mtpt_min_reads_used = (report.mtpt_supported_ends > 0).then_some(mtpt_floor);
    report.reads = selected.len();
    report.bases = selected.iter().map(|c| c.len as u64).sum();
    selected
}

pub(crate) fn collect(
    graph: &Graph, open_ends: &[Oriented], plastid: &Words, pools: &[PathBuf],
    baseline: &[PathBuf], depth: f64, recruited_bases: u64, out: &Path, mtpt_only: bool,
    mtpt_min_reads: usize,
) -> Result<Report> {
    let mut report = Report { open_ends: open_ends.len(), mtpt_only, mtpt_min_reads, ..Report::default() };
    let tips = Tips::with_mode(graph, open_ends, plastid, !mtpt_only);
    if tips.words.is_empty() && tips.mtpt.is_empty() { return Ok(report); }
    let mut seen = FxHashSet::default();
    for path in baseline {
        for_each_rec(path, |r| { seen.insert(sample_name(&r.id, true).to_vec()); })?;
    }
    let mut candidates = Vec::new();
    for (pool, path) in pools.iter().enumerate() {
        if fs::metadata(path)?.len() == 0 { continue; }
        let (batches, reader) = read_batches(std::slice::from_ref(path));
        let mut offset = 0;
        for batch in batches {
            let matches: Vec<_> = batch.par_iter().map(|r| {
                if seen.contains(sample_name(&r.id, true)) { Vec::new() } else { tips.crossings(&r.seq) }
            }).collect();
            for (i, (r, crossings)) in batch.iter().zip(matches).enumerate() {
                if !crossings.is_empty() {
                    let mut digest = Sha256::new();
                    digest.update(&r.seq);
                    digest.update([0]);
                    digest.update(&r.id);
                    if let Some(q) = &r.qual { digest.update(q); }
                    candidates.push(Candidate {
                        pool, row: offset + i, len: r.seq.len(),
                        name: sample_name(&r.id, true).to_vec(), digest: digest.finalize().into(), crossings,
                    });
                }
            }
            offset += batch.len();
        }
        reader.join().expect("add-back pool reader panicked")?;
    }
    candidates.sort_unstable_by(|a, b| {
        a.name.cmp(&b.name).then_with(|| b.extension().cmp(&a.extension()))
            .then_with(|| a.digest.cmp(&b.digest)).then_with(|| a.pool.cmp(&b.pool))
    });
    candidates.dedup_by(|a, b| a.name == b.name);
    report.anchored_reads = candidates.len();
    let selected = select(&candidates, depth, recruited_bases, &mut report);
    if selected.is_empty() { return Ok(report); }
    let mut rows = vec![FxHashMap::default(); pools.len()];
    for (i, c) in selected.iter().enumerate() { rows[c.pool].insert(c.row, i); }
    let mut records = Vec::with_capacity(selected.len());
    for (path, rows) in pools.iter().zip(rows) {
        if rows.is_empty() { continue; }
        let mut index = 0;
        for_each_rec(path, |r| {
            if let Some(&i) = rows.get(&index) { records.push((i, r)); }
            index += 1;
        })?;
    }
    anyhow::ensure!(records.len() == selected.len(), "add-back pools changed between passes");
    records.sort_unstable_by_key(|(i, _)| *i);
    let mut writer = BufWriter::new(File::create(out)?);
    let mut audit = BufWriter::new(File::create(out.with_extension("tsv"))?);
    writeln!(audit, "read_id	pool	read_bp	physical_ends")?;
    for (i, r) in records {
        let c = selected[i];
        let ends = c.crossings.iter().filter(|h| report.supported_junctions.contains(&h.key))
            .map(|h| graph.label(open_ends[h.key.0])).collect::<std::collections::BTreeSet<_>>();
        write_rec(&mut writer, &r)?;
        writeln!(audit, "{}	{}	{}	{}", String::from_utf8_lossy(&c.name), pools[c.pool].display(),
            c.len, ends.into_iter().collect::<Vec<_>>().join(","))?;
    }
    writer.flush()?;
    audit.flush()?;
    Ok(report)
}

/// A guard for graph cleaning and terminal replacement, backed by original,
/// deduplicated read records. A shared sequence by itself is never a witness.
pub(crate) struct MtptReadSupport<'a> {
    pub plastid: &'a Words,
    pub reads: &'a [PathBuf],
    pub original_mito_tips: bool,
    cache: std::cell::RefCell<FxHashMap<Vec<u8>, bool>>,
}

impl<'a> MtptReadSupport<'a> {
    pub fn new(plastid: &'a Words, reads: &'a [PathBuf]) -> Self {
        Self { plastid, reads, original_mito_tips: false, cache: Default::default() }
    }

    pub fn witnesses(&self, queries: &[(usize, Vec<u8>)]) -> Result<FxHashSet<usize>> {
        let minimum = if self.original_mito_tips { 8 } else { MIN_READS };
        let mut cache = self.cache.borrow_mut();
        let mut pending = BTreeMap::new();
        for (_, seq) in queries.iter().filter(|(_, seq)| !cache.contains_key(seq)) {
            let reverse = revcomp(seq);
            pending.entry(seq.as_slice()).or_insert((reverse, FxHashSet::default()));
        }
        if !pending.is_empty() {
            if self.original_mito_tips {
                indexed_tip_witnesses(self.reads, &mut pending, minimum)?;
            } else {
                for path in self.reads {
                    if fs::metadata(path)?.len() == 0 { continue; }
                    let (batches, reader) = read_batches(std::slice::from_ref(path));
                    for batch in batches {
                        for r in batch {
                            let Ok(sequence) = std::str::from_utf8(&r.seq) else { continue };
                            for (&needle, (rc, ids)) in &mut pending {
                                if ids.len() >= minimum { continue; }
                                let (Ok(forward), Ok(reverse)) = (std::str::from_utf8(needle), std::str::from_utf8(rc)) else { continue };
                                if sequence.contains(forward) || sequence.contains(reverse) {
                                    ids.insert(sample_name(&r.id, true).to_vec());
                                }
                            }
                        }
                    }
                    reader.join().expect("MTPT witness reader panicked")?;
                    if pending.values().all(|(_, ids)| ids.len() >= minimum) { break; }
                }
            }
            for (query, (_, ids)) in pending { cache.insert(query.to_vec(), ids.len() >= minimum); }
        }
        Ok(queries.iter().filter_map(|(i, query)| cache[query].then_some(*i)).collect())
    }
}

const TIP_TRIPLET_ANCHOR: usize = 101;
const TIP_WITNESS_INDEX_K: usize = 31;
type TipWitnesses<'a> = BTreeMap<&'a [u8], (Vec<u8>, FxHashSet<Vec<u8>>)>;

#[derive(Default)]
struct TipWitnessIndex {
    by_word: FxHashMap<u64, Vec<usize>>,
    unindexed: Vec<usize>,
}

impl TipWitnessIndex {
    fn new(targets: &[Option<(&str, &str)>]) -> Self {
        let mut index = Self::default();
        let prefix_word = |seq: &str| {
            let bytes = seq.as_bytes();
            CanonicalKmers::new(&bytes[..bytes.len().min(TIP_TRIPLET_ANCHOR)], TIP_WITNESS_INDEX_K)
                .next().map(|(_, word)| word)
        };
        for (i, target) in targets.iter().enumerate() {
            let Some((forward, reverse)) = target else { continue; };
            // Both whole-string matching and the triplet require this exact prefix
            // word in the chosen orientation. Short and ambiguous prefixes use
            // the original full check without a word requirement.
            if let (Some(a), Some(b)) = (prefix_word(forward), prefix_word(reverse)) {
                index.by_word.entry(a).or_default().push(i);
                if a != b { index.by_word.entry(b).or_default().push(i); }
            } else {
                index.unindexed.push(i);
            }
        }
        index
    }

    fn matching(&self, sequence: &[u8], targets: &[Option<(&str, &str)>], needed: &[bool]) -> Vec<usize> {
        let Ok(read) = std::str::from_utf8(sequence) else { return Vec::new(); };
        let mut unchecked = needed.to_vec();
        let mut matches = Vec::new();
        let mut verify = |i| {
            if !std::mem::replace(&mut unchecked[i], false) {
                return;
            }
            if let Some((forward, reverse)) = targets[i] {
                if [forward, reverse].into_iter().any(|s| read.contains(s) || triplet_witness(read, s)) {
                    matches.push(i);
                }
            }
        };
        for &i in &self.unindexed {
            verify(i);
        }
        if !self.by_word.is_empty() {
            for (_, word) in CanonicalKmers::new(sequence, TIP_WITNESS_INDEX_K) {
                if let Some(ids) = self.by_word.get(&word) {
                    for &i in ids { verify(i); }
                }
            }
        }
        matches
    }
}

fn indexed_tip_witnesses(reads: &[PathBuf], pending: &mut TipWitnesses<'_>, minimum: usize) -> Result<()> {
    let (targets, mut originals): (Vec<_>, Vec<_>) = pending.iter_mut().map(|(&needle, (rc, ids))| {
        (std::str::from_utf8(needle).ok().zip(std::str::from_utf8(rc).ok()), ids)
    }).unzip();
    let index = TipWitnessIndex::new(&targets);
    for path in reads {
        if fs::metadata(path)?.len() == 0 { continue; }
        let (batches, reader) = read_batches(std::slice::from_ref(path));
        for batch in batches {
            let needed: Vec<bool> = originals.iter().map(|ids| ids.len() < minimum).collect();
            if !needed.contains(&true) { continue; }
            let matching: Vec<_> = batch.par_iter().map(|r| index.matching(&r.seq, &targets, &needed)).collect();
            for (r, candidates) in batch.iter().zip(matching) {
                for i in candidates {
                    if originals[i].len() < minimum {
                        originals[i].insert(sample_name(&r.id, true).to_vec());
                    }
                }
            }
        }
        reader.join().expect("MTPT witness reader panicked")?;
        if originals.iter().all(|ids| ids.len() >= minimum) { break; }
    }
    Ok(())
}

/// Three ordered, independently spaced exact anchors must occur on one raw HiFi record.
/// The bounded offset tolerates substitutions and small indels between anchor windows.
fn triplet_witness(read: &str, target: &str) -> bool {
    const SLACK: usize = 20;
    if target.len() < 1_500 || read.len() < target.len() - SLACK || !target.is_ascii() || !read.is_ascii() {
        return false;
    }
    let anchor = TIP_TRIPLET_ANCHOR;
    let offsets = [(target.len() - anchor) / 2, target.len() - anchor];
    read.match_indices(&target[..anchor]).any(|(start, _)| {
        offsets.iter().all(|&offset| {
            let expected = start + offset;
            let lo = expected.saturating_sub(SLACK);
            let hi = (expected + anchor + SLACK).min(read.len());
            lo < hi && read[lo..hi].contains(&target[offset..offset + anchor])
        })
    })
}

#[cfg(test)]
#[test]
fn original_tip_witness_spans_the_flank_in_one_record() {
    let mut x = 0x24cd235937_u64;
    let target: String = (0..2300).map(|_| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        b"ACGT"[(x & 3) as usize] as char
    }).collect();
    let mut with_indel = target.clone();
    with_indel.insert_str(650, "TGA");
    assert!(triplet_witness(&with_indel, &target));
    assert!(!triplet_witness(&format!("{}{}", &target[..1_700], "A".repeat(600)), &target));
}

#[cfg(test)]
#[test]
fn indexed_tip_witnesses_equal_exhaustive_matching_at_boundaries() {
    let mut state = 0x2b51eda703d85_u64;
    let sequence: String = (0..2_301).map(|_| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        b"ACGT"[(state & 3) as usize] as char
    }).collect();
    let rc = |s: &str| String::from_utf8(revcomp(s.as_bytes())).unwrap();
    let ambiguous = format!("{}{}", "N".repeat(TIP_TRIPLET_ANCHOR), &sequence[101..]);
    let queries = [sequence.as_str(), ambiguous.as_str(), "TTAGCG", ""];
    let reverses: Vec<_> = queries.iter().map(|s| rc(s)).collect();
    let targets: Vec<_> = queries.iter().zip(&reverses).map(|(&a, b)| Some((a, b.as_str()))).collect();
    let index = TipWitnessIndex::new(&targets);
    assert!(index.unindexed.contains(&1));
    assert!(index.unindexed.contains(&2));

    let mut insertion = sequence.clone();
    insertion.insert_str(650, "ACGTACGTACGTACGTACGT");
    let mut deletion = sequence.clone();
    deletion.replace_range(650..670, "");
    for varied in [&insertion, &deletion] {
        assert!(!varied.contains(sequence.as_str()));
        assert!(triplet_witness(varied, &sequence));
    }
    let reads = [
        sequence.clone(), rc(&sequence), insertion.clone(), rc(&insertion), deletion, ambiguous.clone(),
        format!("NN{}NN", &sequence[..31]), "TTAGCG".into(), "tTAGCG".into(), "".into(),
    ];
    for read in reads {
        for needed in [[true; 4], [false, true, true, false], [false; 4]] {
            let expected: Vec<_> = targets.iter().enumerate().filter_map(|(i, pair)| {
                let (a, b) = pair.as_ref().copied()?;
                (needed[i] && [a, b].into_iter().any(|s| read.contains(s) || triplet_witness(&read, s)))
                    .then_some(i)
            }).collect();
            let mut actual = index.matching(read.as_bytes(), &targets, &needed);
            actual.sort_unstable();
            assert_eq!(actual, expected);
        }
    }
    assert!(index.matching(b"\xff", &targets, &[true; 4]).is_empty());
}

fn circular(header: &str) -> bool {
    header.split_whitespace().any(|field| field == "circular=true")
}

/// Test the same flank and outward fingerprint in the new representative. A change in
/// global end count, or an existing internal path copied into the retry, is not enough.
pub(crate) fn extended_ends(
    graph: &Graph, ends: &[Oriented], plastid: &Words, selection: &Report,
    before: &[(String, Vec<u8>)], after: &[(String, Vec<u8>)],
) -> Vec<String> {
    let tips = Tips::with_mode(graph, ends, plastid, !selection.mtpt_only);
    let witnessed = |molecules: &[(String, Vec<u8>)]| {
        molecules.iter().flat_map(|(h, seq)| {
            let wrap;
            let seq = if circular(h) {
                let flank = seq.len().min(TIP_BP + PATH_BP);
                wrap = [&seq[seq.len() - flank..], &seq[..]].concat();
                wrap.as_slice()
            } else { seq.as_slice() };
            tips.crossings(seq).into_iter().map(|h| h.key)
                .filter(|k| selection.supported_junctions.contains(k)).collect::<Vec<_>>()
        }).collect::<FxHashSet<_>>()
    };
    let old = witnessed(before);
    witnessed(after).difference(&old).map(|&(i, _)| graph.label(ends[i]))
        .collect::<std::collections::BTreeSet<_>>().into_iter().collect()
}

fn contains_junction(molecules: &[(String, Vec<u8>)], seam: &[u8]) -> bool {
    let reverse = revcomp(seam);
    let Ok(forward) = std::str::from_utf8(seam) else { return false; };
    let reverse = std::str::from_utf8(&reverse).expect("DNA reverse complement is ASCII");
    molecules.iter().any(|(h, seq)| {
        if seq.is_empty() { return false; }
        let wrapped;
        let seq = if circular(h) {
            wrapped = seq.iter().copied().cycle().take(seq.len() + seam.len() - 1).collect();
            &wrapped
        } else { seq };
        std::str::from_utf8(seq).is_ok_and(|s| s.contains(forward) || s.contains(reverse))
    })
}

/// An almost complete circle must not silently replace a linear molecule if the
/// discarded MTPT terminal window has independent mitochondrial read support.
pub(crate) fn loses_supported_tails<'a>(
    support: &MtptReadSupport<'_>, originals: impl Iterator<Item = &'a [u8]>, closed: &[u8],
) -> Result<bool> {
    let mut queries = Vec::new();
    let circle = [("circular=true".to_owned(), closed.to_vec())];
    for seq in originals.filter(|s| s.len() >= ANCHOR_BP) {
        for tail in [&seq[..ANCHOR_BP], &seq[seq.len() - ANCHOR_BP..]] {
            if mostly_plastid(tail, support.plastid) && diagnostic_markers(tail, support.plastid)
                && !contains_junction(&circle, tail)
            {
                queries.push((queries.len(), tail.to_vec()));
            }
        }
    }
    Ok(!support.witnesses(&queries)?.is_empty())
}

/// Protect the previous walk's adjacencies irrespective of overall base retention.
/// Use one contiguous two-sided witness, including across a circular FASTA origin.
pub(crate) fn lost_junctions(
    g: &Graph, walks: &[(Vec<Oriented>, bool)], after: &[(String, Vec<u8>)],
) -> Vec<String> {
    let overlaps: FxHashMap<_, _> = g.links.iter().zip(&g.overlaps).flat_map(|(&(a, b), &n)| {
        [((a, b), n), ((flip(b), flip(a)), n)]
    }).collect();
    let mut lost = std::collections::BTreeSet::new();
    for (walk, closed) in walks {
        for [a, b] in walk.windows(2).map(|w| [w[0], w[1]])
            .chain(walk.last().zip(walk.first()).filter(|_| *closed).map(|(&a, &b)| [a, b]))
        {
            let Some(&n) = overlaps.get(&(a, b)) else { continue; };
            let left = &g.seqs[a.0];
            let right = &g.seqs[b.0];
            // Crossing the spelling seam alone can lie entirely in B. Require bases
            // on both sides of the *whole* overlap, in one occurrence. A containment
            // has no sequence unique to both sides and is not testable this way.
            if n >= left.len() || n >= right.len() { continue; }
            let l = (left.len() - n).min(K - 1);
            let r = (right.len() - n).min(K - 1);
            let mut seam = if a.1 { left[left.len()-n-l..].to_vec() } else { revcomp(&left[..n+l]) };
            if b.1 { seam.extend(&right[n..n+r]); }
            else { seam.extend(revcomp(&right[right.len()-n-r..right.len()-n])); }
            if !contains_junction(after, &seam) {
                lost.insert(format!("{} {}", g.label(a), g.label(b)));
            }
        }
    }
    lost.into_iter().collect()
}

/// Segments not placed in a representative, but linked to one by independent
/// read records. A graph edge alone is not enough to export an extra sequence.
pub(crate) fn unplaced_segments(
    graph: &Graph, walks: &[(Vec<Oriented>, bool)], evidence: &serde_json::Value, plastid: &Words,
    represented: &Words,
) -> Vec<usize> {
    let used: FxHashSet<_> = walks.iter().flat_map(|(walk, _)| walk.iter().map(|o| o.0)).collect();
    let supported: FxHashSet<_> = evidence["thread_evidence"]["links"].as_array().into_iter().flatten()
        .filter(|link| link["records"].as_u64().is_some_and(|n| n >= MIN_READS as u64))
        .filter_map(|link| Some((link["from"].as_str()?, link["to"].as_str()?)))
        .collect();
    let connected: FxHashSet<_> = graph.links.iter().filter_map(|&(a, b)| {
        let extra = match (used.contains(&a.0), used.contains(&b.0)) {
            (true, false) => b.0,
            (false, true) => a.0,
            _ => return None,
        };
        let accepted = |from, to| supported.contains(&(graph.label(from).as_str(), graph.label(to).as_str()));
        (accepted(a, b) || accepted(flip(b), flip(a))).then_some(extra)
    }).collect();
    graph.seqs.iter().enumerate().filter_map(|(i, seq)| {
        let (mut total, mut known) = (0usize, 0usize);
        for (_, key) in CanonicalKmers::new(seq, K) {
            total += 1;
            known += usize::from(represented.contains(&key));
        }
        let new_sequence = (known as f64) < UNPLACED_MAX_REPRESENTED * total.max(1) as f64;
        (seq.len() >= MIN_UNPLACED_SEGMENT_BP && connected.contains(&i) && new_sequence
            && (!mostly_plastid(seq, plastid) || diagnostic_markers(seq, plastid))).then_some(i)
    }).collect()
}

/// The canonical words of every record in those FASTA files that exist (representatives and
/// their configurations), for `unplaced_segments`.
pub(crate) fn represented_words(paths: &[std::path::PathBuf]) -> Result<Words> {
    let mut words = Words::default();
    for path in paths.iter().filter(|p| p.is_file()) {
        for_each_rec(path, |r| words.extend(CanonicalKmers::new(&r.seq, K).map(|(_, k)| k)))?;
    }
    Ok(words)
}

/// Reject loss of original mt-specific sequence or a detached pt-like molecule.
pub(crate) fn preserves_mitochondrion(
    before: &[(String, Vec<u8>)], after: &[(String, Vec<u8>)], plastid: &Words,
) -> bool {
    preserves_mitochondrion_with(before, after, plastid, false)
}

/// `preserves_mitochondrion`; with `mtpt_pieces`, a pt-like molecule without a 1 kb
/// mt-specific anchor is still allowed when the assembled sequence carries the spaced
/// mitochondrial variants of an MTPT (`diagnostic_markers`). The caller passes it only for an
/// MTPT round whose retry closes graph dead ends, so the piece lies between mitochondrial
/// segments: Carex laevigata's 8.7 kb MTPT interior (93% plastid 21-mers) closed both facing
/// ends, but sat between two short ambiguous bubbles and came out as its own 7,833 bp molecule.
pub(crate) fn preserves_mitochondrion_with(
    before: &[(String, Vec<u8>)], after: &[(String, Vec<u8>)], plastid: &Words, mtpt_pieces: bool,
) -> bool {
    let mt: Words = before.iter().flat_map(|(_, seq)| CanonicalKmers::new(seq, K))
        .map(|(_, k)| k).filter(|k| !plastid.contains(k)).collect();
    let after_words: Words = after.iter().flat_map(|(_, seq)| CanonicalKmers::new(seq, K)).map(|(_, k)| k).collect();
    !mt.is_empty() && (mt.intersection(&after_words).count() as f64) >= MIN_RETAINED_MT_SHARE * mt.len() as f64
        && after.iter().all(|(_, seq)| {
            !has_anchor(seq, |k| plastid.contains(&k)) || has_anchor(seq, |k| mt.contains(&k))
                || (mtpt_pieces && diagnostic_markers(seq, plastid))
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recruit::Rec;

    fn dna(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n).map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(seed >> 35 & 3) as usize]
        }).collect()
    }

    fn rec(seq: &[u8]) -> Rec {
        Rec { id: b"r".to_vec(), seq: seq.to_vec(), qual: None }
    }

    #[test]
    fn solid_word_cutoff_is_a_quarter_of_the_typical_word_and_min_reads_at_least() {
        assert_eq!(MIN_READS, 3);
        assert_eq!(solid_word_cutoff([].into_iter(), 3), None);
        assert_eq!(solid_word_cutoff([1, 2, 2].into_iter(), 3), None);
        // median of the solid counts 200: cutoff 50
        assert_eq!(solid_word_cutoff([3, 200, 200, 201, 2].into_iter(), 3), Some(50));
        // a low typical count keeps the floor
        assert_eq!(solid_word_cutoff([3, 4, 8].into_iter(), 3), Some(3));
    }

    #[test]
    fn plastid_read_words_of_too_few_reads_are_none() {
        let plastid = dna(2_000, 7);
        let mut c = ReadWordCounter::default();
        assert!(c.add(&[rec(&plastid), rec(&plastid)]));
        assert!(c.solid().is_empty(), "two reads are fewer than MIN_READS");
    }

    #[test]
    fn plastid_read_words_keep_deep_words_and_leave_out_shallow_flanks() {
        let plastid = dna(3_000, 11);
        let flank = dna(1_000, 99);
        let mut batch: Vec<Rec> = (0..40).map(|_| rec(&plastid)).collect();
        // an MTPT read at the mitochondrion's lower depth: plastid words with a mitochondrial flank
        let mtpt = [&plastid[..1_000], &flank[..]].concat();
        batch.extend((0..4).map(|_| rec(&mtpt)));
        let mut c = ReadWordCounter::default();
        assert!(c.add(&batch));
        let words = c.solid();
        let has = |s: &[u8]| CanonicalKmers::new(s, K).all(|(_, k)| words.contains(&k));
        assert!(has(&plastid));
        assert!(CanonicalKmers::new(&flank, K).all(|(_, k)| !words.contains(&k)), "4 of 44 reads are under a quarter of 40");
    }

    #[test]
    fn plastid_read_words_stop_at_the_base_cap() {
        let read = dna(1_000, 5);
        let mut c = ReadWordCounter::default();
        c.bases = PLASTID_READ_WORDS_MAX_BASES - 500;
        assert!(!c.add(&[rec(&read), rec(&read), rec(&read)]));
        assert_eq!(c.bases, PLASTID_READ_WORDS_MAX_BASES + 500, "one read past the cap, then no more");
    }

    #[test]
    fn plastid_read_words_of_an_empty_file_are_none() {
        let dir = std::env::temp_dir().join(format!("ovasm-plastid-words-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let p = dir.join("plastid.fastq");
        fs::write(&p, b"").unwrap();
        assert!(plastid_read_words(&p).unwrap().is_empty());
        // a malformed file is an error the caller logs and passes over (`assemble_organelle`)
        fs::write(&p, b"@r
ACGT
+
II
").unwrap();
        assert!(plastid_read_words(&p).is_err());
        fs::remove_dir_all(&dir).unwrap();
    }

    fn graph(seq: Vec<u8>) -> Graph {
        Graph { names: vec!["tip".into()], seqs: vec![seq], links: vec![], overlaps: vec![] }
    }

    fn record(seq: Vec<u8>) -> (String, Vec<u8>) { ("molecule circular=false".into(), seq) }

    #[test]
    fn mtpt_anchor_accepts_only_exact_diagnostic_suffix_on_both_strands() {
        let donor = dna(ANCHOR_BP + 600, 443);
        let mut mt = donor.clone();
        for i in [140, 390, 670] { mt[i] = if mt[i] == b'A' { b'C' } else { b'A' }; }
        let pt = plastid_words(&[record(donor.clone())]);
        let g = graph(mt[..ANCHOR_BP].to_vec());
        let tips = Tips::with_mode(&g, &[(0, true)], &pt, false);
        assert!(mostly_plastid(&g.seqs[0], &pt));
        assert!(Tips::new(&g, &[(0, true)], &pt).crossings(&mt).is_empty());
        assert!(tips.crossings(&donor).is_empty());
        assert!(tips.crossings(&mt[1..]).is_empty());
        let hits = tips.crossings(&mt);
        assert_eq!(hits.len(), 1);
        assert!(hits[0].mtpt);
        assert_eq!(hits[0].extension, 600);
        assert_eq!(tips.crossings(&revcomp(&mt))[0].key, hits[0].key);
        let rev_graph = graph(revcomp(&g.seqs[0]));
        assert_eq!(Tips::with_mode(&rev_graph, &[(0, false)], &pt, false).crossings(&mt)[0].key, hits[0].key);
    }

    #[test]
    fn mtpt_junctions_need_more_reads_than_the_nuclear_depth_explains() {
        assert_eq!(mtpt_min_reads(None), MIN_READS);
        assert_eq!(mtpt_min_reads(Some(1.0)), MIN_READS);
        assert_eq!(mtpt_min_reads(Some(48.0)), 73);
        let donor = dna(ANCHOR_BP + 600, 443);
        let mut mt = donor.clone();
        for i in [140, 390, 670] { mt[i] = if mt[i] == b'A' { b'C' } else { b'A' }; }
        let pt = plastid_words(&[record(donor)]);
        let g = graph(mt[..ANCHOR_BP].to_vec());
        assert!(has_mtpt_tips(&g, &[(0, true)], &pt));
        assert!(!has_mtpt_tips(&graph(dna(ANCHOR_BP, 7)), &[(0, true)], &pt));
        let dir = std::env::temp_dir().join(format!("ovasm-mtpt-floor-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let pool = dir.join("pool.fasta");
        let mut file = File::create(&pool).unwrap();
        for i in 0..5 {
            write_rec(&mut file, &Rec { id: format!("r{i}").into_bytes(), seq: mt.clone(), qual: None }).unwrap();
        }
        drop(file);
        let run = |floor| collect(&g, &[(0, true)], &pt, &[pool.clone()], &[], 100.0, 10_000_000,
            &dir.join("out.fastq"), true, floor).unwrap();
        let low = run(MIN_READS);
        let audit = serde_json::to_value(&low).unwrap();
        assert_eq!((audit["mtpt_supported_ends"].as_u64(), audit["mtpt_min_reads"].as_u64()), (Some(1), Some(MIN_READS as u64)));
        assert_eq!((low.reads, low.mtpt_supported_ends), (5, 1));
        let high = run(6);
        let audit = serde_json::to_value(&high).unwrap();
        assert!(audit.get("mtpt_supported_ends").is_none() && audit.get("mtpt_min_reads").is_none());
        assert_eq!((high.reads, high.mtpt_supported_ends), (0, 0));
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn markers_count_differing_sites_not_words() {
        let donor = dna(ANCHOR_BP, 445);
        let pt = plastid_words(&[record(donor.clone())]);
        let with = |sites: &[usize]| {
            let mut mt = donor.clone();
            for &i in sites { mt[i] = if mt[i] == b'A' { b'C' } else { b'A' }; }
            diagnostic_markers(&mt, &pt)
        };
        assert!(!with(&[300]));
        // two sites far apart give two markers, not three
        assert!(!with(&[100, 330]));
        assert!(!with(&[100, 600]));
        assert!(with(&[100, 330, 600]));
        // three sites within MTPT_MARKER_SPAN are one local cluster
        assert!(!with(&[100, 150, 250]));
    }

    #[test]
    fn one_variant_cluster_is_not_three_markers() {
        let donor = dna(ANCHOR_BP, 445);
        let mut mt = donor.clone();
        for i in [30, 50, 201] { mt[i] = if mt[i] == b'A' { b'C' } else { b'A' }; }
        let pt = plastid_words(&[record(donor)]);
        assert!(!diagnostic_markers(&mt, &pt));
    }

    #[test]
    fn tail_guard_requires_three_original_records_and_honors_circle_seam() {
        let donor = dna(ANCHOR_BP, 498);
        let mut tail = donor.clone();
        for i in [130, 420, 680] { tail[i] = if tail[i] == b'A' { b'C' } else { b'A' }; }
        let pt = plastid_words(&[record(donor)]);
        let middle = dna(2 * ANCHOR_BP, 497);
        let original = [middle.clone(), tail.clone()].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-c47-mtpt-tail-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let input = dir.join("reads.fasta");
        let write = |ids: &[&str]| {
            let mut file = File::create(&input).unwrap();
            for (i, id) in ids.iter().enumerate() {
                let seq = if i == 1 { revcomp(&original) } else { original.clone() };
                write_rec(&mut file, &Rec { id: id.as_bytes().to_vec(), seq, qual: None }).unwrap();
            }
        };
        let reads = [input.clone()];
        write(&["one", "two", "one duplicate"]);
        let loses = |originals: &[u8], closed: &[u8]| {
            let support = MtptReadSupport::new(&pt, &reads);
            loses_supported_tails(&support, std::iter::once(originals), closed).unwrap()
        };
        assert!(!loses(&original, &middle));
        write(&["one", "two", "three"]);
        assert!(loses(&original, &middle));
        let rotated = [&original[original.len() - 300..], &original[..original.len() - 300]].concat();
        assert!(!loses(&original, &rotated));
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn unplaced_export_requires_length_original_read_support_and_both_orientations() {
        let g = Graph {
            names: (0..5).map(|i| format!("u{i}")).collect(),
            seqs: [2000, 1200, 1200, 999, 1400].into_iter().enumerate().map(|(i, n)| dna(n, 560 + i as u64)).collect(),
            links: (1..5).map(|i| ((0, true), (i, true))).collect(),
            overlaps: vec![0; 4],
        };
        let pt = plastid_words(&[record(g.seqs[4].clone())]);
        let evidence = serde_json::json!({"thread_evidence": {"links": [
            {"from": "u1-", "to": "u0-", "records": 3},
            {"from": "u0+", "to": "u2+", "records": 2},
            {"from": "u0+", "to": "u3+", "records": 3},
            {"from": "u0+", "to": "u4+", "records": 3}
        ]}});
        let none = Words::default();
        assert_eq!(unplaced_segments(&g, &[(vec![(0, true)], false)], &evidence, &pt, &none), [1]);
        assert!(unplaced_segments(&g, &[(vec![(0, true), (1, true)], false)], &evidence, &pt, &none).is_empty());
        // a junction whose sequence the representatives already hold is not exported
        let held = plastid_words(&[record(g.seqs[1].clone())]);
        assert!(unplaced_segments(&g, &[(vec![(0, true)], false)], &evidence, &pt, &held).is_empty());
        // nor one that only a reported configuration holds
        let dir = std::env::temp_dir().join(format!("ovasm-unplaced-config-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let (mols, configs) = (dir.join("molecules.fasta"), dir.join("molecules.configurations.fasta"));
        let fasta = |path: &std::path::Path, seq: &[u8]| {
            fs::write(path, [b">r circular=false\n".as_slice(), seq, b"\n".as_slice()].concat()).unwrap();
        };
        fasta(&mols, &g.seqs[0]);
        let only_mols = represented_words(&[mols.clone(), configs.clone()]).unwrap();
        assert_eq!(unplaced_segments(&g, &[(vec![(0, true)], false)], &evidence, &pt, &only_mols), [1]);
        fasta(&configs, &[&g.seqs[0][..], &g.seqs[1][..]].concat());
        let with_configs = represented_words(&[mols, configs]).unwrap();
        assert!(unplaced_segments(&g, &[(vec![(0, true)], false)], &evidence, &pt, &with_configs).is_empty());
        fs::remove_dir_all(dir).unwrap();
    }

    fn collect_fixture(label: &str, graph: &Graph, ends: &[Oriented], pt: &Words,
                       records: &[(String, Vec<u8>)], pt_reads: usize, cap: u64) -> (Report, Vec<Vec<u8>>) {
        let dir = std::env::temp_dir().join(format!("ovasm-c43-{label}-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let pt_pool = dir.join("pt.fastq");
        let mt_pool = dir.join("mt.fastq");
        let write = |path: &Path, rows: &[(String, Vec<u8>)]| {
            let mut file = File::create(path).unwrap();
            for (id, seq) in rows {
                write_rec(&mut file, &Rec { id: id.as_bytes().to_vec(), seq: seq.clone(), qual: None }).unwrap();
            }
        };
        write(&pt_pool, &records[..pt_reads]);
        write(&mt_pool, &records[pt_reads..]);
        let output = dir.join("add.fastq");
        let _ = fs::remove_file(&output);
        let mut blocked = pt.clone();
        mask_plastid_pool(graph, ends, &mut blocked, &Words::default(), pt, &pt_pool).unwrap();
        let report = collect(graph, ends, &blocked, &[mt_pool, pt_pool], &[], 100.0, cap * 10, &output, false, MIN_READS).unwrap();
        let mut names = Vec::new();
        if output.exists() { for_each_rec(&output, |r| names.push(r.id)).unwrap(); }
        names.sort();
        fs::remove_dir_all(dir).unwrap();
        (report, names)
    }

    #[test]
    fn c43_plastid_pool_vetoes_anchor_missing_from_plastid_assembly() {
        let a = dna(1_500, 124);
        let b = dna(1_500, 125);
        let c = dna(1_500, 126);
        let g = graph(a.clone());
        let finished = plastid_words(&[record(c.clone())]);
        let ab = [a, b].concat();
        let records: Vec<_> = (0..12).flat_map(|i| [(format!("ab{i}"), ab.clone()), (format!("c{i}"), c.clone())]).collect();
        let (report, _) = collect_fixture("pt", &g, &[(0, true)], &finished, &records, records.len(), 100_000);
        assert_eq!(report.reads, 0);
    }

    #[test]
    fn bait_at_plastid_depth_masks_an_unfinished_branch_but_shallow_bait_does_not() {
        let true_pt = dna(1_500, 182);
        let shared = dna(1_500, 183);
        let shallow = dna(1_500, 184);
        let mut g = graph(shared.clone());
        g.names.push("shallow".into());
        g.seqs.push(shallow.clone());
        let bait = plastid_words(&[record(shared.clone()), record(shallow.clone())]);
        let finished = [record(true_pt.clone())];
        let mut blocked = plastid_words(&finished);
        let pool = std::env::temp_dir().join(format!("ovasm-c43-bait-{}.fa", std::process::id()));
        let mut out = File::create(&pool).unwrap();
        // 24x calibration: 8x corroborates labeled bait, but not the pool alone.
        for (count, seq) in [(24, true_pt), (8, shared), (3, shallow)] {
            for i in 0..count { writeln!(out, ">{count}-{i}
{}", std::str::from_utf8(&seq).unwrap()).unwrap(); }
        }
        drop(out);
        mask_plastid_pool(&g, &[(0, true), (1, true)], &mut blocked, &bait, &pool_calibration(&finished), &pool).unwrap();
        assert!(!has_anchor(&g.seqs[0], |w| !blocked.contains(&w)));
        assert!(has_anchor(&g.seqs[1], |w| !blocked.contains(&w)));
        fs::remove_file(pool).unwrap();
    }

    #[test]
    fn c43_downstream_repeat_does_not_combine_different_end_paths() {
        let tip = dna(1_500, 249);
        let repeat = dna(1_460, 250);
        let records: Vec<_> = (0..3).map(|i| (format!("r{i}"), [tip.clone(), dna(40, 251+i), repeat.clone()].concat())).collect();
        let (report, _) = collect_fixture("paths", &graph(tip), &[(0, true)], &Words::default(), &records, 0, 100_000);
        assert_eq!(report.anchored_reads, 3);
        assert_eq!(report.reads, 0);
    }

    #[test]
    fn c43_budget_is_order_independent_and_keeps_complete_votes() {
        let a = dna(1_500, 302);
        let b = dna(1_500, 303);
        let mut g = graph(a.clone());
        g.names.push("second".into());
        g.seqs.push(b.clone());
        let first = [a, dna(1_500, 304)].concat();
        let second = [b, dna(1_500, 305)].concat();
        let ordered: Vec<_> = (0..6).map(|i| (format!("r{i}"), if i < 3 { first.clone() } else { second.clone() })).collect();
        let shuffled: Vec<_> = [0, 3, 1, 4, 2, 5].iter().map(|&i| ordered[i].clone()).collect();
        let run = |label, rows: &[_]| collect_fixture(label, &g, &[(0, true), (1, true)], &Words::default(), rows, 0, 9_000).1;
        let keep = run("ordered", &ordered);
        assert_eq!(keep.len(), 3);
        assert_eq!(keep, run("shuffled", &shuffled));
    }

    #[test]
    fn c43_an_overlapping_junction_cannot_be_witnessed_inside_one_segment() {
        let overlap = dna(400, 501);
        let a = [dna(1_200, 502), overlap.clone()].concat();
        let b = [overlap, dna(1_300, 503)].concat();
        let g = Graph { names: vec!["a".into(), "b".into()], seqs: vec![a.clone(), b.clone()],
                        links: vec![((0, true), (1, true))], overlaps: vec![400] };
        let walks = [(vec![(0, true), (1, true)], false)];
        assert_eq!(lost_junctions(&g, &walks, &[record(a.clone()), record(b.clone())]), ["a+ b+"]);
        let joined = [a, b[400..].to_vec()].concat();
        assert!(lost_junctions(&g, &walks, &[record(revcomp(&joined))]).is_empty());
    }

    #[test]
    fn needs_a_new_selected_flank_in_the_delivered_sequence() {
        let tip = dna(1_600, 42);
        let flank = dna(800, 61);
        let g = graph(tip.clone());
        let ends = [(0, true)];
        let pt = Words::default();
        let joined = [&tip[..], &flank[..]].concat();
        let tips = Tips::new(&g, &ends, &pt);
        let report = Report {
            supported_junctions: [tips.crossings(&joined)[0].key].into_iter().collect(),
            ..Default::default()
        };
        let before = [record(tip)];
        assert!(extended_ends(&g, &ends, &pt, &report, &before, &before).is_empty());
        let rotated = [&joined[1_600..], &joined[..1_600]].concat();
        let after = [("molecule circular=true".into(), rotated)];
        assert_eq!(extended_ends(&g, &ends, &pt, &report, &before, &after), ["tip+"]);
        assert!(extended_ends(&g, &ends, &pt, &report, &after, &after).is_empty());
    }

    #[test]
    fn existing_junction_is_protected_even_if_bulk_sequence_is_retained() {
        let left = dna(2_500, 13);
        let right = dna(2_500, 29);
        let g = Graph {
            names: vec!["left".into(), "right".into()], seqs: vec![left.clone(), right.clone()],
            links: vec![((0, true), (1, true))], overlaps: vec![0],
        };
        let walks = [(vec![(0, true), (1, true)], false)];
        assert_eq!(lost_junctions(&g, &walks, &[record(left.clone()), record(right.clone())]), ["left+ right+"]);
        assert!(lost_junctions(&g, &walks, &[("circle circular=true".into(), [right, left].concat())]).is_empty());
    }

    #[test]
    fn finished_plastid_does_not_exclude_a_mitochondrial_graph_branch() {
        let tip = dna(1_200, 1);
        let donor = dna(3_000, 5);
        let bridge = [&tip[..], &donor[..]].concat();
        let g = graph(tip);
        let pt = plastid_words(&[record(donor.clone())]);
        let tips = Tips::new(&g, &[(0, true)], &pt);
        let hits = tips.crossings(&bridge);
        let reversed = tips.crossings(&revcomp(&bridge));
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].extension, donor.len());
        assert_eq!(hits[0].key, reversed[0].key);
        let contaminated_plastid_graph = plastid_words(&[record(donor), record(bridge.clone())]);
        assert!(Tips::new(&g, &[(0, true)], &contaminated_plastid_graph).crossings(&bridge).is_empty());
    }

    #[test]
    fn short_mito_overlap_shared_tip_and_wrong_direction_are_ineligible() {
        let tip = dna(1_500, 9);
        let donor = dna(3_000, 12);
        let short = [&tip[tip.len() - (ANCHOR_BP - 1)..], &donor[..]].concat();
        let opposite = [&donor[..], &tip[..]].concat();
        let g = graph(tip.clone());
        let pt = plastid_words(&[record(donor.clone())]);
        let tips = Tips::new(&g, &[(0, true)], &pt);
        assert!(tips.crossings(&short).is_empty());
        assert!(tips.crossings(&opposite).is_empty());
        assert!(tips.crossings(&tip).is_empty());
        let shared_graph = graph(donor[..1_500].to_vec());
        assert!(Tips::new(&shared_graph, &[(0, true)], &pt).crossings(&donor).is_empty());
    }

    #[test]
    fn three_distinct_crossing_records_survive_dedup_and_budget() {
        let scratch = std::env::temp_dir().join(format!("ovasm-addback-{}", std::process::id()));
        fs::create_dir_all(&scratch).unwrap();
        let p = |name| scratch.join(name);
        let tip = dna(1_200, 7);
        let donor = dna(3_000, 23);
        let bridge = [&tip[..], &donor[..]].concat();
        let g = graph(tip);
        let pt = plastid_words(&[record(donor)]);
        let write = |path: &Path, ids: &[&str]| {
            let mut file = File::create(path).unwrap();
            for id in ids {
                write_rec(&mut file, &Rec { id: id.as_bytes().to_vec(), seq: bridge.clone(), qual: Some(vec![b'H'; bridge.len()]) }).unwrap();
            }
        };
        write(&p("base.fastq"), &["duplicate"]);
        write(&p("mt.fastq"), &["one", "duplicate another copy"]);
        write(&p("pt.fastq"), &["one repeated", "two"]);
        let run = |depth| collect(&g, &[(0, true)], &pt, &[p("mt.fastq"), p("pt.fastq")],
            &[p("base.fastq")], depth, 1_000_000, &p("add.fastq"), false, MIN_READS).unwrap();
        let report = run(100.0);
        assert_eq!(report.anchored_reads, 2);
        assert_eq!(report.reads, 0);
        write(&p("pt.fastq"), &["one repeated", "two", "three"]);
        let budgeted = run(1.5);
        assert_eq!(budgeted.supported_reads, 3);
        assert_eq!(budgeted.reads, 0); // cap allows two, not three
        let report = run(100.0);
        assert_eq!(report.reads, 3);
        assert_eq!(report.supported_ends, 1);
        assert!(report.bases <= report.cap_bases);
        let mut kept = Vec::new();
        for_each_rec(&p("add.fastq"), |r| {
            assert_eq!(r.qual.as_ref().unwrap(), &vec![b'H'; bridge.len()]);
            kept.push(r.id);
        }).unwrap();
        assert_eq!(kept, [b"one".to_vec(), b"three".to_vec(), b"two".to_vec()]);
        fs::remove_dir_all(scratch).unwrap();
    }

    #[test]
    fn closed_exit_and_detached_plastid_cannot_improve_the_assembly() {
        let mt = dna(2_000, 99);
        let donor = dna(3_000, 12);
        let mut g = graph(mt.clone());
        g.links.push(((0, true), (0, true)));
        assert!(ends(&g).is_empty());
        let before = [record(mt.clone())];
        let pt = plastid_words(&[record(donor.clone())]);
        assert!(preserves_mitochondrion(&before, &[record([&mt[..], &donor[..]].concat())], &pt));
        assert!(!preserves_mitochondrion(&before, &[record(mt.clone()), record(donor.clone())], &pt));
        // an MTPT piece needs its own mitochondrial variants, not only the round's permission
        assert!(!preserves_mitochondrion_with(&before, &[record(mt.clone()), record(donor.clone())], &pt, true));
        let mut piece = donor.clone();
        for i in [100, 400, 700] { piece[i] = if piece[i] == b'A' { b'C' } else { b'A' }; }
        assert!(diagnostic_markers(&piece, &pt));
        assert!(!preserves_mitochondrion(&before, &[record(mt.clone()), record(piece.clone())], &pt));
        assert!(preserves_mitochondrion_with(&before, &[record(mt), record(piece)], &pt, true));
    }
}
