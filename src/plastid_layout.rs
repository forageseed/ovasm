//! Circular plastid molecules in the conventional layout: LSC, IRb, SSC, IRa, starting at the
//! first base of the large single-copy region (the IRa/LSC junction), on the strand that holds
//! rbcL forward and psbA reverse, with the small single-copy region turned so that ndhF is on
//! the reverse strand (the orientation of most GenBank plastomes, Arabidopsis NC_000932 and
//! tobacco among them).
//!
//! The assembler starts a circle wherever its walk starts and reads it on either strand, and the
//! SSC exists in both orientations in vivo (flip-flop recombination across the inverted repeat),
//! so two runs of one sample, or two samples of one species, came out rotated, reversed or with
//! the SSC turned: unlike files for the same plastome. The layout is decided from the sequence
//! alone, so it is the same whatever the graph and wherever the walk began, and applying it twice
//! changes nothing.
//!
//! The inverted repeat is found by k-mers: a position is in it when the reverse complement of its
//! k-mer occurs on the molecule. The two longest such runs (gaps of up to `MAX_GAP` bases closed,
//! for the few differences between the copies) are the copies when each is at least `MIN_IR`
//! bases and the shorter is at least `IR_RATIO` of the longer; of the two single-copy regions
//! between them the longer is the LSC. Genes come from the embedded protein panel scanned in six
//! frames (`panel::gene_strands`). A molecule without an inverted repeat (the IR-lacking legumes,
//! conifers) is only oriented, not rotated; one without rbcL and psbA keeps its strand; one
//! without ndhF (it is lost in some lineages) keeps its SSC orientation. What was done is written
//! into the FASTA header (`layout=`, `rotated_by=`, `reverse_complemented=`, `ssc_turned=`): the
//! header's `path=` is the walk before these changes.

use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use rustc_hash::FxHashMap;
use serde_json::{json, Value};

use crate::evidence::revcomp;
use crate::kmer::CanonicalKmers;
use crate::panel::{gene_strands, Panel, PanelParams};
use crate::recruit::{read_sequence_batches, unit_hash, Rec};

/// k-mer length of the inverted-repeat search.
const K: usize = 31;
/// Shortest inverted-repeat copy (plastid IRs are 10-30 kb; IRs of a few kb remain in some
/// lineages; shorter inverted repeats elsewhere on a plastome are a few hundred bases at most).
pub const MIN_IR: usize = 1000;
/// Gap (in k-mer starts) closed inside one IR copy, for the SNPs and small indels between copies.
const MAX_GAP: usize = 300;
/// The shorter IR copy is at least this share of the longer one.
const IR_RATIO: f64 = 0.9;

fn base_code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// (forward, reverse-complement) k-mer starting at each position of the circle; None where the
/// k-mer holds a base other than ACGT.
fn circle_kmers(seq: &[u8]) -> Vec<Option<(u64, u64)>> {
    let n = seq.len();
    let mut out = vec![None; n];
    if n < K {
        return out;
    }
    let mask = (1u64 << (2 * K)) - 1;
    let (mut f, mut r, mut valid) = (0u64, 0u64, 0usize);
    for i in 0..n + K - 1 {
        match base_code(seq[i % n]) {
            Some(c) => {
                f = ((f << 2) | c) & mask;
                r = (r >> 2) | ((3 - c) << (2 * (K - 1)));
                valid += 1;
            }
            None => valid = 0,
        }
        if i + 1 >= K && valid >= K {
            out[i + 1 - K] = Some((f, r));
        }
    }
    out
}

/// The two inverted-repeat copies as (start, length) on the circle, in circle order, or None.
fn inverted_repeat(seq: &[u8]) -> Option<[(usize, usize); 2]> {
    let n = seq.len();
    let km = circle_kmers(seq);
    let mut present: FxHashMap<u64, u32> = FxHashMap::default();
    for &(f, _) in km.iter().flatten() {
        *present.entry(f).or_default() += 1;
    }
    let ir: Vec<bool> = km
        .iter()
        .map(|x| matches!(x, Some((f, r)) if f != r && present.contains_key(r)))
        .collect();
    // runs around the circle, unrolled from a position outside every run
    let start = (0..n).find(|&i| !ir[i])?;
    let mut runs: Vec<(usize, usize)> = Vec::new(); // first and last k-mer start, unrolled
    for j in 1..=n {
        let p = start + j;
        if !ir[p % n] {
            continue;
        }
        match runs.last_mut() {
            Some(r) if p - r.1 <= MAX_GAP => r.1 = p,
            _ => runs.push((p, p)),
        }
    }
    let mut spans: Vec<(usize, usize)> = runs.iter().map(|&(a, b)| (a, b + K - a)).collect();
    spans.sort_by(|x, y| y.1.cmp(&x.1).then(x.0.cmp(&y.0)));
    if spans.len() < 2 {
        return None;
    }
    let (mut a, mut b) = (spans[0], spans[1]);
    if b.1 < MIN_IR || (b.1 as f64) < IR_RATIO * a.1 as f64 {
        return None;
    }
    if b.0 < a.0 {
        std::mem::swap(&mut a, &mut b);
    }
    // the copies may not overlap (a palindrome is no inverted repeat with regions between)
    if a.0 + a.1 >= b.0 || b.0 + b.1 >= a.0 + n {
        return None;
    }
    Some([(a.0 % n, a.1), (b.0 % n, b.1)])
}

/// Region lengths of a molecule in the layout: LSC, IRb, SSC, IRa.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Regions {
    lsc: usize,
    irb: usize,
    ssc: usize,
    ira: usize,
}

/// Rotate to the first base of the LSC (the longer single-copy region): LSC, IR, SSC, IR.
fn rotate_to_lsc(seq: &[u8], ir: [(usize, usize); 2]) -> (Vec<u8>, usize, Regions) {
    let n = seq.len();
    let [(a, la), (b, lb)] = ir;
    let b = if b < a { b + n } else { b };
    let s1 = b - (a + la); // after copy a, before copy b
    let s2 = a + n - (b + lb); // after copy b, before copy a
    let (start, r) = if s1 >= s2 {
        ((a + la) % n, Regions { lsc: s1, irb: lb, ssc: s2, ira: la })
    } else {
        ((b + lb) % n, Regions { lsc: s2, irb: la, ssc: s1, ira: lb })
    };
    let mut out = seq.to_vec();
    out.rotate_left(start);
    (out, start, r)
}

const MIN_LONG_IR: usize = 30_000;
const FLANK_BLOCK: usize = 256;
const FLANK_WORD: usize = 51;
// The nearest read-unique flanks may be separated by several kilobases even
// after the tandem is collapsed. Only add sequence when a read spans both.
const MAX_DRAFT_SPAN: usize = 8_192;
const MIN_INSERTED: usize = 500;
const MAX_INSERTED: usize = 6_000;
const MIN_SPANNING_READS: usize = 8;
const REPEATED_FLANK_READS: usize = 3;
const MAX_SAMPLE: usize = 48;
pub(crate) const RAW_PLASTID_PROBE_BASES: usize = 320_000_000;

#[derive(Default)]
struct SpanReads {
    lengths: Vec<(u64, usize)>,
    insertions: Vec<(u64, Vec<u8>)>,
}

type SpanFamilies = FxHashMap<(usize, usize), [SpanReads; 2]>;

struct SpanRegion<'a> {
    draft: &'a [u8],
    centers: Vec<usize>,
    repeats: Vec<FlankRepeatEvidence>,
    families: SpanFamilies,
}

#[derive(Clone, Copy, Default)]
struct FlankRepeatEvidence([Option<u64>; REPEATED_FLANK_READS]);

impl FlankRepeatEvidence {
    fn observe(&mut self, read: u64) {
        if !self.0.contains(&Some(read)) {
            if let Some(witness) = self.0.iter_mut().find(|n| n.is_none()) {
                *witness = Some(read);
            }
        }
    }

    fn repeated(self) -> bool {
        self.0[REPEATED_FLANK_READS - 1].is_some()
    }
}

impl SpanReads {
    fn add(&mut self, id: u64, seq: &[u8], draft_len: usize) {
        self.lengths.push((id, seq.len()));
        if (MIN_INSERTED..=MAX_INSERTED).contains(&seq.len().saturating_sub(draft_len)) {
            self.insertions.push((id, seq.to_vec()));
            if self.insertions.len() >= MAX_SAMPLE * 2 {
                self.insertions.sort_unstable();
                self.insertions.dedup_by_key(|s| s.0);
                self.insertions.truncate(MAX_SAMPLE);
            }
        }
    }

    fn complete_from_retained(&mut self, mut retained: Self) -> (usize, bool) {
        self.lengths.sort_unstable();
        self.lengths.dedup_by_key(|span| span.0);
        let primary_reads = self.lengths.len();
        if primary_reads >= MIN_SPANNING_READS {
            return (primary_reads, false);
        }

        let already_primary = |id| self.lengths.binary_search_by_key(&id, |span| span.0).is_ok();
        retained.lengths.retain(|span| !already_primary(span.0));
        retained.insertions.retain(|span| !already_primary(span.0));
        let supplemented = !retained.lengths.is_empty();
        self.lengths.extend(retained.lengths);
        self.insertions.extend(retained.insertions);
        self.lengths.sort_unstable();
        self.lengths.dedup_by_key(|span| span.0);
        (primary_reads, supplemented)
    }
}

/// Layout boundaries can run a short way into flanking repeats. Use the
/// longest exact aligned portion of the inverted copies for read placement.
fn exact_repeat_core(seq: &[u8], copies: [(usize, usize); 2]) -> Option<[(usize, usize); 2]> {
    let [(start_a, len_a), (start_b, len_b)] = copies;
    if len_a.min(len_b) < MIN_LONG_IR {
        return None;
    }
    let region = |start, len| seq.iter().cycle().skip(start).take(len).copied().collect::<Vec<_>>();
    let a = region(start_a, len_a);
    let b = revcomp(&region(start_b, len_b));
    let mut sites = FxHashMap::default();
    let mut words = CanonicalKmers::new(&b, K);
    while let Some((at, word, strand)) = words.next_oriented() {
        sites.entry(word).and_modify(|p| *p = None).or_insert(Some((at, strand)));
    }
    let mut diagonals = FxHashMap::default();
    let mut words = CanonicalKmers::new(&a, K);
    while let Some((at, word, strand)) = words.next_oriented() {
        if let Some(&Some((other, other_strand))) = sites.get(&word) {
            if strand == other_strand {
                *diagonals.entry(other as isize - at as isize).or_insert(0usize) += 1;
            }
        }
    }
    let (diag, _) = diagonals.into_iter().max_by_key(|&(d, votes)| (votes, std::cmp::Reverse(d.unsigned_abs()), d))?;
    let (a0, b0) = ((-diag).max(0) as usize, diag.max(0) as usize);
    let mut offset = 0;
    let mut best = (0, 0);
    for (at, (&x, &y)) in a[a0..].iter().zip(&b[b0..]).enumerate() {
        if x != y {
            offset = at + 1;
        } else if at + 1 - offset > best.1 {
            best = (offset, at + 1 - offset);
        }
    }
    let (offset, len) = best;
    if len < MIN_LONG_IR || len * 10 < len_a.min(len_b) * 9 {
        return None;
    }
    Some([((start_a + a0 + offset) % seq.len(), len),
        ((start_b + len_b - b0 - offset - len) % seq.len(), len)])
}

/// Restore sequence missing inside two identical IR copies or a tandem repeat
/// in the flanking LSC. Fold the IR for placement, and require several unique
/// words on both sides plus a dominant spanning length.
/// The reads support a sequence between local anchors, not the phase of the
/// entire IR or the number of physical plastid circles.
fn polish_long_ir(
    seq: &[u8],
    reads: &[PathBuf],
    probe_bases: Option<usize>,
    retained_reads: &[PathBuf],
) -> Result<Option<(Vec<u8>, Vec<Value>)>> {
    let Some(ir) = inverted_repeat(seq).and_then(|copies| exact_repeat_core(seq, copies)) else { return Ok(None) };
    let (rotated, _, r) = rotate_to_lsc(seq, ir);
    let ir_end = r.lsc + r.irb;
    let ira = ir_end + r.ssc;
    let draft = &rotated[r.lsc..ir_end];
    if draft != revcomp(&rotated[ira..]) {
        return Ok(None);
    }

    let folded_reverse = revcomp(&rotated[..ira]);
    let mut counts = FxHashMap::<&[u8], u32>::default();
    for word in rotated[..ira].windows(FLANK_WORD).chain(folded_reverse.windows(FLANK_WORD)) {
        *counts.entry(word).or_default() += 1;
    }
    let drafts = [draft, &rotated[..r.lsc]];
    let reverses = drafts.map(revcomp);
    let mut markers = FxHashMap::default();
    let mut regions: [_; 2] = std::array::from_fn(|region| {
        let draft = drafts[region];
        let mut blocks = vec![Vec::new(); draft.len().div_ceil(FLANK_BLOCK)];
        for (pos, word) in draft.windows(FLANK_WORD).enumerate() {
            let block = &mut blocks[pos / FLANK_BLOCK];
            if counts[&word] == 1
                && block.last().is_none_or(|&(last, _)| pos >= last + 15)
            {
                block.push((pos, word));
            }
        }
        let mut centers = vec![0; blocks.len()];
        for (index, block) in blocks.iter().enumerate().filter(|(_, b)| b.len() >= 3) {
            centers[index] = block[block.len() / 2].0;
            for &(pos, word) in block {
                let other = draft.len() - pos;
                markers.insert(word, (region, index, pos, false));
                markers.insert(
                    &reverses[region][other - FLANK_WORD..other],
                    (region, index, pos, true),
                );
            }
        }
        SpanRegion {
            draft,
            centers,
            repeats: vec![FlankRepeatEvidence::default(); blocks.len()],
            families: SpanFamilies::default(),
        }
    });
    let mut observe = |record: Rec, source: usize| {
        let id = unit_hash(record.id.split(|b| b.is_ascii_whitespace()).next().unwrap_or(&record.id), 0).to_bits();
        let seq = record.seq.to_ascii_uppercase();
        let mut found = [[FxHashMap::<usize, Vec<(isize, usize)>>::default(), FxHashMap::default()],
            [FxHashMap::default(), FxHashMap::default()]];
        for (query, word) in seq.windows(FLANK_WORD).enumerate() {
            if let Some(&(region, block, pos, reverse)) = markers.get(word) {
                let query = if reverse { seq.len() - query - FLANK_WORD } else { query };
                found[region][usize::from(reverse)].entry(block).or_default()
                    .push((query as isize - pos as isize, pos));
            }
        }
        for (found, region) in found.iter_mut().zip(&mut regions) {
            let mut placed = found.each_mut().map(|hits| {
                placed_flanks(hits, &region.centers, id, &mut region.repeats)
            });
            // A read placing both strands of a region cannot determine
            // which placement spans its repeat.
            if placed[0].len() >= 2 && placed[1].len() >= 2 {
                continue;
            }
            for (reverse, positions) in placed.iter_mut().enumerate().filter(|(_, p)| p.len() >= 2) {
                positions.sort_unstable();
                let rev;
                let read = if reverse == 0 { &seq[..] } else { rev = revcomp(&seq); &rev };
                for (i, &(left, q0)) in positions.iter().enumerate() {
                    for &(right, q1) in positions[i + 1..].iter()
                        .take_while(|&&(r, _)| r - left <= MAX_DRAFT_SPAN)
                    {
                        if q0 < q1 {
                            let observed = &read[q0..q1 + FLANK_WORD];
                            region.families.entry((left, right + FLANK_WORD)).or_default()[source]
                                .add(id, observed, right + FLANK_WORD - left);
                        }
                    }
                }
            }
        }
    };
    // Overspanning reads may miss recruitment. Also examine retained raw
    // reads: the beginning of a sequencing library can miss a locus entirely.
    let mut examined = [0; 2];
    for (source, (paths, cap)) in [(reads, probe_bases), (retained_reads, None)].into_iter().enumerate() {
        if paths.is_empty() {
            continue;
        }
        let (batches, reader) = read_sequence_batches(paths);
        'probe: for batch in &batches {
            for read in batch {
                if cap.is_some_and(|cap| examined[source] + read.seq.len() > cap) {
                    break 'probe;
                }
                examined[source] += read.seq.len();
                observe(read, source);
            }
        }
        drop(batches);
        reader.join().expect("plastid IR reader panicked")?;
    }

    let [ir, lsc] = regions;
    let (fixed_ir, mut reports) = restore_spans(ir, examined, probe_bases.is_some(), None);
    let (fixed_lsc, lsc_reports) = restore_spans(lsc, examined, probe_bases.is_some(), Some(&counts));
    reports.extend(lsc_reports);
    if reports.is_empty() {
        return Ok(None);
    }
    let fixed = [fixed_lsc.as_slice(), &fixed_ir, &rotated[ir_end..ira], &revcomp(&fixed_ir)].concat();
    Ok(Some((fixed, reports)))
}

fn restore_spans(
    region: SpanRegion<'_>,
    examined: [usize; 2],
    original_library_probe: bool,
    tandem_words: Option<&FxHashMap<&[u8], u32>>,
) -> (Vec<u8>, Vec<Value>) {
    let SpanRegion { draft, repeats, families, .. } = region;
    let mut proposals = Vec::new();
    for ((start, end), [mut spans, retained]) in families {
        // A marker can look unique because the draft already collapsed its
        // tandem array. Short reads may place it once even when longer reads
        // place it several times. Forbid the endpoint across the whole pool
        // so the short reads cannot decide the length by themselves.
        if repeats[start / FLANK_BLOCK].repeated()
            || repeats[(end - FLANK_WORD) / FLANK_BLOCK].repeated()
        {
            continue;
        }
        let (primary_reads, supplemented) = spans.complete_from_retained(retained);
        let total = spans.lengths.len();
        if total < MIN_SPANNING_READS || spans.insertions.len() < MIN_SPANNING_READS {
            continue;
        }
        spans.lengths.sort_unstable_by_key(|s| s.1);
        let length = spans.lengths[total / 2].1;
        let delta = length.saturating_sub(end - start);
        if !(MIN_INSERTED..=MAX_INSERTED).contains(&delta) {
            continue;
        }
        let tolerance = (delta / 100).max(20);
        let agreeing = spans.lengths.iter().filter(|s| s.1.abs_diff(length) <= tolerance).count();
        if agreeing < MIN_SPANNING_READS || agreeing * 10 < total * 7 {
            continue;
        }
        spans.insertions.retain(|s| s.1.len().abs_diff(length) <= tolerance);
        spans.insertions.sort_unstable();
        spans.insertions.dedup_by_key(|s| s.0);
        spans.insertions.truncate(MAX_SAMPLE);
        if spans.insertions.len() >= MIN_SPANNING_READS {
            proposals.push((start, end, delta, tolerance, agreeing, total, (primary_reads, supplemented), spans.insertions));
        }
    }
    proposals.sort_unstable_by_key(|&(start, end, _, _, agreeing, _, (_, supplemented), _)| {
        (supplemented, end - start, usize::MAX - agreeing, start)
    });
    let mut accepted = Vec::<(usize, usize, Vec<u8>, Value)>::new();
    let rejected_flanks = repeats.iter().filter(|flank| flank.repeated()).count();
    for (start, end, delta, tolerance, agreeing, total, (primary_reads, supplemented), spans) in proposals {
        if accepted.iter().any(|(a, b, _, _)| start < *b && *a < end) {
            continue;
        }
        let spans: Vec<_> = spans.into_iter().map(|(_, s)| s).collect();
        let replacement = crate::span_fill::consensus(&spans, &[], &[]);
        if !replacement.starts_with(&draft[start..start + FLANK_WORD])
            || !replacement.ends_with(&draft[end - FLANK_WORD..end])
            || replacement.len().abs_diff(end - start + delta) > tolerance
        {
            continue;
        }
        // Single-copy corrections restore a tandem already represented in the
        // molecule. At most two new sets of words can come from its new joins.
        let novel_words = tandem_words.map(|words| replacement.windows(FLANK_WORD)
            .filter(|word| !words.contains_key(*word)).take(2 * FLANK_WORD - 1).count());
        if novel_words.is_some_and(|n| n > 2 * (FLANK_WORD - 1)) {
            continue;
        }
        let mut report = json!({"spanning_reads": total, "supporting_reads": agreeing,
            "consensus_reads": spans.len(), "examined_read_bases": examined[0],
            "original_library_probe": original_library_probe});
        let inserted = replacement.len() - (end - start);
        if let Some(novel) = novel_words {
            report["region"] = json!("LSC");
            report["draft_lsc_start0"] = json!(start);
            report["draft_lsc_end0"] = json!(end);
            report["inserted_bp"] = json!(inserted);
            report["novel_words"] = json!(novel);
        } else {
            report["draft_ir_start0"] = json!(start);
            report["draft_ir_end0"] = json!(end);
            report["inserted_bp_per_copy"] = json!(inserted);
        }
        if supplemented {
            report["original_spanning_reads"] = json!(primary_reads);
            report["examined_retained_read_bases"] = json!(examined[1]);
        }
        if rejected_flanks > 0 {
            report["repeated_flank_blocks_excluded"] = json!(rejected_flanks);
        }
        accepted.push((start, end, replacement, report));
    }
    accepted.sort_unstable_by_key(|(start, _, _, _)| *start);
    let mut fixed = Vec::new();
    let mut at = 0;
    let mut reports = Vec::new();
    for (start, end, replacement, report) in accepted {
        fixed.extend_from_slice(&draft[at..start]);
        fixed.extend(replacement);
        reports.push(report);
        at = end;
    }
    fixed.extend_from_slice(&draft[at..]);
    (fixed, reports)
}

/// Locate the center word of a block only when three separated words place it
/// on the read with consistent offsets and there is no second placement.
fn placed_flanks(
    hits: &mut FxHashMap<usize, Vec<(isize, usize)>>,
    centers: &[usize],
    read: u64,
    repeats: &mut [FlankRepeatEvidence],
) -> Vec<(usize, usize)> {
    hits.iter_mut().filter_map(|(&block, offsets)| {
        if repeats[block].repeated() {
            return None;
        }
        offsets.sort_unstable();
        // A second full placement is direct evidence. Even a partial second
        // placement suffices when it repeats an exact word from the first.
        if offsets.first().zip(offsets.last()).is_some_and(|(a, b)| a.0.abs_diff(b.0) > 8) {
            let mut seen = FxHashMap::default();
            if offsets.iter().any(|&(offset, word)| {
                seen.insert(word, offset).is_some_and(|old: isize| old.abs_diff(offset) > 8)
            }) {
                repeats[block].observe(read);
                return None;
            }
        }
        let mut groups = offsets.chunk_by(|a, b| b.0 - a.0 <= 4).filter(|g| g.len() >= 3);
        let group = groups.next()?;
        if groups.next().is_some() {
            repeats[block].observe(read);
            return None;
        }
        let center = centers[block];
        let mut at = group.iter().filter(|s| s.1 == center);
        let offset = at.next()?.0;
        at.next().is_none().then_some((center, (center as isize + offset) as usize))
    }).collect()
}

/// Polish one circular plastome using reads across its long identical IR copies.
pub(crate) fn polish_repeat_fasta(
    fasta: &Path, reads: &[PathBuf], probe_bases: Option<usize>, retained_reads: &[PathBuf], out: &Path,
) -> Result<Vec<Value>> {
    let text = fs::read_to_string(fasta)?;
    let mut lines = text.lines();
    let Some(header) = lines.next().filter(|h| h.starts_with('>') && h.split_whitespace().any(|t| t == "circular=true")) else {
        return Ok(Vec::new());
    };
    let mut seq = Vec::new();
    for line in lines {
        if line.starts_with('>') {
            return Ok(Vec::new());
        }
        seq.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
    }
    let Some((fixed, reports)) = polish_long_ir(&seq, reads, probe_bases, retained_reads)? else { return Ok(Vec::new()) };
    let length = format!("length={}", fixed.len());
    let mut result = header.split_whitespace().map(|t| if t.starts_with("length=") { &length } else { t }).collect::<Vec<_>>().join(" ");
    result.push('\n');
    for chunk in fixed.chunks(80) {
        result.push_str(std::str::from_utf8(chunk)?);
        result.push('\n');
    }
    fs::write(out, result)?;
    Ok(reports)
}

/// The strand a gene lies on within [from, to): the strand of most of its hits' bases there.
fn strand_of(hits: &[(String, usize, usize, bool)], gene: &str, from: usize, to: usize) -> Option<bool> {
    let (mut fwd, mut rev) = (0usize, 0usize);
    for (name, s, e, forward) in hits {
        let mid = (s + e) / 2;
        if name.eq_ignore_ascii_case(gene) && mid >= from && mid < to {
            if *forward {
                fwd += e - s
            } else {
                rev += e - s
            }
        }
    }
    match fwd.cmp(&rev) {
        std::cmp::Ordering::Greater => Some(true),
        std::cmp::Ordering::Less => Some(false),
        std::cmp::Ordering::Equal => None,
    }
}

fn panel_hits(seq: &[u8], panel: &Panel) -> Vec<(String, usize, usize, bool)> {
    let p = PanelParams::default();
    gene_strands(seq, panel, &p)
        .into_iter()
        .map(|(g, s, e, f)| (panel.gene_name(g).to_string(), s, e, f))
        .collect()
}

/// Whether the strand is the conventional one: rbcL forward and psbA reverse within [from, to).
/// None when neither gene says.
fn conventional_strand(hits: &[(String, usize, usize, bool)], from: usize, to: usize) -> Option<bool> {
    let votes: Vec<bool> = [("rbcl", true), ("psba", false)]
        .iter()
        .filter_map(|&(g, want)| strand_of(hits, g, from, to).map(|s| s == want))
        .collect();
    match (votes.iter().filter(|&&v| v).count(), votes.iter().filter(|&&v| !v).count()) {
        (0, 0) => None,
        (y, n) if y > n => Some(true),
        (y, n) if n > y => Some(false),
        _ => None, // the genes disagree (a rearranged plastome): leave the strand
    }
}

/// The conventional layout of one circular plastid molecule and what was done to reach it.
pub fn layout(seq: &[u8], panel: &Panel) -> (Vec<u8>, Value) {
    let n = seq.len();
    let Some(ir) = inverted_repeat(seq) else {
        // no inverted repeat: orient only
        let hits = panel_hits(seq, panel);
        let flip = conventional_strand(&hits, 0, n) == Some(false);
        let out = if flip { revcomp(seq) } else { seq.to_vec() };
        return (out, json!({"layout": "no_inverted_repeat", "rotated_by": 0, "reverse_complemented": flip, "ssc_turned": false}));
    };
    // `rotated`: where the LSC began on the input, on the input's strand
    let (mut s, rotated, mut r) = rotate_to_lsc(seq, ir);
    let mut hits = panel_hits(&s, panel);
    let flip = conventional_strand(&hits, 0, r.lsc) == Some(false);
    if flip {
        // rc(LSC IRb SSC IRa) = rc(IRa) rc(SSC) rc(IRb) rc(LSC): rotate to rc(LSC)
        s = revcomp(&s);
        s.rotate_left(n - r.lsc);
        r = Regions { lsc: r.lsc, irb: r.ira, ssc: r.ssc, ira: r.irb };
        hits = panel_hits(&s, panel);
    }
    let (ssc_from, ssc_to) = (r.lsc + r.irb, r.lsc + r.irb + r.ssc);
    let turn = strand_of(&hits, "ndhf", ssc_from, ssc_to) == Some(true);
    if turn {
        let t = revcomp(&s[ssc_from..ssc_to]);
        s[ssc_from..ssc_to].copy_from_slice(&t);
    }
    (
        s,
        json!({
            "layout": "LSC-IRb-SSC-IRa",
            "lsc": r.lsc, "irb": r.irb, "ssc": r.ssc, "ira": r.ira,
            "rotated_by": rotated,
            "reverse_complemented": flip,
            "ssc_turned": turn,
        }),
    )
}

/// Rewrite the circular records of a plastid FASTA in the conventional layout, in place; linear
/// records are left as they are. Returns one report per record.
pub fn rewrite_fasta(path: &Path, panel: &Panel) -> Result<Vec<Value>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut records: Vec<(String, Vec<u8>)> = Vec::new();
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            records.push((h.to_string(), Vec::new()));
        } else if let Some(r) = records.last_mut() {
            r.1.extend_from_slice(line.trim().as_bytes());
        }
    }
    let mut out = String::with_capacity(text.len() + 256);
    let mut reports = Vec::new();
    for (header, seq) in records {
        let circular = header.split_whitespace().any(|t| t == "circular=true");
        let mut fields: Vec<String> = header
            .split_whitespace()
            .filter(|t| !["layout=", "rotated_by=", "reverse_complemented=", "ssc_turned="].iter().any(|p| t.starts_with(p)))
            .map(str::to_string)
            .collect();
        let seq = if circular {
            let (s, rep) = layout(&seq, panel);
            fields.push(format!("layout={}", rep["layout"].as_str().unwrap_or("")));
            fields.push(format!("rotated_by={}", rep["rotated_by"]));
            fields.push(format!("reverse_complemented={}", rep["reverse_complemented"]));
            fields.push(format!("ssc_turned={}", rep["ssc_turned"]));
            let mut rep = rep;
            rep["name"] = json!(fields.first().cloned().unwrap_or_default());
            reports.push(rep);
            s
        } else {
            seq
        };
        out.push('>');
        out.push_str(&fields.join(" "));
        out.push('\n');
        for chunk in seq.chunks(80) {
            out.push_str(std::str::from_utf8(chunk).unwrap_or(""));
            out.push('\n');
        }
    }
    fs::write(path, out).with_context(|| format!("writing {}", path.display()))?;
    Ok(reports)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A deterministic pseudo-random sequence (no long repeats by chance).
    fn random(n: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x % 4) as usize]
            })
            .collect()
    }

    fn plastome(lsc: &[u8], ir: &[u8], ssc: &[u8]) -> Vec<u8> {
        [lsc, ir, ssc, &revcomp(ir)].concat()
    }

    #[test]
    fn one_supported_local_insertion_repairs_both_long_ir_copies() {
        let mut lsc = random(41_000, 202);
        let mut ssc = random(2_500, 203);
        lsc[0] = b'A';
        *lsc.last_mut().unwrap() = b'A';
        ssc[0] = b'C';
        *ssc.last_mut().unwrap() = b'C';
        let ir = random(31_000, 204);
        let insertion = random(650, 205);
        let draft = plastome(&lsc, &ir, &ssc);
        let start = lsc.len();
        let other = start + ir.len() + ssc.len();
        let approximate = [(start - 70, ir.len() + 90), (other - 25, ir.len() + 110)];
        assert_eq!(exact_repeat_core(&draft, approximate),
            Some([(start, ir.len()), (other, ir.len())]));
        let (mut true_ir, point) = (ir.clone(), 14_901);
        true_ir.splice(point..point, insertion);
        let fasta = std::env::temp_dir().join(format!("ovasm-ir-span-{}.fasta", std::process::id()));
        let mut reads = String::new();
        for i in 0..12 {
            let read = &true_ir[point - 920 + 11 * i..point + 1_570 - 13 * i];
            let read = if i % 2 == 0 { read.to_vec() } else { revcomp(read) };
            reads.push_str(&format!(">r{i}\n{}\n", std::str::from_utf8(&read).unwrap()));
        }
        fs::write(&fasta, reads).unwrap();
        let repaired = polish_long_ir(&draft, std::slice::from_ref(&fasta), None, &[]).unwrap();
        fs::remove_file(fasta).unwrap();
        let (sequence, evidence) = repaired.expect("a consistent local read span");
        assert_eq!(sequence, plastome(&lsc, &true_ir, &ssc));
        assert_eq!(evidence.len(), 1);
        assert_eq!(evidence[0]["inserted_bp_per_copy"], 650);
    }

    #[test]
    fn restores_a_large_single_copy_tandem_once_and_rejects_novel_sequence() {
        let mut prefix = random(14_000, 1201);
        let mut suffix = random(25_000, 1202);
        let unit = random(1_568, 1203);
        let ir = random(31_000, 1204);
        let mut ssc = random(2_800, 1205);
        prefix[0] = b'A';
        *suffix.last_mut().unwrap() = b'A';
        ssc[0] = b'C';
        *ssc.last_mut().unwrap() = b'C';
        let old_lsc = [prefix.as_slice(), &unit, &suffix].concat();
        let draft = plastome(&old_lsc, &ir, &ssc);
        let fasta = std::env::temp_dir().join(format!("ovasm-lsc-tandem-{}.fa", std::process::id()));

        let novel = random(unit.len(), 1206);
        for added in [&unit, &novel] {
            let lsc = [prefix.as_slice(), &unit, added, &suffix].concat();
            let first = prefix.len();
            let end = first + unit.len() + added.len();
            let mut reads = String::new();
            for i in 0..16 {
                let read = &lsc[first - 1100 + 9 * i..end + 1050 - 11 * i];
                let oriented = if i % 2 == 0 { read.to_vec() } else { revcomp(read) };
                reads.push_str(&format!(">lsc{i}\n{}\n", std::str::from_utf8(&oriented).unwrap()));
            }
            fs::write(&fasta, reads).unwrap();
            let result = polish_long_ir(&draft, std::slice::from_ref(&fasta), None, &[]).unwrap();
            if added == &unit {
                let (sequence, evidence) = result.expect("the raw reads span both copies of the tandem");
                assert_eq!(sequence, plastome(&lsc, &ir, &ssc));
                assert_eq!(evidence.len(), 1);
                assert_eq!(evidence[0]["region"], "LSC");
                assert_eq!(evidence[0]["inserted_bp"], unit.len());
            } else {
                assert!(result.is_none(), "single-copy repeat polishing must not import novel sequence");
            }
        }
        fs::remove_file(fasta).unwrap();
    }

    #[test]
    fn reads_across_multiple_repeat_copies_disqualify_the_internal_flank() {
        let centers = [51, FLANK_BLOCK + 51, 2 * FLANK_BLOCK + 51];
        let mut repeats = [FlankRepeatEvidence::default(); 3];
        let place = |read, tandem, repeats: &mut [_]| {
            let mut hits = FxHashMap::default();
            for (block, center) in centers.into_iter().enumerate() {
                let mut offsets = vec![(100, center - 20), (100, center), (100, center + 20)];
                if block == 1 && tandem {
                    offsets.push((2_807, center));
                }
                hits.insert(block, offsets);
            }
            placed_flanks(&mut hits, &centers, read, repeats)
        };
        assert_eq!(place(0, false, &mut repeats).len(), 3);
        for molecule in [1, 1, 2] {
            assert_eq!(place(molecule, true, &mut repeats).len(), 2);
        }
        assert!(!repeats[1].repeated(), "duplicate records are one witness");
        assert_eq!(place(3, true, &mut repeats).len(), 2);
        assert!(repeats[1].repeated());
        let mut subsequent = place(4, false, &mut repeats);
        subsequent.sort_unstable();
        assert_eq!(subsequent, vec![
            (centers[0], centers[0] + 100), (centers[2], centers[2] + 100),
        ]);
    }

    #[test]
    fn outer_flanks_restore_a_collapsed_tandem_despite_short_internal_reads() {
        assert_exterior_flanks_restore_tandem(2_707, 3, false);
    }

    #[test]
    fn exterior_flanks_beyond_the_short_window_still_restore_a_tandem() {
        assert_exterior_flanks_restore_tandem(5_500, 2, false);
    }

    #[test]
    fn retained_raw_reads_restore_tandem_when_library_probe_misses_it() {
        assert_exterior_flanks_restore_tandem(5_500, 2, true);
    }

    #[test]
    fn retained_span_support_is_deduplicated_and_does_not_replace_a_complete_probe() {
        let mut primary = SpanReads { lengths: vec![(1, 1_000); 2], ..SpanReads::default() };
        let retained = SpanReads { lengths: vec![(1, 2_000), (2, 2_000), (2, 2_000)], ..SpanReads::default() };
        assert_eq!(primary.complete_from_retained(retained), (1, true));
        assert_eq!(primary.lengths, [(1, 1_000), (2, 2_000)]);

        let mut primary = SpanReads {
            lengths: (0..MIN_SPANNING_READS as u64).map(|id| (id, 1_000)).collect(),
            ..SpanReads::default()
        };
        let retained = SpanReads { lengths: vec![(100, 2_000)], ..SpanReads::default() };
        assert_eq!(primary.complete_from_retained(retained), (MIN_SPANNING_READS, false));
        assert!(primary.lengths.iter().all(|span| span.1 == 1_000));
    }

    fn assert_exterior_flanks_restore_tandem(unit_bp: usize, copies: usize, use_retained: bool) {
        let mut lsc = random(41_000, 304);
        let mut ssc = random(2_500, 305);
        lsc[0] = b'A';
        *lsc.last_mut().unwrap() = b'A';
        ssc[0] = b'C';
        *ssc.last_mut().unwrap() = b'C';
        let prefix = random(13_000, 306);
        let unit = random(unit_bp, 307);
        let suffix = random(16_000, 308);
        let old_ir = [&prefix[..], &unit, &suffix].concat();
        let true_ir = [&prefix[..], &unit.repeat(copies), &suffix].concat();
        let end = prefix.len() + copies * unit.len();
        let fasta = std::env::temp_dir().join(format!(
            "ovasm-ir-tandem-span-{}-{unit_bp}-{use_retained}.fasta",
            std::process::id()
        ));
        let mut reads = String::new();
        for i in 0..12 {
            let span = &true_ir[prefix.len() - 950 + i..end + 850 - i];
            let read = if i % 2 == 0 { span.to_vec() } else { revcomp(span) };
            reads.push_str(&format!(">outer{i}\n{}\n", std::str::from_utf8(&read).unwrap()));
        }
        // These reads start within the last tandem copy. Draft-only anchors
        // make them appear to span the collapsed array at its shorter length.
        for i in 0..24 {
            let read = &true_ir[end - unit.len() + 90 + i..end + 600 - i];
            reads.push_str(&format!(">internal{i}\n{}\n", std::str::from_utf8(read).unwrap()));
        }
        fs::write(&fasta, reads).unwrap();
        let paths = std::slice::from_ref(&fasta);
        let (primary, retained) = if use_retained { (&[][..], paths) } else { (paths, &[][..]) };
        let repaired = polish_long_ir(
            &plastome(&lsc, &old_ir, &ssc), primary, use_retained.then_some(320), retained
        ).unwrap();
        fs::remove_file(fasta).unwrap();
        let (sequence, evidence) = repaired.expect("the exterior flanks span the additional tandem copies");
        assert_eq!(sequence, plastome(&lsc, &true_ir, &ssc));
        assert_eq!(evidence.len(), 1);
        assert_eq!(evidence[0]["inserted_bp_per_copy"], (copies - 1) * unit.len());
        let span = evidence[0]["draft_ir_end0"].as_u64().unwrap()
            - evidence[0]["draft_ir_start0"].as_u64().unwrap();
        if unit_bp > 4_500 {
            assert!(span > 4_500, "supported exterior window {span} bp");
        }
        assert!(evidence[0]["repeated_flank_blocks_excluded"].as_u64().unwrap() > 0);
        if use_retained {
            assert_eq!(evidence[0]["original_spanning_reads"], 0);
            assert!(evidence[0]["examined_retained_read_bases"].as_u64().unwrap() > 0);
        }
    }

    #[test]
    fn rotation_strand_and_ssc_turn_come_back_to_one_layout() {
        let (lsc, ir, ssc) = (random(8000, 1), random(2500, 2), random(1500, 3));
        let canon = plastome(&lsc, &ir, &ssc);
        let panel = Panel::embedded(6, &[]).unwrap();
        let (want, rep) = layout(&canon, &panel);
        assert_eq!(rep["layout"], "LSC-IRb-SSC-IRa");
        // the repeat is the longest exact inverted repeat: bases at the single-copy ends that
        // happen to pair with each other join it (here a few at the SSC), as in real plastomes
        let (l, s) = (rep["lsc"].as_u64().unwrap(), rep["ssc"].as_u64().unwrap());
        assert!((7980..=8000).contains(&l) && (1480..=1500).contains(&s), "{rep}");
        assert_eq!(rep["lsc"].as_u64().unwrap() + rep["irb"].as_u64().unwrap() + s + rep["ira"].as_u64().unwrap(), 14_500);
        // without genes the strand stays; any rotation of either strand gives one of two sequences
        let rc_want = {
            let mut s = revcomp(&want);
            s.rotate_left(want.len() - l as usize);
            s
        };
        for start in [0, 123, 8000, 9100, 12_400] {
            let mut s = canon.clone();
            s.rotate_left(start);
            assert_eq!(layout(&s, &panel).0, want, "rotation {start}");
            let (r, _) = layout(&revcomp(&s), &panel);
            assert_eq!(r, rc_want, "reverse complement, rotation {start}");
        }
        // applying it twice changes nothing
        assert_eq!(layout(&want, &panel).0, want);
    }

    #[test]
    fn a_molecule_without_an_inverted_repeat_is_left_where_it_starts() {
        let s = random(12_000, 9);
        let panel = Panel::embedded(6, &[]).unwrap();
        let (out, rep) = layout(&s, &panel);
        assert_eq!(rep["layout"], "no_inverted_repeat");
        assert_eq!(out, s);
    }

    #[test]
    fn copies_with_a_few_differences_are_one_repeat() {
        let (lsc, ir, ssc) = (random(8000, 4), random(3000, 5), random(1500, 6));
        let mut ira = revcomp(&ir);
        for i in [400, 1100, 2000] {
            ira[i] = if ira[i] == b'A' { b'C' } else { b'A' };
        }
        let s = [lsc.as_slice(), &ir, &ssc, &ira].concat();
        let rep = layout(&s, &Panel::embedded(6, &[]).unwrap()).1;
        assert_eq!(rep["layout"], "LSC-IRb-SSC-IRa");
        assert_eq!(rep["lsc"].as_u64(), Some(8000));
    }
}
