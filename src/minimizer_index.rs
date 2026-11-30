//! Compact `(w = 160, k = 21)` minimizer inverted index over cached long reads.
//!
//! Any exact match of at least `MINIMIZER_W + MINIMIZER_K - 1 = 180` bases between a read and
//! the recruitment bait's newly added k-mers (`delta`) is mathematically guaranteed to contain at
//! least one indexed minimizer bucket, enabling Pass 2..N to skip untouched `Call::Other` reads
//! with zero biological drift while keeping index RAM bounded.

use std::collections::VecDeque;
use std::sync::atomic::{AtomicU32, Ordering};

use anyhow::Result;
use rayon::prelude::*;

use crate::bait::BaitSet;
use crate::kmer::{CanonicalKmers, PackedKmers};
use crate::replay::Replay;

pub const MINIMIZER_K: usize = 21;
pub const MINIMIZER_W: usize = 160;
const BUCKET_BITS: u32 = 24;
const NUM_BUCKETS: usize = 1 << BUCKET_BITS;
const BUCKET_MASK: u32 = (NUM_BUCKETS - 1) as u32;

#[inline]
fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[inline]
fn extract_from_iter(
    kmers: impl Iterator<Item = (usize, u64)>,
    out: &mut Vec<u32>,
) {
    out.clear();
    let mut dq: VecDeque<(usize, u64)> = VecDeque::with_capacity(MINIMIZER_W + 4);
    let mut run_start = 0usize;
    let mut prev_pos = 0usize;
    let mut cont = false;
    let mut last_emitted_pos: Option<usize> = None;

    for (pos, km) in kmers {
        let h = mix64(km);
        if !cont || pos != prev_pos + 1 {
            dq.clear();
            run_start = pos;
            last_emitted_pos = None;
        }
        cont = true;
        prev_pos = pos;
        while dq.back().is_some_and(|&(_, bh)| bh >= h) {
            dq.pop_back();
        }
        dq.push_back((pos, h));
        let win_start = pos.saturating_sub(MINIMIZER_W - 1);
        while dq.front().is_some_and(|&(fpos, _)| fpos < win_start) {
            dq.pop_front();
        }
        if pos + 1 - run_start >= MINIMIZER_W {
            let &(fpos, fh) = dq.front().unwrap();
            if last_emitted_pos != Some(fpos) {
                last_emitted_pos = Some(fpos);
                out.push((fh as u32) & BUCKET_MASK);
            }
        }
    }
    out.sort_unstable();
    out.dedup();
}

pub fn extract_minimizer_buckets_packed(packed: &[u8], len: usize, out: &mut Vec<u32>) {
    extract_from_iter(PackedKmers::new(packed, len, MINIMIZER_K).enumerate(), out);
}

pub fn extract_minimizer_buckets_seq(seq: &[u8], out: &mut Vec<u32>) {
    extract_from_iter(CanonicalKmers::new(seq, MINIMIZER_K), out);
}

pub struct MinimizerIndex {
    offsets: Vec<u32>,
    postings: Vec<u32>,
}

impl MinimizerIndex {
    /// Build a CSR minimizer index over reads in `replay` where `skip_mask` bit is 0 (`Call::Other`
    /// with `bound == 0` and `len >= 1000`). Returns `Ok(None)` cleanly if postings would exceed
    /// `max_postings_bytes` so recruitment can fall back without exceeding RAM limits.
    pub fn build(
        replay: &Replay,
        always_check: &[u8],
        max_postings_bytes: usize,
    ) -> Result<Option<Self>> {
        let t0 = std::time::Instant::now();
        let max_postings = (max_postings_bytes / std::mem::size_of::<u32>()).min(u32::MAX as usize - 1);
        let counts: Vec<AtomicU32> = (0..NUM_BUCKETS).map(|_| AtomicU32::new(0)).collect();

        // Pass A: count bucket frequencies in parallel across eligible reads.
        let (rx, reader) = replay.batches_lazy();
        let mut base_id = 0usize;
        for batch in rx {
            let first = base_id;
            base_id += batch.len();
            batch.par_chunks(128).enumerate().for_each(|(cidx, chunk)| {
                let mut local = Vec::with_capacity(256);
                let cstart = first + cidx * 128;
                for (j, entry) in chunk.iter().enumerate() {
                    let rid = cstart + j;
                    if always_check.get(rid >> 3).is_some_and(|&b| (b & (1 << (rid & 7))) != 0) {
                        continue;
                    }
                    match &entry.packed {
                        Some(packed) => extract_minimizer_buckets_packed(packed, entry.len, &mut local),
                        None => extract_minimizer_buckets_seq(&entry.rec.seq, &mut local),
                    }
                    for &b in &local {
                        counts[b as usize].fetch_add(1, Ordering::Relaxed);
                    }
                }
            });
        }
        reader.join().expect("cache reader panicked")?;

        let mut offsets = Vec::with_capacity(NUM_BUCKETS + 1);
        let mut total = 0usize;
        offsets.push(0);
        for c in &counts {
            total += c.load(Ordering::Relaxed) as usize;
            if total > max_postings {
                drop(counts);
                eprintln!(
                    "[ovasm] recruit: minimizer index needs > {} MB, falling back to full scan",
                    max_postings_bytes >> 20
                );
                return Ok(None);
            }
            offsets.push(total as u32);
        }
        drop(counts);

        let mut postings = vec![0u32; total];
        let cursors: Vec<AtomicU32> = offsets[..NUM_BUCKETS]
            .iter()
            .map(|&off| AtomicU32::new(off))
            .collect();

        // Pass B: populate CSR postings in parallel.
        let postings_addr = postings.as_mut_ptr() as usize;
        let (rx2, reader2) = replay.batches_lazy();
        let mut base_id2 = 0usize;
        for batch in rx2 {
            let first = base_id2;
            base_id2 += batch.len();
            batch.par_chunks(128).enumerate().for_each(|(cidx, chunk)| {
                let mut local = Vec::with_capacity(256);
                let cstart = first + cidx * 128;
                let base_ptr = postings_addr as *mut u32;
                for (j, entry) in chunk.iter().enumerate() {
                    let rid = cstart + j;
                    if always_check.get(rid >> 3).is_some_and(|&b| (b & (1 << (rid & 7))) != 0) {
                        continue;
                    }
                    match &entry.packed {
                        Some(packed) => extract_minimizer_buckets_packed(packed, entry.len, &mut local),
                        None => extract_minimizer_buckets_seq(&entry.rec.seq, &mut local),
                    }
                    let rid_u32 = rid as u32;
                    for &b in &local {
                        let slot = cursors[b as usize].fetch_add(1, Ordering::Relaxed) as usize;
                        // SAFETY: prefix sums reserve a disjoint `[offsets[b], offsets[b+1])` slice per bucket,
                        // and `cursors[b]` yields unique strictly-increasing indices inside that slice.
                        unsafe {
                            *base_ptr.add(slot) = rid_u32;
                        }
                    }
                }
            });
        }
        reader2.join().expect("cache reader panicked")?;
        drop(cursors);

        eprintln!(
            "[ovasm] recruit: built minimizer index (w={MINIMIZER_W}, k={MINIMIZER_K}, {:.1}M postings, {:.0} MB) in {:.1}s",
            total as f64 / 1e6,
            (total * 4 + offsets.len() * 4) as f64 / (1024.0 * 1024.0),
            t0.elapsed().as_secs_f64()
        );
        Ok(Some(Self { offsets, postings }))
    }

    /// Set bit `rid` in `out_bits` for every indexed read sharing a minimizer bucket with `delta`.
    /// Returns `false` if posting traversal exceeds `max_postings_scan` (caller falls back cleanly).
    pub fn query_delta(&self, delta: &BaitSet, out_bits: &mut [u8], max_postings_scan: usize) -> bool {
        let mut buckets: Vec<u32> = delta
            .keys()
            .map(|km| (mix64(km) as u32) & BUCKET_MASK)
            .collect();
        buckets.sort_unstable();
        buckets.dedup();
        let mut total_hits = 0usize;
        for &b in &buckets {
            let start = self.offsets[b as usize] as usize;
            let end = self.offsets[b as usize + 1] as usize;
            total_hits += end - start;
            if total_hits > max_postings_scan {
                return false;
            }
        }
        for b in buckets {
            let start = self.offsets[b as usize] as usize;
            let end = self.offsets[b as usize + 1] as usize;
            for &rid in &self.postings[start..end] {
                let r = rid as usize;
                out_bits[r >> 3] |= 1 << (r & 7);
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recruit::Rec;

    fn pseudo_random(n: usize, seed: u64) -> Vec<u8> {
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

    #[test]
    fn packed_and_seq_minimizers_match_and_catch_180bp_overlap() {
        let a = pseudo_random(1_000, 42);
        let overlap = pseudo_random(185, 77);
        let b = pseudo_random(1_000, 99);
        let read = [&a[..400], &overlap, &b[..500]].concat();
        let mut packed = vec![0u8; read.len().div_ceil(4)];
        for (i, &ch) in read.iter().enumerate() {
            let v = match ch { b'A' => 0, b'C' => 1, b'G' => 2, b'T' => 3, _ => unreachable!() };
            packed[i / 4] |= v << (2 * (i % 4));
        }

        let mut b_seq = Vec::new();
        let mut b_pack = Vec::new();
        extract_minimizer_buckets_seq(&read, &mut b_seq);
        extract_minimizer_buckets_packed(&packed, read.len(), &mut b_pack);
        assert_eq!(b_seq, b_pack);
        assert!(!b_seq.is_empty());

        let mut delta = BaitSet::new(MINIMIZER_K);
        let t = delta.target("mt").unwrap();
        delta.add_sequence(t, &overlap);
        let d_buckets: Vec<u32> = delta.keys().map(|km| (mix64(km) as u32) & BUCKET_MASK).collect();
        assert!(b_seq.iter().any(|b| d_buckets.contains(b)));
    }

    #[test]
    fn minimizer_index_queries_exact_matching_reads_and_respects_budget() {
        let dir = std::env::temp_dir().join(format!("ovasm-minidx-{}", std::process::id()));
        std::fs::remove_dir_all(&dir).ok();
        let mut cache = Replay::new(&dir).unwrap();
        let shared = pseudo_random(200, 501);
        let r0 = [pseudo_random(600, 1), shared.clone(), pseudo_random(600, 2)].concat();
        let r1 = pseudo_random(1400, 3);
        let r2 = [pseudo_random(500, 4), b"NNNNN".to_vec(), shared.clone(), pseudo_random(500, 5)].concat();
        let entries: Vec<_> = [r0, r1, r2]
            .into_iter()
            .enumerate()
            .map(|(i, seq)| crate::replay::Entry {
                len: seq.len(),
                rec: Rec { id: format!("r{i}").into_bytes(), seq, qual: None },
                packed: None,
            })
            .collect();
        cache.store(&entries).unwrap();
        cache.finish().unwrap();

        let always = [0u8; 1]; // inspect all 3 reads
        assert!(MinimizerIndex::build(&cache, &always, 8).unwrap().is_none());
        let idx = MinimizerIndex::build(&cache, &always, 64 << 20).unwrap().unwrap();

        let mut delta = BaitSet::new(MINIMIZER_K);
        let t = delta.target("mt").unwrap();
        delta.add_sequence(t, &shared);

        let mut out_bits = [0u8; 1];
        assert!(idx.query_delta(&delta, &mut out_bits, 100));
        assert_eq!(out_bits[0] & 0b111, 0b101, "expected reads 0 and 2 hit, read 1 missed");
        assert!(!idx.query_delta(&delta, &mut out_bits, 1));

        cache.remove().unwrap();
        std::fs::remove_dir_all(&dir).ok();
    }
}
