//! Bait k-mer sets: canonical k-mer -> bitmask of organelle targets it came from.

use std::path::Path;

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use crate::kmer::CanonicalKmers;

/// At most 8 targets (one bit each in the `u8` mask).
pub const MAX_TARGETS: usize = 8;

#[derive(Debug, Clone, serde::Serialize)]
pub struct Target {
    pub name: String,
    /// Summed length of the seed sequences, used as the genome-size estimate for depth.
    pub seed_length: u64,
    pub seed_files: Vec<String>,
    /// Seeded from reads of the sample (`add_seed_reads`): complete, so never extended.
    pub from_reads: bool,
    /// The share of a read this target's bait must hold for the read to join it, where it is not
    /// the run's `ClassifyParams::min_cover` (`recruit::SHALLOW_MIN_COVER`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_cover: Option<f64>,
}

#[derive(Clone)]
pub struct BaitSet {
    pub k: usize,
    map: FxHashMap<u64, u8>,
    pub targets: Vec<Target>,
    lookup: Option<LookupIndex>,
    changes: Option<FxHashMap<u64, u8>>,
    /// Bitmask of target indices whose bait set gained k-mers since the last `take_changes`.
    pub changed_targets: u8,
    /// The reads are high-error long reads (PacBio CLR; `find recruit --high-error`, set only by
    /// `ovasm run ont` when it detects them): solid k-mers from reads are counted with
    /// `SolidCounting::HighError`. Off: `SolidCounting::Exact`, as before the CLR changes.
    pub high_error: bool,
}

/// Read-only index of the bait used during one scan: a blocked Bloom filter (three bits in one
/// 64-byte block per key) in front of an exact open-addressing copy of the key-to-mask map. A
/// clear bit proves absence; a set one is settled by the table, so masks are exactly the map's.
///
/// Classification is bound by memory latency: a 10 kb HiFi read looks up ten thousand k-mers at
/// random places of a bait of ~10 million keys. The previous single-bit filter passed 12% of
/// absent keys on to the hash map (one more cache miss each), and the map's buckets could not be
/// prefetched. Here one block holds all of a key's bits (about 0.6% pass, 12 bits a key), the
/// table's slots can be prefetched (`BaitSet::scan_masks`) and a hit is a few probes in one line.
#[derive(Clone)]
struct LookupIndex {
    bloom: Vec<BloomBlock>,
    bloom_mask: usize,
    /// `EMPTY` for an unused slot; linear probing.
    keys: Vec<u64>,
    masks: Vec<u8>,
    table_mask: usize,
    /// Of a small set (a pass's change set): where in a read one of its k-mers can start.
    grid: Option<Grid>,
}

#[derive(Clone, Copy, Default)]
#[repr(align(64))]
struct BloomBlock([u64; 8]);

/// One bit for every `s`-mer (`s` < k) of the set's k-mers, on both strands, as a packed read
/// holds it (`grid_word`).
///
/// A k-mer holds `step` = k - s + 1 `s`-mers, one of them starting at a multiple of `step` in the
/// read: a read is asked for its `s`-mer at every `step`-th base only, and the k-mers around one
/// that is marked are then looked up as ever. So a read no k-mer of the set is in is cleared by a
/// tenth of the lookups, each in a bitmap of 0.5-8 MB, and exactly the same k-mers are found.
/// A replay pass asks every cached read for the k-mers the last extension changed: 216 of them
/// against 9.2 Gb (Galium aparine's third pass, 15 s on 8 threads before).
#[derive(Clone)]
struct Grid {
    bits: Vec<u64>,
    s: usize,
    step: usize,
}

impl Grid {
    /// `s` by the set's size, so that a few percent of the bitmap at most is marked (each k-mer
    /// marks `2 * step` words); none for a set the bitmap would not thin out, nor for a k whose
    /// k-mer and a byte's offset do not fit one 64-bit load of the packed read.
    fn build(map: &FxHashMap<u64, u8>, k: usize) -> Option<Self> {
        let s = match map.len() {
            0 => return None,
            1..=4_000 => 11,
            4_001..=25_000 => 12,
            25_001..=100_000 => 13,
            _ => return None,
        };
        if k < s + 4 || k > 29 {
            return None;
        }
        Some(Self::build_at_width(map, k, s))
    }

    /// A large extension usually adds overlapping words from a few read blocks. Its actual
    /// number of distinct 13-mers can still be small. Use at most 8 MiB here and keep the normal
    /// lookup for classes of deltas for which the extra grid would not save enough probes.
    fn build_for_large_delta(map: &FxHashMap<u64, u8>, k: usize) -> Option<Self> {
        const SHORT_WORD: usize = 13;
        if !(100_001..=2_000_000).contains(&map.len()) || !(SHORT_WORD + 4..=29).contains(&k) {
            return None;
        }
        let grid = Self::build_at_width(map, k, SHORT_WORD);
        let occupied: usize = grid.bits.iter().map(|word| word.count_ones() as usize).sum();
        (occupied <= grid.bits.len() * 8).then_some(grid)
    }

    fn build_at_width(map: &FxHashMap<u64, u8>, k: usize, s: usize) -> Self {
        let step = k - s + 1;
        let mut bits = vec![0u64; 1usize << (2 * s - 6)];
        let kmask = (1u64 << (2 * k)) - 1;
        let smask = (1u64 << (2 * s)) - 1;
        for &key in map.keys() {
            // the k-mer and its reverse complement, first base lowest (`grid_word`)
            for word in [group_reverse(key) >> (64 - 2 * k), !key & kmask] {
                for offset in 0..step {
                    let v = ((word >> (2 * offset)) & smask) as usize;
                    bits[v >> 6] |= 1u64 << (v & 63);
                }
            }
        }
        Self { bits, s, step }
    }
}

/// The 2-bit groups of a word in reverse order.
#[inline]
fn group_reverse(x: u64) -> u64 {
    let x = x.swap_bytes();
    let x = ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F) | ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4);
    ((x >> 2) & 0x3333_3333_3333_3333) | ((x & 0x3333_3333_3333_3333) << 2)
}

/// The bases of a packed read from `base` on, the first one lowest (two bits a base): at least 29
/// bases, zeros past the read's end.
#[inline]
fn grid_word(packed: &[u8], base: usize) -> u64 {
    let byte = base >> 2;
    let word = match packed.get(byte..byte + 8) {
        Some(bytes) => u64::from_le_bytes(bytes.try_into().unwrap()),
        None => {
            let mut bytes = [0u8; 8];
            let rest = packed.get(byte..).unwrap_or(&[]);
            bytes[..rest.len()].copy_from_slice(rest);
            u64::from_le_bytes(bytes)
        }
    };
    word >> (2 * (base & 3))
}

/// No canonical k-mer (at most 62 bits, `MAX_K` 31) is all ones.
const EMPTY: u64 = u64::MAX;
const BLOOM_BITS_PER_KEY: usize = 12;

/// Half of MurmurHash3's finalizer: k-mer codes are far from uniform in their low bits, and one
/// multiply keeps a lookup of a small (cache-resident) set as cheap as the bit test it is.
#[inline]
fn mix(key: u64) -> u64 {
    let h = (key ^ (key >> 33)).wrapping_mul(0xFF51_AFD7_ED55_8CCD);
    h ^ (h >> 33)
}

/// An index this small stays in cache: `scan_masks` looks it up without prefetching.
const PREFETCH_FROM_BYTES: usize = 4 << 20;

#[inline]
fn prefetch<T>(r: &T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: a prefetch is only a hint; `r` is a valid reference.
    unsafe {
        core::arch::x86_64::_mm_prefetch(r as *const T as *const i8, core::arch::x86_64::_MM_HINT_T0);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = r;
}

impl LookupIndex {
    fn build(map: &FxHashMap<u64, u8>, k: usize) -> Self {
        let n = map.len();
        let blocks = (n * BLOOM_BITS_PER_KEY).div_ceil(512).max(1).next_power_of_two();
        // load at most 0.8: hits take a few probes; misses come here only past the filter
        let slots = (n * 5 / 4 + 1).max(16).next_power_of_two();
        let mut index = Self {
            bloom: vec![BloomBlock::default(); blocks],
            bloom_mask: blocks - 1,
            keys: vec![EMPTY; slots],
            masks: vec![0; slots],
            table_mask: slots - 1,
            grid: Grid::build(map, k),
        };
        for (&key, &mask) in map {
            let h = mix(key);
            let block = &mut index.bloom[h as usize & index.bloom_mask];
            for bit in Self::bits(h) {
                block.0[bit >> 6] |= 1u64 << (bit & 63);
            }
            let mut slot = Self::slot(h, index.table_mask);
            while index.keys[slot] != EMPTY {
                slot = (slot + 1) & index.table_mask;
            }
            index.keys[slot] = key;
            index.masks[slot] = mask;
        }
        index
    }

    /// Three bit positions in a 512-bit block, from bits the block index does not use.
    #[inline]
    fn bits(h: u64) -> [usize; 3] {
        [
            (h >> 37) as usize & 511,
            (h >> 46) as usize & 511,
            (h >> 55) as usize & 511,
        ]
    }

    #[inline]
    fn slot(h: u64, table_mask: usize) -> usize {
        h.rotate_left(32) as usize & table_mask
    }

    #[inline]
    fn may_contain(&self, h: u64) -> bool {
        let block = &self.bloom[h as usize & self.bloom_mask];
        Self::bits(h)
            .iter()
            .all(|&bit| block.0[bit >> 6] & (1u64 << (bit & 63)) != 0)
    }

    #[inline]
    fn exact(&self, key: u64, h: u64) -> u8 {
        let mut slot = Self::slot(h, self.table_mask);
        loop {
            let k = self.keys[slot];
            if k == key {
                return self.masks[slot];
            }
            if k == EMPTY {
                return 0;
            }
            slot = (slot + 1) & self.table_mask;
        }
    }

    #[inline]
    fn get(&self, key: u64) -> u8 {
        let h = mix(key);
        if self.may_contain(h) {
            self.exact(key, h)
        } else {
            0
        }
    }
}

/// How far ahead `scan_masks` prefetches: filter blocks `AHEAD` k-mers ahead, table slots of the
/// keys that passed `AHEAD / 2` ahead.
const AHEAD: usize = 16;

impl BaitSet {
    pub fn new(k: usize) -> Self {
        Self {
            k,
            map: FxHashMap::default(),
            targets: Vec::new(),
            lookup: None,
            changes: None,
            changed_targets: 0,
            high_error: false,
        }
    }

    /// How this bait counts solid k-mers from reads (`high_error`); `smooth_hist` applies to
    /// high-error reads only.
    pub(crate) fn solid_counting(&self, smooth_hist: bool) -> SolidCounting {
        if self.high_error {
            SolidCounting::HighError { smooth_hist }
        } else {
            SolidCounting::Exact
        }
    }

    /// Register a target name, returning its index (existing names are reused).
    pub fn target(&mut self, name: &str) -> Result<usize> {
        if let Some(i) = self.targets.iter().position(|t| t.name == name) {
            return Ok(i);
        }
        if self.targets.len() == MAX_TARGETS {
            bail!("at most {MAX_TARGETS} targets are supported");
        }
        self.targets.push(Target {
            name: name.to_string(),
            seed_length: 0,
            seed_files: Vec::new(),
            from_reads: false,
            min_cover: None,
        });
        Ok(self.targets.len() - 1)
    }

    /// The share of a read target `t`'s bait must hold for the read to join it.
    pub fn cover_of(&self, t: usize, default: f64) -> f64 {
        self.targets.get(t).and_then(|x| x.min_cover).unwrap_or(default)
    }

    /// The lowest `cover_of` of any target: what a read left out of every target can still reach.
    pub fn lowest_cover(&self, default: f64) -> f64 {
        self.targets.iter().map(|x| x.min_cover.unwrap_or(default)).fold(default, f64::min)
    }

    /// Add every canonical k-mer of every record in a FASTA/FASTQ(.gz) seed file.
    pub fn add_seed_file(&mut self, target: usize, path: &Path) -> Result<()> {
        let mut reader = needletail::parse_fastx_file(path)
            .with_context(|| format!("cannot read seed file {}", path.display()))?;
        while let Some(record) = reader.next() {
            let record =
                record.with_context(|| format!("malformed record in {}", path.display()))?;
            let seq = record.seq();
            self.targets[target].seed_length += seq.len() as u64;
            self.add_sequence(target, &seq);
        }
        self.targets[target]
            .seed_files
            .push(path.display().to_string());
        Ok(())
    }

    /// Seed a target from reads instead of a reference: the k-mers solid in them (see
    /// `solid_kmers`), e.g. corrected long reads of the same sample, to recruit its short reads.
    /// A reference seed from another accession lacks what the sample has and it does not
    /// (Nipponbare: the NC_011033 seed held 211 bp of a 1.4 kb stretch, which no short read was
    /// recruited for). The genome-size estimate is the number of solid k-mers.
    pub fn add_seed_reads(&mut self, target: usize, path: &Path, min_count: u32) -> Result<usize> {
        self.add_seed_reads_with_peak_fraction(target, path, min_count, SEED_PEAK_FRACTION)
    }

    /// Seed a target from reads using a caller-supplied `peak_fraction`; high-error reads
    /// (`high_error`) take the 5-bin smoothed depth peak (suppressing noisy CLR error-tail
    /// wiggles without biasing toward high-copy regions).
    pub fn add_seed_reads_with_peak_fraction(
        &mut self,
        target: usize,
        path: &Path,
        min_count: u32,
        peak_fraction: f64,
    ) -> Result<usize> {
        self.lookup = None;
        let mut reader = needletail::parse_fastx_file(path)
            .with_context(|| format!("cannot read seed reads {}", path.display()))?;
        let mut reads: Vec<Vec<u8>> = Vec::new();
        while let Some(record) = reader.next() {
            let record =
                record.with_context(|| format!("malformed record in {}", path.display()))?;
            reads.push(record.seq().into_owned());
        }
        let solid = solid_kmers_with(
            self.k,
            reads.iter().map(Vec::as_slice),
            min_count,
            peak_fraction,
            self.solid_counting(true),
        );
        let bit = 1u8 << target;
        for &kmer in &solid {
            let entry = self.map.entry(kmer).or_insert(0);
            if *entry & bit == 0 {
                if let Some(changes) = self.changes.as_mut() {
                    *changes.entry(kmer).or_insert(0) |= bit;
                    self.changed_targets |= bit;
                }
            }
            *entry |= bit;
        }
        self.targets[target].seed_length += solid.len() as u64;
        self.targets[target]
            .seed_files
            .push(format!("{} (reads)", path.display()));
        self.targets[target].from_reads = true;
        Ok(solid.len())
    }

    pub fn add_sequence(&mut self, target: usize, seq: &[u8]) {
        self.add_sequence_counted(target, seq);
    }

    /// `add_sequence`, returning how many k-mers were new to the target.
    pub fn add_sequence_counted(&mut self, target: usize, seq: &[u8]) -> usize {
        self.lookup = None;
        let bit = 1u8 << target;
        let mut added = 0;
        for (_, kmer) in CanonicalKmers::new(seq, self.k) {
            let entry = self.map.entry(kmer).or_insert(0);
            if *entry & bit == 0 {
                if let Some(changes) = self.changes.as_mut() {
                    *changes.entry(kmer).or_insert(0) |= bit;
                    self.changed_targets |= bit;
                }
                *entry |= bit;
                added += 1;
            }
        }
        added
    }

    /// Add k-mers seen in at least `min_count` recruited reads of a target (iterative baiting).
    ///
    /// Counting per read (not per occurrence) suppresses sequencing-error k-mers, which appear
    /// in only one read, while real organelle k-mers recur across hundreds of reads.
    pub fn extend_from_reads<'a, I>(&mut self, target: usize, reads: I, min_count: u32) -> usize
    where
        I: IntoIterator<Item = &'a [u8]>,
    {
        self.lookup = None;
        let bit = 1u8 << target;
        let mut added = 0;
        for kmer in solid_kmers_with(self.k, reads, min_count, 0.1, self.solid_counting(false)) {
            let entry = self.map.entry(kmer).or_insert(0);
            if *entry & bit == 0 {
                if let Some(changes) = self.changes.as_mut() {
                    *changes.entry(kmer).or_insert(0) |= bit;
                    self.changed_targets |= bit;
                }
                *entry |= bit;
                added += 1;
            }
        }
        added
    }

    /// The k-mers `extend_from_reads` would add to a target, without adding them.
    pub fn new_from_reads<'a, I>(&self, target: usize, reads: I, min_count: u32) -> Vec<u64>
    where
        I: IntoIterator<Item = &'a [u8]>,
    {
        let bit = 1u8 << target;
        solid_kmers_with(self.k, reads, min_count, 0.1, self.solid_counting(false))
            .into_iter()
            .filter(|kmer| self.map.get(kmer).map_or(true, |&m| m & bit == 0))
            .collect()
    }

    /// Number of k-mers currently assigned to `target`, without allocating.
    pub fn target_kmer_count(&self, target: usize) -> usize {
        let bit = 1u8 << target;
        self.map.values().filter(|&&m| m & bit != 0).count()
    }

    /// Add k-mers to a target; returns how many were new to it.
    pub fn add_kmers(&mut self, target: usize, kmers: &[u64]) -> usize {
        self.lookup = None;
        let bit = 1u8 << target;
        let mut added = 0;
        for &kmer in kmers {
            let entry = self.map.entry(kmer).or_insert(0);
            if *entry & bit == 0 {
                if let Some(changes) = self.changes.as_mut() {
                    *changes.entry(kmer).or_insert(0) |= bit;
                    self.changed_targets |= bit;
                }
                *entry |= bit;
                added += 1;
            }
        }
        added
    }

    #[inline]
    pub fn get(&self, kmer: u64) -> u8 {
        match &self.lookup {
            Some(index) => index.get(kmer),
            None => self.map.get(&kmer).copied().unwrap_or(0),
        }
    }

    /// `f(start, mask)` for every canonical k-mer of `seq` in order, as
    /// `CanonicalKmers::new(seq, k).map(|(pos, km)| (pos, self.get(km)))` gives them, with the
    /// prepared index's memory reads issued ahead so that their latencies overlap.
    #[inline]
    pub fn scan_masks_until(
        &self,
        keys: impl Iterator<Item = (usize, u64)>,
        mut f: impl FnMut(usize, u8) -> std::ops::ControlFlow<()>,
    ) {
        let index = match &self.lookup {
            Some(index) if index.bloom.len() * 64 + index.keys.len() * 9 >= PREFETCH_FROM_BYTES => index,
            _ => {
                for (pos, km) in keys {
                    if f(pos, self.get(km)).is_break() {
                        return;
                    }
                }
                return;
            }
        };
        // ring of (start, key, hash, passed the filter); entry i is filter-tested when i + AHEAD/2
        // arrives and resolved when i + AHEAD does
        let mut ring = [(0usize, 0u64, 0u64, false); AHEAD];
        let mut n = 0usize;
        let test = |e: &mut (usize, u64, u64, bool)| {
            e.3 = index.may_contain(e.2);
            if e.3 {
                prefetch(&index.keys[LookupIndex::slot(e.2, index.table_mask)]);
                prefetch(&index.masks[LookupIndex::slot(e.2, index.table_mask)]);
            }
        };
        for (pos, key) in keys {
            if n >= AHEAD {
                let e = ring[n % AHEAD];
                if f(e.0, if e.3 { index.exact(e.1, e.2) } else { 0 }).is_break() {
                    return;
                }
            }
            let h = mix(key);
            prefetch(&index.bloom[h as usize & index.bloom_mask]);
            ring[n % AHEAD] = (pos, key, h, false);
            if n >= AHEAD / 2 {
                test(&mut ring[(n - AHEAD / 2) % AHEAD]);
            }
            n += 1;
        }
        // the last AHEAD entries: those not yet filter-tested first, then all in order
        for i in n.saturating_sub(AHEAD / 2)..n {
            test(&mut ring[i % AHEAD]);
        }
        for i in n.saturating_sub(AHEAD)..n {
            let e = ring[i % AHEAD];
            if f(e.0, if e.3 { index.exact(e.1, e.2) } else { 0 }).is_break() {
                return;
            }
        }
    }

    #[inline]
    pub fn scan_masks(&self, seq: &[u8], mut f: impl FnMut(usize, u8)) {
        self.scan_masks_until(CanonicalKmers::new(seq, self.k), |pos, mask| {
            f(pos, mask);
            std::ops::ControlFlow::Continue(())
        });
    }

    #[inline]
    pub fn scan_masks_packed(&self, packed: &[u8], len: usize, mut f: impl FnMut(usize, u8)) {
        self.scan_masks_until(crate::kmer::PackedKmers::new(packed, len, self.k).enumerate(), |pos, mask| {
            f(pos, mask);
            std::ops::ControlFlow::Continue(())
        });
    }

    #[inline]
    pub fn scan_masks_packed_until(
        &self,
        packed: &[u8],
        len: usize,
        f: impl FnMut(usize, u8) -> std::ops::ControlFlow<()>,
    ) {
        self.scan_masks_until(crate::kmer::PackedKmers::new(packed, len, self.k).enumerate(), f);
    }

    /// `f(start, mask)` for the k-mers of a packed read (`kmer::PackedKmers`) that are in the set, in
    /// order: the calls `scan_masks_packed_until` makes with a mask that is not zero, and no others.
    /// A caller that does nothing for a zero mask gets the same result from either.
    ///
    /// Nearly every k-mer of nearly every read is absent from the set, and a call per absent k-mer
    /// through the iterator and the caller's closure cost about 12 ns of thread time each (Galium
    /// aparine HiFi, 9.2 Gb: 111-113 s of 8 threads a replay pass, 161 s for the first pass's
    /// classification). Here an absent k-mer costs its two shifts, a multiplication and the
    /// filter's block, and against a small set (`Grid`) one bitmap bit for `step` k-mers.
    #[inline]
    pub fn scan_hits_packed_until(
        &self,
        packed: &[u8],
        len: usize,
        mut f: impl FnMut(usize, u8) -> std::ops::ControlFlow<()>,
    ) {
        let k = self.k;
        let Some(index) = self.lookup.as_ref().filter(|_| len >= k) else {
            self.scan_masks_until(crate::kmer::PackedKmers::new(packed, len, k).enumerate(), |pos, mask| {
                if mask == 0 {
                    std::ops::ControlFlow::Continue(())
                } else {
                    f(pos, mask)
                }
            });
            return;
        };
        assert!(packed.len() * 4 >= len, "packed sequence shorter than its length");
        let kmask = (1u64 << (2 * k)) - 1;
        if let Some(grid) = &index.grid {
            let (s, step) = (grid.s, grid.step);
            let smask = (1u64 << (2 * s)) - 1;
            let last_start = len - k;
            let mut at = 0usize;
            while at + s <= len {
                let v = (grid_word(packed, at) & smask) as usize;
                if grid.bits[v >> 6] & (1u64 << (v & 63)) != 0 {
                    // the k-mers that hold the `s`-mer at `at`: no other grid point's
                    for start in at.saturating_sub(k - s)..=at.min(last_start) {
                        let word = grid_word(packed, start) & kmask;
                        let key = (group_reverse(word) >> (64 - 2 * k)).min(!word & kmask);
                        let mask = index.get(key);
                        if mask != 0 && f(start, mask).is_break() {
                            return;
                        }
                    }
                }
                at += step;
            }
            return;
        }
        let shift = (2 * (k - 1)) as u32;
        let (mut fwd, mut rev) = (0u64, 0u64);
        // SAFETY: every index is below `len`, and `packed` holds `len` bases (asserted above).
        let code = |i: usize| -> u64 { u64::from(unsafe { *packed.get_unchecked(i >> 2) } >> (2 * (i & 3))) & 3 };
        for i in 0..k - 1 {
            let c = code(i);
            fwd = ((fwd << 2) | c) & kmask;
            rev = (rev >> 2) | ((3 - c) << shift);
        }
        if index.bloom.len() * 64 + index.keys.len() * 9 < PREFETCH_FROM_BYTES {
            for i in k - 1..len {
                let c = code(i);
                fwd = ((fwd << 2) | c) & kmask;
                rev = (rev >> 2) | ((3 - c) << shift);
                let key = fwd.min(rev);
                let h = mix(key);
                if index.may_contain(h) {
                    let mask = index.exact(key, h);
                    if mask != 0 && f(i + 1 - k, mask).is_break() {
                        return;
                    }
                }
            }
            return;
        }
        // a large index: the filter blocks of a run of k-mers are fetched together, then the table
        // slots of those that passed, so that the memory latencies overlap (as `scan_masks_until`)
        const RUN: usize = 32;
        let mut keys = [0u64; RUN];
        let mut hashes = [0u64; RUN];
        let mut i = k - 1;
        while i < len {
            let n = RUN.min(len - i);
            for j in 0..n {
                let c = code(i + j);
                fwd = ((fwd << 2) | c) & kmask;
                rev = (rev >> 2) | ((3 - c) << shift);
                let key = fwd.min(rev);
                let h = mix(key);
                keys[j] = key;
                hashes[j] = h;
                prefetch(&index.bloom[h as usize & index.bloom_mask]);
            }
            let mut passed = 0u32;
            for j in 0..n {
                if index.may_contain(hashes[j]) {
                    passed |= 1 << j;
                    let slot = LookupIndex::slot(hashes[j], index.table_mask);
                    prefetch(&index.keys[slot]);
                    prefetch(&index.masks[slot]);
                }
            }
            while passed != 0 {
                let j = passed.trailing_zeros() as usize;
                passed &= passed - 1;
                let mask = index.exact(keys[j], hashes[j]);
                if mask != 0 && f(i + j + 1 - k, mask).is_break() {
                    return;
                }
            }
            i += n;
        }
    }

    /// Whether any k-mer of a packed read is in the set: `any_key` of its `kmer::PackedKmers`.
    #[inline]
    pub fn any_key_packed(&self, packed: &[u8], len: usize) -> bool {
        let mut any = false;
        self.scan_hits_packed_until(packed, len, |_, _| {
            any = true;
            std::ops::ControlFlow::Break(())
        });
        any
    }

    /// Whether any of `keys` is in the set, as `keys.any(|km| self.get(km) != 0)` says, with the
    /// lookups of a large prepared index prefetched like `scan_masks`. The replay passes ask this
    /// of every cached read against the k-mers the last extension changed.
    #[inline]
    pub fn any_key(&self, mut keys: impl Iterator<Item = u64>) -> bool {
        let index = match &self.lookup {
            Some(index) if index.bloom.len() * 64 + index.keys.len() * 9 >= PREFETCH_FROM_BYTES => index,
            _ => return keys.any(|km| self.get(km) != 0),
        };
        let mut ring = [(0u64, 0u64, false); AHEAD];
        let mut n = 0usize;
        let test = |e: &mut (u64, u64, bool)| {
            e.2 = index.may_contain(e.1);
            if e.2 {
                prefetch(&index.keys[LookupIndex::slot(e.1, index.table_mask)]);
            }
        };
        for key in keys.by_ref() {
            if n >= AHEAD {
                let e = ring[n % AHEAD];
                if e.2 && index.exact(e.0, e.1) != 0 {
                    return true;
                }
            }
            let h = mix(key);
            prefetch(&index.bloom[h as usize & index.bloom_mask]);
            ring[n % AHEAD] = (key, h, false);
            if n >= AHEAD / 2 {
                test(&mut ring[(n - AHEAD / 2) % AHEAD]);
            }
            n += 1;
        }
        for i in n.saturating_sub(AHEAD / 2)..n {
            test(&mut ring[i % AHEAD]);
        }
        (n.saturating_sub(AHEAD)..n).any(|i| {
            let e = ring[i % AHEAD];
            e.2 && index.exact(e.0, e.1) != 0
        })
    }

    /// The prepared index as `gpu_delta.cu` reads it: filter words (eight per block), block mask,
    /// table keys, table mask. Only the change set's are used there, whose masks are all 1.
    pub fn lookup_parts(&self) -> Option<(&[u64], u64, &[u64], u64)> {
        let index = self.lookup.as_ref()?;
        // SAFETY: a `BloomBlock` is eight `u64`s (64 bytes, no padding).
        let words = unsafe {
            std::slice::from_raw_parts(index.bloom.as_ptr().cast::<u64>(), index.bloom.len() * 8)
        };
        Some((words, index.bloom_mask as u64, &index.keys, index.table_mask as u64))
    }

    /// Preserve the effective bait, without retaining transient scan indexes.
    pub(crate) fn snapshot(&self) -> Self {
        Self { k: self.k, map: self.map.clone(), targets: self.targets.clone(), lookup: None, changes: None, changed_targets: 0, high_error: self.high_error }
    }

    /// Rebuild after extension, before scanning reads (see `LookupIndex`).
    /// This changes lookup cost only: masks and all classification scores are exact.
    pub fn prepare_lookup(&mut self) {
        self.lookup = Some(LookupIndex::build(&self.map, self.k));
    }

    /// Only replay needs mutation tracking. A new target bit on an existing key
    /// matters just as much as a new key: either can change a read's classification.
    pub fn track_changes(&mut self) {
        self.changes = Some(FxHashMap::default());
        self.changed_targets = 0;
    }

    pub fn take_changes(&mut self) -> Self {
        let map = std::mem::take(self.changes.as_mut().expect("tracking enabled"));
        let changed_targets = std::mem::take(&mut self.changed_targets);
        let mut delta = Self::new(self.k);
        delta.map = map;
        delta.changed_targets = changed_targets;
        delta.prepare_lookup();
        delta
    }

    /// The same changes and masks as `take_changes`, with a wider range of packed scans served
    /// by a short-word grid. The grid only rejects absent words. Exact lookup still supplies the
    /// positions and masks to the coverage and competition checks.
    pub(crate) fn take_changes_with_large_grid(&mut self) -> Self {
        let mut delta = self.take_changes();
        let index = delta.lookup.as_mut().expect("change-set lookup prepared");
        if index.grid.is_none() {
            index.grid = Grid::build_for_large_delta(&delta.map, delta.k);
        }
        delta
    }

    /// Extract the subset of k-mers whose target bitmask overlaps `keep_mask`, prepared for `any_key`.
    pub fn filter_targets(&self, keep_mask: u8) -> Self {
        let mut sub = Self::new(self.k);
        sub.map = self
            .map
            .iter()
            .filter_map(|(&k, &m)| {
                let masked = m & keep_mask;
                (masked != 0).then_some((k, masked))
            })
            .collect();
        sub.changed_targets = self.changed_targets & keep_mask;
        sub.prepare_lookup();
        sub
    }

    pub fn len(&self) -> usize {
        self.map.len()
    }

    pub fn keys(&self) -> impl Iterator<Item = u64> + '_ {
        self.map.keys().copied()
    }

    /// The canonical k-mers of one target.
    pub fn target_kmers(&self, target: usize) -> FxHashSet<u64> {
        let bit = 1u8 << target;
        self.map
            .iter()
            .filter(|&(_, &m)| m & bit != 0)
            .map(|(&x, _)| x)
            .collect()
    }
}

/// `SolidCounting::Exact`: the counting of every read type but high-error long reads.
/// Reads holding each canonical k-mer of `reads` (each read counted once), in shards of the k-mer
/// hash counted on the thread pool: every shard reads every read and counts only its own k-mers,
/// so together the shards hold the counts of one serial pass. Counting on one thread took most of
/// a recruitment pass's serial time after its scan.
fn read_kmer_counts(k: usize, reads: &[&[u8]]) -> Vec<FxHashMap<u64, u32>> {
    let shards = rayon::current_num_threads().clamp(1, 32);
    let total: usize = reads.iter().map(|r| r.len()).sum();
    let shards = if total < (1 << 20) { 1 } else { shards };
    let shard_of = |kmer: u64| ((kmer.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40) as usize) % shards;
    (0..shards)
        .into_par_iter()
        .map(|s| {
            let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
            let mut seen: FxHashSet<u64> = FxHashSet::default();
            for seq in reads {
                seen.clear();
                for (_, kmer) in CanonicalKmers::new(seq, k) {
                    if shard_of(kmer) == s && seen.insert(kmer) {
                        *counts.entry(kmer).or_insert(0) += 1;
                    }
                }
            }
            counts
        })
        .collect()
}

fn solid_kmers_exact<'a, I>(k: usize, reads: I, min_count: u32, peak_fraction: f64) -> Vec<u64>
where
    I: IntoIterator<Item = &'a [u8]>,
{
    let reads: Vec<&[u8]> = reads.into_iter().collect();
    let shards = read_kmer_counts(k, &reads);
    drop(reads);
    let mut hist = vec![0u64; 4098];
    for &n in shards.iter().flat_map(|c| c.values()) {
        hist[(n as usize).min(4097)] += 1;
    }
    let valley = (3..4097)
        .find(|&c| hist[c] <= hist[c - 1] && hist[c] < hist[c + 1])
        .unwrap_or(3);
    // The last bin holds every k-mer seen in more than 4,096 reads, and it is the peak of a
    // target deeper than that: left out, the peak fell in the error tail and recurrent errors
    // joined the bait (Medicago polymorpha plastid at ~10,000x: 1.15 M k-mers added to a
    // 125 kb genome in one pass).
    let peak = (valley..=4097).max_by_key(|&c| hist[c]).unwrap_or(valley);
    let threshold = min_count.max((peak_fraction * peak as f64) as u32);
    let mut out: Vec<u64> = shards
        .into_iter()
        .flatten()
        .filter(|&(_, n)| n >= threshold)
        .map(|(kmer, _)| kmer)
        .collect();
    out.sort_unstable();
    out
}

/// Seed reads keep k-mers from a quarter of the depth peak. Long reads recruited for an
/// organelle include NUMT-bearing nuclear reads (Nipponbare ONT: 67-205 kb reads), whose flanks
/// reach a tenth of the peak; as bait those flanks recruited 16,079 nuclear short reads that
/// assembled into separate tangles. From 0.1 to 0.25 of the peak, gold 21-mer recall went from
/// 99.65% to 99.64% and non-gold k-mers from 17,200 to 10,800.
pub const SEED_PEAK_FRACTION: f64 = 0.25;

/// Count independent .ovseed records when the trusted prescan is too shallow to
/// supply a three-record peak. The caller has already deduplicated read pairs.
pub(crate) fn solid_kmers_for_initial_bait<'a, I>(k: usize, reads: I, min_count: u32) -> Vec<u64>
where
    I: IntoIterator<Item = &'a [u8]>,
{
    if min_count != 2 {
        return solid_kmers(k, reads, min_count, SEED_PEAK_FRACTION);
    }
    let mut observed = FxHashSet::default();
    let mut shared = FxHashSet::default();
    let mut in_record = FxHashSet::default();
    for bases in reads {
        in_record.clear();
        for (_, word) in CanonicalKmers::new(bases, k) {
            if in_record.insert(word) && !observed.insert(word) {
                shared.insert(word);
            }
        }
    }
    let mut solid: Vec<_> = shared.into_iter().collect();
    solid.sort_unstable();
    solid
}

/// Canonical k-mers seen in at least `min_count` reads, and from `peak_fraction` of the depth
/// peak (a tenth for iterative extension).
///
/// Counting per read (not per occurrence) suppresses sequencing-error k-mers, which appear in only
/// one read, while real organelle k-mers recur across hundreds of reads. The depth-relative floor:
/// noisy reads (ONT, CLR) at hundreds of x produce millions of error k-mers seen a few times each,
/// and random short k-mers also occur in the nuclear genome, so a fixed small count lets extension
/// run away into nuclear reads. Keep k-mers from a tenth of the depth peak (the peak past the error
/// spike).
#[allow(dead_code)] // the crate calls `solid_kmers_with` with the bait's `SolidCounting`
pub fn solid_kmers<'a, I>(k: usize, reads: I, min_count: u32, peak_fraction: f64) -> Vec<u64>
where
    I: IntoIterator<Item = &'a [u8]>,
{
    solid_kmers_with(k, reads, min_count, peak_fraction, SolidCounting::Exact)
}

/// How `solid_kmers_with` counts k-mers and finds the depth peak.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolidCounting {
    /// Exact per-read counts and a 4,098-bin histogram whose last bin holds every count above
    /// 4,096: accurate reads (HiFi, ONT, short reads), unchanged by the CLR work.
    Exact,
    /// High-error long reads (PacBio CLR): k-mers enter the count table on their second read
    /// past a Bloom filter of 2^`HIGH_ERROR_BLOOM_LOG2_BITS` bits (single-read error k-mers stay
    /// out; a false positive counts one read more), the histogram runs to the largest count
    /// (`correct::HIST_MAX`), and with `smooth_hist` the valley and peak are read from a 5-bin
    /// moving average.
    HighError { smooth_hist: bool },
}

/// Bloom filter size (log2 bits, 128 MB) of `SolidCounting::HighError`.
const HIGH_ERROR_BLOOM_LOG2_BITS: u32 = 30;

/// `solid_kmers` counted as `counting` says (`SolidCounting`).
pub(crate) fn solid_kmers_with<'a, I>(
    k: usize,
    reads: I,
    min_count: u32,
    peak_fraction: f64,
    counting: SolidCounting,
) -> Vec<u64>
where
    I: IntoIterator<Item = &'a [u8]>,
{
    let smooth_hist = match counting {
        SolidCounting::Exact => return solid_kmers_exact(k, reads, min_count, peak_fraction),
        SolidCounting::HighError { smooth_hist } => smooth_hist,
    };
    let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
    if min_count >= 2 {
        let mut bloom = crate::correct::Bloom::new(HIGH_ERROR_BLOOM_LOG2_BITS);
        for seq in reads {
            let mut seen: FxHashSet<u64> = FxHashSet::default();
            for (_, kmer) in CanonicalKmers::new(seq, k) {
                if seen.insert(kmer) {
                    if !bloom.insert(kmer) {
                        continue;
                    }
                    *counts.entry(kmer).or_insert(1) += 1;
                }
            }
        }
    } else {
        for seq in reads {
            let mut seen: FxHashSet<u64> = FxHashSet::default();
            for (_, kmer) in CanonicalKmers::new(seq, k) {
                if seen.insert(kmer) {
                    *counts.entry(kmer).or_insert(0) += 1;
                }
            }
        }
    }
    let top = counts.values().copied().max().unwrap_or(0) as usize;
    if top < min_count as usize {
        return Vec::new();
    }
    let len = top.min(crate::correct::HIST_MAX) + 2;
    let mut hist = vec![0u64; len];
    for &n in counts.values() {
        hist[(n as usize).min(len - 1)] += 1;
    }
    // High-error seed-from-reads (`smooth_hist = true`) smooths the count histogram with an unweighted 5-bin
    // moving average (`c-2..=c+2`) so 1-bin wiggles on a noisy CLR error tail cannot impersonate
    // a peak without adding high-copy `c` weighting that would erase low-depth organelle regions.
    // Dynamic `len` up to `HIST_MAX` prevents the fixed 4,096-bin overflow of high-error reads.
    let peak = if smooth_hist && len >= 6 {
        let mut prefix = vec![0u64; len + 1];
        for c in 0..len {
            prefix[c + 1] = prefix[c] + hist[c];
        }
        let max_bin = len - 2;
        let sm5 = |c: usize| -> f64 {
            let lo = c.saturating_sub(2);
            let hi = (c + 2).min(max_bin);
            (prefix[hi + 1] - prefix[lo]) as f64 / (hi - lo + 1) as f64
        };
        let valley = (3..max_bin)
            .find(|&c| sm5(c) <= sm5(c - 1) && sm5(c) < sm5(c + 1))
            .unwrap_or(3);
        let best = (valley..=max_bin).max_by(|&a, &b| {
            sm5(a)
                .total_cmp(&sm5(b))
                .then_with(|| hist[a].cmp(&hist[b]))
        });
        if hist[len - 1] > 0 && best.is_none_or(|b| sm5(b) == 0.0) {
            max_bin as u32
        } else {
            best.unwrap_or(valley) as u32
        }
    } else {
        let valley = (3..len - 1)
            .find(|&c| hist[c] <= hist[c - 1] && hist[c] < hist[c + 1])
            .unwrap_or(3);
        (valley..len)
            .max_by_key(|&c| hist[c])
            .unwrap_or(valley) as u32
    };
    let threshold = min_count.max((peak_fraction * peak as f64) as u32);
    let mut out: Vec<u64> = counts
        .into_iter()
        .filter(|&(_, n)| n >= threshold)
        .map(|(kmer, _)| kmer)
        .collect();
    out.sort_unstable();
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_initial_bait_requires_two_records_for_each_word() {
        let first = b"AAAACGCAGTTAGAAA";
        let second = b"TCTCGCAGTTAGTGT";
        let shared = solid_kmers_for_initial_bait(5, [first.as_slice(), second.as_slice()], 2);
        assert!(!shared.is_empty());
        assert!(solid_kmers_for_initial_bait(5, [first.as_slice()], 2).is_empty());
        assert!(solid_kmers_for_initial_bait(5, [first.as_slice(), second.as_slice()], 3).is_empty());
    }

    #[test]
    fn tracking_includes_existing_keys_that_gain_another_target() {
        let seq = genome(1000, 401);
        let extra = genome(1000, 402);
        let mut bait = BaitSet::new(21);
        bait.target("a").unwrap();
        bait.target("b").unwrap();
        bait.add_sequence(0, &seq);
        let before = bait.clone();
        bait.track_changes();
        bait.add_sequence(1, &seq);
        bait.extend_from_reads(0, [extra.as_slice(), extra.as_slice(), extra.as_slice()], 3);
        let delta = bait.take_changes();
        for (&key, &mask) in &bait.map {
            assert_eq!(delta.get(key) != 0, before.get(key) != mask);
        }
        assert_eq!(bait.take_changes().len(), 0);
        assert!(CanonicalKmers::new(&seq, 21).all(|(_, key)| delta.get(key) != 0));
    }

    #[test]
    fn judging_then_adding_reads_matches_extending_from_them() {
        let (seq, extra) = (genome(1000, 403), genome(1000, 404));
        let reads = [seq.as_slice(), extra.as_slice(), extra.as_slice(), extra.as_slice()];
        let mut a = BaitSet::new(21);
        a.target("a").unwrap();
        a.add_sequence(0, &seq);
        let mut b = a.clone();
        let before = b.len();
        let n = a.extend_from_reads(0, reads, 3);
        let new = b.new_from_reads(0, reads, 3);
        assert!(n > 0);
        assert_eq!(new.len(), n);
        assert_eq!(b.len(), before, "judging adds nothing");
        assert_eq!(b.add_kmers(0, &new), n);
        assert_eq!(a.map, b.map);
    }

    fn genome(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed;
        (0..n)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(s >> 62) as usize]
            })
            .collect()
    }

    #[test]
    fn prepared_lookup_preserves_masks_and_extension_invalidates_it() {
        let mut bait = BaitSet::new(21);
        for t in 0..MAX_TARGETS {
            let target = bait.target(&format!("t{t}")).unwrap();
            bait.add_sequence(target, &genome(5000, t as u64 + 1));
        }
        let shared = genome(1000, 81);
        for t in 0..MAX_TARGETS {
            bait.add_sequence(t, &shared);
        }
        let exact = bait.clone();
        bait.prepare_lookup();
        for seq in [genome(100_000, 19), shared.clone(), genome(5000, 1)] {
            for (_, key) in CanonicalKmers::new(&seq, bait.k) {
                assert_eq!(bait.get(key), exact.get(key));
            }
        }
        assert!(CanonicalKmers::new(&shared, bait.k).all(|(_, key)| bait.get(key) == u8::MAX));
        let added = genome(1000, 101);
        bait.add_sequence(0, &added);
        assert!(CanonicalKmers::new(&added, bait.k).all(|(_, key)| bait.get(key) & 1 != 0));
        bait.prepare_lookup();
        bait.extend_from_reads(1, [added.as_slice(), added.as_slice(), added.as_slice()], 3);
        assert!(CanonicalKmers::new(&added, bait.k).all(|(_, key)| bait.get(key) & 3 == 3));
    }

    #[test]
    fn scanned_masks_are_the_lookups_in_order() {
        // 450,000 keys: an index past `PREFETCH_FROM_BYTES`, scanned with prefetching
        let mut bait = BaitSet::new(21);
        for t in 0..3 {
            let target = bait.target(&format!("t{t}")).unwrap();
            bait.add_sequence(target, &genome(150_000, t as u64 + 31));
        }
        let mut reads = vec![Vec::new(), b"ACGT".to_vec(), genome(25, 2), genome(30, 3)];
        reads.push([genome(3000, 4), genome(20_000, 31)[500..4500].to_vec()].concat());
        let mut mixed = genome(20_000, 32)[..2000].to_vec();
        mixed.extend_from_slice(b"NNNNacgtRY");
        mixed.extend(genome(500, 5));
        reads.push(mixed);
        for prepared in [false, true] {
            if prepared {
                bait.prepare_lookup();
                let index = bait.lookup.as_ref().unwrap();
                assert!(index.bloom.len() * 64 + index.keys.len() * 9 >= PREFETCH_FROM_BYTES);
            }
            for r in &reads {
                let expected: Vec<(usize, u8)> = CanonicalKmers::new(r, 21)
                    .map(|(pos, km)| (pos, bait.map.get(&km).copied().unwrap_or(0)))
                    .collect();
                let mut got = Vec::new();
                bait.scan_masks(r, |pos, mask| got.push((pos, mask)));
                assert_eq!(got, expected);
            }
        }
        // absent keys: a filter false positive still reads 0 from the table
        let absent = genome(200_000, 77);
        let mut wrong = 0;
        bait.scan_masks(&absent, |pos, mask| {
            let km = CanonicalKmers::new(&absent[pos..pos + 21], 21).next().unwrap().1;
            wrong += usize::from(mask != bait.map.get(&km).copied().unwrap_or(0));
        });
        assert_eq!(wrong, 0);
    }

    /// 2-bit packing as the recruitment cache stores ACGT-only reads.
    fn pack_for_test(seq: &[u8]) -> Vec<u8> {
        let mut out = vec![0u8; seq.len().div_ceil(4)];
        for (i, &b) in seq.iter().enumerate() {
            let v = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                _ => 3,
            };
            out[i / 4] |= v << (2 * (i % 4));
        }
        out
    }

    #[test]
    fn large_delta_grid_keeps_mask_order_and_early_stop() {
        let source = genome(160_000, 730);
        let unrelated = genome(2_000, 731);
        let mut bait = BaitSet::new(21);
        let a = bait.target("mitochondrion").unwrap();
        let b = bait.target("plastid").unwrap();
        bait.add_sequence(a, &source[..20_000]);
        bait.track_changes();
        bait.add_sequence(a, &source);
        bait.add_sequence(b, &source[..90_000]);
        let original = bait.clone().take_changes();
        let screened = bait.take_changes_with_large_grid();
        assert!(original.len() > 100_000);
        assert!(original.lookup.as_ref().unwrap().grid.is_none());
        let grid = screened.lookup.as_ref().unwrap().grid.as_ref().unwrap();
        assert_eq!(grid.bits.len() * std::mem::size_of::<u64>(), 8 << 20);
        assert_eq!(screened.changed_targets, (1 << a) | (1 << b));

        // Hits isolated at every probe phase, at the first or last possible start, on either
        // strand, and within blocks of different target masks.
        let mut reads = vec![unrelated.clone(), source[19_970..20_030].to_vec()];
        for offset in 0..grid.step {
            let word = &source[55_000..55_021];
            reads.push([&unrelated[..offset], word].concat());
            reads.push([&unrelated[..offset], word, &unrelated[100..320]].concat());
            reads.push([word, &unrelated[..offset]].concat());
        }
        for read in reads {
            let reverse: Vec<u8> = read
                .iter()
                .rev()
                .map(|&base| match base {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    _ => unreachable!(),
                })
                .collect();
            for strand in [&read, &reverse] {
                let packed = pack_for_test(strand);
                let mut expected = Vec::new();
                original.scan_hits_packed_until(&packed, strand.len(), |pos, mask| {
                    expected.push((pos, mask));
                    std::ops::ControlFlow::Continue(())
                });
                for stop in [1, 7, usize::MAX] {
                    let mut actual = Vec::new();
                    screened.scan_hits_packed_until(&packed, strand.len(), |pos, mask| {
                        actual.push((pos, mask));
                        if actual.len() == stop {
                            std::ops::ControlFlow::Break(())
                        } else {
                            std::ops::ControlFlow::Continue(())
                        }
                    });
                    assert_eq!(actual, expected[..stop.min(expected.len())]);
                }
            }
        }
    }

    #[test]
    fn hits_only_scan_makes_the_nonzero_calls_of_the_full_scan_and_stops_where_it_does() {
        // Sets with each grid (s 11, 12, 13), a small index without one, a large index (runs of
        // 32, prefetched) and an unprepared set; reads shorter than k, of k, across run and grid
        // boundaries, with hits at their first and last k-mers, single hits between mismatches,
        // reverse complements, and reads sharing nothing with the set.
        let other = genome(6_000, 12);
        for (bait_len, prepared, grid_s) in [
            (3_000usize, true, Some(11)),
            (12_000, true, Some(12)),
            (60_000, true, Some(13)),
            (150_000, true, None),
            (600_000, true, None),
            (3_000, false, None),
        ] {
            let source = genome(bait_len, 11);
            let mut bait = BaitSet::new(21);
            let a = bait.target("a").unwrap();
            let b = bait.target("b").unwrap();
            bait.add_sequence(a, &source[..bait_len / 2 + 500]);
            bait.add_sequence(b, &source[bait_len / 2 - 500..]);
            if prepared {
                bait.prepare_lookup();
                let index = bait.lookup.as_ref().unwrap();
                let large = index.bloom.len() * 64 + index.keys.len() * 9 >= PREFETCH_FROM_BYTES;
                assert_eq!(large, bait_len > 200_000, "the test covers both index sizes");
                assert_eq!(index.grid.as_ref().map(|g| g.s), grid_s, "and every grid ({bait_len})");
            }
            let mid = bait_len / 2;
            let mut reads: Vec<Vec<u8>> = vec![
                Vec::new(),
                source[..20].to_vec(),
                source[..21].to_vec(),
                source[100..153].to_vec(),
                other.clone(),
                [&other[..777], &source[mid - 300..mid + 300], &other[777..]].concat(),
                [&source[5..40], &other[..1000], &source[bait_len - 40..]].concat(),
                source[mid - 800..mid + 800].to_vec(),
                source.iter().rev().map(|&c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).take(2_500).collect(),
            ];
            for n in [8usize, 9, 10, 11, 12, 31, 32, 33, 63, 64, 65, 95, 96, 97] {
                reads.push(source[200..200 + 20 + n].to_vec());
                reads.push([&other[..n], &source[300..330]].concat());
                reads.push([&source[400..421], &other[..n]].concat());
            }
            // mismatches every 22-40 bases: single k-mers of the set between them
            for (r, every) in [22usize, 23, 25, 31, 40].into_iter().enumerate() {
                let mut read = source[1_000 + 37 * r..2_600 + 37 * r].to_vec();
                for i in (r..read.len()).step_by(every) {
                    read[i] = match read[i] { b'A' => b'C', b'C' => b'G', b'G' => b'T', _ => b'A' };
                }
                reads.push(read);
            }
            for read in &reads {
                let packed = pack_for_test(read);
                let mut full = Vec::new();
                bait.scan_masks_packed(&packed, read.len(), |pos, mask| {
                    if mask != 0 {
                        full.push((pos, mask));
                    }
                });
                let mut hits = Vec::new();
                bait.scan_hits_packed_until(&packed, read.len(), |pos, mask| {
                    hits.push((pos, mask));
                    std::ops::ControlFlow::Continue(())
                });
                assert_eq!(hits, full, "bait {bait_len} prepared {prepared} read {}", read.len());
                assert_eq!(bait.any_key_packed(&packed, read.len()), !full.is_empty());
                assert_eq!(
                    bait.any_key_packed(&packed, read.len()),
                    bait.any_key(crate::kmer::PackedKmers::new(&packed, read.len(), bait.k))
                );
                // stopping at the n-th hit makes exactly the first n calls
                for stop in [1usize, 2, 7, 40] {
                    let mut seen = Vec::new();
                    bait.scan_hits_packed_until(&packed, read.len(), |pos, mask| {
                        seen.push((pos, mask));
                        if seen.len() == stop {
                            std::ops::ControlFlow::Break(())
                        } else {
                            std::ops::ControlFlow::Continue(())
                        }
                    });
                    assert_eq!(seen[..], full[..stop.min(full.len())]);
                }
            }
        }
    }

    #[test]
    fn hits_only_scan_is_exact_for_every_k_of_the_read_platforms() {
        // k 15-29 (ONT, CLR and short-read presets): grids of s 11-13 where k allows one, none
        // where it does not; reads shorter than k, of k and k + 1 bases, across grid points,
        // with single hits between mismatches and on the other strand
        let other = genome(3_000, 77);
        for k in 15..=29usize {
            for bait_len in [1_500usize, 9_000, 40_000] {
                let source = genome(bait_len, 100 + k as u64);
                let mut bait = BaitSet::new(k);
                let a = bait.target("a").unwrap();
                let b = bait.target("b").unwrap();
                bait.add_sequence(a, &source[..bait_len * 2 / 3]);
                bait.add_sequence(b, &source[bait_len / 3..]);
                bait.prepare_lookup();
                let grid = bait.lookup.as_ref().unwrap().grid.as_ref().map(|g| (g.s, g.step));
                if let Some((s, step)) = grid {
                    assert!(k >= s + 4 && step == k - s + 1);
                }
                let mut reads: Vec<Vec<u8>> = Vec::new();
                for len in [0usize, 1, k - 1, k, k + 1, k + 2, 2 * k, 3 * k + 5] {
                    reads.push(source[50..50 + len].to_vec());
                    reads.push(other[..len].to_vec());
                }
                reads.push([&other[..13], &source[90..90 + k], &other[13..40]].concat());
                reads.push(source[..600].iter().rev().map(|&c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect());
                let mut read = source[700..1_400].to_vec();
                for i in (3..read.len()).step_by(k + 3) {
                    read[i] = match read[i] { b'A' => b'C', b'C' => b'G', b'G' => b'T', _ => b'A' };
                }
                reads.push(read);
                for read in &reads {
                    let packed = pack_for_test(read);
                    let mut full = Vec::new();
                    bait.scan_masks_packed(&packed, read.len(), |pos, mask| {
                        if mask != 0 {
                            full.push((pos, mask));
                        }
                    });
                    let mut hits = Vec::new();
                    bait.scan_hits_packed_until(&packed, read.len(), |pos, mask| {
                        hits.push((pos, mask));
                        std::ops::ControlFlow::Continue(())
                    });
                    assert_eq!(hits, full, "k {k} bait {bait_len} grid {grid:?} read {}", read.len());
                    assert_eq!(bait.any_key_packed(&packed, read.len()), !full.is_empty());
                }
            }
        }
    }

    #[test]
    fn any_key_is_any_lookup_at_every_position_of_the_hit() {
        let mut bait = BaitSet::new(21);
        let target = bait.target("t").unwrap();
        bait.add_sequence(target, &genome(450_000, 41));
        let present = genome(450_000, 41);
        let absent = genome(30_000, 78);
        for prepared in [false, true] {
            if prepared {
                bait.prepare_lookup();
                let index = bait.lookup.as_ref().unwrap();
                assert!(index.bloom.len() * 64 + index.keys.len() * 9 >= PREFETCH_FROM_BYTES);
            }
            let keys = |s: &[u8]| CanonicalKmers::new(s, 21).map(|(_, km)| km).collect::<Vec<_>>();
            assert!(!bait.any_key(std::iter::empty()));
            assert!(!bait.any_key(keys(&absent).into_iter()));
            // one present k-mer at the start, inside the prefetch ring, and at the very end
            for at in [0, 3, 9, 15, 16, 17, 200, 29_978] {
                let mut s = absent[..at].to_vec();
                s.extend_from_slice(&present[1000..1021]);
                s.extend_from_slice(&absent[at..at + 50.min(30_000 - at)]);
                let ks = keys(&s);
                assert_eq!(bait.any_key(ks.iter().copied()), ks.iter().any(|&km| bait.get(km) != 0), "at {at}");
                assert!(bait.any_key(ks.into_iter()), "at {at}");
            }
        }
    }

    #[test]
    fn errors_stay_out_of_a_target_deeper_than_the_histogram() {
        // 5,000 copies of a 2 kb genome; one error recurs in 20 of them
        let g = genome(2000, 11);
        let mut bad = g.clone();
        bad[1000] = if bad[1000] == b'A' { b'C' } else { b'A' };
        let mut reads: Vec<&[u8]> = vec![g.as_slice(); 5000];
        reads.extend(std::iter::repeat(bad.as_slice()).take(20));
        let solid: FxHashSet<u64> = solid_kmers(21, reads, 3, 0.1).into_iter().collect();
        let error: Vec<u64> = CanonicalKmers::new(&bad[980..1021], 21)
            .map(|(_, k)| k)
            .collect();
        assert!(error.iter().all(|k| !solid.contains(k)), "the error's k-mers");
        assert!(CanonicalKmers::new(&g, 21).all(|(_, k)| solid.contains(&k)));
    }

    #[test]
    fn a_seed_from_reads_keeps_the_genome_and_drops_their_errors() {
        // 30 kb circular genome, 3 kb reads every 50 bp (60x), each with one error.
        let g = genome(30_000, 7);
        let circ = [g.clone(), g[..3000].to_vec()].concat();
        let mut reads: Vec<Vec<u8>> = (0..g.len())
            .step_by(50)
            .map(|st| circ[st..st + 3000].to_vec())
            .collect();
        for (i, r) in reads.iter_mut().enumerate() {
            let p = (i * 997) % r.len();
            r[p] = if r[p] == b'A' { b'C' } else { b'A' };
        }
        let dir = std::env::temp_dir().join(format!("ovasm-bait-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("reads.fa");
        let text: String = reads
            .iter()
            .enumerate()
            .map(|(i, r)| format!(">r{i}\n{}\n", std::str::from_utf8(r).unwrap()))
            .collect();
        std::fs::write(&fa, text).unwrap();

        let mut bait = BaitSet::new(25);
        let t = bait.target("mitochondrion").unwrap();
        let n = bait.add_seed_reads(t, &fa, 3).unwrap();
        let genome_kmers: FxHashSet<u64> = CanonicalKmers::new(&circ, 25).map(|(_, k)| k).collect();
        let found = genome_kmers
            .iter()
            .filter(|&&k| bait.get(k) & (1 << t) != 0)
            .count();
        assert_eq!(found, genome_kmers.len(), "every genome k-mer is bait");
        assert_eq!(n, genome_kmers.len(), "no error k-mer is");
        let size = bait.targets[t].seed_length as f64;
        assert!((size - 30_000.0).abs() < 100.0, "genome size {size}");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn solid_kmers_bloom_prefilter_matches_exact_counts_for_min_count_ge_3() {
        let seq_a = genome(2500, 101);
        let seq_b = genome(2500, 202);
        let err1 = genome(400, 303);
        let err2 = genome(400, 404);
        let reads: Vec<&[u8]> = vec![
            seq_a.as_slice(),
            seq_a.as_slice(),
            seq_a.as_slice(),
            seq_b.as_slice(),
            seq_b.as_slice(),
            seq_b.as_slice(),
            seq_b.as_slice(),
            err1.as_slice(),
            err2.as_slice(),
            err2.as_slice(),
        ];
        let high_error = SolidCounting::HighError { smooth_hist: false };
        let got = solid_kmers_with(21, reads.iter().copied(), 3, 0.1, high_error);
        assert_eq!(got, solid_kmers(21, reads.iter().copied(), 3, 0.1));
        let mut expected: Vec<u64> = CanonicalKmers::new(&seq_a, 21)
            .chain(CanonicalKmers::new(&seq_b, 21))
            .map(|(_, km)| km)
            .collect();
        expected.sort_unstable();
        expected.dedup();
        assert_eq!(got, expected);
    }

    #[test]
    fn solid_kmers_ignores_error_tail_wiggle_below_clr_peak() {
        // Decaying error tail across counts 1..=20 with a slight 1-bin wiggle at 15 < 16 (`hist[15]
        // < hist[16]`): an unsmoothed 1-bin valley/peak locks onto peak=16 (threshold=4 at 0.25)
        // and admits tail junk; smoothed `valley_and_peak_hist` must find the 120x genome peak.
        // Smear true 15 kb genome across ~35 depth buckets (100..=135 reads per locus) as in real
        // CLR coverage so single-bucket peak height (~420 k-mers/bucket) is below a 1-bin wiggle
        // at count 16 (35 * 20 = 700 k-mers vs 25 * 20 = 500 at 15), defeating unsmoothed argmax.
        let g = genome(15_000, 711);
        let mut reads: Vec<Vec<u8>> = vec![g.clone(); 100];
        for extra in 1..=35usize {
            let start = extra * 400;
            if start < g.len() {
                reads.push(g[..start].to_vec());
            }
        }
        let mut wiggle_kmers: Vec<u64> = Vec::new();
        let mut seed_id = 10_000u64;
        for cnt in 1..=20usize {
            let n_frags = if cnt == 16 {
                35
            } else {
                100usize.saturating_sub(cnt * 5).max(5)
            };
            for _ in 0..n_frags {
                seed_id += 1;
                let frag = genome(40, seed_id);
                if cnt == 16 {
                    wiggle_kmers.extend(CanonicalKmers::new(&frag, 21).map(|(_, k)| k));
                }
                for _ in 0..cnt {
                    reads.push(frag.clone());
                }
            }
        }
        let solid: FxHashSet<u64> =
            solid_kmers_with(
                21,
                reads.iter().map(Vec::as_slice),
                3,
                0.25,
                SolidCounting::HighError { smooth_hist: true },
            )
                .into_iter()
                .collect();
        assert!(
            CanonicalKmers::new(&g, 21).all(|(_, k)| solid.contains(&k)),
            "all 120x genome k-mers must be kept"
        );
        assert!(
            wiggle_kmers.iter().all(|k| !solid.contains(k)),
            "count-16 error-tail wiggle k-mers must be rejected"
        );
    }

    #[test]
    fn solid_kmers_deep_target_tracks_peak_past_4096() {
        // 6,000 copies of a 200 bp genome plus 1,200 copies of a variant: if peak were capped at
        // 4,097, `0.25 * 4097 = 1024` would admit the 1,200-copy variant; full histogram tracking
        // sets peak=6,000 (`0.25 * 6000 = 1500`) and rejects it.
        let g = genome(200, 811);
        let mut variant = g.clone();
        variant[100] = if variant[100] == b'A' { b'C' } else { b'A' };
        let mut reads: Vec<&[u8]> = vec![g.as_slice(); 6_000];
        reads.extend(std::iter::repeat(variant.as_slice()).take(1_200));
        let high_error = SolidCounting::HighError { smooth_hist: false };
        let solid: FxHashSet<u64> =
            solid_kmers_with(21, reads.iter().copied(), 3, 0.25, high_error).into_iter().collect();
        let var_kmers: Vec<u64> = CanonicalKmers::new(&variant[80..121], 21).map(|(_, k)| k).collect();
        assert!(var_kmers.iter().all(|k| !solid.contains(k)), "1200-copy variant must stay out");
        assert!(CanonicalKmers::new(&g, 21).all(|(_, k)| solid.contains(&k)));
        // switch off (every read type but high-error long reads): the 4,097-bin cap of before,
        // peak 4,097 and threshold 1,024, so the variant is kept exactly as it was
        let exact: FxHashSet<u64> = solid_kmers(21, reads.iter().copied(), 3, 0.25).into_iter().collect();
        assert!(var_kmers.iter().all(|k| exact.contains(k)), "exact counting keeps the old cap");
        assert!(CanonicalKmers::new(&g, 21).all(|(_, k)| exact.contains(&k)));
    }

    #[test]
    fn bait_counts_exactly_unless_high_error() {
        // every k-mer in exactly two reads: exact counting puts the peak in the 4,097 bin (all
        // empty past the valley) and keeps nothing at a tenth of it, as before; high-error
        // counting peaks at the largest count and keeps them
        let a = genome(300, 901);
        let reads: Vec<&[u8]> = vec![a.as_slice(), a.as_slice()];
        let mut bait = BaitSet::new(21);
        assert!(!bait.high_error);
        assert_eq!(bait.solid_counting(true), SolidCounting::Exact);
        let t = bait.target("t").unwrap();
        assert!(bait.new_from_reads(t, reads.iter().copied(), 2).is_empty());
        assert_eq!(
            bait.new_from_reads(t, reads.iter().copied(), 2),
            solid_kmers_exact(21, reads.iter().copied(), 2, 0.1)
        );
        bait.high_error = true;
        assert_eq!(bait.solid_counting(true), SolidCounting::HighError { smooth_hist: true });
        assert_eq!(bait.solid_counting(false), SolidCounting::HighError { smooth_hist: false });
        assert!(!bait.new_from_reads(t, reads.iter().copied(), 2).is_empty());
    }
}
