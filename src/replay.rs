//! Process-local, lossless replay of the original ordered recruitment batches.
//! Lossless input replay with packed sequences and optional original-quality storage.

use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

mod quality_disk;

use crate::recruit::{read_batches, read_sequence_batches, Rec};
use anyhow::{ensure, Context, Result};
use flate2::read::ZlibDecoder;
use flate2::Compression;
use rayon::prelude::*;

/// RAM budgets a test gives the shared cache to build it in memory whatever the environment says
/// (`Replay::build_with_gate_sketch_within`): 1 GiB of sequences, 2 GiB in all.
#[cfg(test)]
pub(crate) const TEST_RAM: Option<(usize, usize)> = Some((1 << 30, 2 << 30));

/// Bytes of RAM the shared recruitment cache (`Replay::build_with_gate_sketch`) may hold, packed
/// sequences and deflated qualities together: 0, the default, keeps the cache on disk.
///
/// In memory the cache saved the passes their reading (Carpobrotus edulis and Bryoerythrophyllum
/// caledonicum HiFi), but it was the default and the runs peaked at 17-19 GB where they had peaked
/// at a few: a laptop's memory. It is now asked for (`ovasm run --ram-cache-gb`).
static RAM_CACHE_BYTES: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// `--ram-cache-gb`: the shared recruitment cache in up to `gb` GiB of RAM; 0 for on disk.
pub fn set_ram_cache_gb(gb: f64) {
    let bytes = if gb.is_finite() && gb > 0.0 { (gb * (1u64 << 30) as f64) as usize } else { 0 };
    RAM_CACHE_BYTES.store(bytes, std::sync::atomic::Ordering::Relaxed);
}

/// The cache's RAM budgets, (packed sequences, sequences and qualities together), from the
/// configured total and the environment's overrides in MB (`OVASM_REPLAY_RAM_MB`,
/// `OVASM_REPLAY_TOTAL_RAM_MB`): the sequences get 22/31 of the total unless told (11 of 15.5 GiB,
/// the budgets the cache had while it was the default). A sequence budget alone, larger than the
/// total, raises the total to 31/22 of it: the sequences in memory, and their qualities as they
/// were beside them.
fn ram_budgets(configured: usize, env_seq_mb: Option<usize>, env_total_mb: Option<usize>) -> (usize, usize) {
    let seq_env = env_seq_mb.map(|mb| mb.saturating_mul(1 << 20));
    let total = match (env_total_mb, seq_env) {
        (Some(mb), _) => mb.saturating_mul(1 << 20),
        (None, Some(seq)) if seq > configured => (seq / 22).saturating_mul(31),
        (None, _) => configured,
    };
    let seq = seq_env.unwrap_or(total / 31 * 22);
    (seq, total)
}

fn trim_heap_after_spill() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    unsafe {
        extern "C" {
            fn malloc_trim(pad: usize) -> std::ffi::c_int;
        }
        malloc_trim(0);
    }
}

fn env_mb(name: &str) -> Option<usize> {
    std::env::var(name).ok().and_then(|s| s.parse::<usize>().ok())
}

pub struct Entry {
    pub rec: Rec,
    /// A cached ACGT-only read's sequence as the cache stores it (`pack`), for replay passes to
    /// scan without decoding (`kmer::PackedKmers`).
    pub packed: Option<Vec<u8>>,
    /// The read's length: `rec.seq` is empty for a packed read `batches_lazy` has not decoded.
    pub len: usize,
}

impl Entry {
    /// The read's sequence, decoded into `slot` when `batches_lazy` left it packed.
    pub fn seq_or<'a>(&'a self, slot: &'a std::cell::OnceCell<Vec<u8>>) -> &'a [u8] {
        match &self.packed {
            Some(packed) if self.rec.seq.len() != self.len => {
                slot.get_or_init(|| unpack(packed, self.len))
            }
            _ => &self.rec.seq,
        }
    }

    /// Decode the read's sequence into `rec.seq` when `batches_lazy` left it packed.
    pub fn ensure_seq(&mut self) {
        if self.rec.seq.len() != self.len {
            if let Some(packed) = &self.packed {
                self.rec.seq = unpack(packed, self.len);
            }
        }
    }

    /// Whether this entry's cached sequence matches `seq` byte-for-byte, without allocating.
    pub fn matches_seq(&self, seq: &[u8]) -> bool {
        if self.len != seq.len() {
            return false;
        }
        let Some(packed) = &self.packed else {
            return self.rec.seq == seq;
        };
        let full_bytes = seq.len() / 4;
        for (i, chunk) in seq[..full_bytes * 4].chunks_exact(4).enumerate() {
            if chunk != UNPACKED[packed[i] as usize] {
                return false;
            }
        }
        let rem = seq.len() & 3;
        if rem > 0 && &seq[full_bytes * 4..] != &UNPACKED[packed[full_bytes] as usize][..rem] {
            return false;
        }
        true
    }
}

pub struct SelectedBatch {
    pub skipped_reads: u64,
    pub skipped_bases: u64,
    pub items: Vec<(usize, Entry)>,
}

/// A failed write to an automatically chosen cache may fall back to reading the inputs.
#[derive(Debug)]
pub(crate) struct AutomaticCacheUnavailable(anyhow::Error);

impl std::fmt::Display for AutomaticCacheUnavailable {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(formatter, "{:#}", self.0)
    }
}
impl std::error::Error for AutomaticCacheUnavailable {}

pub struct Replay {
    dir: PathBuf,
    sequence: Option<BufWriter<File>>,
    defer_remove: bool,
    max_ram_seq_bytes: usize,
    max_ram_total_bytes: usize,
    building_batches: Option<Vec<(usize, Vec<u8>)>>,
    mem_seq_bytes: usize,
    mem_batches: Option<Arc<Vec<(usize, Vec<u8>)>>>,
    building_quals: Option<Vec<Vec<u8>>>,
    mem_qual_bytes: usize,
    mem_quals: Option<Arc<Vec<Vec<u8>>>>,
    disk_quals: Option<Arc<quality_disk::Locations>>,
    sequence_bytes: u64,
    disk_written: u64,
    total_reads: usize,
    batch_file_offsets: Vec<(u64, usize, usize)>,
    /// Each cached read's length, shared with the threads of the selected readers.
    read_lengths: Arc<Vec<u32>>,

    pub ready: bool,
    pub prebuilt: bool,
    pub calls: Vec<crate::recruit::Call>,
    /// Per read, an upper bound on its coverage by any target since it was last classified
    /// (`recruit::still_other`).
    pub cover_bounds: Vec<u16>,
    /// Per-read trans-MTPT / unmasked exclusive-flank target mask updated whenever `classify_with` runs.
    pub extra_partial: Vec<u8>,
    pub reclassified_reads: Vec<u64>,
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct ReplayStats {
    pub source_classification_passes: usize,
    pub replay_classification_passes: usize,
    pub sequence_bytes: u64,
    pub final_output_input_passes: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub disk_quality_bytes: Option<u64>,
    pub reclassified_reads: Vec<u64>,
}

fn number(w: &mut impl Write, n: u64) -> Result<()> {
    w.write_all(&n.to_le_bytes())?;
    Ok(())
}

fn next_number(r: &mut impl Read) -> Result<u64> {
    let mut bytes = [0; 8];
    r.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}

pub(crate) fn pack(seq: &[u8]) -> Option<Vec<u8>> {
    let mut out = vec![0; seq.len().div_ceil(4)];
    for (i, &b) in seq.iter().enumerate() {
        let value = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return None,
        };
        out[i / 4] |= value << (2 * (i % 4));
    }
    Some(out)
}

fn encode_one(r: &Rec) -> Vec<u8> {
    let packed = pack(&r.seq);
    let body = packed.as_deref().unwrap_or(&r.seq);
    let mut out = Vec::with_capacity(17 + r.id.len() + body.len());
    out.extend_from_slice(&(r.id.len() as u64).to_le_bytes());
    out.extend_from_slice(&(r.seq.len() as u64).to_le_bytes());
    out.push(u8::from(packed.is_some()));
    out.extend_from_slice(&r.id);
    out.extend_from_slice(body);
    out
}

/// One batch encoded for the cache (`Replay::encode`), written by `Replay::write`.
pub struct Encoded {
    flat: Vec<u8>,
    lengths: Vec<u32>,
}

/// The four bases of every packed byte (`pack` puts base i at bits 2(i % 4) of byte i / 4).
const UNPACKED: [[u8; 4]; 256] = {
    let mut table = [[0u8; 4]; 256];
    let mut byte = 0;
    while byte < 256 {
        let mut i = 0;
        while i < 4 {
            table[byte][i] = b"ACGT"[(byte >> (2 * i)) & 3];
            i += 1;
        }
        byte += 1;
    }
    table
};

/// Four bases per lookup: the cache is read and unpacked on one thread.
pub(crate) fn unpack(bytes: &[u8], len: usize) -> Vec<u8> {
    let mut seq = Vec::with_capacity(bytes.len() * 4);
    for &b in bytes {
        seq.extend_from_slice(&UNPACKED[b as usize]);
    }
    seq.truncate(len);
    seq
}

/// Quality bytes (and their 4-byte lengths) one deflate stream of a batch's qualities holds at
/// most, up to the read that reaches it: whole reads, a HiFi read to a stream and short reads
/// together.
const QUAL_STREAM_BYTES: usize = 8 << 10;

/// The qualities of one batch, deflated: the number of streams (u32), each stream's reads, its
/// compressed and its inflated length (three u32), then the streams, each holding consecutive
/// whole reads (a read's length or `u32::MAX` for none, then its qualities).
///
/// One stream a batch was deflated on one thread while the reader waited: 159-161 s of the 165 s
/// the shared cache of Galium aparine's 9.2 Gb took (8 threads; the input reader had a batch
/// ready all but 1.2 s of them). Streams of whole reads deflate on every thread, and a pass that
/// wants the qualities of a few reads (the final outputs: the organelle reads) inflates the
/// streams that hold them and no other. A read's own stream is also smaller than its share of a
/// batch's (the codes fit the read: 4% less over 160 Mb of Galium aparine qualities).
fn encode_quals(batch: &[Entry]) -> Result<Vec<u8>> {
    let mut starts = vec![0usize];
    let mut held = 0usize;
    for (i, entry) in batch.iter().enumerate() {
        held += 4 + entry.rec.qual.as_ref().map_or(0, Vec::len);
        if held >= QUAL_STREAM_BYTES && i + 1 < batch.len() {
            starts.push(i + 1);
            held = 0;
        }
    }
    // (reads, inflated length, stream) of each stream; a thread's deflate state serves all of its
    let streams: Vec<(usize, usize, Vec<u8>)> = starts
        .par_iter()
        .enumerate()
        .map_init(
            || (flate2::Compress::new(Compression::fast(), true), Vec::new()),
            |(deflate, raw), (c, &first)| -> Result<(usize, usize, Vec<u8>)> {
                let end = starts.get(c + 1).copied().unwrap_or(batch.len());
                raw.clear();
                for entry in &batch[first..end] {
                    match &entry.rec.qual {
                        Some(q) => {
                            raw.extend_from_slice(&(q.len() as u32).to_le_bytes());
                            raw.extend_from_slice(q);
                        }
                        None => raw.extend_from_slice(&u32::MAX.to_le_bytes()),
                    }
                }
                deflate.reset();
                let mut stream = Vec::with_capacity(raw.len() / 2 + 64);
                loop {
                    let taken = deflate.total_in() as usize;
                    let status = deflate.compress_vec(&raw[taken..], &mut stream, flate2::FlushCompress::Finish)?;
                    if status == flate2::Status::StreamEnd {
                        break;
                    }
                    stream.reserve(stream.capacity().max(1 << 10));
                }
                Ok((end - first, raw.len(), stream))
            },
        )
        .collect::<Result<_>>()?;
    let mut out = Vec::with_capacity(4 + streams.iter().map(|(_, _, s)| 12 + s.len()).sum::<usize>());
    out.extend_from_slice(&(streams.len() as u32).to_le_bytes());
    for (reads, inflated, stream) in &streams {
        out.extend_from_slice(&(*reads as u32).to_le_bytes());
        out.extend_from_slice(&u32::try_from(stream.len()).context("quality stream over 4 GB")?.to_le_bytes());
        out.extend_from_slice(&u32::try_from(*inflated).context("qualities over 4 GB in a stream")?.to_le_bytes());
    }
    for (_, _, stream) in &streams {
        out.extend_from_slice(stream);
    }
    Ok(out)
}

/// The qualities `encode_quals` stored for a batch of `expected_count` reads; with `selected`
/// (bits by read, and the batch's first read), `None` for the reads it leaves out, and no stream
/// without a selected read is inflated.
fn decode_quals_selected(
    blob: &[u8],
    expected_count: usize,
    selected: Option<(&[u8], usize)>,
) -> Result<Vec<Option<Vec<u8>>>> {
    let word = |at: usize| -> Result<usize> {
        let bytes = blob.get(at..at + 4).context("truncated compressed quality index")?;
        Ok(u32::from_le_bytes(bytes.try_into().unwrap()) as usize)
    };
    let n_streams = word(0)?;
    ensure!(blob.len() / 12 >= n_streams, "truncated compressed quality index");
    let mut streams = Vec::with_capacity(n_streams);
    let (mut first, mut at) = (0usize, 4 + 12 * n_streams);
    for c in 0..n_streams {
        let (reads, bytes, inflated) = (word(4 + 12 * c)?, word(8 + 12 * c)?, word(12 + 12 * c)?);
        let stream = blob.get(at..at + bytes).context("truncated compressed quality stream")?;
        streams.push((first, reads, inflated, stream));
        first += reads;
        at += bytes;
    }
    ensure!(first == expected_count, "compressed qualities of another number of reads");
    let decoded: Vec<Vec<Option<Vec<u8>>>> = streams
        .par_iter()
        .map(|&(first, reads, inflated, stream)| -> Result<Vec<Option<Vec<u8>>>> {
            if selected.is_some_and(|(bits, base_id)| !any_bit_set(bits, base_id + first, reads)) {
                return Ok(vec![None; reads]);
            }
            let mut raw = Vec::with_capacity(inflated);
            ZlibDecoder::new(stream).read_to_end(&mut raw)?;
            ensure!(raw.len() == inflated, "compressed qualities of another length");
            let mut out = Vec::with_capacity(reads);
            let mut pos = 0usize;
            for j in first..first + reads {
                ensure!(pos + 4 <= raw.len(), "truncated compressed quality header");
                let qlen = u32::from_le_bytes(raw[pos..pos + 4].try_into().unwrap());
                pos += 4;
                if qlen == u32::MAX {
                    out.push(None);
                } else {
                    let n = qlen as usize;
                    ensure!(pos + n <= raw.len(), "truncated compressed quality body");
                    let keep = selected.map_or(true, |(bits, base_id)| bit_is_set(bits, base_id + j));
                    out.push(keep.then(|| raw[pos..pos + n].to_vec()));
                    pos += n;
                }
            }
            Ok(out)
        })
        .collect::<Result<_>>()?;
    Ok(decoded.into_iter().flatten().collect())
}

/// The bases of `count` reads from `first` on that a selected reader skips. Every cache it reads
/// batches of, in memory or by their offsets on disk, has all its reads' lengths (`write`); a
/// cache without them is read record by record (`batches_lazy_selected`'s fallback).
fn skipped_bases(read_lengths: &[u32], first: usize, count: usize) -> Result<u64> {
    let lengths = read_lengths
        .get(first..first + count)
        .context("the recruitment cache lacks the lengths of the reads it skips")?;
    Ok(lengths.iter().map(|&l| u64::from(l)).sum())
}

#[inline]
fn bit_is_set(bits: &[u8], idx: usize) -> bool {
    bits.get(idx >> 3)
        .is_some_and(|&b| (b & (1 << (idx & 7))) != 0)
}

fn any_bit_set(bits: &[u8], base_id: usize, count: usize) -> bool {
    if count == 0 {
        return false;
    }
    let end = base_id + count;
    let first_byte = base_id >> 3;
    let last_byte = (end - 1) >> 3;
    if first_byte >= bits.len() {
        return false;
    }
    let last_byte = last_byte.min(bits.len() - 1);
    if first_byte == last_byte {
        let lo_mask = !0u8 << (base_id & 7);
        let rem = end & 7;
        let hi_mask = if rem == 0 { !0u8 } else { (1u8 << rem) - 1 };
        return (bits[first_byte] & lo_mask & hi_mask) != 0;
    }
    if (bits[first_byte] & (!0u8 << (base_id & 7))) != 0 {
        return true;
    }
    if bits[first_byte + 1..last_byte].iter().any(|&b| b != 0) {
        return true;
    }
    let rem = end & 7;
    let hi_mask = if rem == 0 { !0u8 } else { (1u8 << rem) - 1 };
    (bits[last_byte] & hi_mask) != 0
}

fn decode_flat_batch(
    flat: &[u8],
    count: usize,
    selected: Option<&[u8]>,
    base_id: usize,
    decode: bool,
) -> Result<SelectedBatch> {
    let mut items = Vec::with_capacity(if selected.is_some() { count / 4 + 1 } else { count });
    let mut pos = 0usize;
    let mut skipped_reads = 0u64;
    let mut skipped_bases = 0u64;
    for j in 0..count {
        ensure!(pos + 17 <= flat.len(), "truncated flat replay batch header");
        let id_len = u64::from_le_bytes(flat[pos..pos + 8].try_into().unwrap()) as usize;
        let len = u64::from_le_bytes(flat[pos + 8..pos + 16].try_into().unwrap()) as usize;
        let flag = flat[pos + 16];
        ensure!(flag <= 1, "invalid recruit cache encoding");
        pos += 17;
        let body_len = if flag == 1 { len.div_ceil(4) } else { len };
        ensure!(pos + id_len + body_len <= flat.len(), "truncated flat replay batch body");
        let rid = base_id + j;
        if selected.is_some_and(|sel| !bit_is_set(sel, rid)) {
            skipped_reads += 1;
            skipped_bases += len as u64;
            pos += id_len + body_len;
            continue;
        }
        let id = flat[pos..pos + id_len].to_vec();
        let body = flat[pos + id_len..pos + id_len + body_len].to_vec();
        pos += id_len + body_len;
        let (seq, packed) = if flag == 1 {
            (Vec::new(), Some(body))
        } else {
            (body, None)
        };
        items.push((
            rid,
            Entry {
                rec: Rec {
                    id,
                    seq,
                    qual: None,
                },
                packed,
                len,
            },
        ));
    }
    if decode {
        items.par_iter_mut().for_each(|(_, entry)| {
            if let Some(packed) = &entry.packed {
                entry.rec.seq = unpack(packed, entry.len);
            }
        });
    }
    Ok(SelectedBatch {
        skipped_reads,
        skipped_bases,
        items,
    })
}

impl Replay {
    /// Test-only audit handle for a separately retained, completed sequence cache.
    /// This creates no writer, calls no remove method, and Replay has no Drop cleanup.
    #[cfg(test)]
    pub(crate) fn audit_completed_cache(dir: &Path) -> Result<Self> {
        Self::open_ready(dir.to_path_buf())
    }

    fn base_struct(dir: PathBuf) -> Self {
        let (max_ram_seq_bytes, max_ram_total_bytes) = ram_budgets(
            RAM_CACHE_BYTES.load(std::sync::atomic::Ordering::Relaxed),
            env_mb("OVASM_REPLAY_RAM_MB"),
            env_mb("OVASM_REPLAY_TOTAL_RAM_MB"),
        );
        Self {
            dir,
            sequence: None,
            defer_remove: false,
            max_ram_seq_bytes,
            max_ram_total_bytes,
            building_batches: None,
            mem_seq_bytes: 0,
            mem_batches: None,
            building_quals: None,
            mem_qual_bytes: 0,
            mem_quals: None,
            disk_quals: None,
            sequence_bytes: 0,
            disk_written: 0,
            total_reads: 0,
            batch_file_offsets: Vec::new(),
            read_lengths: Arc::new(Vec::new()),
            ready: false,
            prebuilt: false,
            calls: Vec::new(),
            cover_bounds: Vec::new(),
            extra_partial: Vec::new(),
            reclassified_reads: Vec::new(),
        }
    }

    /// Open a completed sequence cache for read-only lazy replay after `recruit` has finished.
    pub fn open_ready(dir: PathBuf) -> Result<Self> {
        let mut file = File::open(dir.join("sequence.bin"))?;
        let file_len = file.metadata()?.len();
        ensure!(file_len >= 8, "incomplete replay cache");
        file.seek(SeekFrom::End(-8))?;
        ensure!(next_number(&mut file)? == 0, "replay cache has no terminal batch marker");
        let mut r = Self::base_struct(dir);
        r.sequence_bytes = file_len;
        r.ready = true;
        Ok(r)
    }

    pub fn dir(&self) -> &Path {
        &self.dir
    }

    pub fn total_reads(&self) -> usize {
        self.total_reads
    }

    pub fn read_lengths(&self) -> &[u32] {
        &self.read_lengths
    }

    pub fn is_in_memory(&self) -> bool {
        self.mem_batches.is_some()
    }

    pub fn ram_bytes(&self) -> usize {
        self.mem_seq_bytes + self.mem_qual_bytes
    }

    /// Bits of the reads whose last call (and trans-target flank mask, `extra_partial`) `pick`
    /// selects, for `batches_lazy_selected`: a step that looks again at one target's reads, or at
    /// the partial candidates, reads those from the cache and no others.
    pub fn select_calls(&self, pick: impl Fn(crate::recruit::Call, u8) -> bool) -> Arc<Vec<u8>> {
        let mut bits = vec![0u8; self.calls.len().div_ceil(8)];
        for (rid, &call) in self.calls.iter().enumerate() {
            if pick(call, self.extra_partial.get(rid).copied().unwrap_or(0)) {
                bits[rid >> 3] |= 1 << (rid & 7);
            }
        }
        Arc::new(bits)
    }

    pub fn has_qual_cache(&self) -> bool {
        self.mem_quals.is_some() || self.disk_quals.is_some()
    }

    pub fn drop_qual_cache(&mut self) {
        let had = self.mem_qual_bytes > 0
            || self.building_quals.as_ref().is_some_and(|v| !v.is_empty())
            || self.mem_quals.as_ref().is_some_and(|v| !v.is_empty());
        self.building_quals = None;
        self.mem_quals = None;
        if self.disk_quals.take().is_some() {
            let _ = std::fs::remove_file(self.dir.join(quality_disk::NAME));
        }
        self.mem_qual_bytes = 0;
        if had {
            trim_heap_after_spill();
        }
    }

    /// Keep the cache after `remove` for a later reader (`open_ready`): an in-memory cache is
    /// written to `sequence.bin` first. A write that fails (a full disk) leaves the cache in
    /// memory as it was, removes the partial file and is the error.
    pub fn set_defer_remove(&mut self, defer: bool) -> Result<()> {
        if defer && self.mem_batches.is_some() {
            self.flush_mem_batches_to_disk(self.ready)?;
        }
        self.defer_remove = defer;
        Ok(())
    }

    pub fn remove_dir(dir: &Path) -> Result<()> {
        for name in ["sequence.bin", quality_disk::NAME] {
            let path = dir.join(name);
            if path.exists() {
                std::fs::remove_file(path)?;
            }
        }
        if dir.exists() {
            std::fs::remove_dir(dir)?;
        }
        Ok(())
    }

    fn create_dir_checked(dir: &Path) -> Result<()> {
        // No persistent-cache reuse: this directory belongs to one invocation. Its parent may
        // not be made yet (`--recruit-cache out/recruit/cache` on a new --out).
        if let Some(parent) = dir.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent)
                .with_context(|| format!("making the parent of the recruit cache {}", dir.display()))?;
        }
        std::fs::create_dir(dir)
            .with_context(|| format!("recruit cache must be a new directory: {}", dir.display()))?;
        Ok(())
    }

    fn open_sequence_writer(dir: &Path) -> Result<BufWriter<File>> {
        Ok(BufWriter::with_capacity(
            1 << 20,
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(dir.join("sequence.bin"))?,
        ))
    }

    pub fn new(dir: &Path) -> Result<Self> {
        Self::create_dir_checked(dir)?;
        let mut r = Self::base_struct(dir.into());
        r.sequence = Some(Self::open_sequence_writer(dir)?);
        Ok(r)
    }

    fn new_bounded_ram_for_inputs(
        dir: &Path,
        inputs: &[PathBuf],
        budgets: Option<(usize, usize)>,
        quals: bool,
    ) -> Result<Self> {
        Self::create_dir_checked(dir)?;
        let mut r = Self::base_struct(dir.into());
        if let Some((seq, total)) = budgets {
            (r.max_ram_seq_bytes, r.max_ram_total_bytes) = (seq, total);
        }
        let est_compressed_bytes: u64 = inputs
            .iter()
            .filter_map(|p| {
                let len = std::fs::metadata(p).ok()?.len();
                let is_gz = p
                    .extension()
                    .and_then(|e| e.to_str())
                    .is_some_and(|e| e.eq_ignore_ascii_case("gz") || e.eq_ignore_ascii_case("bgz"));
                Some(if is_gz { len } else { len / 3 })
            })
            .sum();
        let can_fit_ram = r.max_ram_seq_bytes > 0
            && est_compressed_bytes <= (r.max_ram_total_bytes as u64).saturating_mul(2);
        if can_fit_ram {
            r.building_batches = Some(Vec::new());
            if r.max_ram_total_bytes > 0 && quals {
                r.building_quals = Some(Vec::new());
            }
        } else {
            r.sequence = Some(Self::open_sequence_writer(dir)?);
        }
        Ok(r)
    }

    fn write_batch_to_disk_writer(
        w: &mut BufWriter<File>,
        batch_file_offsets: &mut Vec<(u64, usize, usize)>,
        disk_written: &mut u64,
        first_read: usize,
        count: usize,
        flat: &[u8],
    ) -> Result<()> {
        batch_file_offsets.push((*disk_written, first_read, count));
        number(w, count as u64)?;
        w.write_all(flat)?;
        *disk_written += 8 + flat.len() as u64;
        Ok(())
    }

    fn spill_building_batches_to_disk(&mut self) -> Result<()> {
        let Some(batches) = self.building_batches.take() else {
            return Ok(());
        };
        let mut w = Self::open_sequence_writer(&self.dir)?;
        let mut first_read = 0usize;
        for (count, flat) in &batches {
            Self::write_batch_to_disk_writer(
                &mut w,
                &mut self.batch_file_offsets,
                &mut self.disk_written,
                first_read,
                *count,
                flat,
            )?;
            first_read += *count;
        }
        self.sequence = Some(w);
        self.mem_seq_bytes = 0;
        drop(batches);
        trim_heap_after_spill();
        Ok(())
    }

    /// Write the in-memory batches to `sequence.bin` and read them from there from now on. The
    /// batches stay in memory, and nothing else changes, unless the whole file was written.
    fn flush_mem_batches_to_disk(&mut self, write_terminal: bool) -> Result<()> {
        let Some(batches) = self.mem_batches.clone() else {
            return Ok(());
        };
        let seq_path = self.dir.join("sequence.bin");
        ensure!(
            !seq_path.exists(),
            "{} exists beside an in-memory recruitment cache",
            seq_path.display()
        );
        let (mut offsets, mut written) = (Vec::with_capacity(batches.len()), 0u64);
        let wrote = (|| -> Result<()> {
            let mut w = Self::open_sequence_writer(&self.dir)?;
            let mut first_read = 0usize;
            for (count, flat) in batches.iter() {
                Self::write_batch_to_disk_writer(&mut w, &mut offsets, &mut written, first_read, *count, flat)?;
                first_read += *count;
            }
            if write_terminal {
                number(&mut w, 0)?;
                written += 8;
            }
            w.into_inner().map_err(|e| e.into_error())?.sync_all()?;
            Ok(())
        })();
        if let Err(e) = wrote {
            let _ = std::fs::remove_file(&seq_path);
            return Err(e.context(format!("cannot write the recruitment cache to {}", seq_path.display())));
        }
        self.batch_file_offsets.extend(offsets);
        self.disk_written += written;
        self.mem_batches = None;
        self.mem_seq_bytes = 0;
        Ok(())
    }

    /// Build the shared sequence cache (bounded in RAM with automatic spill to `sequence.bin`),
    /// compressed quality cache, and `GateSketch` in a single pass over `inputs`.
    pub fn build_with_gate_sketch(
        dir: &Path,
        inputs: &[PathBuf],
    ) -> Result<(Self, crate::seedfree::GateSketch, crate::metrics::StageRecord)> {
        Self::build_with_gate_sketch_for(dir, inputs, true, None, false)
    }

    /// `build_with_gate_sketch`, an in-memory cache holding the reads' qualities only when
    /// `quals` says they are wanted: placeholder qualities (`--placeholder-qualities`) need none.
    pub fn build_with_gate_sketch_for(
        dir: &Path,
        inputs: &[PathBuf],
        quals: bool,
        quality_disk_budget: Option<u64>,
        automatic: bool,
    ) -> Result<(Self, crate::seedfree::GateSketch, crate::metrics::StageRecord)> {
        Self::build_shared(dir, inputs, None, quals, quality_disk_budget, automatic)
    }

    /// `build_with_gate_sketch_for` within the given RAM budgets (`ram_budgets`) instead of the
    /// configured ones: (0, 0) for a cache on disk.
    pub(crate) fn build_with_gate_sketch_within(
        dir: &Path,
        inputs: &[PathBuf],
        budgets: Option<(usize, usize)>,
        quals: bool,
    ) -> Result<(Self, crate::seedfree::GateSketch, crate::metrics::StageRecord)> {
        Self::build_shared(dir, inputs, budgets, quals, None, false)
    }

    fn build_shared(
        dir: &Path,
        inputs: &[PathBuf],
        budgets: Option<(usize, usize)>,
        quals: bool,
        quality_disk_budget: Option<u64>,
        automatic: bool,
    ) -> Result<(Self, crate::seedfree::GateSketch, crate::metrics::StageRecord)> {
        let stage_guard = crate::metrics::StageGuard::start("shared_cache_and_sketch");
        let created = Self::new_bounded_ram_for_inputs(dir, inputs, budgets, quals);
        let mut replay = if automatic {
            created.map_err(AutomaticCacheUnavailable)?
        } else {
            created?
        };
        let mut disk_quals = if quals && replay.building_quals.is_none() {
            quality_disk_budget.and_then(|budget| match quality_disk::Writer::create(dir, budget) {
                Ok(writer) => Some(writer),
                Err(error) => {
                    eprintln!("[ovasm] quality cache unavailable ({error:#}); final output will read original qualities");
                    None
                }
            })
        } else {
            None
        };
        let sketch = crate::seedfree::GateSketch::default();
        let (k, threshold) = sketch.sampling();
        let (tx_sk, rx_sk) = crossbeam_channel::bounded::<(Vec<Vec<u64>>, u64)>(4);
        let mut owned_sketch = sketch;
        let sketch_thread = std::thread::spawn(move || {
            for (reads, bases) in rx_sk {
                owned_sketch.add(reads, bases);
            }
            owned_sketch
        });
        let mut compress_quals = replay.building_quals.is_some() || disk_quals.is_some();
        let (rx, reader) = source_batches_with_qualities(inputs, compress_quals);
        let (mut t_wait, mut t_work, mut t_enc, mut t_qual) = (0f64, 0f64, 0f64, 0f64);
        let mut tw = std::time::Instant::now();
        for batch in rx {
            t_wait += tw.elapsed().as_secs_f64();
            let t1 = std::time::Instant::now();
            let bases: u64 = batch.iter().map(|r| r.len as u64).sum();
            // A read is packed for the cache and its sketch k-mers are sampled from the packed
            // form (the k-mers of its sequence, `kmer::PackedKmers`), both on the thread pool
            // while the batch's qualities are deflated there too.
            let (((encoded, sampled_kmers), d_enc), (qual_res, d_qual)) = rayon::join(
                || {
                    let t = std::time::Instant::now();
                    let e = Self::encode_and_sample(&batch, k, threshold);
                    (e, t.elapsed().as_secs_f64())
                },
                || {
                    let t = std::time::Instant::now();
                    let q = compress_quals.then(|| encode_quals(&batch)).transpose();
                    (q, t.elapsed().as_secs_f64())
                },
            );
            t_enc += d_enc; t_qual += d_qual;
            t_work += t1.elapsed().as_secs_f64();
            tw = std::time::Instant::now();
            tx_sk
                .send((sampled_kmers, bases))
                .context("depth sketch thread stopped")?;
            let written = if automatic {
                replay.write_with_reserve(encoded)
            } else {
                replay.write(encoded)
            };
            if let Err(error) = written {
                return Err(replay.cache_write_error(disk_quals, error, automatic));
            }
            if let Some(writer) = disk_quals.as_mut() {
                let written = qual_res.and_then(|blob| writer.append(&blob.expect("disk quality compression is active")));
                if let Err(error) = written {
                    disk_quals.take().expect("quality writer exists").discard();
                    eprintln!("[ovasm] quality cache stopped ({error:#}); final output will read original qualities");
                    compress_quals = false;
                }
            } else if replay.building_batches.is_none() {
                if compress_quals {
                    replay.drop_qual_cache();
                    compress_quals = false;
                }
            } else if let Some(blob) = qual_res? {
                if replay.mem_seq_bytes + replay.mem_qual_bytes + blob.len()
                    <= replay.max_ram_total_bytes
                {
                    replay.mem_qual_bytes += blob.len();
                    if let Some(quals) = replay.building_quals.as_mut() {
                        quals.push(blob);
                    }
                } else {
                    replay.drop_qual_cache();
                    compress_quals = false;
                }
            }
        }
        if let Err(error) = reader.join().expect("input reader panicked") {
            if automatic {
                replay.discard_incomplete(disk_quals);
            }
            return Err(error);
        }
        if crate::recruit::profiling() {
            eprintln!(
                "[ovasm] profile shared-cache build: wait_reader={t_wait:.1}s work={t_work:.1}s (wall of encode+sample={t_enc:.1}s quals={t_qual:.1}s); in RAM: sequences {} MB, qualities {} MB",
                replay.mem_seq_bytes >> 20, replay.mem_qual_bytes >> 20
            );
        }
        drop(tx_sk);
        let sketch = sketch_thread.join().expect("depth sketch thread panicked");
        if let Err(error) = replay.finish() {
            return Err(replay.cache_write_error(disk_quals, error, automatic));
        }
        if let Some(writer) = disk_quals {
            match writer.finish() {
                Ok(locations) => {
                    if crate::recruit::profiling() {
                        eprintln!("[ovasm] cached {:.2} GB of original qualities", locations.bytes as f64 / 1e9);
                    }
                    replay.disk_quals = Some(Arc::new(locations));
                }
                Err(error) => eprintln!("[ovasm] quality cache incomplete ({error:#}); final output will read original qualities"),
            }
        }
        replay.prebuilt = true;
        Ok((replay, sketch, stage_guard.finish()))
    }

    /// One batch for `write`, encoded on the worker threads: the scan encodes a batch while it
    /// classifies it (packing on the scan's own thread took 46-53 s of a ~200 s first pass).
    pub fn encode(batch: &[Entry]) -> Encoded {
        let per: Vec<(u32, Vec<u8>)> = batch
            .par_iter()
            .map(|e| (u32::try_from(e.rec.seq.len()).unwrap_or(u32::MAX), encode_one(&e.rec)))
            .collect();
        let total_bytes: usize = per.iter().map(|(_, b)| b.len()).sum();
        let mut flat = Vec::with_capacity(total_bytes);
        let mut lengths = Vec::with_capacity(per.len());
        for (len, bytes) in per {
            lengths.push(len);
            flat.extend_from_slice(&bytes);
        }
        Encoded { flat, lengths }
    }

    /// `encode` of a batch and `GateSketch::sample` of each of its reads, a read packed once and
    /// its k-mers sampled from the packed form (the unpacked sequence's when it holds another
    /// letter than ACGT).
    fn encode_and_sample(batch: &[Entry], k: usize, threshold: u64) -> (Encoded, Vec<Vec<u64>>) {
        let per: Vec<(u32, Vec<u8>, Vec<u64>)> = batch
            .par_iter()
            .map(|e| {
                let bytes = encode_one(&e.rec);
                let sampled = if bytes[16] == 1 {
                    let body = &bytes[17 + e.rec.id.len()..];
                    crate::seedfree::GateSketch::sample_packed(k, threshold, body, e.rec.seq.len())
                } else {
                    crate::seedfree::GateSketch::sample(k, threshold, &e.rec.seq)
                };
                (u32::try_from(e.rec.seq.len()).unwrap_or(u32::MAX), bytes, sampled)
            })
            .collect();
        let total_bytes: usize = per.iter().map(|(_, b, _)| b.len()).sum();
        let mut flat = Vec::with_capacity(total_bytes);
        let mut lengths = Vec::with_capacity(per.len());
        let mut sampled = Vec::with_capacity(per.len());
        for (len, bytes, s) in per {
            lengths.push(len);
            flat.extend_from_slice(&bytes);
            sampled.push(s);
        }
        (Encoded { flat, lengths }, sampled)
    }

    fn write_with_reserve(&mut self, batch: Encoded) -> Result<()> {
        let bytes = batch.flat.len().saturating_add(16);
        if self.building_batches.is_none()
            || self.mem_seq_bytes.saturating_add(bytes) > self.max_ram_seq_bytes
        {
            let needed = self.mem_seq_bytes.saturating_add(bytes) as u64;
            ensure!(
                crate::pipeline::free_bytes(&self.dir)
                    .and_then(|free| free.checked_sub(crate::pipeline::CACHE_DISK_RESERVE))
                    .is_some_and(|free| needed <= free),
                "sequence replay reached the assembly disk reserve"
            );
        }
        self.write(batch)
    }

    fn cache_write_error(
        self,
        qualities: Option<quality_disk::Writer>,
        error: anyhow::Error,
        automatic: bool,
    ) -> anyhow::Error {
        if automatic {
            self.discard_incomplete(qualities);
            AutomaticCacheUnavailable(error).into()
        } else {
            error
        }
    }

    fn discard_incomplete(self, qualities: Option<quality_disk::Writer>) {
        if let Some(writer) = qualities {
            writer.discard();
        }
        if let Err(cleanup) = self.discard() {
            eprintln!("[ovasm] could not remove incomplete automatic read cache: {cleanup:#}");
        }
    }

    pub fn write(&mut self, batch: Encoded) -> Result<()> {
        ensure!(!self.ready, "recruit cache is already complete");
        let count = batch.lengths.len();
        let batch_bytes = 8 + batch.flat.len();
        let first_read = self.total_reads;
        self.sequence_bytes += batch_bytes as u64;
        self.total_reads += count;
        Arc::make_mut(&mut self.read_lengths).extend(batch.lengths);
        if self.building_batches.is_some()
            && self.mem_seq_bytes + batch_bytes <= self.max_ram_seq_bytes
        {
            self.mem_seq_bytes += batch_bytes;
            self.building_batches
                .as_mut()
                .unwrap()
                .push((count, batch.flat));
            return Ok(());
        }
        if self.building_batches.is_some() {
            self.spill_building_batches_to_disk()?;
        }
        let s = self.sequence.as_mut().expect("writer open");
        Self::write_batch_to_disk_writer(
            s,
            &mut self.batch_file_offsets,
            &mut self.disk_written,
            first_read,
            count,
            &batch.flat,
        )
    }

    pub fn store(&mut self, batch: &[Entry]) -> Result<()> {
        self.write(Self::encode(batch))
    }

    pub(crate) fn store_with_limit(&mut self, batch: &[Entry], limit: u64) -> Result<()> {
        if batch.is_empty() {
            return Ok(());
        }
        let encoded = Self::encode(batch);
        let bytes = encoded.flat.len() as u64 + 16; // batch count and terminal marker
        ensure!(
            bytes <= limit.saturating_sub(self.sequence_bytes)
                && crate::pipeline::free_bytes(&self.dir)
                    .and_then(|free| free.checked_sub(crate::pipeline::CACHE_DISK_RESERVE))
                    .is_some_and(|free| bytes <= free),
            "sequence replay reached its scratch budget"
        );
        self.write(encoded)
    }

    pub(crate) fn written_sequence_bytes(&self) -> u64 {
        self.sequence_bytes
    }

    pub(crate) fn discard(mut self) -> Result<()> {
        drop(self.sequence.take());
        Self::remove_dir(&self.dir)
    }

    pub fn finish(&mut self) -> Result<()> {
        self.sequence_bytes += 8;
        if let Some(mut s) = self.sequence.take() {
            number(&mut s, 0)?;
            s.flush()?;
            self.disk_written += 8;
        }
        self.mem_batches = self.building_batches.take().map(Arc::new);
        self.mem_quals = self.building_quals.take().map(Arc::new);
        self.ready = true;
        Ok(())
    }

    pub fn batches(
        &self,
    ) -> (
        crossbeam_channel::Receiver<Vec<Entry>>,
        std::thread::JoinHandle<Result<()>>,
    ) {
        self.batches_decoded(true)
    }

    /// `batches` leaving packed reads packed (`rec.seq` empty, `Entry::len` set): a scan pass
    /// decodes only the reads it looks at again (`Entry::seq_or`, `Entry::ensure_seq`).
    pub fn batches_lazy(
        &self,
    ) -> (
        crossbeam_channel::Receiver<Vec<Entry>>,
        std::thread::JoinHandle<Result<()>>,
    ) {
        self.batches_decoded(false)
    }

    /// Stream cached batches along with decompressed original qualities from `mem_quals`,
    /// decompressing in parallel across chunks and skipping `Call::Other` reads when known.
    pub fn batches_with_quals(
        &self,
    ) -> (
        crossbeam_channel::Receiver<Vec<Entry>>,
        std::thread::JoinHandle<Result<()>>,
    ) {
        let quals = self.mem_quals.clone();
        let disk_quals = self.disk_quals.clone();
        let need_qual: Arc<Vec<u8>> = if !self.calls.is_empty() && self.calls.len() == self.total_reads {
            let mut bits = vec![0u8; self.calls.len().div_ceil(8)];
            for (rid, &c) in self.calls.iter().enumerate() {
                if !matches!(c, crate::recruit::Call::Other) {
                    bits[rid >> 3] |= 1 << (rid & 7);
                }
            }
            Arc::new(bits)
        } else {
            Arc::new(Vec::new())
        };
        if let (Some(mem_batches), Some(quals)) = (self.mem_batches.clone(), quals.clone()) {
            let mut base_offsets = Vec::with_capacity(mem_batches.len());
            let mut acc = 0usize;
            for &(count, _) in mem_batches.iter() {
                base_offsets.push(acc);
                acc += count;
            }
            let (tx, rx) = crossbeam_channel::bounded(8);
            let thread = std::thread::spawn(move || -> Result<()> {
                for chunk_start in (0..mem_batches.len()).step_by(8) {
                    let chunk_end = (chunk_start + 8).min(mem_batches.len());
                    let decoded: Result<Vec<Vec<Entry>>> = (chunk_start..chunk_end)
                        .into_par_iter()
                        .map(|batch_idx| -> Result<Vec<Entry>> {
                            let (count, ref flat) = mem_batches[batch_idx];
                            let base_id = base_offsets[batch_idx];
                            let mut sb = decode_flat_batch(flat, count, None, base_id, false)?;
                            let mut batch: Vec<Entry> =
                                sb.items.drain(..).map(|(_, e)| e).collect();
                            if need_qual.is_empty() || any_bit_set(&need_qual, base_id, count) {
                                let blob = quals
                                    .get(batch_idx)
                                    .context("missing compressed quality batch")?;
                                let qs = decode_quals_selected(
                                    blob,
                                    count,
                                    (!need_qual.is_empty())
                                        .then_some((need_qual.as_slice(), base_id)),
                                )?;
                                for (entry, q) in batch.iter_mut().zip(qs) {
                                    entry.rec.qual = q;
                                }
                            }
                            Ok(batch)
                        })
                        .collect();
                    for batch in decoded? {
                        if tx.send(batch).is_err() {
                            return Ok(());
                        }
                    }
                }
                Ok(())
            });
            return (rx, thread);
        }

        let (rx_in, reader) = self.batches_decoded(false);
        let (tx, rx) = crossbeam_channel::bounded(8);
        let thread = std::thread::spawn(move || -> Result<()> {
            let mut base_id = 0usize;
            let disk = disk_quals.as_ref();
            let mut file = disk.map(|locations| locations.open()).transpose()?;
            let mut buffer = Vec::new();
            for (batch_idx, mut batch) in rx_in.into_iter().enumerate() {
                let count = batch.len();
                if need_qual.is_empty() || any_bit_set(&need_qual, base_id, count) {
                    let blob = if let Some(quals) = quals.as_ref() {
                        quals.get(batch_idx).context("missing compressed quality batch")?.as_slice()
                    } else {
                        disk.context("missing on-disk quality cache")?
                            .read(file.as_mut().context("missing quality file")?, batch_idx, &mut buffer)?
                    };
                    let qs = decode_quals_selected(
                        blob,
                        count,
                        (!need_qual.is_empty()).then_some((need_qual.as_slice(), base_id)),
                    )?;
                    for (entry, q) in batch.iter_mut().zip(qs) {
                        entry.rec.qual = q;
                    }
                }
                base_id += count;
                if tx.send(batch).is_err() {
                    return Ok(());
                }
            }
            reader.join().expect("cache reader panicked")
        });
        (rx, thread)
    }

    /// Sparse qual-restoring reader: yields only non-`Other` reads (attaching decompressed original
    /// qualities in parallel) and accumulates skipped `Call::Other` read/base counts cleanly.
    pub fn batches_with_quals_selected(
        &self,
    ) -> (
        crossbeam_channel::Receiver<SelectedBatch>,
        std::thread::JoinHandle<Result<()>>,
    ) {
        let need_qual: Arc<Vec<u8>> = if !self.calls.is_empty() && self.calls.len() == self.total_reads {
            let mut bits = vec![0u8; self.calls.len().div_ceil(8)];
            for (rid, &c) in self.calls.iter().enumerate() {
                if !matches!(c, crate::recruit::Call::Other) {
                    bits[rid >> 3] |= 1 << (rid & 7);
                }
            }
            Arc::new(bits)
        } else {
            Arc::new(Vec::new())
        };
        if let (Some(mem_batches), Some(quals)) = (self.mem_batches.clone(), self.mem_quals.clone()) {
            if !need_qual.is_empty() {
                let mut base_offsets = Vec::with_capacity(mem_batches.len());
                let mut acc = 0usize;
                for &(count, _) in mem_batches.iter() {
                    base_offsets.push(acc);
                    acc += count;
                }
                let read_lengths = Arc::clone(&self.read_lengths);
                let (tx, rx) = crossbeam_channel::bounded::<SelectedBatch>(8);
                let thread = std::thread::spawn(move || -> Result<()> {
                    let mut pending_skip_reads = 0u64;
                    let mut pending_skip_bases = 0u64;
                    let sum_skipped = |base_id: usize, count: usize| -> Result<u64> {
                        skipped_bases(&read_lengths, base_id, count)
                    };
                    for chunk_start in (0..mem_batches.len()).step_by(8) {
                        let chunk_end = (chunk_start + 8).min(mem_batches.len());
                        let decoded: Result<Vec<(usize, usize, Option<SelectedBatch>)>> = (chunk_start..chunk_end)
                            .into_par_iter()
                            .map(|batch_idx| -> Result<(usize, usize, Option<SelectedBatch>)> {
                                let (count, ref flat) = mem_batches[batch_idx];
                                let base_id = base_offsets[batch_idx];
                                if !any_bit_set(&need_qual, base_id, count) {
                                    return Ok((base_id, count, None));
                                }
                                let mut sb = decode_flat_batch(flat, count, Some(&need_qual), base_id, false)?;
                                let blob = quals
                                    .get(batch_idx)
                                    .context("missing compressed quality batch")?;
                                let qs = decode_quals_selected(
                                    blob,
                                    count,
                                    Some((need_qual.as_slice(), base_id)),
                                )?;
                                let mut qi = qs
                                    .into_iter()
                                    .enumerate()
                                    .filter(|(j, _)| bit_is_set(&need_qual, base_id + j));
                                for (_, entry) in &mut sb.items {
                                    if let Some((_, q)) = qi.next() {
                                        entry.rec.qual = q;
                                    }
                                }
                                Ok((base_id, count, Some(sb)))
                            })
                            .collect();
                        for (base_id, count, maybe_sb) in decoded? {
                            match maybe_sb {
                                None => {
                                    pending_skip_reads += count as u64;
                                    pending_skip_bases += sum_skipped(base_id, count)?;
                                }
                                Some(mut sb) => {
                                    sb.skipped_reads += pending_skip_reads;
                                    sb.skipped_bases += pending_skip_bases;
                                    pending_skip_reads = 0;
                                    pending_skip_bases = 0;
                                    if tx.send(sb).is_err() {
                                        return Ok(());
                                    }
                                }
                            }
                        }
                    }
                    if pending_skip_reads > 0 || pending_skip_bases > 0 {
                        let _ = tx.send(SelectedBatch {
                            skipped_reads: pending_skip_reads,
                            skipped_bases: pending_skip_bases,
                            items: Vec::new(),
                        });
                    }
                    Ok(())
                });
                return (rx, thread);
            }
        }

        if let Some(qualities) = self.disk_quals.clone().filter(|_| !need_qual.is_empty()) {
            let offsets = self.batch_file_offsets.clone();
            let (rx_in, reader) = self.batches_lazy_selected(need_qual.clone());
            let (tx, rx) = crossbeam_channel::bounded(8);
            let thread = std::thread::spawn(move || -> Result<()> {
                let mut file = qualities.open()?;
                let mut buffer = Vec::new();
                for mut batch in rx_in {
                    if let Some((rid, _)) = batch.items.first() {
                        let index = offsets.partition_point(|&(_, first, _)| first <= *rid);
                        let batch_index = index.checked_sub(1).context("missing cached sequence batch")?;
                        let (_, first, count) = offsets[batch_index];
                        let blob = qualities.read(&mut file, batch_index, &mut buffer)?;
                        let mut decoded = decode_quals_selected(blob, count, Some((&need_qual, first)))?;
                        for (ordinal, entry) in &mut batch.items {
                            let local = ordinal.checked_sub(first).context("quality batch starts after its read")?;
                            entry.rec.qual = decoded.get_mut(local)
                                .context("quality cache has other record boundaries")?.take();
                        }
                    }
                    if tx.send(batch).is_err() {
                        return Ok(());
                    }
                }
                reader.join().expect("cache reader panicked")
            });
            return (rx, thread);
        }

        let (rx_in, reader) = self.batches_with_quals();
        let (tx, rx) = crossbeam_channel::bounded::<SelectedBatch>(8);
        let thread = std::thread::spawn(move || -> Result<()> {
            let mut base_id = 0usize;
            for batch in rx_in {
                let count = batch.len();
                let items = batch
                    .into_iter()
                    .enumerate()
                    .map(|(j, e)| (base_id + j, e))
                    .collect();
                base_id += count;
                if tx
                    .send(SelectedBatch {
                        skipped_reads: 0,
                        skipped_bases: 0,
                        items,
                    })
                    .is_err()
                {
                    return Ok(());
                }
            }
            reader.join().expect("qual reader panicked")
        });
        (rx, thread)
    }

    /// Lazy sparse reader: yields only records whose index has bit 1 in `selected`, summing skipped
    /// reads and bases cleanly so `out.reads` / `out.bases` remain exact with zero wasted decoding
    /// or disk reads across skipped regions.
    pub fn batches_lazy_selected(
        &self,
        selected: Arc<Vec<u8>>,
    ) -> (
        crossbeam_channel::Receiver<SelectedBatch>,
        std::thread::JoinHandle<Result<()>>,
    ) {
        let mem_batches = self.mem_batches.clone();
        let path = self.dir.join("sequence.bin");
        let offsets = self.batch_file_offsets.clone();
        let read_lengths = Arc::clone(&self.read_lengths);
        let total_reads = self.total_reads;
        let (tx, rx) = crossbeam_channel::bounded::<SelectedBatch>(8);
        let thread = std::thread::spawn(move || -> Result<()> {
            let mut pending_skip_reads = 0u64;
            let mut pending_skip_bases = 0u64;
            let sum_skipped = |base_id: usize, count: usize| -> Result<u64> {
                skipped_bases(&read_lengths, base_id, count)
            };
            if let Some(batches) = mem_batches {
                let mut base_id = 0usize;
                for &(count, ref flat) in batches.iter() {
                    if !any_bit_set(&selected, base_id, count) {
                        pending_skip_reads += count as u64;
                        pending_skip_bases += sum_skipped(base_id, count)?;
                        base_id += count;
                        continue;
                    }
                    let mut sb = decode_flat_batch(flat, count, Some(&selected), base_id, false)?;
                    sb.skipped_reads += pending_skip_reads;
                    sb.skipped_bases += pending_skip_bases;
                    pending_skip_reads = 0;
                    pending_skip_bases = 0;
                    base_id += count;
                    if tx.send(sb).is_err() {
                        return Ok(());
                    }
                }
                if pending_skip_reads > 0 || pending_skip_bases > 0 {
                    let _ = tx.send(SelectedBatch {
                        skipped_reads: pending_skip_reads,
                        skipped_bases: pending_skip_bases,
                        items: Vec::new(),
                    });
                }
                return Ok(());
            }

            let mut r = BufReader::with_capacity(1 << 20, File::open(path)?);
            if !offsets.is_empty() && selected.len() * 8 >= total_reads {
                let mut need_seek = false;
                for &(file_offset, base_id, count) in &offsets {
                    if !any_bit_set(&selected, base_id, count) {
                        pending_skip_reads += count as u64;
                        pending_skip_bases += sum_skipped(base_id, count)?;
                        need_seek = true;
                        continue;
                    }
                    if need_seek {
                        r.seek(SeekFrom::Start(file_offset))?;
                        need_seek = false;
                    }
                    let c = next_number(&mut r)? as usize;
                    ensure!(c == count, "batch count mismatch in replay offsets");
                    let mut items = Vec::with_capacity(c / 4 + 1);
                    let mut skipped_reads = pending_skip_reads;
                    let mut skipped_bases = pending_skip_bases;
                    pending_skip_reads = 0;
                    pending_skip_bases = 0;
                    for j in 0..c {
                        let id_len = next_number(&mut r)? as usize;
                        let len = next_number(&mut r)? as usize;
                        let mut flags = [0; 1];
                        r.read_exact(&mut flags)?;
                        ensure!(flags[0] <= 1, "invalid recruit cache encoding");
                        let body_len = if flags[0] == 1 { len.div_ceil(4) } else { len };
                        let rid = base_id + j;
                        if !bit_is_set(&selected, rid) {
                            r.seek_relative((id_len + body_len) as i64)?;
                            skipped_reads += 1;
                            skipped_bases += len as u64;
                            continue;
                        }
                        let mut id = vec![0; id_len];
                        r.read_exact(&mut id)?;
                        let mut body = vec![0; body_len];
                        r.read_exact(&mut body)?;
                        let (seq, packed) = if flags[0] == 1 {
                            (Vec::new(), Some(body))
                        } else {
                            (body, None)
                        };
                        items.push((
                            rid,
                            Entry {
                                rec: Rec {
                                    id,
                                    seq,
                                    qual: None,
                                },
                                packed,
                                len,
                            },
                        ));
                    }
                    if tx
                        .send(SelectedBatch {
                            skipped_reads,
                            skipped_bases,
                            items,
                        })
                        .is_err()
                    {
                        return Ok(());
                    }
                }
                if pending_skip_reads > 0 || pending_skip_bases > 0 {
                    let _ = tx.send(SelectedBatch {
                        skipped_reads: pending_skip_reads,
                        skipped_bases: pending_skip_bases,
                        items: Vec::new(),
                    });
                }
                return Ok(());
            }

            // Fallback when opened via open_ready (no batch_file_offsets recorded).
            let mut base_id = 0usize;
            loop {
                let count = next_number(&mut r)? as usize;
                if count == 0 {
                    break;
                }
                let mut items = Vec::with_capacity(count);
                let mut skipped_reads = 0u64;
                let mut skipped_bases = 0u64;
                for j in 0..count {
                    let id_len = next_number(&mut r)? as usize;
                    let len = next_number(&mut r)? as usize;
                    let mut flags = [0; 1];
                    r.read_exact(&mut flags)?;
                    ensure!(flags[0] <= 1, "invalid recruit cache encoding");
                    let body_len = if flags[0] == 1 { len.div_ceil(4) } else { len };
                    let rid = base_id + j;
                    if !bit_is_set(&selected, rid) {
                        r.seek_relative((id_len + body_len) as i64)?;
                        skipped_reads += 1;
                        skipped_bases += len as u64;
                        continue;
                    }
                    let mut id = vec![0; id_len];
                    r.read_exact(&mut id)?;
                    let mut body = vec![0; body_len];
                    r.read_exact(&mut body)?;
                    let (seq, packed) = if flags[0] == 1 {
                        (Vec::new(), Some(body))
                    } else {
                        (body, None)
                    };
                    items.push((
                        rid,
                        Entry {
                            rec: Rec {
                                id,
                                seq,
                                qual: None,
                            },
                            packed,
                            len,
                        },
                    ));
                }
                base_id += count;
                if tx
                    .send(SelectedBatch {
                        skipped_reads,
                        skipped_bases,
                        items,
                    })
                    .is_err()
                {
                    return Ok(());
                }
            }
            Ok(())
        });
        (rx, thread)
    }

    fn batches_decoded(
        &self,
        decode: bool,
    ) -> (
        crossbeam_channel::Receiver<Vec<Entry>>,
        std::thread::JoinHandle<Result<()>>,
    ) {
        let mem_batches = self.mem_batches.clone();
        let path = self.dir.join("sequence.bin");
        let (tx, rx) = crossbeam_channel::bounded(8);
        let thread = std::thread::spawn(move || -> Result<()> {
            if let Some(batches) = mem_batches {
                // Packed batches are copied out of the cache a few at a time on the thread pool
                // and sent in the cache's order: one thread copying them one by one is all a
                // pass waits for once its reads are checked in a second or two.
                let ahead = if decode { 1 } else { 4 };
                for group in batches.chunks(ahead) {
                    let tw = std::time::Instant::now();
                    let decoded: Vec<Vec<Entry>> = group
                        .par_iter()
                        .map(|&(count, ref flat)| -> Result<Vec<Entry>> {
                            let sb = decode_flat_batch(flat, count, None, 0, decode)?;
                            Ok(sb.items.into_iter().map(|(_, e)| e).collect())
                        })
                        .collect::<Result<_>>()?;
                    crate::recruit::PROF_READER_WORK_NS.fetch_add(
                        tw.elapsed().as_nanos() as u64,
                        std::sync::atomic::Ordering::Relaxed,
                    );
                    let ts = std::time::Instant::now();
                    for batch in decoded {
                        if tx.send(batch).is_err() {
                            return Ok(());
                        }
                    }
                    crate::recruit::PROF_READER_SEND_NS.fetch_add(
                        ts.elapsed().as_nanos() as u64,
                        std::sync::atomic::Ordering::Relaxed,
                    );
                }
                return Ok(());
            }

            let mut r = BufReader::with_capacity(1 << 20, File::open(path)?);
            loop {
                let tw = std::time::Instant::now();
                let count = next_number(&mut r)?;
                if count == 0 {
                    break;
                }
                let mut batch = Vec::with_capacity(count as usize);
                let mut lengths = Vec::with_capacity(count as usize);
                for _ in 0..count {
                    let id_len = next_number(&mut r)? as usize;
                    let len = next_number(&mut r)? as usize;
                    let mut flags = [0; 1];
                    r.read_exact(&mut flags)?;
                    ensure!(
                        flags.iter().all(|&f| f <= 1),
                        "invalid recruit cache encoding"
                    );
                    let mut id = vec![0; id_len];
                    r.read_exact(&mut id)?;
                    let mut seq = vec![0; if flags[0] == 1 { len.div_ceil(4) } else { len }];
                    r.read_exact(&mut seq)?;
                    // Keep packed bytes until the whole batch has been read. Decode on the
                    // worker pool in input order; each record retains its packed form.
                    let (seq, packed) = if flags[0] == 1 {
                        (Vec::new(), Some(seq))
                    } else {
                        (seq, None)
                    };
                    lengths.push(len);
                    batch.push(Entry {
                        rec: Rec {
                            id,
                            seq,
                            qual: None,
                        },
                        packed,
                        len,
                    });
                }
                if decode {
                    batch
                        .par_iter_mut()
                        .zip(lengths.par_iter())
                        .for_each(|(entry, &len)| {
                            if let Some(packed) = &entry.packed {
                                entry.rec.seq = unpack(packed, len);
                            }
                        });
                }
                crate::recruit::PROF_READER_WORK_NS.fetch_add(
                    tw.elapsed().as_nanos() as u64,
                    std::sync::atomic::Ordering::Relaxed,
                );
                let ts = std::time::Instant::now();
                if tx.send(batch).is_err() {
                    return Ok(());
                }
                crate::recruit::PROF_READER_SEND_NS.fetch_add(
                    ts.elapsed().as_nanos() as u64,
                    std::sync::atomic::Ordering::Relaxed,
                );
            }
            Ok(())
        });
        (rx, thread)
    }

    /// The cached reads as plain records without qualities, as the depth sketch reads them.
    pub fn sequences(&self) -> crate::seedfree::Batches {
        let (cached, reader) = self.batches();
        let (tx, rx) = crossbeam_channel::bounded(2);
        let thread = std::thread::spawn(move || -> Result<()> {
            for batch in cached {
                if tx
                    .send(batch.into_iter().map(|entry| entry.rec).collect())
                    .is_err()
                {
                    break; // the consumer stopped; dropping `cached` stops the reader
                }
            }
            reader.join().expect("cache reader panicked")
        });
        (rx, thread)
    }

    pub fn stats(&self, passes: usize, final_output_input_passes: usize) -> Result<ReplayStats> {
        Ok(ReplayStats {
            source_classification_passes: usize::from(!self.prebuilt),
            replay_classification_passes: if self.prebuilt {
                passes
            } else {
                passes.saturating_sub(1)
            },
            sequence_bytes: self.sequence_bytes,
            final_output_input_passes,
            disk_quality_bytes: self.disk_quals.as_ref().map(|locations| locations.bytes),
            reclassified_reads: self.reclassified_reads.clone(),
        })
    }

    /// Called only after successful final output/report writing. Failed caches remain inspectable.
    pub fn remove(self) -> Result<()> {
        if self.defer_remove {
            if self.disk_quals.is_some() {
                std::fs::remove_file(self.dir.join(quality_disk::NAME))?;
            }
            return Ok(());
        }
        Self::remove_dir(&self.dir)
    }
}

pub fn source_batches(
    inputs: &[PathBuf],
) -> (
    crossbeam_channel::Receiver<Vec<Entry>>,
    std::thread::JoinHandle<Result<()>>,
) {
    source_batches_with_qualities(inputs, true)
}

fn source_batches_with_qualities(
    inputs: &[PathBuf],
    qualities: bool,
) -> (
    crossbeam_channel::Receiver<Vec<Entry>>,
    std::thread::JoinHandle<Result<()>>,
) {
    let (original, reader) = if qualities {
        read_batches(inputs)
    } else {
        read_sequence_batches(inputs)
    };
    let (tx, rx) = crossbeam_channel::bounded(1);
    let thread = std::thread::spawn(move || -> Result<()> {
        for batch in original {
            let batch = batch
                .into_iter()
                .map(|rec| {
                    let len = rec.seq.len();
                    Entry {
                        rec,
                        packed: None,
                        len,
                    }
                })
                .collect();
            if tx.send(batch).is_err() {
                return Ok(());
            }
        }
        reader.join().expect("input reader panicked")?;
        Ok(())
    });
    (rx, thread)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn audit_cache_is_read_only_and_requires_a_completion_marker() {
        let dir = std::env::temp_dir().join(format!("ovasm-audit-cache-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        std::fs::write(dir.join("sequence.bin"), [1u8; 8]).unwrap();
        assert!(Replay::audit_completed_cache(&dir).is_err());
        std::fs::write(dir.join("sequence.bin"), [0u8; 8]).unwrap();
        let handle = Replay::audit_completed_cache(&dir).unwrap();
        let (rx, reader) = handle.sequences();
        assert!(rx.iter().next().is_none());
        reader.join().unwrap().unwrap();
        drop(handle);
        assert!(dir.join("sequence.bin").exists(), "audit must not remove its source");
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn matches_seq_compares_packed_and_unpacked_records_without_allocating() {
        let seq = b"ACGTACGTACGTA";
        let packed = Entry {
            rec: Rec {
                id: b"p".to_vec(),
                seq: Vec::new(),
                qual: None,
            },
            packed: Some(pack(seq).unwrap()),
            len: seq.len(),
        };
        assert!(packed.matches_seq(seq));
        assert!(!packed.matches_seq(b"ACGTACGTACGTT"));
        assert!(!packed.matches_seq(b"ACGT"));

        let plain = Entry {
            rec: Rec {
                id: b"u".to_vec(),
                seq: b"ACGTN".to_vec(),
                qual: None,
            },
            packed: None,
            len: 5,
        };
        assert!(plain.matches_seq(b"ACGTN"));
        assert!(!plain.matches_seq(b"ACGTA"));
    }

    #[test]
    fn shared_cache_and_sketch_matches_depth_gate_long_reads() {
        let dir = std::env::temp_dir().join(format!("ovasm-shared-gate-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("reads.fastq");
        let cache_dir = dir.join("cache");
        let mut s = 0x1234_5678_9abc_def0u64;
        let nuc_len = 2500usize;
        let mut template = Vec::with_capacity(nuc_len);
        for _ in 0..nuc_len {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            template.push(b"ACGT"[((s >> 60) & 3) as usize]);
        }
        let mut fastq = String::new();
        for i in 0..240 {
            let off = (i * 7) % 100;
            let read_seq = std::str::from_utf8(&template[off..off + 1200]).unwrap();
            let qual = "I".repeat(1200);
            fastq.push_str(&format!("@r{i}\n{read_seq}\n+\n{qual}\n"));
        }
        std::fs::write(&fq, fastq).unwrap();

        let direct = crate::seedfree::DepthGate::long_reads(std::slice::from_ref(&fq)).unwrap();
        let (replay, sketch, stage) =
            Replay::build_with_gate_sketch_within(&cache_dir, std::slice::from_ref(&fq), TEST_RAM, true).unwrap();
        assert_eq!(stage.stage, "shared_cache_and_sketch");
        assert!(replay.prebuilt && replay.ready);
        assert!(replay.is_in_memory());
        assert!(replay.has_qual_cache());
        let from_shared = crate::seedfree::DepthGate::long_reads_from_entries_sketch(
            sketch,
            || replay.batches_lazy(),
            "shared cache and sketch",
        )
        .unwrap();

        assert_eq!(from_shared.nuclear_peak_depth, direct.nuclear_peak_depth);
        assert_eq!(from_shared.organelle_min_depth, direct.organelle_min_depth);
        assert_eq!(from_shared.report.kmer_peak_depth, direct.report.kmer_peak_depth);
        assert_eq!(from_shared.report.sampled_kmers, direct.report.sampled_kmers);
        assert_eq!(from_shared.report.sketch_bases, direct.report.sketch_bases);
        assert_eq!(from_shared.report.read_depth_histogram, direct.report.read_depth_histogram);
        let stats = replay.stats(3, 0).unwrap();
        assert_eq!(stats.source_classification_passes, 0);
        assert_eq!(stats.replay_classification_passes, 3);
        assert_eq!(stats.final_output_input_passes, 0);

        // Verify batches_with_quals restores exact qualities, and batches_lazy_selected selects exact subset.
        let (qrx, qh) = replay.batches_with_quals();
        let qrecs: Vec<Entry> = qrx.iter().flatten().collect();
        qh.join().unwrap().unwrap();
        assert_eq!(qrecs.len(), 240);
        assert_eq!(qrecs[0].rec.qual.as_deref(), Some(vec![b'I'; 1200].as_slice()));

        let mut sel = vec![0u8; 240usize.div_ceil(8)];
        sel[0] |= 1 << 3;
        sel[200 >> 3] |= 1 << (200 & 7);
        let (srx, sh) = replay.batches_lazy_selected(Arc::new(sel));
        let mut got_ids = Vec::new();
        let mut total_seen = 0u64;
        for sb in srx {
            total_seen += sb.skipped_reads + sb.items.len() as u64;
            for (rid, _) in sb.items {
                got_ids.push(rid);
            }
        }
        sh.join().unwrap().unwrap();
        assert_eq!(total_seen, 240);
        assert_eq!(got_ids, vec![3, 200]);

        replay.remove().unwrap();
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn cached_sequences_and_ids_are_exact_including_non_acgt_and_fasta() {
        let dir = std::env::temp_dir().join(format!("ovasm-replay-{}", std::process::id()));
        let mut cache = Replay::new(&dir).unwrap();
        let sequences: &[&[u8]] = &[b"ACGTA", b"acgtnNRY-", b"TT", b""];
        let entries: Vec<_> = sequences
            .iter()
            .enumerate()
            .map(|(i, seq)| Entry {
                rec: Rec {
                    id: format!("same name {i}").into_bytes(),
                    seq: seq.to_vec(),
                    qual: (i != 2).then(|| vec![b'!' + i as u8; seq.len()]),
                },
                packed: None,
                len: seq.len(),
            })
            .collect();
        cache.store(&entries[..2]).unwrap();
        cache.store(&entries[2..]).unwrap();
        cache.finish().unwrap();
        let (rx, thread) = cache.sequences();
        let plain: Vec<Rec> = rx.iter().flatten().collect();
        thread.join().unwrap().unwrap();
        assert_eq!(plain.len(), entries.len());
        for (r, e) in plain.iter().zip(&entries) {
            assert_eq!((&r.id, &r.seq, &r.qual), (&e.rec.id, &e.rec.seq, &None));
        }
        let (rx, thread) = cache.batches();
        let mut index = 0;
        for batch in rx {
            for entry in batch {
                assert_eq!(entry.rec.id, entries[index].rec.id);
                assert_eq!(entry.rec.seq, entries[index].rec.seq);
                assert!(entry.rec.qual.is_none());
                // ACGT-only reads come with their packed form
                assert_eq!(entry.packed, pack(&entries[index].rec.seq));
                index += 1;
            }
        }
        thread.join().unwrap().unwrap();
        assert_eq!(index, entries.len());
        cache.remove().unwrap();
        assert!(!dir.exists());
    }

    #[test]
    fn calls_select_the_reads_a_full_stream_would_keep_in_ram_and_on_disk() {
        use crate::recruit::Call;
        let dir = std::env::temp_dir().join(format!("ovasm-select-calls-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("reads.fq");
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut fastq = String::new();
        for i in 0..300usize {
            let len = 40 + (i * 37) % 900;
            let seq: String = (0..len)
                .map(|_| {
                    s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[((s >> 60) & 3) as usize] as char
                })
                .collect();
            fastq.push_str(&format!("@read{i}\n{seq}\n+\n{}\n", "I".repeat(len)));
        }
        std::fs::write(&fq, fastq).unwrap();
        let (mut ram, _, _) =
            Replay::build_with_gate_sketch_within(&dir.join("ram"), std::slice::from_ref(&fq), TEST_RAM, true).unwrap();
        assert!(ram.is_in_memory());
        // the same reads in a cache on disk, in several batches
        let mut disk = Replay::new(&dir.join("disk")).unwrap();
        let (rx, reader) = source_batches(std::slice::from_ref(&fq));
        for batch in rx {
            for part in batch.chunks(50) {
                disk.store(part).unwrap();
            }
        }
        reader.join().unwrap().unwrap();
        disk.finish().unwrap();
        assert!(!disk.is_in_memory());
        for cache in [&mut ram, &mut disk] {
            cache.calls = (0..300)
                .map(|i| match i % 7 {
                    0 => Call::Organelle(1),
                    1 => Call::NumtCandidate(0),
                    2 => Call::Organelle(3),
                    3 => Call::TandemArray(2),
                    _ => Call::Other,
                })
                .collect();
            cache.extra_partial = (0..300).map(|i| u8::from(i % 11 == 0)).collect();
            let picks: [&dyn Fn(Call, u8) -> bool; 4] = [
                &|call, _| matches!(call, Call::Organelle(m) | Call::TandemArray(m) if m & 2 != 0),
                &|call, extra| matches!(call, Call::NumtCandidate(_)) || extra != 0,
                &|_, _| false,
                &|_, _| true,
            ];
            for pick in picks {
                let (rx, reader) = cache.batches_lazy();
                let want: Vec<(usize, Vec<u8>, Option<Vec<u8>>, usize)> = rx
                    .iter()
                    .flatten()
                    .enumerate()
                    .filter(|(rid, _)| pick(cache.calls[*rid], cache.extra_partial[*rid]))
                    .map(|(rid, e)| (rid, e.rec.id, e.packed, e.len))
                    .collect();
                reader.join().unwrap().unwrap();
                let (rx, reader) = cache.batches_lazy_selected(cache.select_calls(pick));
                let (mut got, mut reads, mut bases) = (Vec::new(), 0u64, 0u64);
                for sb in rx {
                    reads += sb.skipped_reads + sb.items.len() as u64;
                    bases += sb.skipped_bases;
                    for (rid, e) in sb.items {
                        bases += e.len as u64;
                        got.push((rid, e.rec.id, e.packed, e.len));
                    }
                }
                reader.join().unwrap().unwrap();
                assert_eq!(got, want, "the selected stream is the full stream's selected reads, in order");
                assert_eq!(reads, 300);
                assert_eq!(bases, cache.read_lengths().iter().map(|&l| u64::from(l)).sum::<u64>());
            }
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn the_ram_cache_is_asked_for_and_the_environment_overrides_it() {
        // not asked for: on disk
        assert_eq!(ram_budgets(0, None, None), (0, 0));
        // --ram-cache-gb 15.5: the budgets of the time the cache was in memory by default
        assert_eq!(ram_budgets(15_872 << 20, None, None), (11 << 30, 15_872 << 20));
        assert_eq!(ram_budgets(31 << 30, None, None), (22 << 30, 31 << 30));
        // the environment's megabytes override the option, each its own budget
        assert_eq!(ram_budgets(0, None, Some(3100)), (2200 << 20, 3100 << 20));
        assert_eq!(ram_budgets(31 << 30, Some(512), None), (512 << 20, 31 << 30));
        assert_eq!(ram_budgets(31 << 30, Some(0), Some(0)), (0, 0));
        // a sequence budget alone turns the cache on: the total grows to 31/22 of it
        assert_eq!(ram_budgets(0, Some(2200), None), (2200 << 20, 3100 << 20));
        assert_eq!(ram_budgets(0, Some(0), None), (0, 0));
        assert_eq!(ram_budgets(1 << 20, Some(2200), None), (2200 << 20, 3100 << 20));
        // ...and that cache is built in memory
        let (seq, total) = ram_budgets(0, Some(2200), None);
        assert!(seq > 0 && total >= seq);

        let dir = std::env::temp_dir().join(format!("ovasm-ram-cache-choice-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("reads.fq");
        let mut fastq = String::new();
        for i in 0..60usize {
            let seq: String = (0..300).map(|j| b"ACGT"[(i * 7 + j * 3 + j / 5 + i * j) % 4] as char).collect();
            fastq.push_str(&format!("@r{i}\n{seq}\n+\n{}\n", "F".repeat(300)));
        }
        std::fs::write(&fq, fastq).unwrap();
        let inputs = std::slice::from_ref(&fq);
        let (on_disk, _, _) = Replay::build_with_gate_sketch_within(&dir.join("disk"), inputs, Some((0, 0)), true).unwrap();
        assert!(!on_disk.is_in_memory() && !on_disk.has_qual_cache() && on_disk.ram_bytes() == 0);
        assert!(dir.join("disk/sequence.bin").exists());
        let (in_ram, _, _) = Replay::build_with_gate_sketch_within(&dir.join("ram"), inputs, TEST_RAM, true).unwrap();
        assert!(in_ram.is_in_memory() && in_ram.has_qual_cache());
        // the same reads either way
        let read = |cache: &Replay| -> Vec<(Vec<u8>, Vec<u8>)> {
            let (rx, reader) = cache.batches();
            let all = rx.iter().flatten().map(|e| (e.rec.id, e.rec.seq)).collect();
            reader.join().unwrap().unwrap();
            all
        };
        assert_eq!(read(&on_disk), read(&in_ram));
        assert_eq!(read(&on_disk).len(), 60);
        // a sequence budget alone builds it in memory too
        let (in_ram_seq, _, _) =
            Replay::build_with_gate_sketch_within(&dir.join("ram-seq"), inputs, Some(ram_budgets(0, Some(64), None)), true).unwrap();
        assert!(in_ram_seq.is_in_memory() && in_ram_seq.has_qual_cache());
        // placeholder qualities: the sequences in memory, no qualities held
        let (no_quals, _, _) = Replay::build_with_gate_sketch_within(&dir.join("ram-noq"), inputs, TEST_RAM, false).unwrap();
        assert!(no_quals.is_in_memory() && !no_quals.has_qual_cache());
        assert_eq!(read(&no_quals), read(&in_ram));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn disk_quality_replay_restores_selected_records_across_batch_boundaries() {
        use crate::recruit::Call;
        let root = std::env::temp_dir().join(format!("ovasm-disk-qualities-{}", std::process::id()));
        std::fs::create_dir(&root).unwrap();
        let dir = root.join("cache");
        let mut replay = Replay::new(&dir).unwrap();
        let mut writer = quality_disk::Writer::create(&dir, 1 << 20).unwrap();
        let mut all = Vec::new();
        for number in 0..9 {
            all.push(Entry {
                rec: Rec {
                    id: format!("read-{number}").into_bytes(),
                    seq: b"ACGTACGTA".to_vec(),
                    qual: (number != 8).then(|| vec![b'!' + number; 9]),
                },
                packed: None,
                len: 9,
            });
        }
        for batch in all.chunks(3) {
            replay.store(batch).unwrap();
            if crate::pipeline::free_bytes(&dir)
                .is_some_and(|free| free >= crate::pipeline::CACHE_DISK_RESERVE + (1 << 20))
            {
                writer.append(&encode_quals(batch).unwrap()).unwrap();
            } else {
                writer.discard();
                replay.discard().unwrap();
                std::fs::remove_dir(&root).unwrap();
                return;
            }
        }
        replay.finish().unwrap();
        replay.disk_quals = Some(Arc::new(writer.finish().unwrap()));
        replay.calls = (0..9).map(|i| if [1, 7, 8].contains(&i) { Call::Organelle(1) } else { Call::Other }).collect();
        let (records, reader) = replay.batches_with_quals_selected();
        let mut seen = 0;
        let mut actual = Vec::new();
        for batch in records {
            seen += batch.skipped_reads + batch.items.len() as u64;
            for (i, entry) in batch.items {
                assert_eq!(entry.rec.id, all[i].rec.id);
                assert_eq!(entry.rec.qual, all[i].rec.qual);
                actual.push(i);
            }
        }
        reader.join().unwrap().unwrap();
        assert_eq!(seen, 9);
        assert_eq!(actual, [1, 7, 8]);
        replay.remove().unwrap();
        std::fs::remove_dir(&root).unwrap();
    }

    #[test]
    fn qualities_round_trip_through_their_streams_and_only_the_selected_come_back() {
        let mut s = 7u64;
        let mut next = move || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 33) as usize
        };
        let entries: Vec<Entry> = (0..400usize)
            .map(|i| {
                let len = match i % 9 {
                    0 => 0,
                    1 => 70_000,
                    _ => 200 + next() % 30_000,
                };
                let qual = (i % 13 != 5).then(|| (0..len).map(|_| b'!' + (next() % 60) as u8).collect::<Vec<u8>>());
                Entry { rec: Rec { id: format!("q{i}").into_bytes(), seq: vec![b'A'; len], qual }, packed: None, len }
            })
            .collect();
        for batch in [&entries[..], &entries[..1], &entries[..0], &entries[5..6], &entries[100..140]] {
            let blob = encode_quals(batch).unwrap();
            let streams = u32::from_le_bytes(blob[..4].try_into().unwrap()) as usize;
            if batch.len() == 400 {
                assert!(streams > 20, "the whole batch is in many streams ({streams})");
            }
            let all = decode_quals_selected(&blob, batch.len(), None).unwrap();
            assert_eq!(all, batch.iter().map(|e| e.rec.qual.clone()).collect::<Vec<_>>());
            // a selection is by read number: the batch's first read's and the read's place in it
            for (base_id, every) in [(0usize, 3usize), (1234, 7), (77, 1), (5, 1000), (9, 61)] {
                let mut bits = vec![0u8; (base_id + batch.len()).div_ceil(8) + 1];
                for j in (0..batch.len()).filter(|j| j % every == 0) {
                    bits[(base_id + j) >> 3] |= 1 << ((base_id + j) & 7);
                }
                let got = decode_quals_selected(&blob, batch.len(), Some((&bits, base_id))).unwrap();
                let want: Vec<Option<Vec<u8>>> = batch
                    .iter()
                    .enumerate()
                    .map(|(j, e)| if j % every == 0 { e.rec.qual.clone() } else { None })
                    .collect();
                assert_eq!(got, want, "first read {base_id}, every {every}th of {}", batch.len());
            }
            assert!(decode_quals_selected(&blob, batch.len() + 1, None).is_err());
            assert!(decode_quals_selected(&blob[..blob.len() - 1], batch.len(), None).is_err());
        }
    }

    #[test]
    fn a_failed_spill_keeps_the_cache_in_memory_and_a_good_one_reads_the_same_from_disk() {
        let dir = std::env::temp_dir().join(format!("ovasm-spill-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("reads.fq");
        let mut fastq = String::new();
        for i in 0..80usize {
            let seq: String = (0..200 + i).map(|j| b"ACGT"[(i * 5 + j * 7 + j / 3) % 4] as char).collect();
            fastq.push_str(&format!("@s{i}\n{seq}\n+\n{}\n", "G".repeat(200 + i)));
        }
        std::fs::write(&fq, fastq).unwrap();
        let read = |cache: &Replay| -> Vec<(Vec<u8>, Vec<u8>)> {
            let (rx, reader) = cache.batches();
            let all = rx.iter().flatten().map(|e| (e.rec.id, e.rec.seq)).collect();
            reader.join().unwrap().unwrap();
            all
        };
        let (mut cache, _, _) =
            Replay::build_with_gate_sketch_within(&dir.join("cache"), std::slice::from_ref(&fq), TEST_RAM, true).unwrap();
        assert!(cache.is_in_memory());
        let want = read(&cache);
        // a file in the way: the spill fails, and the cache is still whole in memory
        std::fs::write(cache.dir().join("sequence.bin"), b"not ours").unwrap();
        assert!(cache.set_defer_remove(true).is_err());
        assert!(cache.is_in_memory());
        assert!(!cache.defer_remove);
        assert_eq!(read(&cache), want);
        std::fs::remove_file(cache.dir().join("sequence.bin")).unwrap();
        // the spill writes a cache `open_ready` reads back the same
        cache.set_defer_remove(true).unwrap();
        assert!(!cache.is_in_memory() && cache.defer_remove);
        assert_eq!(read(&cache), want);
        let reopened = Replay::open_ready(cache.dir().to_path_buf()).unwrap();
        assert_eq!(read(&reopened), want);
        // a selection over a cache that lacks the read lengths is an error, not a wrong count
        assert!(skipped_bases(&[], 0, 3).is_err());
        assert_eq!(skipped_bases(&[4, 5, 6], 1, 2).unwrap(), 11);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn packing_round_trips_every_length() {
        for len in 0..40 {
            let seq: Vec<u8> = (0..len).map(|i| b"ACGT"[(i * 7 + len / 3) % 4]).collect();
            assert_eq!(unpack(&pack(&seq).unwrap(), len), seq);
        }
    }

    #[test]
    fn truncated_cache_fails_without_reopening_original_input() {
        let dir =
            std::env::temp_dir().join(format!("ovasm-replay-truncated-{}", std::process::id()));
        let mut cache = Replay::new(&dir).unwrap();
        cache.finish().unwrap();
        File::options()
            .write(true)
            .open(dir.join("sequence.bin"))
            .unwrap()
            .set_len(3)
            .unwrap();
        let (rx, thread) = cache.batches();
        assert!(rx.recv().is_err());
        assert!(thread.join().unwrap().is_err());
        cache.remove().unwrap();
    }
}
