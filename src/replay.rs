//! Process-local, lossless replay of the original ordered recruitment batches.
//! Only sequences are cached. Final output replays the original input once for exact qualities.
//!
//! Caching the qualities too did not pay: deflated (8.5 GB for a 12.9 GB DToL HiFi library)
//! they cost the first pass about the 40 s they saved the final one, and stored as they are
//! (19.6 GB) the final pass took 335 s to read them from a busy disk, against 99 s to
//! decompress the input.

use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use crate::recruit::{read_batches, Rec};
use anyhow::{ensure, Context, Result};
use rayon::prelude::*;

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
            Some(packed) if self.rec.seq.len() != self.len => slot.get_or_init(|| unpack(packed, self.len)),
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

pub struct Replay {
    dir: PathBuf,
    sequence: Option<BufWriter<File>>,
    defer_remove: bool,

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

fn pack(seq: &[u8]) -> Option<Vec<u8>> {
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

/// One read's `sequence.bin` record: id and sequence lengths, whether the sequence is packed,
/// the id, the sequence.
fn encode(r: &Rec) -> Vec<u8> {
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
    records: Vec<Vec<u8>>,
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
fn unpack(bytes: &[u8], len: usize) -> Vec<u8> {
    let mut seq = Vec::with_capacity(bytes.len() * 4);
    for &b in bytes {
        seq.extend_from_slice(&UNPACKED[b as usize]);
    }
    seq.truncate(len);
    seq
}

impl Replay {
    /// Test-only audit handle for a separately retained, completed sequence cache.
    /// This creates no writer, calls no remove method, and Replay has no Drop cleanup.
    #[cfg(test)]
    pub(crate) fn audit_completed_cache(dir: &Path) -> Result<Self> {
        Self::open_ready(dir.to_path_buf())
    }

    /// Open a completed sequence cache for read-only lazy replay after `recruit` has finished.
    pub fn open_ready(dir: PathBuf) -> Result<Self> {
        use std::io::{Seek, SeekFrom};
        let mut file = File::open(dir.join("sequence.bin"))?;
        ensure!(file.metadata()?.len() >= 8, "incomplete replay cache");
        file.seek(SeekFrom::End(-8))?;
        ensure!(next_number(&mut file)? == 0, "replay cache has no terminal batch marker");
        Ok(Self { dir, sequence: None, defer_remove: false, ready: true, prebuilt: false,
            calls: Vec::new(), cover_bounds: Vec::new(), extra_partial: Vec::new(), reclassified_reads: Vec::new() })
    }

    pub fn dir(&self) -> &Path {
        &self.dir
    }

    pub fn set_defer_remove(&mut self, defer: bool) {
        self.defer_remove = defer;
    }

    pub fn remove_dir(dir: &Path) -> Result<()> {
        let seq_bin = dir.join("sequence.bin");
        if seq_bin.exists() {
            std::fs::remove_file(&seq_bin)?;
        }
        if dir.exists() {
            std::fs::remove_dir(dir)?;
        }
        Ok(())
    }

    pub fn new(dir: &Path) -> Result<Self> {
        // No persistent-cache reuse: this directory belongs to one invocation. Its parent may
        // not be made yet (`--recruit-cache out/recruit/cache` on a new --out).
        if let Some(parent) = dir.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent)
                .with_context(|| format!("making the parent of the recruit cache {}", dir.display()))?;
        }
        std::fs::create_dir(dir)
            .with_context(|| format!("recruit cache must be a new directory: {}", dir.display()))?;
        let create = |name| -> Result<BufWriter<File>> {
            Ok(BufWriter::with_capacity(
                1 << 20,
                OpenOptions::new()
                    .write(true)
                    .create_new(true)
                    .open(dir.join(name))?,
            ))
        };
        Ok(Self {
            dir: dir.into(),
            sequence: Some(create("sequence.bin")?),
            defer_remove: false,
            ready: false,
            prebuilt: false,
            calls: Vec::new(),
            cover_bounds: Vec::new(),
            extra_partial: Vec::new(),
            reclassified_reads: Vec::new(),
        })
    }

    /// Build the shared sequence cache (`sequence.bin`) and `GateSketch` in a single pass
    /// over `inputs`, encoding batches and sampling k-mers concurrently.
    pub fn build_with_gate_sketch(
        dir: &Path,
        inputs: &[PathBuf],
    ) -> Result<(Self, crate::seedfree::GateSketch, crate::metrics::StageRecord)> {
        let stage_guard = crate::metrics::StageGuard::start("shared_cache_and_sketch");
        let mut replay = Self::new(dir)?;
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
        let (rx, reader) = source_batches(inputs);
        for batch in rx {
            let bases: u64 = batch.iter().map(|r| r.len as u64).sum();
            let (encoded, sampled_kmers) = rayon::join(
                || Self::encode(&batch),
                || {
                    batch
                        .par_iter()
                        .map(|r| crate::seedfree::GateSketch::sample(k, threshold, &r.rec.seq))
                        .collect::<Vec<_>>()
                },
            );
            tx_sk
                .send((sampled_kmers, bases))
                .context("depth sketch thread stopped")?;
            replay.write(encoded)?;
        }
        reader.join().expect("input reader panicked")?;
        drop(tx_sk);
        let sketch = sketch_thread.join().expect("depth sketch thread panicked");
        replay.finish()?;
        replay.prebuilt = true;
        Ok((replay, sketch, stage_guard.finish()))
    }

    /// One batch for `write`, encoded on the worker threads: the scan encodes a batch while it
    /// classifies it (packing on the scan's own thread took 46-53 s of a ~200 s first pass).
    pub fn encode(batch: &[Entry]) -> Encoded {
        Encoded {
            records: batch.par_iter().map(|e| encode(&e.rec)).collect(),
        }
    }

    pub fn write(&mut self, batch: Encoded) -> Result<()> {
        ensure!(!self.ready, "recruit cache is already complete");
        let s = self.sequence.as_mut().expect("writer open");
        number(s, batch.records.len() as u64)?;
        for r in &batch.records {
            s.write_all(r)?;
        }
        Ok(())
    }

    pub fn store(&mut self, batch: &[Entry]) -> Result<()> {
        self.write(Self::encode(batch))
    }

    pub fn finish(&mut self) -> Result<()> {
        number(self.sequence.as_mut().expect("writer open"), 0)?;
        self.sequence.as_mut().expect("writer open").flush()?;
        self.sequence.take();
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
    /// decodes only the reads it looks at again (`Entry::seq_or`, `Entry::ensure_seq`). Decoding
    /// every read of the library each pass, and freeing it on the scan's serial thread, took
    /// ZM4 (155.6 M reads) 80-90 s of reader work and much of the serial part's 60-80 s a pass.
    pub fn batches_lazy(
        &self,
    ) -> (
        crossbeam_channel::Receiver<Vec<Entry>>,
        std::thread::JoinHandle<Result<()>>,
    ) {
        self.batches_decoded(false)
    }

    fn batches_decoded(
        &self,
        decode: bool,
    ) -> (
        crossbeam_channel::Receiver<Vec<Entry>>,
        std::thread::JoinHandle<Result<()>>,
    ) {
        let path = self.dir.join("sequence.bin");
        let (tx, rx) = crossbeam_channel::bounded(8);
        let thread = std::thread::spawn(move || -> Result<()> {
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
                    batch.par_iter_mut().zip(lengths.par_iter()).for_each(|(entry, &len)| {
                        if let Some(packed) = &entry.packed {
                            entry.rec.seq = unpack(packed, len);
                        }
                    });
                }
                crate::recruit::PROF_READER_WORK_NS.fetch_add(tw.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
                let ts = std::time::Instant::now();
                if tx.send(batch).is_err() {
                    return Ok(());
                }
                crate::recruit::PROF_READER_SEND_NS.fetch_add(ts.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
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
            sequence_bytes: std::fs::metadata(self.dir.join("sequence.bin"))?.len(),
            final_output_input_passes,
            reclassified_reads: self.reclassified_reads.clone(),
        })
    }

    /// Called only after successful final output/report writing. Failed caches remain inspectable.
    pub fn remove(self) -> Result<()> {
        if self.defer_remove {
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
    let (original, reader) = read_batches(inputs);
    let (tx, rx) = crossbeam_channel::bounded(1);
    let thread = std::thread::spawn(move || -> Result<()> {
        for batch in original {
            let batch = batch.into_iter().map(|rec| { let len = rec.seq.len(); Entry { rec, packed: None, len } }).collect();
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
        let dir = std::env::temp_dir().join(format!("ovasm-audit-cache-{}",std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        std::fs::write(dir.join("sequence.bin"), [1u8;8]).unwrap();
        assert!(Replay::audit_completed_cache(&dir).is_err());
        std::fs::write(dir.join("sequence.bin"), [0u8;8]).unwrap();
        let handle = Replay::audit_completed_cache(&dir).unwrap();
        let (rx, reader) = handle.sequences();
        assert!(rx.iter().next().is_none());
        reader.join().unwrap().unwrap();
        drop(handle);
        assert!(dir.join("sequence.bin").exists(), "audit must not remove its source");
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn entry_matches_seq_handles_packed_unpacked_and_mismatches() {
        for len in [0usize, 1, 2, 3, 4, 5, 19, 64, 67] {
            let seq: Vec<u8> = (0..len).map(|i| b"ACGT"[i % 4]).collect();
            let packed = pack(&seq);
            let lazy = Entry {
                rec: Rec { id: b"r".to_vec(), seq: Vec::new(), qual: None },
                packed: packed.clone(),
                len,
            };
            assert!(lazy.matches_seq(&seq), "len={len}");
            assert!(!lazy.matches_seq(&seq[..len.saturating_sub(1)]) || len == 0);
            if len > 0 {
                let mut mutated = seq.clone();
                mutated[len - 1] = if mutated[len - 1] == b'A' { b'C' } else { b'A' };
                assert!(!lazy.matches_seq(&mutated), "tail mismatch len={len}");
                let mut head = seq.clone();
                head[0] = b'N';
                assert!(!lazy.matches_seq(&head), "non-ACGT mismatch len={len}");
            }
        }
        let plain = Entry {
            rec: Rec { id: b"n".to_vec(), seq: b"ACGTN".to_vec(), qual: None },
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
        let (replay, sketch, stage) = Replay::build_with_gate_sketch(&cache_dir, std::slice::from_ref(&fq)).unwrap();
        assert_eq!(stage.stage, "shared_cache_and_sketch");
        assert!(replay.prebuilt && replay.ready);
        let from_shared = crate::seedfree::DepthGate::long_reads_from_sketch(
            sketch,
            || replay.sequences(),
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
