//! One ordered, lossless decode of an input modBAM for the lifetime of an assembly.
//! Keeping sequence, quality and compiled modification calls in separate streams lets
//! sequence-only consumers avoid both quality and modification I/O.
use std::collections::BTreeSet;
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, Weak};

use anyhow::{ensure, Context, Result};
use rayon::prelude::*;
use serde_json::json;

use super::{
    count_bam_filtering, decode_read_mods, is_bam_path, stream_original_bam, summarize_calls,
    BamIngestFilter, BamRead, ModContext, ReadModCall,
};

const BUFFER: usize = 1 << 20;
const BATCH_BASES: usize = 4 << 20;
const HEADER: usize = 21;
const PACKED: u8 = 1;
const QUAL: u8 = 2;
const MODS: u8 = 4;
static NEXT_DIRECTORY: AtomicU64 = AtomicU64::new(0);
static ACTIVE: Mutex<Vec<(PathBuf, Weak<CachedBam>)>> = Mutex::new(Vec::new());

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Detail {
    None,
    Cg,
    Full,
}

#[derive(Clone, Copy)]
pub(super) enum Quality {
    None,
    All,
    Passing(BamIngestFilter, bool),
}

#[derive(Clone, Debug)]
pub(super) struct CachedMods {
    pub(super) called_cg: usize,
    pub(super) modified_cg: usize,
    pub(super) encoded: Option<Vec<u8>>,
}

struct CacheDir(PathBuf);

impl Drop for CacheDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

pub(crate) struct CacheScope {
    bams: Vec<Arc<CachedBam>>,
    output: PathBuf,
}

pub(super) struct CachedBam {
    original: PathBuf,
    directory: Arc<CacheDir>,
    slot: usize,
    records: u64,
    bases: u64,
    tags_present: u64,
    bytes: [u64; 3],
    visits: [AtomicU64; 3],
}

impl CachedBam {
    fn file(&self, name: &str) -> PathBuf {
        self.directory.0.join(format!("{}-{name}", self.slot))
    }

    pub(super) fn visit(
        &self,
        detail: Detail,
        quality: Quality,
        mut visit: impl FnMut(BamRead) -> Result<bool>,
    ) -> Result<()> {
        let mode = match detail { Detail::None => 0, Detail::Cg => 1, Detail::Full => 2 };
        self.visits[mode].fetch_add(1, Ordering::Relaxed);
        let open = |name| -> Result<BufReader<File>> {
            Ok(BufReader::with_capacity(BUFFER, File::open(self.file(name))?))
        };
        let mut records = open("records.bin")?;
        let mut qualities = matches!(quality, Quality::All | Quality::Passing(_, true))
            .then(|| open("qualities.bin")).transpose()?;
        let mut modifications = (detail == Detail::Full).then(|| open("calls.bin")).transpose()?;
        for _ in 0..self.records {
            let mut header = [0u8; HEADER];
            records.read_exact(&mut header)?;
            let id_len = u16::from_le_bytes(header[..2].try_into().unwrap()) as usize;
            let len = get_u32(&header[2..6]);
            let flag = u16::from_le_bytes(header[6..8].try_into().unwrap());
            let flags = header[8];
            let called_cg = get_u32(&header[9..13]);
            let modified_cg = get_u32(&header[13..17]);
            let encoded_len = get_u32(&header[17..21]);
            ensure!(modified_cg <= called_cg, "invalid cached BAM record");
            let sequence_bytes = if flags & PACKED != 0 { len.div_ceil(4) } else { len };
            if let Quality::Passing(filter, _) = quality {
                if flags & MODS != 0 && reject_cg(called_cg, modified_cg, filter) {
                    count_bam_filtering(len);
                    records.seek_relative((id_len + sequence_bytes) as i64)?;
                    if let Some(reader) = qualities.as_mut().filter(|_| flags & QUAL != 0) {
                        reader.seek_relative(len as i64)?;
                    }
                    if let Some(reader) = modifications.as_mut() {
                        reader.seek_relative(encoded_len as i64)?;
                    }
                    continue;
                }
            }

            let mut name = vec![0; id_len];
            records.read_exact(&mut name)?;
            let mut body = vec![0; sequence_bytes];
            records.read_exact(&mut body)?;
            let seq = if flags & PACKED != 0 { crate::replay::unpack(&body, len) } else { body };

            let mut qual = None;
            if let Some(reader) = qualities.as_mut().filter(|_| flags & QUAL != 0) {
                let mut values = vec![0; len];
                reader.read_exact(&mut values)?;
                qual = Some(values);
            }
            let cached_mods = if detail != Detail::None && flags & MODS != 0 {
                let encoded = if let Some(reader) = modifications.as_mut() {
                    let mut values = vec![0; encoded_len];
                    reader.read_exact(&mut values)?;
                    Some(values)
                } else { None };
                Some(CachedMods { called_cg, modified_cg, encoded })
            } else { None };
            if !visit(BamRead { name, flag, seq, qual, mm: None, ml: None, cached_mods })? {
                return Ok(());
            }
        }
        Ok(())
    }

    fn receipt(&self) -> serde_json::Value {
        json!({
            "input": self.original,
            "original_bam_passes": 1,
            "records": self.records,
            "bases": self.bases,
            "records_with_mm_ml_decoded_once": self.tags_present,
            "cache_bytes": {"sequence_and_summaries": self.bytes[0], "qualities": self.bytes[1], "calls": self.bytes[2]},
            "logical_cache_traversals": {
                "sequence": self.visits[0].load(Ordering::Relaxed),
                "cg_summary": self.visits[1].load(Ordering::Relaxed),
                "modification_calls": self.visits[2].load(Ordering::Relaxed),
            },
        })
    }
}

pub(super) fn reject_cg(called: usize, modified: usize, filter: BamIngestFilter) -> bool {
    filter.max_cg_methylation.is_some_and(|maximum| {
        called >= filter.min_cpgs && called > 0 && modified as f64 / called as f64 > maximum
    })
}

pub(super) fn lookup(path: &Path) -> Result<Option<Arc<CachedBam>>> {
    let mut active = ACTIVE.lock().expect("BAM cache registry");
    active.retain(|(_, value)| value.strong_count() != 0);
    if active.is_empty() {
        return Ok(None);
    }
    let source = fs::canonicalize(path)?;
    Ok(active.iter().find(|(key, _)| *key == source).and_then(|(_, value)| value.upgrade()))
}

fn ensure_cache_space(path: &Path, pending: u64) -> Result<()> {
    // Keep headroom for buffered writes and other outputs while the one-pass cache grows.
    const RESERVE_BYTES: u64 = 512 << 20;
    if let Some(free) = crate::pipeline::free_bytes(path) {
        ensure!(
            free >= pending.saturating_add(RESERVE_BYTES),
            "insufficient free space for modBAM replay in {}: {} MiB free (need {} MiB including reserve)",
            path.display(), free >> 20, pending.saturating_add(RESERVE_BYTES).div_ceil(1 << 20),
        );
    }
    Ok(())
}

pub(crate) fn prepare(inputs: &[PathBuf], out: &Path, cache_parent: &Path) -> Result<CacheScope> {
    let mut seen = BTreeSet::new();
    let mut paths = Vec::new();
    for path in inputs.iter().filter(|p| is_bam_path(p)) {
        let original = fs::canonicalize(path)?;
        if seen.insert(original.clone()) {
            paths.push(original);
        }
    }
    ensure!(!paths.is_empty(), "modBAM cache has no BAM inputs");
    fs::create_dir_all(cache_parent)?;
    ensure_cache_space(cache_parent, 0)?;
    let serial = NEXT_DIRECTORY.fetch_add(1, Ordering::Relaxed);
    let path = cache_parent.join(format!(".modbam-cache-{}-{serial}", std::process::id()));
    fs::create_dir(&path)?;
    let directory = Arc::new(CacheDir(path));
    let mut bams = Vec::new();
    for (slot, path) in paths.into_iter().enumerate() {
        let cache = build(path, directory.clone(), slot)?;
        bams.push(Arc::new(cache));
    }
    let mut active = ACTIVE.lock().expect("BAM cache registry");
    active.retain(|(_, value)| value.strong_count() != 0);
    for bam in &bams {
        ensure!(!active.iter().any(|(path, _)| *path == bam.original), "modBAM cache is already active");
    }
    active.extend(bams.iter().map(|bam| (bam.original.clone(), Arc::downgrade(bam))));
    Ok(CacheScope { bams, output: out.join("modbam-cache.json") })
}

impl CacheScope {
    pub(crate) fn write_receipt(&self) -> Result<()> {
        let rows: Vec<_> = self.bams.iter().map(|bam| bam.receipt()).collect();
        fs::write(&self.output, serde_json::to_string_pretty(&json!({"inputs":rows}))? + "\n")?;
        Ok(())
    }
}

fn get_u32(bytes: &[u8]) -> usize {
    u32::from_le_bytes(bytes.try_into().unwrap()) as usize
}

struct EncodedRead {
    header: [u8; HEADER],
    name: Vec<u8>,
    sequence: Vec<u8>,
    quality: Option<Vec<u8>>,
    modifications: Vec<u8>,
}

impl EncodedRead {
    fn from_read(read: BamRead) -> Result<Self> {
        let mut flags = 0;
        let len = u32::try_from(read.seq.len())?;
        let mut header = [0; HEADER];
        let mut modifications = Vec::new();
        if let (Some(mm), Some(ml)) = (read.mm.as_deref(), read.ml.as_deref()) {
            flags |= MODS;
            let calls = decode_read_mods(&read.seq, mm, ml);
            let summary = summarize_calls(&calls, 0.5);
            header[9..13].copy_from_slice(&u32::try_from(summary.cg_calls)?.to_le_bytes());
            header[13..17].copy_from_slice(&u32::try_from(summary.cg_mod)?.to_le_bytes());
            modifications.reserve(calls.len() * 2);
            encode_calls(&calls, &mut modifications);
        }
        let sequence = match crate::replay::pack(&read.seq) {
            Some(bytes) => { flags |= PACKED; bytes }
            None => read.seq,
        };
        if read.qual.is_some() { flags |= QUAL; }
        header[..2].copy_from_slice(&u16::try_from(read.name.len())?.to_le_bytes());
        header[2..6].copy_from_slice(&len.to_le_bytes());
        header[6..8].copy_from_slice(&read.flag.to_le_bytes());
        header[8] = flags;
        header[17..21].copy_from_slice(&u32::try_from(modifications.len())?.to_le_bytes());
        Ok(Self { header, name: read.name, sequence, quality: read.qual, modifications })
    }
}

fn build(original: PathBuf, directory: Arc<CacheDir>, slot: usize) -> Result<CachedBam> {
    let stage = crate::metrics::StageGuard::start("modbam_cache");
    let mut cache = CachedBam {
        original,
        directory,
        slot,
        records: 0,
        bases: 0,
        tags_present: 0,
        bytes: [0; 3],
        visits: Default::default(),
    };
    let create = |name| -> Result<BufWriter<File>> {
        Ok(BufWriter::with_capacity(BUFFER, File::create_new(cache.file(name))?))
    };
    let [mut records, mut qualities, mut calls] =
        [create("records.bin")?, create("qualities.bin")?, create("calls.bin")?];
    let path = cache.original.clone();
    let mut batch = Vec::new();
    let mut batch_bases = 0;
    let mut flush = |batch: &mut Vec<BamRead>| -> Result<()> {
        let encoded: Result<Vec<_>> = std::mem::take(batch).into_par_iter().map(EncodedRead::from_read).collect();
        let encoded = encoded?;
        let pending: u64 = encoded.iter().map(|read| {
            (HEADER + read.name.len() + read.sequence.len() + read.modifications.len()
                + read.quality.as_ref().map_or(0, Vec::len)) as u64
        }).sum();
        ensure_cache_space(&cache.directory.0, pending)?;
        for read in encoded {
            records.write_all(&read.header)?;
            records.write_all(&read.name)?;
            records.write_all(&read.sequence)?;
            cache.bytes[0] += (HEADER + read.name.len() + read.sequence.len()) as u64;
            if let Some(q) = read.quality {
                qualities.write_all(&q)?;
                cache.bytes[1] += q.len() as u64;
            }
            calls.write_all(&read.modifications)?;
            cache.bytes[2] += read.modifications.len() as u64;
            cache.records += 1;
            cache.bases += get_u32(&read.header[2..6]) as u64;
            cache.tags_present += u64::from(read.header[8] & MODS != 0);
        }
        Ok(())
    };
    stream_original_bam(&path, true, |read| {
        batch_bases += read.seq.len();
        batch.push(read);
        if batch_bases >= BATCH_BASES {
            flush(&mut batch)?;
            batch_bases = 0;
        }
        Ok(true)
    })?;
    flush(&mut batch)?;
    records.flush()?;
    qualities.flush()?;
    calls.flush()?;
    let _ = stage.finish();
    Ok(cache)
}

fn encode_calls(calls: &[ReadModCall], bytes: &mut Vec<u8>) {
    let mut previous = 0i64;
    for call in calls {
        let pos = i64::from(call.read_pos);
        let delta = pos - previous;
        previous = pos;
        let zigzag = ((delta << 1) ^ (delta >> 63)) as u64;
        let flags = u64::from(call.context as u8) << 1 | u64::from(call.on_orig_strand);
        let mut code = zigzag << 3 | flags;
        while code >= 128 {
            bytes.push((code as u8 & 127) | 128);
            code >>= 7;
        }
        bytes.push(code as u8);
        bytes.push(call.qual);
    }
}

pub(super) fn decode_calls(bytes: &[u8]) -> Result<Vec<ReadModCall>> {
    let mut iter = bytes.iter().copied();
    let mut calls = Vec::with_capacity(bytes.len() / 2);
    let mut position = 0i64;
    while let Some(first) = iter.next() {
        let mut byte = first;
        let mut code = u64::from(byte & 127);
        let mut shift = 7;
        while byte & 128 != 0 {
            ensure!(shift <= 35, "invalid cached modification offset");
            byte = iter.next().context("truncated cached modification offset")?;
            code |= u64::from(byte & 127) << shift;
            shift += 7;
        }
        let zigzag = code >> 3;
        position += ((zigzag >> 1) as i64) ^ -(zigzag as i64 & 1);
        let context = match (code >> 1) & 3 {
            0 => ModContext::Cg,
            1 => ModContext::Chg,
            2 => ModContext::Chh,
            _ => ModContext::M6a,
        };
        calls.push(ReadModCall {
            read_pos: u32::try_from(position)?,
            on_orig_strand: code & 1 != 0,
            context,
            qual: iter.next().context("truncated cached modification probability")?,
        });
    }
    Ok(calls)
}
