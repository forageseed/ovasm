//! Invocation-local backing for original qualities of a packed sequence replay.
use std::fs::{self, File, OpenOptions};
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};

pub(super) const NAME: &str = "qualities.bin";

pub(super) struct Writer {
    path: PathBuf,
    file: BufWriter<File>,
    budget: u64,
    written: u64,
    spans: Vec<(u64, usize)>,
}

impl Writer {
    pub(super) fn create(directory: &Path, budget: u64) -> Result<Self> {
        let path = directory.join(NAME);
        let file = OpenOptions::new().write(true).create_new(true).open(&path)?;
        Ok(Self { path, file: BufWriter::with_capacity(1 << 20, file), budget, written: 0, spans: Vec::new() })
    }

    pub(super) fn append(&mut self, data: &[u8]) -> Result<()> {
        let bytes = data.len() as u64;
        ensure!(bytes <= self.budget - self.written, "quality cache exceeded its disk budget");
        let free = crate::pipeline::free_bytes(self.path.parent().expect("cache directory"));
        ensure!(
            free.and_then(|n| n.checked_sub(crate::pipeline::CACHE_DISK_RESERVE))
                .is_some_and(|left| left >= bytes),
            "quality cache reached the assembly disk reserve"
        );
        self.file.write_all(data)?;
        self.spans.push((self.written, data.len()));
        self.written += bytes;
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<Locations> {
        if let Err(error) = self.file.flush() {
            self.discard();
            return Err(error.into());
        }
        Ok(Locations { path: self.path, spans: self.spans, bytes: self.written })
    }

    pub(super) fn discard(self) {
        let path = self.path.clone();
        drop(self);
        if let Err(error) = fs::remove_file(&path) {
            eprintln!("[ovasm] could not remove unfinished quality cache {}: {error}", path.display());
        }
    }
}

pub(super) struct Locations {
    path: PathBuf,
    spans: Vec<(u64, usize)>,
    pub(super) bytes: u64,
}

impl Locations {
    pub(super) fn open(&self) -> Result<File> {
        Ok(File::open(&self.path)?)
    }

    pub(super) fn read<'a>(&self, file: &mut File, batch: usize, buffer: &'a mut Vec<u8>) -> Result<&'a [u8]> {
        let &(position, length) = self.spans.get(batch).context("missing on-disk quality batch")?;
        if file.stream_position()? != position {
            file.seek(SeekFrom::Start(position))?;
        }
        buffer.resize(length, 0);
        file.read_exact(buffer)?;
        Ok(buffer)
    }
}
