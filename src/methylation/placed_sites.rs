use std::fs::{self, File, OpenOptions};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use anyhow::{ensure, Result};

use super::{ModContext, ProjectedSite};

const SITE_BYTES: usize = 8;
static NEXT_FILE: AtomicU64 = AtomicU64::new(0);

/// Projected sites are needed after the sample-wide thresholds have been fitted. Only per-read
/// summaries stay in memory while the profiling pass is in progress.
pub(super) struct PlacedSites {
    file: PathBuf,
    writer: Option<BufWriter<File>>,
    bytes: Vec<u8>,
}

impl PlacedSites {
    pub(super) fn new(dir: &Path) -> Result<Self> {
        let number = NEXT_FILE.fetch_add(1, Ordering::Relaxed);
        let file = dir.join(format!(".placed-sites-{}-{number}.bin", std::process::id()));
        let writer = OpenOptions::new().write(true).create_new(true).open(&file)?;
        Ok(Self {
            file,
            writer: Some(BufWriter::with_capacity(1 << 20, writer)),
            bytes: Vec::new(),
        })
    }

    pub(super) fn append(&mut self, sites: &[ProjectedSite]) -> Result<()> {
        self.bytes.clear();
        for site in sites {
            self.bytes.extend_from_slice(&site.contig.to_le_bytes());
            self.bytes.extend_from_slice(&site.pos.to_le_bytes());
            self.bytes.push((site.context as u8) * 2 + u8::from(site.plus_strand));
            self.bytes.push(site.qual);
        }
        self.writer.as_mut().expect("sites writer is open").write_all(&self.bytes)?;
        Ok(())
    }

    pub(super) fn finish(&mut self) -> Result<BufReader<File>> {
        self.writer.take().expect("sites writer is open").flush()?;
        Ok(BufReader::with_capacity(1 << 20, File::open(&self.file)?))
    }
}

impl Drop for PlacedSites {
    fn drop(&mut self) {
        self.writer.take();
        let _ = fs::remove_file(&self.file);
    }
}

pub(super) fn read_sites<'a>(
    reader: &mut impl Read,
    bytes: &'a mut Vec<u8>,
    count: usize,
) -> Result<impl Iterator<Item = ProjectedSite> + 'a> {
    let length = count.checked_mul(SITE_BYTES).expect("projected site length fits in usize");
    bytes.resize(length, 0);
    reader.read_exact(bytes)?;
    ensure!(bytes.chunks_exact(SITE_BYTES).all(|site| site[6] < 8), "invalid projected site");
    Ok(bytes.chunks_exact(SITE_BYTES).map(|site| {
        let context = match site[6] >> 1 {
            0 => ModContext::Cg,
            1 => ModContext::Chg,
            2 => ModContext::Chh,
            _ => ModContext::M6a,
        };
        ProjectedSite {
            contig: u16::from_le_bytes([site[0], site[1]]),
            pos: u32::from_le_bytes([site[2], site[3], site[4], site[5]]),
            plus_strand: site[6] & 1 == 1,
            context,
            qual: site[7],
        }
    }))
}
