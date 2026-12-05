//! Ordered decompression of independent gzip members using the BGZF block-size extension.
use std::io::{self, BufRead, Read};
use std::ops::Range;

use rayon::prelude::*;

const MAX_BLOCK: usize = 1 << 16;
const BATCH_BLOCKS: usize = 128;

pub(crate) fn block_size(header: &[u8]) -> Option<usize> {
    if header.len() < 12 || header[..3] != [0x1f, 0x8b, 8] || header[3] & 4 == 0 {
        return None;
    }
    let end = 12 + u16::from_le_bytes([header[10], header[11]]) as usize;
    let mut extra = header.get(12..end)?;
    while extra.len() >= 4 {
        let len = u16::from_le_bytes([extra[2], extra[3]]) as usize;
        let field = extra.get(4..4 + len)?;
        if extra[..2] == *b"BC" && len == 2 {
            return Some(u16::from_le_bytes([field[0], field[1]]) as usize + 1);
        }
        extra = &extra[4 + len..];
    }
    None
}

fn append_exact(reader: &mut impl Read, buffer: &mut Vec<u8>, bytes: usize) -> io::Result<()> {
    let start = buffer.len();
    buffer.resize(start + bytes, 0);
    reader.read_exact(&mut buffer[start..])
}

fn read_block(
    reader: &mut impl BufRead,
    buffer: &mut Vec<u8>,
) -> io::Result<Option<Range<usize>>> {
    if reader.fill_buf()?.is_empty() {
        return Ok(None);
    }
    let start = buffer.len();
    append_exact(reader, buffer, 10)?;
    if buffer[start..start + 3] != [0x1f, 0x8b, 8] || buffer[start + 3] & 4 == 0 {
        return Ok(None);
    }
    append_exact(reader, buffer, 2)?;
    let end = buffer.len();
    let extra = u16::from_le_bytes([buffer[end - 2], buffer[end - 1]]) as usize;
    append_exact(reader, buffer, extra)?;
    let Some(size) = block_size(&buffer[start..]) else {
        return Ok(None);
    };
    let prefix = buffer.len() - start;
    if size < prefix + 8 {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF block size"));
    }
    append_exact(reader, buffer, size - prefix)?;
    Ok(Some(start..start + size))
}

fn inflate(block: &[u8]) -> io::Result<Vec<u8>> {
    // Gzip decoding checks the trailer CRC and length. The extra byte lets us reject a
    // member with more than 64 KiB of output without allocating according to its trailer.
    let size = u32::from_le_bytes(block[block.len() - 4..].try_into().unwrap()) as usize;
    if size > MAX_BLOCK {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF output size"));
    }
    let mut data = Vec::with_capacity(size);
    let mut decoder = flate2::bufread::GzDecoder::new(block);
    decoder.by_ref().take((MAX_BLOCK + 1) as u64).read_to_end(&mut data)?;
    if data.len() != size || !decoder.into_inner().is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF member length"));
    }
    Ok(data)
}

/// Stream verified blocks in file order. An ordinary gzip member can follow a BGZF prefix;
/// return the bytes already read from its header so the caller can continue with gzip.
pub(crate) fn decompress(
    reader: &mut impl BufRead,
    mut emit: impl FnMut(Vec<u8>) -> bool,
) -> io::Result<Option<Vec<u8>>> {
    let mut packed = Vec::new();
    let mut blocks = Vec::with_capacity(BATCH_BLOCKS);
    loop {
        packed.clear();
        blocks.clear();
        let mut other = None;
        for _ in 0..BATCH_BLOCKS {
            let start = packed.len();
            match read_block(reader, &mut packed)? {
                Some(range) => blocks.push(range),
                None => {
                    other = Some(start);
                    break;
                }
            }
        }
        let decoded: io::Result<Vec<_>> = blocks
            .par_iter()
            .map(|range| inflate(&packed[range.clone()]))
            .collect();
        let decoded = decoded?;
        let mut batch = Vec::with_capacity(decoded.iter().map(Vec::len).sum());
        for block in decoded {
            batch.extend_from_slice(&block);
        }
        if !batch.is_empty() && !emit(batch) {
            return Ok(None);
        }
        if let Some(start) = other {
            return Ok((start < packed.len()).then(|| packed[start..].to_vec()));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Cursor, Write};

    fn member(payload: &[u8]) -> Vec<u8> {
        let mut enc = flate2::GzBuilder::new()
            .extra(b"BC\x02\x00\x00\x00".to_vec())
            .write(Vec::new(), flate2::Compression::fast());
        enc.write_all(payload).unwrap();
        let mut block = enc.finish().unwrap();
        let size = (block.len() - 1) as u16;
        block[16..18].copy_from_slice(&size.to_le_bytes());
        block
    }

    #[test]
    fn parallel_blocks_preserve_order_across_batches_and_ignore_empty_members() {
        let mut packed = Vec::new();
        let mut expected = Vec::new();
        for n in 0..BATCH_BLOCKS * 2 + 3 {
            let input = format!("@read{n}\nACGT\n+\nIIII\n");
            // FASTQ records need not end where the compression blocks end.
            packed.extend(member(&input.as_bytes()[..5]));
            packed.extend(member(&input.as_bytes()[5..]));
            expected.extend_from_slice(input.as_bytes());
        }
        packed.extend(member(b""));
        let mut decoded = Vec::new();
        assert!(decompress(&mut Cursor::new(packed), |part| {
            decoded.extend(part);
            true
        }).unwrap().is_none());
        assert_eq!(decoded, expected);
    }

    #[test]
    fn ordinary_gzip_after_bgzf_keeps_its_header_and_bytes() {
        let mut packed = member(b"leading\n");
        let mut ordinary = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        ordinary.write_all(b"trailing\n").unwrap();
        packed.extend(ordinary.finish().unwrap());
        let mut source = Cursor::new(packed);
        let mut decoded = Vec::new();
        let rest = decompress(&mut source, |part| {
            decoded.extend(part);
            true
        }).unwrap().unwrap();
        flate2::read::MultiGzDecoder::new(Cursor::new(rest).chain(source))
            .read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, b"leading\ntrailing\n");
    }

    #[test]
    fn rejects_truncated_or_bad_crc_bgzf() {
        let mut bad = member(b"ACGT");
        let crc = bad.len() - 8;
        bad[crc] ^= 1;
        assert!(decompress(&mut Cursor::new(bad), |_| true).is_err());
        let mut truncated = member(b"ACGT");
        truncated.pop();
        assert!(decompress(&mut Cursor::new(truncated), |_| true).is_err());
    }
}
