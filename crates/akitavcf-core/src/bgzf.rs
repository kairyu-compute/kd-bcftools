//! Parallel BGZF block reader and writer backed by `libdeflater` and `rayon`.

use libdeflater::{CompressionLvl, Compressor, Decompressor};
use rayon::prelude::*;
use std::fs::File;
use std::io::{self, Read, Write};
use std::path::Path;

pub const BGZF_MAX_BLOCK_SIZE: usize = 65280;
pub const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InputKind {
    PlainVcf,
    BgzfVcf,
    Unsupported,
}

/// Parse the total compressed size (`bsize + 1`) of a BGZF block starting at `hdr`.
/// Returns `None` if `hdr` is not a valid BGZF block header.
#[inline]
pub fn parse_bgzf_block_size(hdr: &[u8]) -> Option<usize> {
    if hdr.len() < 18 {
        return None;
    }
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 0x08 || (hdr[3] & 0x04) == 0 {
        return None;
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    if hdr.len() < 12 + xlen {
        return None;
    }
    let mut pos = 12usize;
    let end = 12 + xlen;
    while pos + 4 <= end {
        let si1 = hdr[pos];
        let si2 = hdr[pos + 1];
        let slen = u16::from_le_bytes([hdr[pos + 2], hdr[pos + 3]]) as usize;
        pos += 4;
        if pos + slen > end {
            return None;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            let bsize = u16::from_le_bytes([hdr[pos], hdr[pos + 1]]) as usize;
            let total = bsize + 1;
            if total < 26 {
                return None;
            }
            return Some(total);
        }
        pos += slen;
    }
    None
}

/// Detect whether `path` is a regular plain VCF, BGZF-compressed VCF, or unsupported (BCF/plain-gzip/pipe).
pub fn detect_input_kind(path: &Path) -> io::Result<InputKind> {
    let meta = std::fs::metadata(path)?;
    if !meta.is_file() || meta.len() == 0 {
        return Ok(InputKind::Unsupported);
    }
    let mut f = File::open(path)?;
    let mut head = [0u8; 64];
    let n = f.read(&mut head)?;
    if n < 16 {
        return Ok(InputKind::Unsupported);
    }

    if head[0] == 0x1f && head[1] == 0x8b {
        let bsize = match parse_bgzf_block_size(&head[..n]) {
            Some(s) => s,
            None => return Ok(InputKind::Unsupported),
        };
        if (bsize as u64) > meta.len() {
            return Ok(InputKind::Unsupported);
        }
        let mut block = vec![0u8; bsize];
        block[..n.min(bsize)].copy_from_slice(&head[..n.min(bsize)]);
        if bsize > n {
            f.read_exact(&mut block[n..])?;
        }
        let isize = u32::from_le_bytes([
            block[bsize - 4],
            block[bsize - 3],
            block[bsize - 2],
            block[bsize - 1],
        ]) as usize;
        if isize == 0 || isize > 65536 {
            return Ok(InputKind::Unsupported);
        }
        let mut out = vec![0u8; isize];
        let mut dec = Decompressor::new();
        let actual = match dec.gzip_decompress(&block, &mut out) {
            Ok(sz) => sz,
            Err(_) => return Ok(InputKind::Unsupported),
        };
        if actual >= 16 && out[..16] == *b"##fileformat=VCF" {
            return Ok(InputKind::BgzfVcf);
        }
        return Ok(InputKind::Unsupported);
    }

    if &head[..16] == b"##fileformat=VCF" {
        return Ok(InputKind::PlainVcf);
    }

    Ok(InputKind::Unsupported)
}

struct BlockSpan {
    comp_start: usize,
    comp_end: usize,
    uncomp_len: usize,
}

/// Streaming bounded-memory parallel BGZF reader.
pub struct BgzfBatchReader {
    file: File,
    comp_buf: Vec<u8>,
    comp_pos: usize,
    comp_len: usize,
    eof: bool,
    max_blocks_per_batch: usize,
}

impl BgzfBatchReader {
    pub fn open(path: &Path, max_blocks_per_batch: usize) -> io::Result<Self> {
        Ok(Self {
            file: File::open(path)?,
            comp_buf: vec![0u8; 1024 * 1024],
            comp_pos: 0,
            comp_len: 0,
            eof: false,
            max_blocks_per_batch: max_blocks_per_batch.max(16),
        })
    }

    fn refill(&mut self, min_bytes: usize) -> io::Result<()> {
        if self.comp_len - self.comp_pos >= min_bytes || self.eof {
            return Ok(());
        }
        let rem = self.comp_len - self.comp_pos;
        if rem > 0 && self.comp_pos > 0 {
            self.comp_buf.copy_within(self.comp_pos..self.comp_len, 0);
        }
        self.comp_pos = 0;
        self.comp_len = rem;
        if self.comp_buf.len() < min_bytes {
            self.comp_buf.resize(min_bytes.max(128 * 1024), 0);
        }
        while self.comp_len < min_bytes {
            let n = self.file.read(&mut self.comp_buf[self.comp_len..])?;
            if n == 0 {
                self.eof = true;
                break;
            }
            self.comp_len += n;
        }
        // Fill remaining buffer space greedily when we just compacted
        if !self.eof && self.comp_len < self.comp_buf.len() / 2 {
            let n = self.file.read(&mut self.comp_buf[self.comp_len..])?;
            if n == 0 {
                self.eof = true;
            } else {
                self.comp_len += n;
            }
        }
        Ok(())
    }

    /// Inflate the next batch of BGZF blocks in parallel, appending directly to `dest`.
    /// Returns `Ok(bytes_appended)` (`0` at EOF).
    pub fn read_batch_into(
        &mut self,
        pool: &rayon::ThreadPool,
        dest: &mut Vec<u8>,
    ) -> io::Result<usize> {
        let mut spans: Vec<BlockSpan> = Vec::with_capacity(self.max_blocks_per_batch);
        let mut total_uncomp = 0usize;

        while spans.len() < self.max_blocks_per_batch {
            let avail = self.comp_len - self.comp_pos;
            if avail < 26 {
                if !spans.is_empty() {
                    break;
                }
                self.refill(65536)?;
                if self.comp_len - self.comp_pos == 0 {
                    break;
                }
            }
            let avail = self.comp_len - self.comp_pos;
            if avail < 18 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "truncated BGZF header",
                ));
            }
            let bsize = parse_bgzf_block_size(&self.comp_buf[self.comp_pos..self.comp_len])
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF block header")
                })?;
            if self.comp_len - self.comp_pos < bsize {
                if !spans.is_empty() {
                    break;
                }
                self.refill(bsize)?;
                if self.comp_len - self.comp_pos < bsize {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "truncated BGZF block",
                    ));
                }
            }
            let start = self.comp_pos;
            let end = start + bsize;
            let isize = u32::from_le_bytes([
                self.comp_buf[end - 4],
                self.comp_buf[end - 3],
                self.comp_buf[end - 2],
                self.comp_buf[end - 1],
            ]) as usize;
            if isize > 65536 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BGZF block ISIZE exceeds 65536",
                ));
            }
            self.comp_pos = end;
            spans.push(BlockSpan {
                comp_start: start,
                comp_end: end,
                uncomp_len: isize,
            });
            total_uncomp += isize;
        }

        if spans.is_empty() {
            return Ok(0);
        }

        let base = dest.len();
        dest.resize(base + total_uncomp, 0);

        if spans.len() <= 4 || pool.current_num_threads() <= 1 {
            let mut dec = Decompressor::new();
            let mut offset = base;
            for sp in &spans {
                let comp = &self.comp_buf[sp.comp_start..sp.comp_end];
                if sp.uncomp_len == 0 {
                    let mut dummy = [0u8; 1];
                    let got = dec
                        .gzip_decompress(comp, &mut dummy[..0])
                        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "BGZF inflate error"))?;
                    if got != 0 {
                        return Err(io::Error::new(io::ErrorKind::InvalidData, "BGZF empty block mismatch"));
                    }
                } else {
                    let got = dec
                        .gzip_decompress(comp, &mut dest[offset..offset + sp.uncomp_len])
                        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "BGZF inflate error"))?;
                    if got != sp.uncomp_len {
                        return Err(io::Error::new(io::ErrorKind::InvalidData, "BGZF ISIZE mismatch"));
                    }
                    offset += sp.uncomp_len;
                }
            }
            return Ok(total_uncomp);
        }

        // Split destination buffer into disjoint per-block mutable slices
        let mut out_slices: Vec<&mut [u8]> = Vec::with_capacity(spans.len());
        let mut rem_slice = &mut dest[base..];
        for sp in &spans {
            let (head, tail) = rem_slice.split_at_mut(sp.uncomp_len);
            out_slices.push(head);
            rem_slice = tail;
        }

        let comp_buf = &self.comp_buf;
        let res: Result<(), io::Error> = pool.install(|| {
            spans
                .par_iter()
                .zip(out_slices.into_par_iter())
                .map_init(Decompressor::new, |dec, (sp, out)| {
                    let comp = &comp_buf[sp.comp_start..sp.comp_end];
                    let got = dec
                        .gzip_decompress(comp, out)
                        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "BGZF inflate error"))?;
                    if got != sp.uncomp_len {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "BGZF ISIZE mismatch",
                        ));
                    }
                    Ok(())
                })
                .collect()
        });
        res?;
        Ok(total_uncomp)
    }
}

/// Compress a single slice (`<= BGZF_MAX_BLOCK_SIZE` bytes) into one or more valid BGZF blocks.
fn compress_bgzf_chunk(
    comp: &mut Compressor,
    data: &[u8],
    cbuf: &mut Vec<u8>,
    out: &mut Vec<u8>,
) -> io::Result<()> {
    let max_deflate = comp.deflate_compress_bound(data.len());
    if cbuf.len() < max_deflate {
        cbuf.resize(max_deflate, 0);
    }
    let clen = comp
        .deflate_compress(data, cbuf)
        .map_err(|_| io::Error::new(io::ErrorKind::Other, "libdeflate compress failed"))?;

    if clen + 26 > 65536 {
        // Rare incompressible block: split in half so BSIZE never overflows u16.
        let mid = data.len() / 2;
        compress_bgzf_chunk(comp, &data[..mid], cbuf, out)?;
        compress_bgzf_chunk(comp, &data[mid..], cbuf, out)?;
        return Ok(());
    }

    let bsize = (18 + clen + 8 - 1) as u16;
    let crc = libdeflater::crc32(data);
    let isize = data.len() as u32;

    out.reserve(18 + clen + 8);
    out.extend_from_slice(&[
        0x1f,
        0x8b,
        0x08,
        0x04,
        0x00,
        0x00,
        0x00,
        0x00,
        0x00,
        0xff,
        0x06,
        0x00,
        b'B',
        b'C',
        0x02,
        0x00,
    ]);
    out.extend_from_slice(&bsize.to_le_bytes());
    out.extend_from_slice(&cbuf[..clen]);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&isize.to_le_bytes());
    Ok(())
}

/// Parallel BGZF writer using `libdeflater` and `rayon`.
pub struct BgzfParallelWriter<W: Write> {
    writer: W,
    pending: Vec<u8>,
    flush_threshold: usize,
    level: CompressionLvl,
}

impl<W: Write> BgzfParallelWriter<W> {
    pub fn new(writer: W, level: i32, num_threads: usize) -> io::Result<Self> {
        let lvl = CompressionLvl::new(level)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid compression level"))?;
        let batch_blocks = (num_threads.max(1) * 8).clamp(16, 64);
        Ok(Self {
            writer,
            pending: Vec::with_capacity(batch_blocks * BGZF_MAX_BLOCK_SIZE),
            flush_threshold: batch_blocks * BGZF_MAX_BLOCK_SIZE,
            level: lvl,
        })
    }

    pub fn write_bytes(&mut self, pool: &rayon::ThreadPool, data: &[u8]) -> io::Result<()> {
        if data.is_empty() {
            return Ok(());
        }
        self.pending.extend_from_slice(data);
        if self.pending.len() >= self.flush_threshold {
            self.flush_full_blocks(pool)?;
        }
        Ok(())
    }

    fn flush_full_blocks(&mut self, pool: &rayon::ThreadPool) -> io::Result<()> {
        let full_len = (self.pending.len() / BGZF_MAX_BLOCK_SIZE) * BGZF_MAX_BLOCK_SIZE;
        if full_len == 0 {
            return Ok(());
        }
        self.compress_and_write(pool, full_len)?;
        let rem = self.pending.len() - full_len;
        if rem > 0 {
            self.pending.copy_within(full_len.., 0);
        }
        self.pending.truncate(rem);
        Ok(())
    }

    fn compress_and_write(&mut self, pool: &rayon::ThreadPool, len: usize) -> io::Result<()> {
        if len == 0 {
            return Ok(());
        }
        let chunks: Vec<&[u8]> = self.pending[..len].chunks(BGZF_MAX_BLOCK_SIZE).collect();
        let lvl = self.level;
        let blocks: Result<Vec<Vec<u8>>, io::Error> = if chunks.len() <= 2 || pool.current_num_threads() <= 1 {
            let mut comp = Compressor::new(lvl);
            let mut cbuf = vec![0u8; 70_000];
            chunks
                .iter()
                .map(|ch| {
                    let mut out = Vec::with_capacity(ch.len() / 2 + 64);
                    compress_bgzf_chunk(&mut comp, ch, &mut cbuf, &mut out)?;
                    Ok(out)
                })
                .collect()
        } else {
            pool.install(|| {
                chunks
                    .par_iter()
                    .map_init(
                        || (Compressor::new(lvl), vec![0u8; 70_000]),
                        |(comp, cbuf), ch| {
                            let mut out = Vec::with_capacity(ch.len() / 2 + 64);
                            compress_bgzf_chunk(comp, ch, cbuf, &mut out)?;
                            Ok(out)
                        },
                    )
                    .collect()
            })
        };
        for blk in blocks? {
            self.writer.write_all(&blk)?;
        }
        Ok(())
    }

    pub fn finish(mut self, pool: &rayon::ThreadPool) -> io::Result<()> {
        let rem = self.pending.len();
        if rem > 0 {
            self.compress_and_write(pool, rem)?;
            self.pending.clear();
        }
        self.writer.write_all(&BGZF_EOF_BLOCK)?;
        self.writer.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bgzf_roundtrip_and_eof() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        let mut payload = Vec::new();
        payload.extend_from_slice(b"##fileformat=VCFv4.2\n");
        for i in 0..5000 {
            payload.extend_from_slice(
                format!("chr1\t{}\tvar{}\tA\tG\t30\tPASS\tDP=50\n", i * 10 + 1, i).as_bytes(),
            );
        }

        let tmp = std::env::temp_dir().join(format!(
            "akitavcf_bgzf_test_{}.vcf.gz",
            std::process::id()
        ));
        {
            let f = File::create(&tmp).unwrap();
            let mut w = BgzfParallelWriter::new(io::BufWriter::new(f), 6, 2).unwrap();
            w.write_bytes(&pool, &payload).unwrap();
            w.finish(&pool).unwrap();
        }

        // Verify 28-byte EOF marker
        let raw_bytes = std::fs::read(&tmp).unwrap();
        assert!(raw_bytes.len() > 28);
        assert_eq!(&raw_bytes[raw_bytes.len() - 28..], &BGZF_EOF_BLOCK);
        assert_eq!(detect_input_kind(&tmp).unwrap(), InputKind::BgzfVcf);

        let mut reader = BgzfBatchReader::open(&tmp, 32).unwrap();
        let mut decoded = Vec::new();
        loop {
            let n = reader.read_batch_into(&pool, &mut decoded).unwrap();
            if n == 0 {
                break;
            }
        }
        assert_eq!(decoded, payload);
        let _ = std::fs::remove_file(&tmp);
    }
}
