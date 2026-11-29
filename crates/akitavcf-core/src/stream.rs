//! Bounded-memory VCF batch streaming and line-aligned parallel chunking.

use crate::bgzf::{detect_input_kind, BgzfBatchReader, InputKind};
use crate::vcf_header::VcfHeader;
use std::fs::File;
use std::io::{self, Read};
use std::path::Path;

pub const FALLBACK_UPSTREAM: i32 = -2;

pub fn build_thread_pool(requested_threads: usize) -> io::Result<rayon::ThreadPool> {
    let n = if requested_threads > 0 {
        requested_threads
    } else {
        std::thread::available_parallelism()
            .map(|p| p.get())
            .unwrap_or(4)
            .min(8)
    };
    rayon::ThreadPoolBuilder::new()
        .num_threads(n.max(1))
        .build()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, e.to_string()))
}

enum ReaderInner {
    Bgzf(BgzfBatchReader),
    Plain { file: File, eof: bool },
}

pub struct VcfBatchStream {
    inner: ReaderInner,
    buf: Vec<u8>,
    carry_start: usize,
    done: bool,
}

impl VcfBatchStream {
    /// Open `path`, detect format, and parse the full VCF header before any output is produced.
    /// Returns `Ok(Some((header, stream)))` on success, `Ok(None)` if input should fall back to upstream.
    pub fn open_and_parse_header(
        path: &Path,
        pool: &rayon::ThreadPool,
    ) -> io::Result<Option<(VcfHeader, Self)>> {
        let kind = match detect_input_kind(path) {
            Ok(k) => k,
            Err(_) => return Ok(None),
        };
        let mut inner = match kind {
            InputKind::BgzfVcf => {
                let batch_blocks = (pool.current_num_threads() * 12).clamp(32, 64);
                ReaderInner::Bgzf(BgzfBatchReader::open(path, batch_blocks)?)
            }
            InputKind::PlainVcf => ReaderInner::Plain {
                file: File::open(path)?,
                eof: false,
            },
            InputKind::Unsupported => return Ok(None),
        };

        let mut buf = Vec::with_capacity(2 * 1024 * 1024);
        let mut header_opt = None;
        let mut rec_start = 0usize;

        // Read until we have the full header (up to a 64 MiB sanity cap)
        while buf.len() < 64 * 1024 * 1024 {
            let n = Self::read_more(&mut inner, pool, &mut buf)?;
            if let Ok((hdr, start)) = VcfHeader::parse_from_slice(&buf) {
                header_opt = Some(hdr);
                rec_start = start;
                break;
            }
            if n == 0 {
                return Ok(None);
            }
            // If we already saw a non-header line, don't keep reading
            if buf.windows(7).any(|w| w == b"\n#CHROM") {
                // Might still be incomplete line; continue one more read
                continue;
            }
        }

        let header = match header_opt {
            Some(h) => h,
            None => return Ok(None),
        };

        Ok(Some((
            header,
            Self {
                inner,
                buf,
                carry_start: rec_start,
                done: false,
            },
        )))
    }

    fn read_more(
        inner: &mut ReaderInner,
        pool: &rayon::ThreadPool,
        dest: &mut Vec<u8>,
    ) -> io::Result<usize> {
        match inner {
            ReaderInner::Bgzf(r) => r.read_batch_into(pool, dest),
            ReaderInner::Plain { file, eof } => {
                if *eof {
                    return Ok(0);
                }
                let base = dest.len();
                let chunk_sz = 8 * 1024 * 1024;
                dest.resize(base + chunk_sz, 0);
                let mut total = 0usize;
                while total < chunk_sz {
                    let n = file.read(&mut dest[base + total..base + chunk_sz])?;
                    if n == 0 {
                        *eof = true;
                        break;
                    }
                    total += n;
                }
                dest.truncate(base + total);
                Ok(total)
            }
        }
    }

    /// Fetch the next batch of complete `\n`-terminated record lines into `out_batch`.
    /// Returns `Ok(true)` if `out_batch` is non-empty, `Ok(false)` at EOF.
    pub fn next_records_batch(
        &mut self,
        pool: &rayon::ThreadPool,
        out_batch: &mut Vec<u8>,
    ) -> io::Result<bool> {
        out_batch.clear();
        if self.done {
            return Ok(false);
        }

        loop {
            let avail = self.buf.len() - self.carry_start;
            // Ensure we have enough data for parallel processing unless EOF reached
            if avail < 2 * 1024 * 1024 {
                if self.carry_start > 0 {
                    self.buf.copy_within(self.carry_start.., 0);
                    self.buf.truncate(avail);
                    self.carry_start = 0;
                }
                let got = Self::read_more(&mut self.inner, pool, &mut self.buf)?;
                if got == 0 {
                    self.done = true;
                    if self.buf.is_empty() {
                        return Ok(false);
                    }
                    out_batch.extend_from_slice(&self.buf);
                    if !out_batch.ends_with(b"\n") {
                        out_batch.push(b'\n');
                    }
                    self.buf.clear();
                    return Ok(true);
                }
            }

            let slice = &self.buf[self.carry_start..];
            if let Some(last_nl) = memchr::memrchr(b'\n', slice) {
                let end = self.carry_start + last_nl + 1;
                if self.carry_start == 0 && end == self.buf.len() {
                    std::mem::swap(&mut self.buf, out_batch);
                    self.buf.clear();
                } else {
                    out_batch.extend_from_slice(&self.buf[self.carry_start..end]);
                    self.carry_start = end;
                    if self.carry_start == self.buf.len() {
                        self.buf.clear();
                        self.carry_start = 0;
                    }
                }
                return Ok(true);
            }
            // No newline yet in buffer (very long single line); loop and read more.
        }
    }
}

/// Split `\n`-terminated record bytes into up to `target_chunks` line-aligned slices.
pub fn split_line_chunks<'a>(data: &'a [u8], target_chunks: usize) -> Vec<&'a [u8]> {
    if data.is_empty() {
        return Vec::new();
    }
    let min_chunk = 128 * 1024;
    if target_chunks <= 1 || data.len() < min_chunk * 2 {
        return vec![data];
    }
    let n_chunks = target_chunks.min(data.len() / min_chunk).max(1);
    let step = data.len() / n_chunks;
    let mut chunks = Vec::with_capacity(n_chunks);
    let mut start = 0usize;
    for i in 1..n_chunks {
        let approx = i * step;
        if approx <= start {
            continue;
        }
        if approx >= data.len() {
            break;
        }
        if let Some(rel) = memchr::memchr(b'\n', &data[approx..]) {
            let cut = approx + rel + 1;
            chunks.push(&data[start..cut]);
            start = cut;
        } else {
            break;
        }
    }
    if start < data.len() {
        chunks.push(&data[start..]);
    }
    chunks
}
