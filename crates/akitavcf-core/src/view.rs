//! Fast-path `akitavcf view` implementation for high-volume VCF site filtering,
//! genotype dropping (`-G`), and parallel `libdeflater` BGZF output (`-O z`).

use crate::bgzf::BgzfParallelWriter;
use crate::kputd::{format_vcf_f32, format_vcf_f32_list};
use crate::stream::{build_thread_pool, split_line_chunks, VcfBatchStream, FALLBACK_UPSTREAM};
use crate::vcf_header::VcfHeader;
use crate::vtype::{classify_record_alleles, VtypeFilter};
use rayon::prelude::*;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;

pub const AKITAVCF_VERSION_STR: &str = "0.1.0rc1";
pub const HTSLIB_VERSION_STR: &str = "1.25";

extern "C" {
    fn time(t: *mut i64) -> i64;
    fn ctime_r(t: *const i64, buf: *mut u8) -> *mut u8;
}

fn ctime_now_line() -> String {
    let mut now: i64 = 0;
    let mut buf = [0u8; 64];
    unsafe {
        time(&mut now);
        if ctime_r(&now, buf.as_mut_ptr()).is_null() {
            return String::from("Thu Jan  1 00:00:00 1970");
        }
    }
    let nul = buf.iter().position(|&b| b == 0).unwrap_or(buf.len());
    let s = String::from_utf8_lossy(&buf[..nul]);
    s.trim_end_matches(|c| c == '\n' || c == '\r').to_string()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum OutputFormat {
    VcfPlain,
    VcfGz,
}

#[derive(Debug)]
struct ViewCli {
    in_path: PathBuf,
    out_path: Option<PathBuf>,
    output_format: OutputFormat,
    clevel: i32,
    n_threads: usize,
    print_header: bool,
    record_cmd_line: bool,
    drop_genotypes: bool,
    apply_filters: Option<String>,
    include_types: Option<VtypeFilter>,
    exclude_types: Option<VtypeFilter>,
    known_only: bool,
    novel_only: bool,
    min_alleles: Option<usize>,
    max_alleles: Option<usize>,
}

fn resolve_output_format(
    explicit_type: Option<char>,
    clevel: i32,
    out_path: Option<&PathBuf>,
) -> Result<(OutputFormat, i32), ()> {
    let mut fmt = match explicit_type {
        None | Some('v') => OutputFormat::VcfPlain,
        Some('z') => OutputFormat::VcfGz,
        Some('b') | Some('u') => return Err(()), // BCF -> upstream fallback
        Some(_) => return Err(()),
    };

    // Match set_wmode() filename extension override in version.c
    if let Some(p) = out_path {
        if let Some(s) = p.to_str() {
            let low = s.to_ascii_lowercase();
            if low.ends_with(".bcf") {
                return Err(());
            } else if low.ends_with(".vcf") {
                if clevel >= 0 {
                    // Upstream errors if clevel is passed for uncompressed .vcf; let upstream emit exact error
                    return Err(());
                }
                fmt = OutputFormat::VcfPlain;
            } else if low.ends_with(".vcf.gz") || low.ends_with(".vcf.bgz") {
                fmt = OutputFormat::VcfGz;
            }
        }
    }

    if fmt == OutputFormat::VcfPlain && clevel >= 0 {
        return Err(());
    }

    let resolved_clevel = if fmt == OutputFormat::VcfGz {
        if clevel < 0 {
            6
        } else {
            clevel
        }
    } else {
        -1
    };

    Ok((fmt, resolved_clevel))
}

fn parse_view_args(args: &[String]) -> Result<ViewCli, ()> {
    let mut out_path: Option<PathBuf> = None;
    let mut explicit_type: Option<char> = None;
    let mut clevel: i32 = -1;
    let mut n_threads: usize = 0;
    let mut print_header = true;
    let mut record_cmd_line = true;
    let mut drop_genotypes = false;
    let mut apply_filters: Option<String> = None;
    let mut include_types_str: Option<String> = None;
    let mut exclude_types_str: Option<String> = None;
    let mut known_only = false;
    let mut novel_only = false;
    let mut min_alleles: Option<usize> = None;
    let mut max_alleles: Option<usize> = None;
    let mut positional: Vec<String> = Vec::new();

    let mut i = 1usize; // skip "view"
    let mut end_opts = false;
    while i < args.len() {
        let arg = &args[i];
        if !end_opts && arg == "--" {
            end_opts = true;
            i += 1;
            continue;
        }
        if !end_opts && arg.starts_with("--") {
            let (flag, eq_val) = match arg.split_once('=') {
                Some((k, v)) => (k, Some(v)),
                None => (arg.as_str(), None),
            };
            let take_val = |idx: &mut usize, eq: Option<&str>| -> Result<String, ()> {
                if let Some(v) = eq {
                    Ok(v.to_string())
                } else {
                    *idx += 1;
                    args.get(*idx).cloned().ok_or(())
                }
            };
            match flag {
                "--drop-genotypes" => {
                    if eq_val.is_some() {
                        return Err(());
                    }
                    drop_genotypes = true;
                }
                "--no-header" => {
                    if eq_val.is_some() {
                        return Err(());
                    }
                    print_header = false;
                }
                "--with-header" => {
                    if eq_val.is_some() {
                        return Err(());
                    }
                    print_header = true;
                }
                "--no-version" => {
                    if eq_val.is_some() {
                        return Err(());
                    }
                    record_cmd_line = false;
                }
                "--known" => {
                    if eq_val.is_some() {
                        return Err(());
                    }
                    known_only = true;
                }
                "--novel" => {
                    if eq_val.is_some() {
                        return Err(());
                    }
                    novel_only = true;
                }
                "--apply-filters" => {
                    apply_filters = Some(take_val(&mut i, eq_val)?);
                }
                "--types" => {
                    include_types_str = Some(take_val(&mut i, eq_val)?);
                }
                "--exclude-types" => {
                    exclude_types_str = Some(take_val(&mut i, eq_val)?);
                }
                "--min-alleles" => {
                    let v = take_val(&mut i, eq_val)?;
                    min_alleles = Some(v.parse::<usize>().map_err(|_| ())?);
                }
                "--max-alleles" => {
                    let v = take_val(&mut i, eq_val)?;
                    max_alleles = Some(v.parse::<usize>().map_err(|_| ())?);
                }
                "--output" | "--output-file" => {
                    out_path = Some(PathBuf::from(take_val(&mut i, eq_val)?));
                }
                "--output-type" => {
                    let v = take_val(&mut i, eq_val)?;
                    parse_output_type_arg(&v, &mut explicit_type, &mut clevel)?;
                }
                "--compression-level" => {
                    let v = take_val(&mut i, eq_val)?;
                    let lvl = v.parse::<i32>().map_err(|_| ())?;
                    if !(0..=9).contains(&lvl) {
                        return Err(());
                    }
                    clevel = lvl;
                    explicit_type = Some('z');
                }
                "--threads" => {
                    let v = take_val(&mut i, eq_val)?;
                    let t = v.parse::<i32>().map_err(|_| ())?;
                    if t < 0 {
                        return Err(());
                    }
                    n_threads = t as usize;
                }
                _ => return Err(()),
            }
            i += 1;
        } else if !end_opts && arg.starts_with('-') && arg.len() > 1 {
            let bytes = arg.as_bytes();
            let mut j = 1usize;
            while j < bytes.len() {
                let take_short = |idx: &mut usize, pos_j: usize| -> Result<String, ()> {
                    if pos_j + 1 < bytes.len() {
                        Ok(arg[pos_j + 1..].to_string())
                    } else {
                        *idx += 1;
                        args.get(*idx).cloned().ok_or(())
                    }
                };
                match bytes[j] {
                    b'G' => {
                        drop_genotypes = true;
                        j += 1;
                    }
                    b'H' => {
                        print_header = false;
                        j += 1;
                    }
                    b'k' => {
                        known_only = true;
                        j += 1;
                    }
                    b'n' => {
                        novel_only = true;
                        j += 1;
                    }
                    b'f' => {
                        apply_filters = Some(take_short(&mut i, j)?);
                        break;
                    }
                    b'v' => {
                        include_types_str = Some(take_short(&mut i, j)?);
                        break;
                    }
                    b'V' => {
                        exclude_types_str = Some(take_short(&mut i, j)?);
                        break;
                    }
                    b'm' => {
                        let v = take_short(&mut i, j)?;
                        min_alleles = Some(v.parse::<usize>().map_err(|_| ())?);
                        break;
                    }
                    b'M' => {
                        let v = take_short(&mut i, j)?;
                        max_alleles = Some(v.parse::<usize>().map_err(|_| ())?);
                        break;
                    }
                    b'o' => {
                        out_path = Some(PathBuf::from(take_short(&mut i, j)?));
                        break;
                    }
                    b'O' => {
                        let v = take_short(&mut i, j)?;
                        parse_output_type_arg(&v, &mut explicit_type, &mut clevel)?;
                        break;
                    }
                    b'l' => {
                        let v = take_short(&mut i, j)?;
                        let lvl = v.parse::<i32>().map_err(|_| ())?;
                        if !(0..=9).contains(&lvl) {
                            return Err(());
                        }
                        clevel = lvl;
                        explicit_type = Some('z');
                        break;
                    }
                    _ => return Err(()),
                }
            }
            i += 1;
        } else {
            positional.push(arg.clone());
            i += 1;
        }
    }

    if positional.len() != 1 || positional[0] == "-" {
        return Err(());
    }
    if include_types_str.is_some() && exclude_types_str.is_some() {
        return Err(());
    }

    let include_types = match include_types_str {
        Some(s) => Some(VtypeFilter::parse_list(&s)?),
        None => None,
    };
    let exclude_types = match exclude_types_str {
        Some(s) => Some(VtypeFilter::parse_list(&s)?),
        None => None,
    };

    let (output_format, resolved_clevel) =
        resolve_output_format(explicit_type, clevel, out_path.as_ref())?;

    Ok(ViewCli {
        in_path: PathBuf::from(&positional[0]),
        out_path,
        output_format,
        clevel: resolved_clevel,
        n_threads,
        print_header,
        record_cmd_line,
        drop_genotypes,
        apply_filters,
        include_types,
        exclude_types,
        known_only,
        novel_only,
        min_alleles,
        max_alleles,
    })
}

fn parse_output_type_arg(
    val: &str,
    explicit_type: &mut Option<char>,
    clevel: &mut i32,
) -> Result<(), ()> {
    let mut chars = val.chars();
    let first = chars.next().ok_or(())?;
    match first {
        'v' | 'z' | 'b' | 'u' => {
            *explicit_type = Some(first);
            let rest: String = chars.collect();
            if !rest.is_empty() {
                let lvl = rest.parse::<i32>().map_err(|_| ())?;
                if !(0..=9).contains(&lvl) {
                    return Err(());
                }
                *clevel = lvl;
            }
            Ok(())
        }
        _ => {
            // Bare numeric compression level
            let lvl = val.parse::<i32>().map_err(|_| ())?;
            if !(0..=9).contains(&lvl) {
                return Err(());
            }
            *clevel = lvl;
            Ok(())
        }
    }
}

struct FilterMatcher {
    allow_dot: bool,
    allowed: Vec<Vec<u8>>,
}

impl FilterMatcher {
    fn from_spec(spec: &str, header: &VcfHeader) -> Result<Self, ()> {
        let mut allow_dot = false;
        let mut allowed = Vec::new();
        for tok in spec.split(',') {
            if tok == "." {
                allow_dot = true;
            } else {
                if !header.filter_ids.contains(tok.as_bytes()) {
                    // Undeclared filter name -> let upstream handle exact synced_bcf_reader semantics
                    return Err(());
                }
                allowed.push(tok.as_bytes().to_vec());
            }
        }
        Ok(Self { allow_dot, allowed })
    }

    #[inline]
    fn matches(&self, filter_col: &[u8]) -> bool {
        if filter_col == b"." {
            return self.allow_dot;
        }
        if self.allowed.len() == 1 && !filter_col.contains(&b';') {
            return filter_col == self.allowed[0].as_slice();
        }
        for part in filter_col.split(|&b| b == b';') {
            if self.allowed.iter().any(|a| a.as_slice() == part) {
                return true;
            }
        }
        false
    }
}

struct ViewPlan {
    drop_genotypes: bool,
    filter_matcher: Option<FilterMatcher>,
    include_types: Option<VtypeFilter>,
    exclude_types: Option<VtypeFilter>,
    known_only: bool,
    novel_only: bool,
    min_alleles: Option<usize>,
    max_alleles: Option<usize>,
    float_info_keys: Vec<Vec<u8>>,
}

/// Canonicalize `Type=Float` tags inside `info_col` if any value changes under `kputd(f32)`.
/// Returns `true` if `out` was populated with a rewritten `INFO` column, `false` if `info_col` is already canonical.
fn canonicalize_float_info(
    info_col: &[u8],
    float_keys: &[Vec<u8>],
    out: &mut Vec<u8>,
    tmp: &mut Vec<u8>,
) -> bool {
    if float_keys.is_empty() || info_col == b"." || info_col.is_empty() {
        return false;
    }

    // Fast pass: verify whether any Float tag actually changes before copying anything
    let mut changed = false;
    let mut ipos = 0usize;
    while ipos < info_col.len() {
        let item = match memchr::memchr(b';', &info_col[ipos..]) {
            Some(rel) => {
                let s = &info_col[ipos..ipos + rel];
                ipos += rel + 1;
                s
            }
            None => {
                let s = &info_col[ipos..];
                ipos = info_col.len();
                s
            }
        };
        if let Some(eq) = memchr::memchr(b'=', item) {
            let k = &item[..eq];
            if float_keys.iter().any(|fk| fk.as_slice() == k) {
                let v = &item[eq + 1..];
                tmp.clear();
                if format_vcf_f32_list(v, tmp) && tmp.as_slice() != v {
                    changed = true;
                    break;
                }
            }
        }
    }

    if !changed {
        return false;
    }

    // Slow pass: rebuild INFO with canonicalized Float tags
    out.clear();
    let mut first = true;
    for item in info_col.split(|&b| b == b';') {
        if !first {
            out.push(b';');
        }
        first = false;
        if let Some(eq) = memchr::memchr(b'=', item) {
            let k = &item[..eq];
            if float_keys.iter().any(|fk| fk.as_slice() == k) {
                let v = &item[eq + 1..];
                out.extend_from_slice(k);
                out.push(b'=');
                tmp.clear();
                if format_vcf_f32_list(v, tmp) {
                    out.extend_from_slice(tmp);
                } else {
                    out.extend_from_slice(v);
                }
                continue;
            }
        }
        out.extend_from_slice(item);
    }
    true
}

fn process_view_chunk(chunk: &[u8], plan: &ViewPlan) -> Result<Vec<u8>, io::Error> {
    let cap = if plan.drop_genotypes {
        chunk.len() / 3 + 1024
    } else {
        chunk.len() + 1024
    };
    let mut out = Vec::with_capacity(cap);
    let mut qual_buf = Vec::with_capacity(32);
    let mut info_buf = Vec::with_capacity(256);
    let mut tmp_buf = Vec::with_capacity(32);
    let mut pos = 0usize;

    while pos < chunk.len() {
        let nl_rel = match memchr::memchr(b'\n', &chunk[pos..]) {
            Some(r) => r,
            None => chunk.len() - pos,
        };
        let mut line = &chunk[pos..pos + nl_rel];
        pos += nl_rel + 1;
        if line.ends_with(b"\r") {
            line = &line[..line.len() - 1];
        }
        if line.is_empty() {
            continue;
        }

        // Find column spans 0..=7 via SIMD memchr without ever parsing genotypes
        let mut starts = [0usize; 8];
        let mut ends = [0usize; 8];
        let mut cstart = 0usize;
        for cidx in 0..8 {
            if cstart > line.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "malformed VCF record: fewer than 8 columns",
                ));
            }
            starts[cidx] = cstart;
            if let Some(rel) = memchr::memchr(b'\t', &line[cstart..]) {
                ends[cidx] = cstart + rel;
                cstart += rel + 1;
            } else {
                ends[cidx] = line.len();
                cstart = line.len() + 1;
            }
        }

        // 1. FILTER check
        if let Some(fm) = &plan.filter_matcher {
            if !fm.matches(&line[starts[6]..ends[6]]) {
                continue;
            }
        }

        // 2. known / novel ID check
        if plan.known_only || plan.novel_only {
            let id_col = &line[starts[2]..ends[2]];
            let is_missing_id = id_col == b".";
            if plan.novel_only && !is_missing_id {
                continue;
            }
            if plan.known_only && is_missing_id {
                continue;
            }
        }

        // 3. min / max alleles check
        if plan.min_alleles.is_some() || plan.max_alleles.is_some() {
            let alt_col = &line[starts[4]..ends[4]];
            let n_alleles = if alt_col == b"." {
                1
            } else {
                2 + memchr::memchr_iter(b',', alt_col).count()
            };
            if let Some(min_a) = plan.min_alleles {
                if n_alleles < min_a {
                    continue;
                }
            }
            if let Some(max_a) = plan.max_alleles {
                if n_alleles > max_a {
                    continue;
                }
            }
        }

        // 4. Variant type check (-v / -V)
        if plan.include_types.is_some() || plan.exclude_types.is_some() {
            let ref_col = &line[starts[3]..ends[3]];
            let alt_col = &line[starts[4]..ends[4]];
            let vt = classify_record_alleles(ref_col, alt_col);
            if let Some(inc) = &plan.include_types {
                if !inc.matches(vt) {
                    continue;
                }
            }
            if let Some(exc) = &plan.exclude_types {
                if exc.matches(vt) {
                    continue;
                }
            }
        }

        // Canonicalize QUAL (and any Type=Float INFO tags) to match HTSlib vcf_format exactly
        let qual_col = &line[starts[5]..ends[5]];
        qual_buf.clear();
        let qual_changed = if format_vcf_f32(qual_col, &mut qual_buf) {
            qual_buf.as_slice() != qual_col
        } else {
            false
        };

        let info_col = &line[starts[7]..ends[7]];
        let info_changed = canonicalize_float_info(
            info_col,
            &plan.float_info_keys,
            &mut info_buf,
            &mut tmp_buf,
        );

        let emit_end = if plan.drop_genotypes {
            ends[7]
        } else {
            line.len()
        };

        if !qual_changed && !info_changed {
            out.extend_from_slice(&line[..emit_end]);
            out.push(b'\n');
        } else {
            out.extend_from_slice(&line[..starts[5]]);
            if qual_changed {
                out.extend_from_slice(&qual_buf);
            } else {
                out.extend_from_slice(qual_col);
            }
            out.extend_from_slice(&line[ends[5]..starts[7]]);
            if info_changed {
                out.extend_from_slice(&info_buf);
            } else {
                out.extend_from_slice(info_col);
            }
            if !plan.drop_genotypes {
                out.extend_from_slice(&line[ends[7]..]);
            }
            out.push(b'\n');
        }
    }

    Ok(out)
}

fn build_output_header(header: &VcfHeader, cli: &ViewCli, args: &[String]) -> Vec<u8> {
    let mut out = Vec::with_capacity(4096);
    for meta in &header.raw_meta_lines {
        if cli.drop_genotypes && meta.starts_with(b"##FORMAT=") {
            continue;
        }
        out.extend_from_slice(meta);
        out.push(b'\n');
    }

    if cli.record_cmd_line {
        out.extend_from_slice(
            format!(
                "##akitavcf_viewVersion={}+htslib-{}\n",
                AKITAVCF_VERSION_STR, HTSLIB_VERSION_STR
            )
            .as_bytes(),
        );
        out.extend_from_slice(b"##akitavcf_viewCommand=");
        for (idx, a) in args.iter().enumerate() {
            if idx > 0 {
                out.push(b' ');
            }
            if idx > 0 && a.contains(' ') {
                out.push(b'\'');
                out.extend_from_slice(a.as_bytes());
                out.push(b'\'');
            } else {
                out.extend_from_slice(a.as_bytes());
            }
        }
        out.extend_from_slice(b"; Date=");
        out.extend_from_slice(ctime_now_line().as_bytes());
        out.push(b'\n');
    }

    if cli.drop_genotypes {
        out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    } else {
        out.extend_from_slice(&header.chrom_line);
        out.push(b'\n');
    }
    out
}

enum ViewSink {
    Plain(Box<dyn Write>),
    Bgzf(BgzfParallelWriter<Box<dyn Write>>),
}

impl ViewSink {
    fn write_bytes(&mut self, pool: &rayon::ThreadPool, data: &[u8]) -> io::Result<()> {
        match self {
            ViewSink::Plain(w) => w.write_all(data),
            ViewSink::Bgzf(w) => w.write_bytes(pool, data),
        }
    }

    fn finish(self, pool: &rayon::ThreadPool) -> io::Result<()> {
        match self {
            ViewSink::Plain(mut w) => w.flush(),
            ViewSink::Bgzf(w) => w.finish(pool),
        }
    }
}

pub fn run_view_fast(args: &[String]) -> i32 {
    let cli = match parse_view_args(args) {
        Ok(c) => c,
        Err(()) => return FALLBACK_UPSTREAM,
    };

    let pool = match build_thread_pool(cli.n_threads) {
        Ok(p) => p,
        Err(_) => return FALLBACK_UPSTREAM,
    };

    let (header, mut stream) = match VcfBatchStream::open_and_parse_header(&cli.in_path, &pool) {
        Ok(Some(v)) => v,
        _ => return FALLBACK_UPSTREAM,
    };

    // If keeping sample columns and header declares Type=Float FORMAT tags, fall back so
    // HTSlib canonicalizes sample-level floats cleanly.
    if !cli.drop_genotypes && header.has_float_format {
        return FALLBACK_UPSTREAM;
    }

    let filter_matcher = match &cli.apply_filters {
        Some(spec) => match FilterMatcher::from_spec(spec, &header) {
            Ok(m) => Some(m),
            Err(()) => return FALLBACK_UPSTREAM,
        },
        None => None,
    };

    let plan = ViewPlan {
        drop_genotypes: cli.drop_genotypes,
        filter_matcher,
        include_types: cli.include_types,
        exclude_types: cli.exclude_types,
        known_only: cli.known_only,
        novel_only: cli.novel_only,
        min_alleles: cli.min_alleles,
        max_alleles: cli.max_alleles,
        float_info_keys: header.float_info_keys.clone(),
    };

    let raw_writer: Box<dyn Write> = match &cli.out_path {
        Some(p) if p.to_str() != Some("-") => match File::create(p) {
            Ok(f) => Box::new(BufWriter::with_capacity(256 * 1024, f)),
            Err(_) => return FALLBACK_UPSTREAM,
        },
        _ => Box::new(BufWriter::with_capacity(256 * 1024, io::stdout().lock())),
    };

    let mut sink = match cli.output_format {
        OutputFormat::VcfPlain => ViewSink::Plain(raw_writer),
        OutputFormat::VcfGz => {
            match BgzfParallelWriter::new(raw_writer, cli.clevel, pool.current_num_threads()) {
                Ok(w) => ViewSink::Bgzf(w),
                Err(_) => return FALLBACK_UPSTREAM,
            }
        }
    };

    if cli.print_header {
        let hdr_bytes = build_output_header(&header, &cli, args);
        if let Err(e) = sink.write_bytes(&pool, &hdr_bytes) {
            if e.kind() == io::ErrorKind::BrokenPipe {
                return 0;
            }
            eprintln!("[akitavcf view] write header error: {}", e);
            return 1;
        }
    }

    let mut batch = Vec::with_capacity(2 * 1024 * 1024);
    let target_chunks = pool.current_num_threads() * 4;

    loop {
        let has_more = match stream.next_records_batch(&pool, &mut batch) {
            Ok(b) => b,
            Err(e) => {
                eprintln!("[akitavcf view] read error: {}", e);
                return 1;
            }
        };
        if !has_more {
            break;
        }
        let chunks = split_line_chunks(&batch, target_chunks);
        let outputs: Result<Vec<Vec<u8>>, io::Error> = if chunks.len() <= 1 {
            chunks
                .iter()
                .map(|ch| process_view_chunk(ch, &plan))
                .collect()
        } else {
            pool.install(|| {
                chunks
                    .par_iter()
                    .map(|ch| process_view_chunk(ch, &plan))
                    .collect()
            })
        };
        let outputs = match outputs {
            Ok(v) => v,
            Err(e) => {
                eprintln!("[akitavcf view] parse error: {}", e);
                return 1;
            }
        };
        for buf in outputs {
            if let Err(e) = sink.write_bytes(&pool, &buf) {
                if e.kind() == io::ErrorKind::BrokenPipe {
                    return 0;
                }
                eprintln!("[akitavcf view] write error: {}", e);
                return 1;
            }
        }
    }

    if let Err(e) = sink.finish(&pool) {
        if e.kind() == io::ErrorKind::BrokenPipe {
            return 0;
        }
        eprintln!("[akitavcf view] finish error: {}", e);
        return 1;
    }

    0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bgzf::{BgzfBatchReader, BGZF_EOF_BLOCK};

    fn sample_vcf() -> &'static str {
        "\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FILTER=<ID=LowQual,Description=\"Low quality\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele freq\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\tvar1\tA\tG\t25.0\tPASS\tDP=40;AF=0.5000\tGT\t0/1\t1/1
chr1\t200\tvar2\tCTA\tC\t30.0\tPASS\tDP=20;AF=0.25\tGT\t0/0\t0/1
chr1\t300\tvar3\tC\tT\t15.2\tLowQual\tDP=10;AF=0.1\tGT\t0/0\t0/0
"
    }

    #[test]
    fn test_view_drop_genotypes_filter_and_bgzf() {
        let dir = std::env::temp_dir().join(format!("akitavcf_vtest_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let in_vcf = dir.join("in.vcf");
        std::fs::write(&in_vcf, sample_vcf()).unwrap();

        // 1. -G --no-version
        let out_g = dir.join("out_g.vcf");
        let args_g = vec![
            "view".to_string(),
            "--no-version".to_string(),
            "-G".to_string(),
            "-o".to_string(),
            out_g.to_string_lossy().to_string(),
            in_vcf.to_string_lossy().to_string(),
        ];
        assert_eq!(run_view_fast(&args_g), 0);
        let got_g = std::fs::read_to_string(&out_g).unwrap();
        assert!(!got_g.contains("##FORMAT="));
        assert!(got_g.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"));
        assert!(got_g.contains("chr1\t100\tvar1\tA\tG\t25\tPASS\tDP=40;AF=0.5\n"));

        // 2. -f PASS -v snps -H
        let out_snps = dir.join("out_snps.vcf");
        let args_snps = vec![
            "view".to_string(),
            "-H".to_string(),
            "-f".to_string(),
            "PASS".to_string(),
            "-v".to_string(),
            "snps".to_string(),
            "-o".to_string(),
            out_snps.to_string_lossy().to_string(),
            in_vcf.to_string_lossy().to_string(),
        ];
        assert_eq!(run_view_fast(&args_snps), 0);
        let got_snps = std::fs::read_to_string(&out_snps).unwrap();
        assert_eq!(
            got_snps,
            "chr1\t100\tvar1\tA\tG\t25\tPASS\tDP=40;AF=0.5\tGT\t0/1\t1/1\n"
        );

        // 3. -O z --threads 2 --no-version -v indels
        let out_gz = dir.join("out_indels.vcf.gz");
        let args_gz = vec![
            "view".to_string(),
            "--no-version".to_string(),
            "-v".to_string(),
            "indels".to_string(),
            "-O".to_string(),
            "z".to_string(),
            "--threads".to_string(),
            "2".to_string(),
            "-o".to_string(),
            out_gz.to_string_lossy().to_string(),
            in_vcf.to_string_lossy().to_string(),
        ];
        assert_eq!(run_view_fast(&args_gz), 0);
        let raw_gz = std::fs::read(&out_gz).unwrap();
        assert_eq!(&raw_gz[raw_gz.len() - 28..], &BGZF_EOF_BLOCK);

        let pool = build_thread_pool(2).unwrap();
        let mut rdr = BgzfBatchReader::open(&out_gz, 16).unwrap();
        let mut dec = Vec::new();
        while rdr.read_batch_into(&pool, &mut dec).unwrap() > 0 {}
        let dec_str = String::from_utf8(dec).unwrap();
        assert!(dec_str.contains("chr1\t200\tvar2\tCTA\tC\t30\tPASS\tDP=20;AF=0.25\tGT\t0/0\t0/1\n"));
        assert!(!dec_str.contains("var1"));
        assert!(!dec_str.contains("var3"));

        // 4. Unsupported -O b must return -2
        let args_bcf = vec![
            "view".to_string(),
            "-O".to_string(),
            "b".to_string(),
            in_vcf.to_string_lossy().to_string(),
        ];
        assert_eq!(run_view_fast(&args_bcf), FALLBACK_UPSTREAM);

        // 5. Default version header includes ##akitavcf_viewVersion and ##akitavcf_viewCommand
        let out_ver = dir.join("out_ver.vcf");
        let args_ver = vec![
            "view".to_string(),
            "-G".to_string(),
            "-o".to_string(),
            out_ver.to_string_lossy().to_string(),
            in_vcf.to_string_lossy().to_string(),
        ];
        assert_eq!(run_view_fast(&args_ver), 0);
        let got_ver = std::fs::read_to_string(&out_ver).unwrap();
        assert!(got_ver.contains("##akitavcf_viewVersion=0.1.0rc1+htslib-1.25\n"));
        assert!(got_ver.contains("##akitavcf_viewCommand=view -G"));

        let _ = std::fs::remove_dir_all(&dir);
    }
}
