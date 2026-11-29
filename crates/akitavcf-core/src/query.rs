//! Fast-path `akitavcf query` implementation for site-level format strings.

use crate::kputd::{format_vcf_f32, format_vcf_f32_list};
use crate::stream::{build_thread_pool, split_line_chunks, VcfBatchStream, FALLBACK_UPSTREAM};
use crate::vcf_header::{InfoType, VcfHeader};
use rayon::prelude::*;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;

const MAX_INFO_TAGS: usize = 32;

#[derive(Debug)]
struct QueryCli {
    format_str: String,
    out_path: Option<PathBuf>,
    in_path: PathBuf,
    allow_undef_tags: bool,
    force_newline: bool,
}

#[derive(Debug, Clone)]
enum QueryToken {
    Literal(Vec<u8>),
    Chrom,
    Pos,
    Id,
    Ref,
    Alt,
    Qual,
    Filter,
    InfoIdx(usize),
}

#[derive(Debug, Clone)]
struct ReqInfoTag {
    key: Vec<u8>,
    info_type: InfoType,
    defined: bool,
}

struct CompiledFormat {
    tokens: Vec<QueryToken>,
    req_info: Vec<ReqInfoTag>,
    max_col_needed: usize,
}

fn parse_query_args(args: &[String]) -> Result<QueryCli, ()> {
    let mut format_str: Option<String> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut allow_undef_tags = false;
    let mut force_newline = true;
    let mut positional: Vec<String> = Vec::new();

    let mut i = 1usize; // skip subcommand name ("query")
    let mut end_opts = false;
    while i < args.len() {
        let arg = &args[i];
        if !end_opts && arg == "--" {
            end_opts = true;
            i += 1;
            continue;
        }
        if !end_opts && arg.starts_with("--") {
            if arg == "--allow-undef-tags" {
                allow_undef_tags = true;
                i += 1;
            } else if arg == "--format" {
                i += 1;
                format_str = Some(args.get(i).ok_or(())?.clone());
                i += 1;
            } else if let Some(val) = arg.strip_prefix("--format=") {
                format_str = Some(val.to_string());
                i += 1;
            } else if arg == "--output" || arg == "--output-file" {
                i += 1;
                out_path = Some(PathBuf::from(args.get(i).ok_or(())?));
                i += 1;
            } else if let Some(val) = arg
                .strip_prefix("--output=")
                .or_else(|| arg.strip_prefix("--output-file="))
            {
                out_path = Some(PathBuf::from(val));
                i += 1;
            } else {
                // Any other long option (-i/-e/-r/-R/-t/-T/-s/-S/-H/-l/-v/--verbosity/etc.)
                return Err(());
            }
        } else if !end_opts && arg.starts_with('-') && arg.len() > 1 {
            let bytes = arg.as_bytes();
            let mut j = 1usize;
            while j < bytes.len() {
                match bytes[j] {
                    b'f' => {
                        if j + 1 < bytes.len() {
                            format_str = Some(arg[j + 1..].to_string());
                        } else {
                            i += 1;
                            format_str = Some(args.get(i).ok_or(())?.clone());
                        }
                        break;
                    }
                    b'o' => {
                        if j + 1 < bytes.len() {
                            out_path = Some(PathBuf::from(&arg[j + 1..]));
                        } else {
                            i += 1;
                            out_path = Some(PathBuf::from(args.get(i).ok_or(())?));
                        }
                        break;
                    }
                    b'u' => {
                        allow_undef_tags = true;
                        j += 1;
                    }
                    b'N' => {
                        force_newline = false;
                        j += 1;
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

    if positional.len() != 1 {
        return Err(());
    }
    let in_str = &positional[0];
    if in_str == "-" {
        return Err(());
    }
    let format_str = format_str.ok_or(())?;
    if format_str.is_empty() {
        return Err(());
    }

    Ok(QueryCli {
        format_str,
        out_path,
        in_path: PathBuf::from(in_str),
        allow_undef_tags,
        force_newline,
    })
}

fn is_ident_char(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_'
}

fn is_info_tag_char(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_' || b == b'.'
}

fn push_literal_byte(tokens: &mut Vec<QueryToken>, b: u8) {
    if let Some(QueryToken::Literal(buf)) = tokens.last_mut() {
        buf.push(b);
    } else {
        tokens.push(QueryToken::Literal(vec![b]));
    }
}

fn compile_format(
    fmt: &str,
    force_newline: bool,
    allow_undef_tags: bool,
    header: &VcfHeader,
) -> Result<CompiledFormat, ()> {
    let bytes = fmt.as_bytes();
    let mut tokens: Vec<QueryToken> = Vec::new();
    let mut req_info: Vec<ReqInfoTag> = Vec::new();
    let mut max_col_needed = 0usize;

    let mut i = 0usize;
    while i < bytes.len() {
        match bytes[i] {
            b'[' | b']' | b'{' | b'}' => return Err(()),
            b'\\' => {
                if i + 1 >= bytes.len() {
                    return Err(());
                }
                match bytes[i + 1] {
                    b't' => push_literal_byte(&mut tokens, b'\t'),
                    b'n' => push_literal_byte(&mut tokens, b'\n'),
                    b'\\' => push_literal_byte(&mut tokens, b'\\'),
                    _ => return Err(()),
                }
                i += 2;
            }
            b'%' => {
                let rest = &bytes[i + 1..];
                if rest.starts_with(b"INFO/") {
                    let tag_start = i + 6;
                    let mut tag_end = tag_start;
                    while tag_end < bytes.len() && is_info_tag_char(bytes[tag_end]) {
                        tag_end += 1;
                    }
                    if tag_end == tag_start {
                        return Err(());
                    }
                    // Reject subscripts like %INFO/AF{0}
                    if tag_end < bytes.len() && (bytes[tag_end] == b'{' || bytes[tag_end] == b'[') {
                        return Err(());
                    }
                    let key = &bytes[tag_start..tag_end];
                    let (info_type, defined) = match header.info_types.get(key) {
                        Some(&ty) => (ty, true),
                        None => {
                            if !allow_undef_tags {
                                return Err(());
                            }
                            (InfoType::String, false)
                        }
                    };
                    let idx = if let Some(pos) = req_info.iter().position(|t| t.key.as_slice() == key)
                    {
                        pos
                    } else {
                        if req_info.len() >= MAX_INFO_TAGS {
                            return Err(());
                        }
                        req_info.push(ReqInfoTag {
                            key: key.to_vec(),
                            info_type,
                            defined,
                        });
                        req_info.len() - 1
                    };
                    tokens.push(QueryToken::InfoIdx(idx));
                    max_col_needed = max_col_needed.max(7);
                    i = tag_end;
                } else {
                    // Match fixed site-level fields
                    let candidates: &[(&[u8], QueryToken, usize)] = &[
                        (b"FILTER", QueryToken::Filter, 6),
                        (b"CHROM", QueryToken::Chrom, 0),
                        (b"QUAL", QueryToken::Qual, 5),
                        (b"POS", QueryToken::Pos, 1),
                        (b"REF", QueryToken::Ref, 3),
                        (b"ALT", QueryToken::Alt, 4),
                        (b"ID", QueryToken::Id, 2),
                    ];
                    let mut matched = false;
                    for (name, tok, col) in candidates {
                        if rest.starts_with(name) {
                            let next_idx = i + 1 + name.len();
                            let boundary_ok = next_idx >= bytes.len()
                                || (!is_ident_char(bytes[next_idx])
                                    && bytes[next_idx] != b'{'
                                    && bytes[next_idx] != b'/');
                            if boundary_ok {
                                tokens.push(tok.clone());
                                max_col_needed = max_col_needed.max(*col);
                                i = next_idx;
                                matched = true;
                                break;
                            }
                        }
                    }
                    if !matched {
                        return Err(());
                    }
                }
            }
            b => {
                push_literal_byte(&mut tokens, b);
                i += 1;
            }
        }
    }

    if force_newline {
        let ends_nl = matches!(tokens.last(), Some(QueryToken::Literal(v)) if v.ends_with(b"\n"));
        if !ends_nl {
            push_literal_byte(&mut tokens, b'\n');
        }
    }

    Ok(CompiledFormat {
        tokens,
        req_info,
        max_col_needed,
    })
}

#[derive(Clone, Copy)]
enum InfoHit<'a> {
    Flag,
    Val(&'a [u8]),
}

#[inline]
fn is_canonical_i32(raw: &[u8]) -> bool {
    if raw.is_empty() || raw.len() > 10 {
        return false;
    }
    let digits = if raw[0] == b'-' { &raw[1..] } else { raw };
    if digits.is_empty() {
        return false;
    }
    if digits.len() == 1 {
        return digits[0].is_ascii_digit() && !(raw[0] == b'-' && digits[0] == b'0');
    }
    digits[0] >= b'1' && digits[0] <= b'9' && digits[1..].iter().all(|b| b.is_ascii_digit())
}

#[inline]
fn format_vcf_int_list(raw: &[u8], out: &mut Vec<u8>) {
    if !raw.contains(&b',') {
        if raw == b"." || is_canonical_i32(raw) {
            out.extend_from_slice(raw);
            return;
        }
        if let Ok(s) = std::str::from_utf8(raw) {
            if let Ok(v) = s.parse::<i32>() {
                let _ = write!(out, "{}", v);
                return;
            }
        }
        out.extend_from_slice(raw);
        return;
    }
    let mut first = true;
    for part in raw.split(|&b| b == b',') {
        if !first {
            out.push(b',');
        }
        first = false;
        if part == b"." || is_canonical_i32(part) {
            out.extend_from_slice(part);
        } else if let Ok(s) = std::str::from_utf8(part) {
            if let Ok(v) = s.parse::<i32>() {
                let _ = write!(out, "{}", v);
            } else {
                out.extend_from_slice(part);
            }
        } else {
            out.extend_from_slice(part);
        }
    }
}

fn process_query_chunk(chunk: &[u8], compiled: &CompiledFormat) -> Result<Vec<u8>, io::Error> {
    let mut out = Vec::with_capacity(chunk.len() / 3 + 1024);
    let need_info = !compiled.req_info.is_empty();
    let max_col = compiled.max_col_needed;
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

        // Extract only columns 0..=max_col using SIMD memchr, completely skipping samples
        let mut cols: [&[u8]; 8] = [b""; 8];
        let mut cstart = 0usize;
        let mut cidx = 0usize;
        while cidx <= max_col {
            if cstart > line.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "malformed VCF record: fewer than expected columns",
                ));
            }
            if let Some(rel) = memchr::memchr(b'\t', &line[cstart..]) {
                cols[cidx] = &line[cstart..cstart + rel];
                cstart += rel + 1;
            } else {
                cols[cidx] = &line[cstart..];
                cstart = line.len() + 1;
            }
            cidx += 1;
        }

        // Single pass over INFO column if any %INFO/<TAG> is requested
        let mut hits: [Option<InfoHit<'_>>; MAX_INFO_TAGS] = [None; MAX_INFO_TAGS];
        if need_info {
            let info_col = cols[7];
            if info_col != b"." && !info_col.is_empty() {
                let mut ipos = 0usize;
                let mut remaining = compiled.req_info.len();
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
                    if item.is_empty() {
                        continue;
                    }
                    let (k, hit) = match memchr::memchr(b'=', item) {
                        Some(eq) => (&item[..eq], InfoHit::Val(&item[eq + 1..])),
                        None => (item, InfoHit::Flag),
                    };
                    for (idx, req) in compiled.req_info.iter().enumerate() {
                        if req.defined && hits[idx].is_none() && req.key.as_slice() == k {
                            hits[idx] = Some(hit);
                            remaining -= 1;
                            break;
                        }
                    }
                    if remaining == 0 {
                        break;
                    }
                }
            }
        }

        for tok in &compiled.tokens {
            match tok {
                QueryToken::Literal(lit) => out.extend_from_slice(lit),
                QueryToken::Chrom => out.extend_from_slice(cols[0]),
                QueryToken::Pos => out.extend_from_slice(cols[1]),
                QueryToken::Id => out.extend_from_slice(cols[2]),
                QueryToken::Ref => out.extend_from_slice(cols[3]),
                QueryToken::Alt => out.extend_from_slice(cols[4]),
                QueryToken::Qual => {
                    if !format_vcf_f32(cols[5], &mut out) {
                        out.extend_from_slice(cols[5]);
                    }
                }
                QueryToken::Filter => out.extend_from_slice(cols[6]),
                QueryToken::InfoIdx(idx) => {
                    let req = &compiled.req_info[*idx];
                    match hits[*idx] {
                        None => out.push(b'.'),
                        Some(InfoHit::Flag) => out.push(b'1'),
                        Some(InfoHit::Val(v)) => match req.info_type {
                            InfoType::Float => {
                                if !format_vcf_f32_list(v, &mut out) {
                                    out.extend_from_slice(v);
                                }
                            }
                            InfoType::Integer => format_vcf_int_list(v, &mut out),
                            InfoType::Flag => out.push(b'1'),
                            InfoType::String | InfoType::Character => out.extend_from_slice(v),
                        },
                    }
                }
            }
        }
    }

    Ok(out)
}

pub fn run_query_fast(args: &[String]) -> i32 {
    let cli = match parse_query_args(args) {
        Ok(c) => c,
        Err(()) => return FALLBACK_UPSTREAM,
    };

    let pool = match build_thread_pool(0) {
        Ok(p) => p,
        Err(_) => return FALLBACK_UPSTREAM,
    };

    let (header, mut stream) = match VcfBatchStream::open_and_parse_header(&cli.in_path, &pool) {
        Ok(Some(v)) => v,
        _ => return FALLBACK_UPSTREAM,
    };

    let compiled = match compile_format(
        &cli.format_str,
        cli.force_newline,
        cli.allow_undef_tags,
        &header,
    ) {
        Ok(c) => c,
        Err(()) => return FALLBACK_UPSTREAM,
    };

    let mut out_writer: Box<dyn Write> = match &cli.out_path {
        Some(p) if p.to_str() != Some("-") => match File::create(p) {
            Ok(f) => Box::new(BufWriter::with_capacity(256 * 1024, f)),
            Err(_) => return FALLBACK_UPSTREAM,
        },
        _ => Box::new(BufWriter::with_capacity(256 * 1024, io::stdout().lock())),
    };

    let mut batch = Vec::with_capacity(2 * 1024 * 1024);
    let target_chunks = pool.current_num_threads() * 4;

    loop {
        let has_more = match stream.next_records_batch(&pool, &mut batch) {
            Ok(b) => b,
            Err(e) => {
                eprintln!("[akitavcf query] read error: {}", e);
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
                .map(|ch| process_query_chunk(ch, &compiled))
                .collect()
        } else {
            pool.install(|| {
                chunks
                    .par_iter()
                    .map(|ch| process_query_chunk(ch, &compiled))
                    .collect()
            })
        };
        let outputs = match outputs {
            Ok(v) => v,
            Err(e) => {
                eprintln!("[akitavcf query] parse error: {}", e);
                return 1;
            }
        };
        for buf in outputs {
            if let Err(e) = out_writer.write_all(&buf) {
                if e.kind() == io::ErrorKind::BrokenPipe {
                    return 0;
                }
                eprintln!("[akitavcf query] write error: {}", e);
                return 1;
            }
        }
    }

    if let Err(e) = out_writer.flush() {
        if e.kind() == io::ErrorKind::BrokenPipe {
            return 0;
        }
        eprintln!("[akitavcf query] flush error: {}", e);
        return 1;
    }

    0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bgzf::BgzfParallelWriter;

    fn sample_vcf() -> &'static str {
        "\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FILTER=<ID=LowQual,Description=\"Low quality\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele freq\">
##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\trs1\tA\tG\t25.0\tPASS\tDP=40;AF=0.5000;DB\tGT\t0/1\t1/1
chr1\t200\t.\tCTA\tC\t.\tLowQual\tDP=12\tGT\t0/0\t0/1
"
    }

    #[test]
    fn test_query_plain_and_bgzf() {
        let dir = std::env::temp_dir().join(format!("akitavcf_qtest_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let vcf_path = dir.join("in.vcf");
        let gz_path = dir.join("in.vcf.gz");
        let out_plain = dir.join("out_plain.tsv");
        let out_gz = dir.join("out_gz.tsv");

        std::fs::write(&vcf_path, sample_vcf()).unwrap();
        {
            let pool = build_thread_pool(2).unwrap();
            let f = File::create(&gz_path).unwrap();
            let mut w = BgzfParallelWriter::new(BufWriter::new(f), 6, 2).unwrap();
            w.write_bytes(&pool, sample_vcf().as_bytes()).unwrap();
            w.finish(&pool).unwrap();
        }

        let fmt = "%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t%INFO/DP\\t%INFO/AF\\t%INFO/DB\\n";
        for (inp, outp) in [(&vcf_path, &out_plain), (&gz_path, &out_gz)] {
            let args = vec![
                "query".to_string(),
                "-f".to_string(),
                fmt.to_string(),
                "-o".to_string(),
                outp.to_string_lossy().to_string(),
                inp.to_string_lossy().to_string(),
            ];
            assert_eq!(run_query_fast(&args), 0);
            let got = std::fs::read_to_string(outp).unwrap();
            let expected = "chr1\t100\trs1\tA\tG\t25\tPASS\t40\t0.5\t1\nchr1\t200\t.\tCTA\tC\t.\tLowQual\t12\t.\t.\n";
            assert_eq!(got, expected);
        }

        // Unsupported expressions / sample specifiers must return -2
        let fallback_args = vec![
            "query".to_string(),
            "-i".to_string(),
            "QUAL>20".to_string(),
            "-f".to_string(),
            "%CHROM\\t%POS\\n".to_string(),
            vcf_path.to_string_lossy().to_string(),
        ];
        assert_eq!(run_query_fast(&fallback_args), FALLBACK_UPSTREAM);

        let sample_fmt_args = vec![
            "query".to_string(),
            "-f".to_string(),
            "%CHROM[\\t%GT]\\n".to_string(),
            vcf_path.to_string_lossy().to_string(),
        ];
        assert_eq!(run_query_fast(&sample_fmt_args), FALLBACK_UPSTREAM);

        let _ = std::fs::remove_dir_all(&dir);
    }
}
