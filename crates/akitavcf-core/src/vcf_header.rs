//! VCF header parser for validating fast-path preconditions and tag types.

use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InfoType {
    Flag,
    Integer,
    Float,
    String,
    Character,
}

#[derive(Debug)]
pub struct VcfHeader {
    pub raw_meta_lines: Vec<Vec<u8>>,
    pub chrom_line: Vec<u8>,
    pub has_pass_filter: bool,
    pub filter_ids: HashSet<Vec<u8>>,
    pub info_types: HashMap<Vec<u8>, InfoType>,
    pub float_info_keys: Vec<Vec<u8>>,
    pub has_float_format: bool,
}

fn parse_kv_field<'a>(body: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    // Parse inside `<ID=...,Type=...,Description="...">`
    let mut pos = 0usize;
    let len = body.len();
    while pos < len {
        // Match key=
        let key_start = pos;
        while pos < len && body[pos] != b'=' && body[pos] != b',' {
            pos += 1;
        }
        if pos >= len || body[pos] != b'=' {
            return None;
        }
        let k = &body[key_start..pos];
        pos += 1; // skip '='
        let val_start = pos;
        let val_end: usize;
        if pos < len && body[pos] == b'"' {
            pos += 1;
            while pos < len {
                if body[pos] == b'\\' && pos + 1 < len {
                    pos += 2;
                    continue;
                }
                if body[pos] == b'"' {
                    pos += 1;
                    break;
                }
                pos += 1;
            }
            val_end = pos;
            if pos < len && body[pos] == b',' {
                pos += 1;
            }
        } else {
            while pos < len && body[pos] != b',' {
                pos += 1;
            }
            val_end = pos;
            if pos < len && body[pos] == b',' {
                pos += 1;
            }
        }
        if k == key {
            return Some(&body[val_start..val_end]);
        }
    }
    None
}

fn strip_angle_brackets<'a>(line: &'a [u8], prefix: &[u8]) -> Option<&'a [u8]> {
    let rest = line.strip_prefix(prefix)?;
    let rest = rest.strip_prefix(b"<")?;
    rest.strip_suffix(b">")
}

impl VcfHeader {
    /// Parse header lines starting at byte 0 of `data`.
    /// Returns `Ok((header, records_start_offset))` if complete and valid for fast path,
    /// or `Err(())` to fall back to upstream `bcftools`.
    pub fn parse_from_slice(data: &[u8]) -> Result<(Self, usize), ()> {
        let mut raw_meta_lines = Vec::new();
        let mut filter_ids = HashSet::new();
        let mut info_types = HashMap::new();
        let mut float_info_keys = Vec::new();
        let mut has_pass_filter = false;
        let mut has_float_format = false;
        let mut pos = 0usize;
        let mut saw_fileformat = false;

        while pos < data.len() {
            let nl = memchr::memchr(b'\n', &data[pos..]).ok_or(())?;
            let line_end = pos + nl;
            let mut line = &data[pos..line_end];
            if line.ends_with(b"\r") {
                line = &line[..line.len() - 1];
            }
            pos = line_end + 1;

            if !saw_fileformat {
                if !line.starts_with(b"##fileformat=VCF") {
                    return Err(());
                }
                saw_fileformat = true;
                raw_meta_lines.push(line.to_vec());
                continue;
            }

            if line.starts_with(b"##") {
                if let Some(body) = strip_angle_brackets(line, b"##FILTER=") {
                    if let Some(id) = parse_kv_field(body, b"ID") {
                        if id == b"PASS" {
                            has_pass_filter = true;
                        }
                        filter_ids.insert(id.to_vec());
                    }
                } else if let Some(body) = strip_angle_brackets(line, b"##INFO=") {
                    let id = parse_kv_field(body, b"ID").ok_or(())?;
                    let ty = parse_kv_field(body, b"Type").ok_or(())?;
                    let info_ty = match ty {
                        b"Flag" => InfoType::Flag,
                        b"Integer" => InfoType::Integer,
                        b"Float" => {
                            if !info_types.contains_key(id) {
                                float_info_keys.push(id.to_vec());
                            }
                            InfoType::Float
                        }
                        b"String" => InfoType::String,
                        b"Character" => InfoType::Character,
                        _ => return Err(()),
                    };
                    info_types.insert(id.to_vec(), info_ty);
                } else if let Some(body) = strip_angle_brackets(line, b"##FORMAT=") {
                    if let Some(ty) = parse_kv_field(body, b"Type") {
                        if ty == b"Float" {
                            has_float_format = true;
                        }
                    }
                }
                raw_meta_lines.push(line.to_vec());
            } else if line.starts_with(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO") {
                if !has_pass_filter {
                    // HTSlib automatically injects PASS into headers lacking it; fall back so exact order matches.
                    return Err(());
                }
                return Ok((
                    VcfHeader {
                        raw_meta_lines,
                        chrom_line: line.to_vec(),
                        has_pass_filter,
                        filter_ids,
                        info_types,
                        float_info_keys,
                        has_float_format,
                    },
                    pos,
                ));
            } else {
                return Err(());
            }
        }

        Err(())
    }
}
