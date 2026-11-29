//! Exact Rust port of HTSlib's `kputd` (`%g` 6-significant-digit formatter)
//! so VCF `QUAL` and `Type=Float` `INFO` values match `bcftools 1.25` byte-for-byte.

use std::ffi::c_int;

extern "C" {
    fn snprintf(s: *mut u8, n: usize, format: *const u8, ...) -> c_int;
}

const DIG2: &[u8; 200] = b"\
00010203040506070809\
10111213141516171819\
20212223242526272829\
30313233343536373839\
40414243444546474849\
50515253545556575859\
60616263646566676869\
70717273747576777879\
80818283848586878889\
90919293949596979899";

/// Format `d` identically to HTSlib's `kputd(double d, kstring_t *s)`.
#[inline]
pub fn kputd(mut d: f64, out: &mut Vec<u8>) {
    if d == 0.0 {
        if d.is_sign_negative() {
            out.extend_from_slice(b"-0");
        } else {
            out.push(b'0');
        }
        return;
    }

    if d < 0.0 {
        out.push(b'-');
        d = -d;
    }

    if !(d >= 0.0001 && d <= 999999.0) {
        let mut buf = [0u8; 64];
        let written = unsafe {
            snprintf(
                buf.as_mut_ptr(),
                buf.len(),
                b"%g\0".as_ptr(),
                d,
            )
        };
        if written > 0 {
            let n = (written as usize).min(buf.len() - 1);
            out.extend_from_slice(&buf[..n]);
        }
        return;
    }

    let mut buf = [0u8; 21];
    let mut cp: usize = 20;
    let mut i: u32;

    if d < 0.001 {
        i = (d * 1_000_000_000.0).round_ties_even() as u32;
        cp -= 1;
    } else if d < 0.01 {
        i = (d * 100_000_000.0).round_ties_even() as u32;
        cp -= 2;
    } else if d < 0.1 {
        i = (d * 10_000_000.0).round_ties_even() as u32;
        cp -= 3;
    } else if d < 1.0 {
        i = (d * 1_000_000.0).round_ties_even() as u32;
        cp -= 4;
    } else if d < 10.0 {
        i = (d * 100_000.0).round_ties_even() as u32;
        cp -= 5;
    } else if d < 100.0 {
        i = (d * 10_000.0).round_ties_even() as u32;
        cp -= 6;
    } else if d < 1000.0 {
        i = (d * 1_000.0).round_ties_even() as u32;
        cp -= 7;
    } else if d < 10_000.0 {
        i = (d * 100.0).round_ties_even() as u32;
        cp -= 8;
    } else if d < 100_000.0 {
        i = (d * 10.0).round_ties_even() as u32;
        cp -= 9;
    } else {
        i = d.round_ties_even() as u32;
        cp -= 10;
    }

    cp -= 2;
    let idx = 2 * (i % 100) as usize;
    buf[cp..cp + 2].copy_from_slice(&DIG2[idx..idx + 2]);
    i /= 100;

    cp -= 2;
    let idx = 2 * (i % 100) as usize;
    buf[cp..cp + 2].copy_from_slice(&DIG2[idx..idx + 2]);
    i /= 100;

    cp -= 2;
    let idx = 2 * (i % 100) as usize;
    buf[cp..cp + 2].copy_from_slice(&DIG2[idx..idx + 2]);

    if i >= 100 {
        cp -= 1;
        buf[cp] = b'0' + (i / 100) as u8;
    }

    let mut p = 20 - cp;
    let mut ep: usize;
    if p <= 10 {
        ep = cp + 5;
        while p < 10 {
            cp -= 1;
            buf[cp] = b'0';
            p += 1;
        }
        cp -= 1;
        buf[cp] = b'.';
        cp -= 1;
        buf[cp] = b'0';
    } else {
        cp -= 1;
        let mut xp = cp;
        ep = cp + 6;
        while p > 10 {
            buf[xp] = buf[xp + 1];
            xp += 1;
            p -= 1;
        }
        buf[xp] = b'.';
    }

    while ep > cp && buf[ep] == b'0' {
        ep -= 1;
    }
    if buf[ep] != 0 && buf[ep] != b'.' {
        ep += 1;
    }

    out.extend_from_slice(&buf[cp..ep]);
}

/// Fast check for already-canonical non-negative integer <= 6 digits (e.g. "0", "30", "123456").
#[inline]
fn is_canonical_small_uint(raw: &[u8]) -> bool {
    if raw.is_empty() || raw.len() > 6 {
        return false;
    }
    if raw.len() == 1 {
        return raw[0].is_ascii_digit();
    }
    if raw[0] < b'1' || raw[0] > b'9' {
        return false;
    }
    raw[1..].iter().all(|b| b.is_ascii_digit())
}

/// Format a VCF float token (parsed as IEEE-754 `f32`, then formatted with `kputd(f as f64)`).
/// Returns `true` on success, `false` if the token cannot be parsed as a float or `.`.
#[inline]
pub fn format_vcf_f32(raw: &[u8], out: &mut Vec<u8>) -> bool {
    if raw == b"." {
        out.push(b'.');
        return true;
    }
    if is_canonical_small_uint(raw) {
        out.extend_from_slice(raw);
        return true;
    }
    let s = match std::str::from_utf8(raw) {
        Ok(s) => s,
        Err(_) => return false,
    };
    let val: f32 = match s.parse::<f32>() {
        Ok(v) => v,
        Err(_) => return false,
    };
    kputd(val as f64, out);
    true
}

/// Format a comma-separated list of VCF floats (used by `Type=Float` INFO tags).
#[inline]
pub fn format_vcf_f32_list(raw: &[u8], out: &mut Vec<u8>) -> bool {
    if !raw.contains(&b',') {
        return format_vcf_f32(raw, out);
    }
    let mut first = true;
    for part in raw.split(|&b| b == b',') {
        if !first {
            out.push(b',');
        }
        first = false;
        if !format_vcf_f32(part, out) {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fmt(s: &str) -> String {
        let mut out = Vec::new();
        assert!(format_vcf_f32(s.as_bytes(), &mut out));
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn test_kputd_vcf_cases() {
        assert_eq!(fmt("."), ".");
        assert_eq!(fmt("25.0"), "25");
        assert_eq!(fmt("30.0"), "30");
        assert_eq!(fmt("21.2"), "21.2");
        assert_eq!(fmt("0.5"), "0.5");
        assert_eq!(fmt("0.5000"), "0.5");
        assert_eq!(fmt("0.5294"), "0.5294");
        assert_eq!(fmt("0.0"), "0");
        assert_eq!(fmt("-0.0"), "-0");
        assert_eq!(fmt("0.0001"), "0.0001");
        assert_eq!(fmt("0.0000999"), "9.99e-05");
        assert_eq!(fmt("999999"), "999999");
        assert_eq!(fmt("1000000"), "1e+06");
        assert_eq!(fmt("0.009999999"), "0.01");
        assert_eq!(fmt("-42.0"), "-42");
    }
}
