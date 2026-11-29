//! Exact Rust port of HTSlib's `bcf_set_variant_type` and `bcftools view` `-v`/`-V` matching.

pub const VCF_REF: u32 = 0;
pub const VCF_SNP: u32 = 1;
pub const VCF_MNP: u32 = 2;
pub const VCF_INDEL: u32 = 4;
pub const VCF_OTHER: u32 = 8;
pub const VCF_BND: u32 = 16;
pub const VCF_OVERLAP: u32 = 32;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct VtypeFilter {
    pub mask: u32,
    pub include_ref: bool,
}

impl VtypeFilter {
    pub fn is_empty(&self) -> bool {
        self.mask == 0 && !self.include_ref
    }

    pub fn parse_list(spec: &str) -> Result<Self, ()> {
        let mut flt = Self::default();
        let mut count = 0usize;
        for tok in spec.split(',') {
            if tok.is_empty() {
                continue;
            }
            count += 1;
            match tok {
                "snps" | "snp" => flt.mask |= VCF_SNP,
                "mnps" | "mnp" => flt.mask |= VCF_MNP,
                "indels" | "indel" => flt.mask |= VCF_INDEL,
                "other" => flt.mask |= VCF_OTHER,
                "bnd" => flt.mask |= VCF_BND,
                "ref" => flt.include_ref = true,
                "overlap" => flt.mask |= VCF_OVERLAP,
                _ => return Err(()),
            }
        }
        if count == 0 {
            return Err(());
        }
        Ok(flt)
    }

    /// Mirrors `has_vtype(rec, flt)` in `vcfview.c`.
    #[inline]
    pub fn matches(&self, record_var_type: u32) -> bool {
        if self.include_ref && record_var_type == VCF_REF {
            return true;
        }
        if self.mask != 0 && (record_var_type & self.mask) != 0 {
            return true;
        }
        false
    }
}

/// Exact port of HTSlib `bcf_set_variant_type(const char *ref, const char *alt, bcf_variant_t *var)`.
#[inline]
pub fn classify_allele(ref_allele: &[u8], alt_allele: &[u8]) -> u32 {
    if alt_allele.is_empty() {
        return VCF_REF;
    }
    if alt_allele.len() == 1 {
        let a0 = alt_allele[0];
        if a0 == b'*' {
            return VCF_OVERLAP;
        }
        if a0 == b'.' {
            return VCF_REF;
        }
        if ref_allele.len() == 1 {
            if ref_allele[0] == a0 {
                return VCF_REF;
            }
            if a0 == b'X' {
                return VCF_REF;
            }
            return VCF_SNP;
        }
    }

    if alt_allele[0] == b'<' {
        if alt_allele.len() >= 3 && alt_allele[1] == b'X' && alt_allele[2] == b'>' {
            return VCF_REF;
        }
        if alt_allele.len() >= 3 && alt_allele[1] == b'*' && alt_allele[2] == b'>' {
            return VCF_REF;
        }
        if alt_allele.len() >= 9 && &alt_allele[1..] == b"NON_REF>" {
            return VCF_REF;
        }
        return VCF_OTHER;
    }

    if alt_allele[0] == b']' || alt_allele[0] == b'[' || alt_allele[0] == b'.' {
        return VCF_BND;
    }

    // Strip matching prefix (case-insensitive)
    let mut ri = 0usize;
    let mut ai = 0usize;
    let rlen = ref_allele.len();
    let alen = alt_allele.len();
    while ri < rlen
        && ai < alen
        && ref_allele[ri].to_ascii_uppercase() == alt_allele[ai].to_ascii_uppercase()
    {
        ri += 1;
        ai += 1;
    }

    if ai < alen && ri == rlen {
        let last = alt_allele[alen - 1];
        if last == b']' || last == b'[' || last == b'.' {
            return VCF_BND;
        }
        return VCF_INDEL;
    } else if ri < rlen && ai == alen {
        return VCF_INDEL;
    } else if ri == rlen && ai == alen {
        return VCF_REF;
    }

    // Strip matching suffix (case-insensitive)
    let mut re = rlen - 1;
    let mut ae = alen - 1;
    let last_a = alt_allele[ae];
    if last_a == b']' || last_a == b'[' || last_a == b'.' {
        return VCF_BND;
    }
    while re > ri
        && ae > ai
        && ref_allele[re].to_ascii_uppercase() == alt_allele[ae].to_ascii_uppercase()
    {
        re -= 1;
        ae -= 1;
    }

    if ae == ai {
        if re == ri {
            return VCF_SNP;
        }
        if ref_allele[re].to_ascii_uppercase() == alt_allele[ae].to_ascii_uppercase() {
            return VCF_INDEL;
        }
        return VCF_OTHER;
    } else if re == ri {
        if ref_allele[re].to_ascii_uppercase() == alt_allele[ae].to_ascii_uppercase() {
            return VCF_INDEL;
        }
        return VCF_OTHER;
    }

    if (re - ri) == (ae - ai) {
        VCF_MNP
    } else {
        VCF_OTHER
    }
}

/// Bitwise OR of `classify_allele` across all comma-separated ALT alleles.
#[inline]
pub fn classify_record_alleles(ref_allele: &[u8], alt_col: &[u8]) -> u32 {
    if !alt_col.contains(&b',') {
        return classify_allele(ref_allele, alt_col);
    }
    let mut combined = 0u32;
    for alt in alt_col.split(|&b| b == b',') {
        combined |= classify_allele(ref_allele, alt);
    }
    combined
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_variant_types() {
        assert_eq!(classify_record_alleles(b"A", b"G"), VCF_SNP);
        assert_eq!(classify_record_alleles(b"A", b"A"), VCF_REF);
        assert_eq!(classify_record_alleles(b"A", b"."), VCF_REF);
        assert_eq!(classify_record_alleles(b"A", b"*"), VCF_OVERLAP);
        assert_eq!(classify_record_alleles(b"CTA", b"C"), VCF_INDEL);
        assert_eq!(classify_record_alleles(b"C", b"CGT"), VCF_INDEL);
        assert_eq!(classify_record_alleles(b"AC", b"GT"), VCF_MNP);
        assert_eq!(classify_record_alleles(b"AT", b"AC"), VCF_SNP);
        assert_eq!(classify_record_alleles(b"ATG", b"AG"), VCF_INDEL);
        assert_eq!(classify_record_alleles(b"A", b"<DEL>"), VCF_OTHER);
        assert_eq!(classify_record_alleles(b"A", b"<NON_REF>"), VCF_REF);
        assert_eq!(classify_record_alleles(b"A", b"A]chr2:100]"), VCF_BND);
        assert_eq!(classify_record_alleles(b"A", b"[chr2:100[A"), VCF_BND);
        assert_eq!(classify_record_alleles(b"A", b"G,AT"), VCF_SNP | VCF_INDEL);
    }
}
