//! C-ABI FFI entrypoints linking `akitavcf-core` into AkitaVCF (`bcftools 1.25` flavor).
//!
//! Return convention:
//! - `0`: fast path completed successfully.
//! - `-2`: input or flags require fallback to unmodified upstream `bcftools 1.25`.
//! - `> 0`: runtime I/O or parse error after output began.

pub mod bgzf;
pub mod kputd;
pub mod query;
pub mod stream;
pub mod vcf_header;
pub mod view;
pub mod vtype;

use std::ffi::{c_char, c_int, CStr};
use std::panic::catch_unwind;
use stream::FALLBACK_UPSTREAM;

fn force_upstream_enabled() -> bool {
    match std::env::var("AKITAVCF_FORCE_UPSTREAM") {
        Ok(v) => {
            let trimmed = v.trim();
            !trimmed.is_empty() && trimmed != "0"
        }
        Err(_) => false,
    }
}

unsafe fn collect_argv(argc: c_int, argv: *const *const c_char) -> Option<Vec<String>> {
    if argc <= 0 || argv.is_null() {
        return None;
    }
    let slice = std::slice::from_raw_parts(argv, argc as usize);
    let mut out = Vec::with_capacity(slice.len());
    for &ptr in slice {
        if ptr.is_null() {
            return None;
        }
        let s = CStr::from_ptr(ptr).to_str().ok()?;
        out.push(s.to_string());
    }
    Some(out)
}

#[no_mangle]
pub extern "C" fn akitavcf_rust_query_fast(argc: c_int, argv: *const *const c_char) -> c_int {
    if force_upstream_enabled() {
        return FALLBACK_UPSTREAM;
    }
    let args = match unsafe { collect_argv(argc, argv) } {
        Some(a) => a,
        None => return FALLBACK_UPSTREAM,
    };
    match catch_unwind(|| query::run_query_fast(&args)) {
        Ok(rc) => rc,
        Err(_) => FALLBACK_UPSTREAM,
    }
}

#[no_mangle]
pub extern "C" fn akitavcf_rust_view_fast(argc: c_int, argv: *const *const c_char) -> c_int {
    if force_upstream_enabled() {
        return FALLBACK_UPSTREAM;
    }
    let args = match unsafe { collect_argv(argc, argv) } {
        Some(a) => a,
        None => return FALLBACK_UPSTREAM,
    };
    match catch_unwind(|| view::run_view_fast(&args)) {
        Ok(rc) => rc,
        Err(_) => FALLBACK_UPSTREAM,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CString;

    #[test]
    fn test_ffi_fallback_on_unsupported() {
        let c_args = [
            CString::new("view").unwrap(),
            CString::new("-O").unwrap(),
            CString::new("b").unwrap(),
            CString::new("nonexistent.vcf.gz").unwrap(),
        ];
        let ptrs: Vec<*const c_char> = c_args.iter().map(|s| s.as_ptr()).collect();
        let rc = akitavcf_rust_view_fast(ptrs.len() as c_int, ptrs.as_ptr());
        assert_eq!(rc, FALLBACK_UPSTREAM);
    }
}
