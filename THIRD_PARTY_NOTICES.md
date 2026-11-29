# Third-Party Notices for AkitaVCF 0.1.0rc1

AkitaVCF 0.1.0rc1 is licensed strictly under the MIT/Expat license with zero GPL, AGPL,
LGPL, or libgsl dependencies.

## Upstream C Codebases

| Component | Version / Pin | Upstream Commit SHA | License |
| :--- | :--- | :--- | :--- |
| `samtools/bcftools` | `1.25` (tag `ff52363d4f3874f41e15680f11fb78cc85e8301d`) | `09795cc2d3f9275e0ac2d0b44d837855b8aceee2` | MIT/Expat (non-GSL election) |
| `samtools/htslib` | `1.25` (tag `c47ecce850186a26ebe540f707c391f19a521da8`) | `20b9f2a85371732a10f4ea285b9708ceb2dd41e2` | MIT/Expat (`cram/`: Modified 3-Clause BSD) |
| `VariantKey` (in bcftools) | bundled in bcftools 1.25 | upstream bundled | MIT |
| `utlist.h` (in bcftools) | bundled in bcftools 1.25 | upstream bundled | BSD |
| `edlib.[ch]` (in bcftools) | bundled in bcftools 1.25 | upstream bundled | MIT |

## Linked System Libraries

| Library | License | Role |
| :--- | :--- | :--- |
| `libdeflate` | MIT | Mandatory fast DEFLATE and CRC32 backend in bundled `htslib-1.25` |
| `zlib` | Zlib License | Standard compression fallback in `htslib-1.25` |
| `bzip2` (`libbz2`) | bzip2 BSD-like License | CRAM compression support in `htslib-1.25` |
| `liblzma` (XZ) | 0BSD / Public Domain | CRAM compression support in `htslib-1.25` |
| `libcurl` | curl License (MIT-like) | Remote HTTP/HTTPS transport in `htslib-1.25` |

`libgsl` and `libgslcblas` are strictly forbidden and verified absent (`0` references)
via `otool -L` on macOS and `ldd` on Linux.

## Rust Cargo Crates (`crates/akitavcf-core`, 12 external crates)

All 12 resolved external crates in `crates/akitavcf-core/Cargo.lock` use permissive
licenses (`MIT`, `Apache-2.0`, or `Unlicense`). Zero GPL, AGPL, LGPL, or MPL crates are used.

| Crate | Version | License | Notes |
| :--- | :--- | :--- | :--- |
| `cc` | `1.12.0` | MIT OR Apache-2.0 | Build-time C compiler helper for `libdeflate-sys` |
| `crossbeam-deque` | `0.8.8` | MIT OR Apache-2.0 | Work-stealing deque for `rayon-core` |
| `crossbeam-epoch` | `0.9.21` | MIT OR Apache-2.0 | Epoch-based reclamation for `crossbeam-deque` |
| `crossbeam-utils` | `0.8.23` | MIT OR Apache-2.0 | Concurrency primitives for `crossbeam` |
| `either` | `1.19.0` | MIT OR Apache-2.0 | Sum type utility for `rayon` |
| `find-msvc-tools` | `0.1.16` | MIT OR Apache-2.0 | Build-time toolchain helper for `cc` |
| `libdeflate-sys` | `1.26.1` | Apache-2.0 | Vendored `libdeflate` C source is MIT-licensed |
| `libdeflater` | `1.26.1` | Apache-2.0 | Safe Rust bindings to `libdeflate` |
| `memchr` | `2.8.3` | Unlicense OR MIT | SIMD byte scanning for VCF lines, tabs, and INFO tags |
| `rayon` | `1.12.0` | MIT OR Apache-2.0 | Data-parallel BGZF and VCF chunk execution |
| `rayon-core` | `1.13.0` | MIT OR Apache-2.0 | Bounded thread-pool runtime for `rayon` |
| `shlex` | `2.0.1` | MIT OR Apache-2.0 | Build-time flag quoting helper for `cc` |
