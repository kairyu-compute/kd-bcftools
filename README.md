# AkitaVCF 0.1.0rc1

AkitaVCF is a strict non-GSL, MIT/Expat-licensed, `libdeflate` and Rust-accelerated
optimized flavor of `samtools/bcftools 1.25` and `samtools/htslib 1.25`.

## Key capabilities

- **Full upstream compatibility**: Every non-GSL `bcftools 1.25` subcommand (`query`,
  `view`, `stats`, `norm`, `isec`, `sort`, `merge`, `concat`, `annotate`, `call`,
  `mpileup`, `consensus`, `csq`, `index`, and more) is compiled directly from pinned
  `bcftools 1.25` + `htslib 1.25`.
- **Strict non-GSL MIT/Expat enforcement**: `USE_GPL` and `libgsl` linkage are blocked
  at build time and verified absent (`0` references) via `otool -L` / `ldd`.
- **Mandatory `libdeflate` + `-O3`**: Bundled `htslib-1.25` is configured with
  `--with-libdeflate` and `-O3` optimization.
- **Rust static library fast path (`crates/akitavcf-core`)**: Linked via C-ABI FFI into
  `akitavcf` with parallel `libdeflater` BGZF decompression/compression and zero-copy
  `memchr` VCF scanning that skips sample genotype unpacking when not needed:
  - `akitavcf query` for site-level format strings (`%CHROM`, `%POS`, `%ID`, `%REF`,
    `%ALT`, `%QUAL`, `%FILTER`, `%INFO/<TAG>`, `\t`, `\n` on `.vcf` and `.vcf.gz`).
  - `akitavcf view` for site filtering and genotype dropping (`-H`, `-G`, `-f`, `-v`/`-V`,
    `-k`/`-n`, `-m`/`-M`, `-O v`/`-O z`, `--no-version`, `--threads`).
  - Any BCF binary input, `-i`/`-e` expression, region/target query, sample subsetting,
    or unhandled option returns `-2` and runs unmodified upstream `bcftools 1.25`.
  - Set `AKITAVCF_FORCE_UPSTREAM=1` to bypass the Rust fast path at any time.
- **Advisory memory budget on sort**: `akitavcf sort --memory-budget <SIZE>` translates a
  total memory budget (for example `256M`, `1G`, `512MiB`) into a safe `--max-mem` cap.

## Build and test

```bash
./scripts/build_akitavcf.sh
cargo test --release --manifest-path crates/akitavcf-core/Cargo.toml
```

See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for license
details.
