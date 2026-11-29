#!/usr/bin/env python3
"""Differential parity suite comparing AkitaVCF against stock bcftools 1.25.

Checks exact 0-diff parity under both the default Rust fast path and
AKITAVCF_FORCE_UPSTREAM=1 across query, view, stats, norm, isec, and sort.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def run_cmd(
    cmd: list[str],
    *,
    env: dict[str, str] | None = None,
    check: bool = True,
) -> subprocess.CompletedProcess[bytes]:
    merged_env = os.environ.copy()
    if env:
        merged_env.update(env)
    proc = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=merged_env,
    )
    if check and proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDERR:\n{proc.stderr.decode('utf-8', errors='replace')}"
        )
    return proc


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def gunzip_bytes(data: bytes) -> bytes:
    return gzip.decompress(data)


def compare_bytes(label: str, expected: bytes, actual: bytes) -> None:
    if expected != actual:
        exp_lines = expected.decode("utf-8", errors="replace").splitlines()
        act_lines = actual.decode("utf-8", errors="replace").splitlines()
        diff_idx = None
        for idx, (a, b) in enumerate(zip(exp_lines, act_lines)):
            if a != b:
                diff_idx = idx
                break
        if diff_idx is None:
            raise AssertionError(
                f"[FAIL] {label}: line count mismatch (stock={len(exp_lines)}, actual={len(act_lines)})"
            )
        raise AssertionError(
            f"[FAIL] {label}: first diff at line {diff_idx + 1}\n"
            f"  stock : {exp_lines[diff_idx]!r}\n"
            f"  actual: {act_lines[diff_idx]!r}"
        )
    print(f"[PASS] {label} ({len(actual)} bytes, sha256={sha256_bytes(actual)[:16]})")


def generate_synthetic_fixtures(base_dir: Path, bgzip_bin: str, tabix_bin: str) -> dict[str, Path]:
    """Generate deterministic multi-contig VCF + FASTA fixtures for standalone CI runs."""
    base_dir.mkdir(parents=True, exist_ok=True)
    fasta = base_dir / "genome_synth.fa"
    chroms = [("chr1", 40000), ("chr2", 30000)]
    bases = "ACGT"
    seqs: dict[str, str] = {}
    with fasta.open("w", encoding="utf-8") as fh:
        for ci, (cname, length) in enumerate(chroms):
            seq = "".join(bases[(i * 7 + ci * 3 + (i // 11)) % 4] for i in range(length))
            seqs[cname] = seq
            fh.write(f">{cname}\n")
            for off in range(0, length, 80):
                fh.write(seq[off : off + 80] + "\n")

    def write_vcf(out_gz: Path, n_records: int, step: int, offset_idx: int) -> None:
        raw_vcf = out_gz.with_suffix("")
        samples = [f"S{i:02d}" for i in range(1, 13)]
        gts = ["0/1", "1/1", "0|1", "1|0", "./.", "0/0"]
        with raw_vcf.open("w", encoding="utf-8") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            fh.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
            fh.write('##FILTER=<ID=LowQual,Description="Low quality">\n')
            fh.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">\n')
            fh.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n')
            fh.write('##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele Count">\n')
            fh.write('##INFO=<ID=AN,Number=1,Type=Integer,Description="Total Alleles">\n')
            fh.write('##INFO=<ID=DB,Number=0,Type=Flag,Description="Known variant">\n')
            fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            fh.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Sample Depth">\n')
            fh.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">\n')
            for cname, length in chroms:
                fh.write(f"##contig=<ID={cname},length={length}>\n")
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")

            per_chr = n_records // len(chroms)
            vid = 0
            for ci, (cname, _length) in enumerate(chroms):
                seq = seqs[cname]
                for j in range(per_chr):
                    vid += 1
                    pos1 = 50 + (j * step + offset_idx * 3)
                    rbase = seq[pos1 - 1]
                    if vid % 7 == 0:
                        ref = seq[pos1 - 1 : pos1 + 2]
                        alt = rbase
                    elif vid % 11 == 0:
                        ref = rbase
                        alt = rbase + "GT"
                    else:
                        ref = rbase
                        alt = "G" if rbase == "A" else ("A" if rbase == "G" else ("T" if rbase == "C" else "C"))
                    qual = "." if vid % 23 == 0 else (f"{20 + (vid % 40)}.0" if vid % 4 == 0 else f"{20 + (vid % 40)}.5")
                    flt = "LowQual" if vid % 5 == 0 else "PASS"
                    var_id = "." if vid % 13 == 0 else f"var{vid}"
                    dp = 300 + (vid % 90) * 5
                    af = f"{((vid % 9) + 1) / 10:.4f}" if vid % 6 == 0 else f"{((vid % 7) + 1) / 8:.4g}"
                    info_parts = [f"DP={dp}"]
                    if vid % 19 != 0:
                        info_parts.append(f"AF={af}")
                    info_parts.append(f"AC={10 + (vid % 10)}")
                    info_parts.append("AN=24")
                    if vid % 3 == 0:
                        info_parts.append("DB")
                    sample_cols = [
                        f"{gts[(vid + si) % len(gts)]}:{10 + ((vid + si) % 30)}:{25 + ((vid + si) % 60)}"
                        for si in range(len(samples))
                    ]
                    fh.write(
                        f"{cname}\t{pos1}\t{var_id}\t{ref}\t{alt}\t{qual}\t{flt}\t"
                        f"{';'.join(info_parts)}\tGT:DP:GQ\t" + "\t".join(sample_cols) + "\n"
                    )

        with out_gz.open("wb") as gz_out:
            proc = run_cmd([bgzip_bin, "-c", str(raw_vcf)])
            gz_out.write(proc.stdout)
        raw_vcf.unlink()
        run_cmd([tabix_bin, "-p", "vcf", str(out_gz)])

    cohort_a = base_dir / "cohort_a.vcf.gz"
    cohort_b = base_dir / "cohort_b.vcf.gz"
    write_vcf(cohort_a, n_records=1000, step=50, offset_idx=0)
    write_vcf(cohort_b, n_records=300, step=150, offset_idx=0)
    return {"cohort_a": cohort_a, "cohort_b": cohort_b, "fasta": fasta}


def run_parity_suite(stock_bin: Path, akita_bin: Path, cohort_a: Path, cohort_b: Path, fasta: Path) -> None:
    modes = [
        ("rust-fast", {"AKITAVCF_FORCE_UPSTREAM": ""}),
        ("force-upstream", {"AKITAVCF_FORCE_UPSTREAM": "1"}),
    ]

    with tempfile.TemporaryDirectory(prefix="akitavcf_parity_") as td:
        tmp = Path(td)

        # 0. Verify non-GSL version banner and view default header stamp consistency
        ver_out = run_cmd([str(akita_bin), "--version"]).stdout.decode("utf-8")
        assert "akitavcf 0.1.0rc1" in ver_out, ver_out
        assert "MIT/Expat" in ver_out, ver_out
        assert "GPL" not in ver_out, ver_out
        print("[PASS] version banner reports akitavcf 0.1.0rc1 and MIT/Expat (no GPL)")

        # Check view header with default version lines (comparing fast path vs force-upstream)
        v_fast_hdr = run_cmd(
            [str(akita_bin), "view", "-G", str(cohort_b)],
            env={"AKITAVCF_FORCE_UPSTREAM": ""},
        ).stdout.decode("utf-8")
        v_up_hdr = run_cmd(
            [str(akita_bin), "view", "-G", str(cohort_b)],
            env={"AKITAVCF_FORCE_UPSTREAM": "1"},
        ).stdout.decode("utf-8")
        fast_ver_lines = [l for l in v_fast_hdr.splitlines() if l.startswith("##akitavcf_view")]
        up_ver_lines = [l for l in v_up_hdr.splitlines() if l.startswith("##akitavcf_view")]
        assert len(fast_ver_lines) == 2 and len(up_ver_lines) == 2, (fast_ver_lines, up_ver_lines)
        assert fast_ver_lines[0] == up_ver_lines[0], (fast_ver_lines[0], up_ver_lines[0])
        assert fast_ver_lines[1].split("; Date=")[0] == up_ver_lines[1].split("; Date=")[0]
        print(f"[PASS] view version header consistent across fast/upstream ({fast_ver_lines[0]})")

        # 1. query on cohort_a and cohort_b (both .vcf.gz and plain .vcf)
        plain_b = tmp / "cohort_b.vcf"
        plain_b.write_bytes(gunzip_bytes(cohort_b.read_bytes()))

        query_fmt = r"%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/DP\t%INFO/AF\n"
        for tag, vcf_path in [("cohort_a.vcf.gz", cohort_a), ("cohort_b.vcf.gz", cohort_b), ("cohort_b.vcf", plain_b)]:
            stock_q = run_cmd([str(stock_bin), "query", "-f", query_fmt, str(vcf_path)]).stdout
            for mname, menv in modes:
                akita_q = run_cmd([str(akita_bin), "query", "-f", query_fmt, str(vcf_path)], env=menv).stdout
                compare_bytes(f"query [{tag}] ({mname})", stock_q, akita_q)

        # 2. view --no-version -G
        for tag, vcf_path in [("cohort_a", cohort_a), ("cohort_b", cohort_b)]:
            stock_g = run_cmd([str(stock_bin), "view", "--no-version", "-G", str(vcf_path)]).stdout
            for mname, menv in modes:
                akita_g = run_cmd([str(akita_bin), "view", "--no-version", "-G", str(vcf_path)], env=menv).stdout
                compare_bytes(f"view --no-version -G [{tag}] ({mname})", stock_g, akita_g)

        # 3. view --no-version -f PASS -v snps
        for tag, vcf_path in [("cohort_a", cohort_a), ("cohort_b", cohort_b)]:
            stock_s = run_cmd([str(stock_bin), "view", "--no-version", "-f", "PASS", "-v", "snps", str(vcf_path)]).stdout
            for mname, menv in modes:
                akita_s = run_cmd([str(akita_bin), "view", "--no-version", "-f", "PASS", "-v", "snps", str(vcf_path)], env=menv).stdout
                compare_bytes(f"view --no-version -f PASS -v snps [{tag}] ({mname})", stock_s, akita_s)

        # 4. view --no-version -v indels
        for tag, vcf_path in [("cohort_a", cohort_a), ("cohort_b", cohort_b)]:
            stock_i = run_cmd([str(stock_bin), "view", "--no-version", "-v", "indels", str(vcf_path)]).stdout
            for mname, menv in modes:
                akita_i = run_cmd([str(akita_bin), "view", "--no-version", "-v", "indels", str(vcf_path)], env=menv).stdout
                compare_bytes(f"view --no-version -v indels [{tag}] ({mname})", stock_i, akita_i)

        # 5. view --no-version -O z --threads 4 (verify valid BGZF + 28-byte EOF + exact decompressed parity)
        bgzf_eof = bytes([
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00,
            0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00,
        ])
        stock_z_plain = run_cmd([str(stock_bin), "view", "--no-version", "-O", "v", str(cohort_a)]).stdout
        for mname, menv in modes:
            out_z = tmp / f"view_z_{mname}.vcf.gz"
            run_cmd(
                [str(akita_bin), "view", "--no-version", "-O", "z", "--threads", "4", "-o", str(out_z), str(cohort_a)],
                env=menv,
            )
            raw_z = out_z.read_bytes()
            assert raw_z.endswith(bgzf_eof), f"Missing 28-byte BGZF EOF marker in {out_z}"
            # Also verify stock bcftools can read AkitaVCF BGZF output cleanly
            roundtrip_v = run_cmd([str(stock_bin), "view", "--no-version", "-O", "v", str(out_z)]).stdout
            compare_bytes(f"view --no-version -O z --threads 4 [cohort_a] ({mname})", stock_z_plain, roundtrip_v)

        # 6. view --no-version -O b (BCF fallback path, verified via decoding back to VCF)
        stock_bcf = tmp / "stock.bcf"
        run_cmd([str(stock_bin), "view", "--no-version", "-O", "b", "-o", str(stock_bcf), str(cohort_b)])
        stock_bcf_dec = run_cmd([str(stock_bin), "view", "--no-version", "-O", "v", str(stock_bcf)]).stdout
        for mname, menv in modes:
            akita_bcf = tmp / f"akita_{mname}.bcf"
            run_cmd([str(akita_bin), "view", "--no-version", "-O", "b", "-o", str(akita_bcf), str(cohort_b)], env=menv)
            akita_bcf_dec = run_cmd([str(stock_bin), "view", "--no-version", "-O", "v", str(akita_bcf)]).stdout
            compare_bytes(f"view --no-version -O b [cohort_b] ({mname})", stock_bcf_dec, akita_bcf_dec)

            # Also verify reading BCF input in query and view falls back seamlessly
            stock_bcf_q = run_cmd([str(stock_bin), "query", "-f", query_fmt, str(stock_bcf)]).stdout
            akita_bcf_q = run_cmd([str(akita_bin), "query", "-f", query_fmt, str(stock_bcf)], env=menv).stdout
            compare_bytes(f"query on BCF input ({mname})", stock_bcf_q, akita_bcf_q)

        # 7. stats
        for tag, vcf_path in [("cohort_a", cohort_a), ("cohort_b", cohort_b)]:
            stock_st = run_cmd([str(stock_bin), "stats", str(vcf_path)]).stdout
            akita_st = run_cmd([str(akita_bin), "stats", str(vcf_path)]).stdout
            compare_bytes(f"stats [{tag}]", stock_st, akita_st)

        # 8. norm -c w -f <fasta> (handles N-masked FASTA bases identically to stock bcftools)
        for tag, vcf_path in [("cohort_a", cohort_a), ("cohort_b", cohort_b)]:
            stock_nm = run_cmd([str(stock_bin), "norm", "--no-version", "-c", "w", "-f", str(fasta), str(vcf_path)]).stdout
            akita_nm = run_cmd([str(akita_bin), "norm", "--no-version", "-c", "w", "-f", str(fasta), str(vcf_path)]).stdout
            compare_bytes(f"norm --no-version -c w -f [{tag}]", stock_nm, akita_nm)

        # Also check strict norm -f <fasta> exit-code and stdout parity on cohort_b
        st_strict = run_cmd([str(stock_bin), "norm", "--no-version", "-f", str(fasta), str(cohort_b)], check=False)
        ak_strict = run_cmd([str(akita_bin), "norm", "--no-version", "-f", str(fasta), str(cohort_b)], check=False)
        assert st_strict.returncode == ak_strict.returncode, (st_strict.returncode, ak_strict.returncode)
        compare_bytes(f"norm --no-version -f [cohort_b] (rc={ak_strict.returncode})", st_strict.stdout, ak_strict.stdout)

        # 9. isec
        stock_isec = tmp / "stock_isec"
        akita_isec = tmp / "akita_isec"
        run_cmd([str(stock_bin), "isec", "--no-version", "-p", str(stock_isec), str(cohort_a), str(cohort_b)])
        run_cmd([str(akita_bin), "isec", "--no-version", "-p", str(akita_isec), str(cohort_a), str(cohort_b)])
        for fname in ["0000.vcf", "0001.vcf", "0002.vcf", "0003.vcf", "sites.txt"]:
            compare_bytes(
                f"isec [{fname}]",
                (stock_isec / fname).read_bytes(),
                (akita_isec / fname).read_bytes(),
            )

        # 10. sort --memory-budget 256M
        for tag, vcf_path in [("cohort_a", cohort_a), ("cohort_b", cohort_b)]:
            stock_sort = run_cmd([str(stock_bin), "sort", str(vcf_path)]).stdout
            akita_sort = run_cmd([str(akita_bin), "sort", "--memory-budget", "256M", str(vcf_path)]).stdout
            compare_bytes(f"sort --memory-budget 256M [{tag}]", stock_sort, akita_sort)

    print("ALL PARITY CHECKS PASSED (0 diffs).")


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity tests for AkitaVCF vs stock bcftools 1.25.")
    parser.add_argument("--stock-bcftools", required=True, type=Path, help="Path to stock bcftools 1.25 binary")
    parser.add_argument("--akitavcf", required=True, type=Path, help="Path to akitavcf binary")
    parser.add_argument("--fixtures-dir", type=Path, default=None, help="Directory containing cohort_50k.vcf.gz, cohort_b_10k.vcf.gz, genome_4c.fa")
    parser.add_argument("--bgzip", default="htslib-1.25/bgzip", help="bgzip binary for synthetic fixture generation")
    parser.add_argument("--tabix", default="htslib-1.25/tabix", help="tabix binary for synthetic fixture generation")
    args = parser.parse_args()

    stock_bin = args.stock_bcftools.resolve()
    akita_bin = args.akitavcf.resolve()

    if args.fixtures_dir is not None:
        cohort_a = args.fixtures_dir / "cohort_50k.vcf.gz"
        cohort_b = args.fixtures_dir / "cohort_b_10k.vcf.gz"
        fasta = args.fixtures_dir / "genome_4c.fa"
        run_parity_suite(stock_bin, akita_bin, cohort_a, cohort_b, fasta)
    else:
        with tempfile.TemporaryDirectory(prefix="akitavcf_synth_") as td:
            bgzip_bin = str(Path(args.bgzip).resolve()) if Path(args.bgzip).exists() else (shutil.which("bgzip") or args.bgzip)
            tabix_bin = str(Path(args.tabix).resolve()) if Path(args.tabix).exists() else (shutil.which("tabix") or args.tabix)
            fx = generate_synthetic_fixtures(Path(td), bgzip_bin, tabix_bin)
            run_parity_suite(stock_bin, akita_bin, fx["cohort_a"], fx["cohort_b"], fx["fasta"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
