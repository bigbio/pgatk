#!/usr/bin/env python3
"""Human-scale wall-clock and peak-RSS comparison: Rust pgatk vs legacy Python.

The script does not download data. Point it at a local cDNA/protein FASTA, a
GTF, and optionally a multi-million-record VCF. Each command is run with GNU
time (`/usr/bin/time -v`) so both wall clock and `Maximum resident set size`
are reported. Outputs are hashed so a speed result without identical output is
flagged.

Example:

  python rust/benchmarks/human_scale.py \
    --rust rust/target/release/pgatk \
    --python /path/to/py39/bin/python \
    --python-src /tmp/pgatk-py-base \
    --protein-fasta proteins.fasta \
    --psm-csv psms.csv \
    --threads 8

The legacy Python checkout must be from before the generation commands were
removed, and `PGATK_USE_PYTHON=1` is set so its Click CLI does not dispatch to
the Rust extension.
"""

import argparse
import hashlib
import os
import re
import subprocess  # nosec B404 - fixed benchmark command list, never a shell
import sys
import tempfile
from pathlib import Path

TIME_RE = re.compile(r"Elapsed \(wall clock\).*?: (\d+:\d+\.\d+)")
RSS_RE = re.compile(r"Maximum resident set size \(kbytes\): (\d+)")


def wall_seconds(text):
    match = TIME_RE.search(text)
    if not match:
        return None
    minutes, seconds = match.group(1).split(":")
    return int(minutes) * 60 + float(seconds)


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def measure(cmd, env, cwd=None):
    with tempfile.NamedTemporaryFile(prefix="pgatk-time-", delete=False) as fh:
        time_path = fh.name
    try:
        with open(time_path, "w") as err:
            proc = subprocess.run(  # nosec B603 - fixed argv list, never a shell
                ["/usr/bin/time", "-v", *cmd],
                env=env,
                cwd=cwd,
                stdout=subprocess.DEVNULL,
                stderr=err,
            )
        text = Path(time_path).read_text(errors="replace")
    finally:
        Path(time_path).unlink(missing_ok=True)
    return proc.returncode, wall_seconds(text), int(RSS_RE.search(text).group(1)) if RSS_RE.search(text) else None


def run_pair(name, rust_cmd, py_cmd, py_env, rust_out, py_out, py_cwd):
    rc_r, wall_r, rss_r = measure(rust_cmd, os.environ.copy())
    rc_p, wall_p, rss_p = measure(py_cmd, py_env, cwd=py_cwd)
    same = None
    if rust_out and py_out and Path(rust_out).is_file() and Path(py_out).is_file():
        same = digest(rust_out) == digest(py_out)
    print(
        f"{name:24s} rust: rc={rc_r} wall={wall_r}s rss={rss_r}KB | "
        f"python: rc={rc_p} wall={wall_p}s rss={rss_p}KB | identical={same}"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rust", required=True)
    ap.add_argument("--python", required=True)
    ap.add_argument("--python-src", required=True)
    ap.add_argument("--protein-fasta")
    ap.add_argument("--cdna-fasta")
    ap.add_argument("--gtf")
    ap.add_argument("--psm-csv")
    ap.add_argument("--spectrumai-psms", help="PSM table for spectrumai")
    ap.add_argument("--mzml-dir", help="directory containing the spectrumai mzML files")
    ap.add_argument("--vcf")
    ap.add_argument("--annotated-vcf", help="VCF with a CSQ/vep INFO annotation, for vcf-to-proteindb")
    ap.add_argument("--annotation-field-name", default="vep")
    ap.add_argument("--af-field")
    ap.add_argument("--assembly-report")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument(
        "--work", default=str(Path(tempfile.gettempdir()) / "pgatk-human-bench")
    )
    args = ap.parse_args()

    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    py_env = os.environ.copy()
    py_env["PGATK_USE_PYTHON"] = "1"
    py_env["PYTHONPATH"] = args.python_src
    threads = str(args.threads)

    if args.protein_fasta:
        run_pair(
            "generate-decoy",
            [args.rust, "generate-decoy", "--input_database", args.protein_fasta,
             "--output_database", str(work / "rust_decoy.fa"), "--method", "protein-reverse",
             "--enzyme", "Trypsin"],
            [args.python, "-m", "pgatk.cli", "generate-decoy", "-in", args.protein_fasta,
             "-out", str(work / "py_decoy.fa"), "-m", "protein-reverse", "-e", "Trypsin"],
            py_env, work / "rust_decoy.fa", work / "py_decoy.fa", args.python_src,
        )

    if args.psm_csv and args.protein_fasta:
        run_pair(
            "blast_get_position",
            [args.rust, "blast_get_position", "-i", args.psm_csv,
             "-o", str(work / "rust_blast.tsv"), "-r", args.protein_fasta, "-n", threads],
            [args.python, "-m", "pgatk.cli", "blast_get_position", "-i", args.psm_csv,
             "-o", str(work / "py_blast.tsv"), "-r", args.protein_fasta, "-n", threads],
            py_env, work / "rust_blast.tsv", work / "py_blast.tsv", args.python_src,
        )

    if args.annotated_vcf and args.gtf and args.cdna_fasta:
        af = ["--af_field", args.af_field] if args.af_field else []
        run_pair(
            "vcf-to-proteindb",
            [args.rust, "vcf-to-proteindb", "-v", args.annotated_vcf, "-g", args.gtf,
             "-f", args.cdna_fasta, "-o", str(work / "rust_vcf.fa"),
             "--annotation_field_name", args.annotation_field_name, *af, "-w", threads],
            [args.python, "-m", "pgatk.cli", "vcf-to-proteindb", "-v", args.annotated_vcf,
             "-g", args.gtf, "-f", args.cdna_fasta, "-o", str(work / "py_vcf.fa"),
             "--annotation_field_name", args.annotation_field_name, *af, "-w", threads],
            py_env, work / "rust_vcf.fa", work / "py_vcf.fa", args.python_src,
        )

    if args.spectrumai_psms and args.mzml_dir:
        run_pair(
            "spectrumai",
            [args.rust, "spectrumai", "-p", args.mzml_dir, "-i", args.spectrumai_psms,
             "-o", str(work / "rust_spectrumai.tsv"), "-n", threads],
            [args.python, "-m", "pgatk.cli", "spectrumai", "-p", args.mzml_dir,
             "-i", args.spectrumai_psms, "-o", str(work / "py_spectrumai.tsv"),
             "-n", threads],
            py_env, work / "rust_spectrumai.tsv", work / "py_spectrumai.tsv",
            args.python_src,
        )

    if args.vcf and args.gtf and args.cdna_fasta and args.assembly_report:
        run_pair(
            "clinvar-to-proteindb",
            [args.rust, "clinvar-to-proteindb", "-v", args.vcf, "-g", args.gtf,
             "-f", args.cdna_fasta, "-a", args.assembly_report,
             "-o", str(work / "rust_clinvar.fa"), "-w", threads],
            [args.python, "-m", "pgatk.cli", "clinvar-to-proteindb", "-v", args.vcf,
             "-g", args.gtf, "-f", args.cdna_fasta, "-a", args.assembly_report,
             "-o", str(work / "py_clinvar.fa"), "-w", threads],
            py_env, work / "rust_clinvar.fa", work / "py_clinvar.fa", args.python_src,
        )


if __name__ == "__main__":
    sys.exit(main())
