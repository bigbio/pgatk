#!/usr/bin/env python3
"""Validate `export-fasta` from the protein variation graph against the Python
flat-FASTA goldens for every graph-capable generator."""

from __future__ import annotations

import argparse
import json
import shutil
# The harness runs the fixed Rust binary built from this repository; no shell.
import subprocess  # nosec B404
import sys
from pathlib import Path

PARITY_DIR = Path(__file__).resolve().parent
REPO_ROOT = PARITY_DIR.parent.parent
GOLDEN_DIR = PARITY_DIR / "golden"
WORK_ROOT = PARITY_DIR / "work-graph"

sys.path.insert(0, str(PARITY_DIR))
from cases import CASES, Case  # noqa: E402
from common import collect_files, env_for_run, prepare_work  # noqa: E402

OUTPUTS = {
    "vcf_to_proteindb": "vcf_to_proteindb.fa",
    "clinvar": "clinvar.fa",
    "cbioportal_grch37": "cbio37.fa",
    "cbioportal_grch38": "cbio38.fa",
    "cosmic": "cosmic.fa",
}


def run_case(case: Case, binary: Path, keep_work: bool) -> list[str]:
    problems: list[str] = []
    golden = GOLDEN_DIR / case.name / "files" / OUTPUTS[case.name]
    if not golden.is_file():
        return [f"missing golden FASTA for {case.name}: {golden}"]
    work = prepare_work(case, WORK_ROOT)
    argv = list(case.argv)
    # The output path already exists in argv for all of these commands.
    argv.extend(["--graph-out", "graph"])
    # Fixed argv from the case table; no shell.
    proc = subprocess.run(  # nosec B603
        [str(binary), *argv],
        cwd=work,
        env=env_for_run(),
        capture_output=True,
        text=True,
        errors="replace",
        timeout=900,
    )
    if proc.returncode != 0:
        return [f"graph build failed with exit {proc.returncode}:\n{proc.stderr[-2000:]}"]

    exported = work / "exported.fa"
    # Fixed argv from the case table; no shell.
    proc = subprocess.run(  # nosec B603
        [str(binary), "export-fasta", "--graph", "graph", "--output", str(exported)],
        cwd=work,
        env=env_for_run(),
        capture_output=True,
        text=True,
        errors="replace",
        timeout=900,
    )
    if proc.returncode != 0:
        return [f"export-fasta failed with exit {proc.returncode}:\n{proc.stderr[-2000:]}"]

    expected = golden.read_bytes()
    actual = exported.read_bytes()
    if expected != actual:
        problems.append(
            f"exported FASTA differs from Python golden: expected {len(expected)} bytes, got {len(actual)} bytes"
        )

    # The normal output files (including split FASTAs) must be unchanged by
    # enabling --graph-out, so compare them to the flat parity manifest too.
    manifest = json.loads((GOLDEN_DIR / case.name / "manifest.json").read_text())
    actual_files = {
        rel: data
        for rel, data in collect_files(work, case).items()
        if not rel.startswith("graph/") and rel != "exported.fa"
    }
    expected_files = manifest["files"]
    for rel in sorted(set(expected_files) - set(actual_files)):
        problems.append(f"missing normal output: {rel}")
    for rel in sorted(set(actual_files) - set(expected_files)):
        problems.append(f"unexpected normal output: {rel}")
    for rel in sorted(set(expected_files) & set(actual_files)):
        if (GOLDEN_DIR / case.name / "files" / rel).read_bytes() != actual_files[rel]:
            problems.append(f"normal output differs: {rel}")

    graph = work / "graph"
    for name in (
        "proteins.parquet",
        "alterations.parquet",
        "origins.parquet",
        "samples.parquet",
        "carriers.parquet",
        "sites.parquet",
        "metadata.json",
    ):
        if not (graph / name).is_file():
            problems.append(f"missing graph file {name}")

    if not problems and not keep_work:
        shutil.rmtree(work, ignore_errors=True)
    return problems


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", default=str(REPO_ROOT / "rust" / "target" / "debug" / "pgatk"))
    parser.add_argument("--case", action="append", default=None)
    parser.add_argument("--keep-work", action="store_true")
    args = parser.parse_args()

    binary = Path(args.binary).resolve()
    if not binary.is_file():
        print(f"binary not found: {binary}", file=sys.stderr)
        return 2

    selected = [
        case
        for case in CASES
        if case.name in OUTPUTS and (args.case is None or case.name in args.case)
    ]
    failed = 0
    for case in selected:
        problems = run_case(case, binary, args.keep_work)
        if problems:
            failed += 1
            print(f"[FAIL] {case.name}")
            for problem in problems:
                print("   " + problem.replace("\n", "\n   "))
        else:
            print(f"[ OK ] {case.name} (graph -> FASTA export)")
    print()
    print(f"{len(selected) - failed}/{len(selected)} graph-export case(s) matched")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
