#!/usr/bin/env python3
"""Compare the Python CLI running through the PyO3 bridge against the Python
goldens. This exercises the default Python CLI dispatch through
`pgatk_python.run_command`.

The file outputs must match the same golden files used by the flat-Rust parity
suite; this proves the binding path is not a separate implementation.
"""

from __future__ import annotations

import argparse
import json
import shutil
# The harness runs the fixed Python CLI entry point; no shell.
import subprocess  # nosec B404
import sys
from pathlib import Path

PARITY_DIR = Path(__file__).resolve().parent
REPO_ROOT = PARITY_DIR.parent.parent
GOLDEN_DIR = PARITY_DIR / "golden"
WORK_ROOT = PARITY_DIR / "work-bridge"

sys.path.insert(0, str(PARITY_DIR))
from cases import CASES, Case  # noqa: E402
from common import collect_files, env_for_run, prepare_work  # noqa: E402

ALLOWED = {
    "vcf-to-proteindb",
    "clinvar-to-proteindb",
    "cbioportal-to-proteindb",
    "cosmic-to-proteindb",
    "dnaseq-to-proteindb",
    "threeframe-translation",
    "ensembl-check",
    "generate-decoy",
    "digest-mutant-protein",
    "map-peptide2genome",
    "blast_get_position",
    "export-fasta",
}


def run_case(case: Case, keep_work: bool) -> list[str]:
    problems: list[str] = []
    golden = GOLDEN_DIR / case.name
    if not (golden / "manifest.json").is_file():
        return [f"missing golden for {case.name}"]
    manifest = json.loads((golden / "manifest.json").read_text())

    work = prepare_work(case, WORK_ROOT)
    env = env_for_run()
    # Fixed argv from the case table; no shell.
    proc = subprocess.run(  # nosec B603
        [sys.executable, "-m", "pgatk.cli", *case.argv],
        cwd=work,
        env=env,
        capture_output=True,
        text=True,
        errors="replace",
        timeout=900,
    )
    if proc.returncode != manifest["exit_code"]:
        problems.append(
            f"exit code: expected {manifest['exit_code']}, got {proc.returncode}"
        )
    if manifest.get("stdout_mode", "exact") == "exact":
        expected_stdout = (golden / "stdout.txt").read_text()
        if proc.stdout != expected_stdout:
            problems.append("stdout differs")
    elif manifest.get("stdout_mode") == "multiset":
        if sorted(proc.stdout.splitlines()) != sorted(
            (golden / "stdout.txt").read_text().splitlines()
        ):
            problems.append("stdout multiset differs")

    expected_files = manifest["files"]
    actual_files = collect_files(work, case)
    for rel in sorted(set(expected_files) - set(actual_files)):
        problems.append(f"missing file: {rel}")
    for rel in sorted(set(actual_files) - set(expected_files)):
        problems.append(f"unexpected file: {rel}")
    for rel in sorted(set(expected_files) & set(actual_files)):
        expected = (golden / "files" / rel).read_bytes()
        actual = actual_files[rel]
        if expected != actual:
            problems.append(f"file differs: {rel}")

    if not problems and not keep_work:
        shutil.rmtree(work, ignore_errors=True)
    return problems


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", action="append", default=None)
    parser.add_argument("--keep-work", action="store_true")
    args = parser.parse_args()

    selected = [
        case
        for case in CASES
        if case.argv[0] in ALLOWED and (args.case is None or case.name in args.case)
    ]
    failed = 0
    for case in selected:
        problems = run_case(case, args.keep_work)
        if problems:
            failed += 1
            print(f"[FAIL] {case.name}")
            for problem in problems:
                print("   " + problem)
        else:
            print(f"[ OK ] {case.name}")
    print()
    print(f"{len(selected) - failed}/{len(selected)} bridge case(s) matched")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
