#!/usr/bin/env python3
"""Compare the Rust implementation against Python-generated golden outputs."""

from __future__ import annotations

import argparse
import difflib
import json
import shutil
# The harness runs the fixed Rust binary built from this repository; no shell.
import subprocess  # nosec B404
import sys
from pathlib import Path

PARITY_DIR = Path(__file__).resolve().parent
REPO_ROOT = PARITY_DIR.parent.parent
TOOLS_BIN = PARITY_DIR / "tools" / "bin"
GOLDEN_DIR = PARITY_DIR / "golden"
WORK_ROOT = PARITY_DIR / "work-rs"

sys.path.insert(0, str(PARITY_DIR))
from cases import CASES, Case  # noqa: E402
from common import collect_files, env_for_run, prepare_work  # noqa: E402


def first_diff(expected: bytes, actual: bytes) -> str:
    limit = min(len(expected), len(actual))
    for i in range(limit):
        if expected[i] != actual[i]:
            start = max(0, i - 40)
            return (
                f"first difference at byte {i}\n"
                f"  expected: {expected[start:i + 80]!r}\n"
                f"  actual  : {actual[start:i + 80]!r}"
            )
    if len(expected) != len(actual):
        return f"length differs: expected {len(expected)}, actual {len(actual)}"
    return ""


def text_diff(rel: str, expected: bytes, actual: bytes) -> str:
    try:
        e = expected.decode("utf-8").splitlines(keepends=True)
        a = actual.decode("utf-8").splitlines(keepends=True)
    except UnicodeDecodeError:
        return first_diff(expected, actual)
    diff = list(difflib.unified_diff(e, a, fromfile=f"golden/{rel}", tofile=f"rust/{rel}", n=2))
    return "".join(diff) or first_diff(expected, actual)


def compare_case(case: Case, binary: Path, keep_work: bool) -> list[str]:
    problems: list[str] = []
    golden = GOLDEN_DIR / case.name
    if not (golden / "manifest.json").is_file():
        return [f"missing golden for {case.name}; see rust/parity/ORACLE.md"]
    manifest = json.loads((golden / "manifest.json").read_text())
    expected_files = manifest["files"]

    work = prepare_work(case, WORK_ROOT)

    # Fixed argv from the case table; no shell.
    proc = subprocess.run(  # nosec B603
        [str(binary), *case.argv],
        cwd=work,
        env=env_for_run(),
        capture_output=True,
        text=True,
        errors="replace",
        timeout=900,
    )

    if proc.returncode != manifest["exit_code"]:
        problems.append(f"exit code: expected {manifest['exit_code']}, got {proc.returncode}")

    mode = manifest.get("stdout_mode", "exact")
    if mode == "exact":
        expected_stdout = (golden / "stdout.txt").read_text()
        if proc.stdout != expected_stdout:
            problems.append("stdout differs:\n" + text_diff("stdout", expected_stdout.encode(), proc.stdout.encode()))
    elif mode == "multiset":
        expected_lines = sorted((golden / "stdout.txt").read_text().splitlines())
        actual_lines = sorted(proc.stdout.splitlines())
        if expected_lines != actual_lines:
            problems.append("stdout multiset differs")

    actual_files = collect_files(work, case)
    for rel in sorted(set(expected_files) - set(actual_files)):
        problems.append(f"missing file: {rel}")
    for rel in sorted(set(actual_files) - set(expected_files)):
        problems.append(f"unexpected file: {rel}")
    for rel in sorted(set(expected_files) & set(actual_files)):
        expected = (golden / "files" / rel).read_bytes()
        actual = actual_files[rel]
        if expected != actual:
            problems.append(f"file differs: {rel}\n" + text_diff(rel, expected, actual))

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

    selected = [c for c in CASES if args.case is None or c.name in args.case]
    failed = 0
    for case in selected:
        problems = compare_case(case, binary, args.keep_work)
        if problems:
            failed += 1
            print(f"[FAIL] {case.name}")
            for p in problems:
                print("   " + p.replace("\n", "\n   "))
        else:
            print(f"[ OK ] {case.name}")
    print()
    print(f"{len(selected) - failed}/{len(selected)} case(s) matched")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
