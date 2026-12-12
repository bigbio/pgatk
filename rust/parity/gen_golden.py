#!/usr/bin/env python3
"""Generate golden outputs from the Python reference implementation."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

PARITY_DIR = Path(__file__).resolve().parent
REPO_ROOT = PARITY_DIR.parent.parent
TOOLS_BIN = PARITY_DIR / "tools" / "bin"
GOLDEN_DIR = PARITY_DIR / "golden"
WORK_ROOT = PARITY_DIR / "work"

sys.path.insert(0, str(PARITY_DIR))
from cases import CASES, Case  # noqa: E402

IGNORE_PATTERNS = (
    "*.db",
    "*.db-journal",
    "*.idx",
    "*.pyc",
    "__pycache__",
    "*_all.bed",
    "*_annotated.vcf",
)


def env_for_run() -> dict[str, str]:
    env = os.environ.copy()
    env["PATH"] = f"{TOOLS_BIN}:{env.get('PATH', '')}"
    env["PYTHONHASHSEED"] = "0"
    env["PGATK_USE_PYTHON"] = "1"
    env["PYTHONPATH"] = str(REPO_ROOT)
    env["PYTHONUNBUFFERED"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env.pop("PYTHONSTARTUP", None)
    return env


def ignored(rel: str, case: Case) -> bool:
    from fnmatch import fnmatch

    parts = Path(rel).parts
    if any(p == "__pycache__" for p in parts):
        return True
    patterns = IGNORE_PATTERNS + case.ignore_globs
    return any(fnmatch(rel, pat) or fnmatch(Path(rel).name, pat) for pat in patterns)


def collect_files(root: Path, case: Case) -> dict[str, bytes]:
    files: dict[str, bytes] = {}
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(root).as_posix()
        if ignored(rel, case):
            continue
        files[rel] = path.read_bytes()
    return files


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def prepare_work(case: Case, root: Path = WORK_ROOT) -> Path:
    work = root / case.name
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    for src_rel, dest_rel in case.copy.items():
        src = REPO_ROOT / src_rel
        if not src.is_file():
            raise FileNotFoundError(f"case {case.name}: missing input {src}")
        dest = work / dest_rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dest)
    return work


def run_case(case: Case) -> dict:
    work = prepare_work(case)
    cmd = [sys.executable, "-m", "pgatk.cli", *case.argv]
    proc = subprocess.run(
        cmd,
        cwd=work,
        env=env_for_run(),
        capture_output=True,
        text=True,
        errors="replace",
        timeout=900,
    )
    files = collect_files(work, case)
    dest = GOLDEN_DIR / case.name
    if dest.exists():
        shutil.rmtree(dest)
    (dest / "files").mkdir(parents=True)
    for rel, data in files.items():
        target = dest / "files" / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)

    manifest = {
        "name": case.name,
        "argv": case.argv,
        "expected_exit": case.expected_exit,
        "stdout_mode": case.stdout_mode,
        "nondeterministic": case.nondeterministic,
        "exit_code": proc.returncode,
        "files": {rel: sha256(data) for rel, data in files.items()},
    }
    (dest / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (dest / "stdout.txt").write_text(proc.stdout)
    (dest / "stderr.txt").write_text(proc.stderr)

    ok = proc.returncode == case.expected_exit
    status = "OK" if ok else f"EXIT {proc.returncode}"
    print(f"[{status:>8}] {case.name}: {len(files)} file(s)")
    if not ok:
        tail = "\n".join(proc.stderr.splitlines()[-15:])
        print(f"           stderr tail:\n{tail}\n")
    return {"name": case.name, "ok": ok, "exit_code": proc.returncode}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", action="append", default=None, help="only these cases")
    args = parser.parse_args()

    selected = [c for c in CASES if args.case is None or c.name in args.case]
    if not selected:
        print("no cases selected", file=sys.stderr)
        return 2

    GOLDEN_DIR.mkdir(parents=True, exist_ok=True)
    results = [run_case(case) for case in selected]
    failures = [r for r in results if not r["ok"]]
    print()
    print(f"{len(results) - len(failures)}/{len(results)} case(s) produced expected exit codes")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
