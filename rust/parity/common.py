"""Shared helpers for the frozen-golden parity suite."""

from __future__ import annotations

import os
import shutil
from pathlib import Path

from cases import Case

PARITY_DIR = Path(__file__).resolve().parent
REPO_ROOT = PARITY_DIR.parent.parent
GOLDEN_DIR = PARITY_DIR / "golden"
WORK_ROOT = PARITY_DIR / "work"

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
    env["PYTHONHASHSEED"] = "0"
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
