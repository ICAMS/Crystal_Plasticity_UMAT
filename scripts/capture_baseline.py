#!/usr/bin/env python3
"""Capture the regression baseline: driver history files for a fixed case matrix.

The baseline records what the code does at a given git ref. It is not a claim
that the numbers are correct (see docs/improvement-plan.md, item T0).

    python3 scripts/capture_baseline.py                 # current working tree
    python3 scripts/capture_baseline.py --ref master    # a git ref, via a temporary worktree
    python3 scripts/capture_baseline.py --out DIR       # write elsewhere

Every case is run with 1 and 4 threads; the outputs must be byte-identical,
otherwise capture fails. Only the 1-thread output is stored.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "tests" / "regression" / "baseline"
THREADS = [1, 4]
POINTS, STEPS = 8, 10

NOTE = ("Baseline of driver output at source_commit: records current behaviour, "
        "not verified correct. Regenerate deliberately when a validated fix "
        "changes results.")

# (strain, steps) per material and load: found by scan as a setting that yields
# plastically for both orientation modes without any cutback (the driver does not
# retry a cut-back increment). Austenite needs smaller increments than the others.
DEFAULT_SETTING = (3e-3, STEPS)
GRID_SETTING = {
    ("austenite", "shearxy"): (6e-3, 40),
    ("austenite", "shearyz"): (6e-3, 40),
    ("austenite", "uz"): (4e-3, 40),
}


def _case(cid, material, load, orientations, strain, steps=STEPS, **extra):
    return {"id": cid, "material": material, "load": load, "strain": strain,
            "dtime": 1.0, "temp": 294.0, "orientations": orientations,
            "order": "natural", "points": POINTS, "steps": steps,
            "file": f"{cid}.csv.gz", **extra}


def _build_cases():
    cases = []
    for material in ("aluminum", "copper", "ferrite", "austenite"):
        for load in ("shearxy", "uz", "shearyz"):
            for orient in ("same", "mixed"):
                strain, steps = GRID_SETTING.get((material, load), DEFAULT_SETTING)
                cases.append(_case(f"grid_{material}_{load}_{orient}",
                                   material, load, orient, strain, steps))
    cases.append(_case("elastic_copper_ux_mixed", "copper", "ux", "mixed", 1e-4,
                       elastic=True))
    cases.append(_case("cutback_ferrite_shearxy_mixed", "ferrite", "shearxy",
                       "mixed", 2e-2, expect_cutbacks=True))
    return cases


CASES = _build_cases()
CASES_BY_ID = {c["id"]: c for c in CASES}


def load_driver(root: Path):
    path = root / "scripts" / "run_fake_umat.py"
    spec = importlib.util.spec_from_file_location(f"fake_umat_{abs(hash(root))}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run_case(root: Path, case: dict, threads: int, work: Path, fc: str = "gfortran") -> str:
    """Build the driver of `root` (cached in `work`) and return the history text."""
    driver = load_driver(root)
    driver.tmpdir = work  # keep compiler module files private
    exe = work / "driver"
    args = argparse.Namespace(
        fc=fc, exe=exe, steps=case["steps"], points=case["points"], threads=threads,
        material=case["material"], load=case["load"], strain=case["strain"],
        dtime=case["dtime"], temp=case["temp"], orientations=case["orientations"],
        order=case["order"], history=work / f"{case['id']}_t{threads}.csv")
    if not exe.exists():
        driver.build(args)
    driver.run(args)
    return args.history.read_text()


def git(*cmd, cwd=ROOT) -> str:
    return subprocess.run(["git", *cmd], cwd=cwd, check=True, text=True,
                          stdout=subprocess.PIPE).stdout.strip()


def compiler_version(fc: str) -> str:
    out = subprocess.run([fc, "--version"], check=True, text=True,
                         stdout=subprocess.PIPE).stdout
    return out.splitlines()[0]


def capture(root: Path, out: Path, ref: str, fc: str, cases: list | None = None) -> None:
    """Write history files and manifest for `cases` (default: all of CASES)."""
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob("*.csv.gz"):
        old.unlink()
    entries = []
    with tempfile.TemporaryDirectory(prefix="cp_capture_") as tmp:
        work = Path(tmp)
        for case in cases or CASES:
            texts = {t: run_case(root, case, t, work, fc) for t in THREADS}
            if len(set(texts.values())) != 1:
                sys.exit(f"{case['id']}: output differs between threads {THREADS}")
            data = gzip.compress(texts[THREADS[0]].encode(), compresslevel=9, mtime=0)
            (out / case["file"]).write_bytes(data)
            entries.append({**case, "sha256": hashlib.sha256(data).hexdigest()})
            print(f"{case['id']}: {len(data) / 1024:.0f} kB")
    manifest = {
        "note": NOTE,
        "source_ref": ref,
        "source_commit": git("rev-parse", "HEAD", cwd=root),
        "source_src_clean": git("status", "--porcelain", "--", "src",
                                "tests/unit/umat_fake_driver.f90", cwd=root) == "",
        "compiler": compiler_version(fc),
        "flags": "-fopenmp -frecursive -ffixed-line-length-132 (no optimisation flag)",
        "threads_checked": THREADS,
        "cases": entries,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ref", help="git ref to capture (default: working tree)")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--fc", default=os.environ.get("FC", "gfortran"))
    args = parser.parse_args()
    if args.ref:
        with tempfile.TemporaryDirectory(prefix="cp_ref_") as tmp:
            tree = Path(tmp) / "tree"
            git("worktree", "add", "--detach", str(tree), args.ref)
            try:
                capture(tree, args.out, args.ref, args.fc)
            finally:
                git("worktree", "remove", "--force", str(tree))
    else:
        capture(ROOT, args.out, "working tree", args.fc)


if __name__ == "__main__":
    main()
