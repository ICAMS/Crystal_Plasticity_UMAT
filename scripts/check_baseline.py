#!/usr/bin/env python3
"""Compare driver output against the regression baseline (item T1).

    python3 scripts/check_baseline.py                    # working tree vs committed baseline
    python3 scripts/check_baseline.py --only CASE ...    # selected cases
    python3 scripts/check_baseline.py --ref origin/master
                                                         # working tree vs a freshly built git ref

The baseline records what the code did when it was captured; it is not a claim
of correctness. Comparison rule: |a - b| <= max(1e-10, 1e-10 * max(|a|, |b|)).
The tolerances can be widened with BASELINE_ATOL and BASELINE_RTOL (CI sets 1e-8 for the
relative one: other CPUs round the last digits differently). SDV1 and SDV3 (Euler angles of
Fe) are not compared where Phi (SDV2) is near 0 or pi, because there only phi1 + phi2 is defined.
Exit status is 0 when everything matches, 1 on any difference, 2 on bad usage.

The base-ref mode is for physics-neutral pull requests (refactors, speed-ups). A
pull request that changes results on purpose regenerates the committed baseline
with scripts/capture_baseline.py instead.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import os
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BASELINE = ROOT / "tests" / "regression" / "baseline"
ATOL = RTOL = 1e-10
SDV1_COLUMN = 45          # SDV1-3: Euler angles (phi1, Phi, phi2) of Fe
GIMBAL_SIN_PHI = 1e-2     # below this |sin Phi| phi1 and phi2 are not individually defined
MAX_LISTED = 10


def _load_capture():
    spec = importlib.util.spec_from_file_location("capture_baseline", ROOT / "scripts" / "capture_baseline.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


capture = _load_capture()


def tolerances() -> tuple:
    """(absolute, relative) tolerance; 1e-10 each unless BASELINE_ATOL / BASELINE_RTOL are set."""
    return (float(os.environ.get("BASELINE_ATOL", ATOL)), float(os.environ.get("BASELINE_RTOL", RTOL)))


def close(ref: float, actual: float, atol: float = ATOL, rtol: float = RTOL) -> bool:
    if not (math.isfinite(ref) and math.isfinite(actual)):
        return False
    return abs(ref - actual) <= max(atol, rtol * max(abs(ref), abs(actual)))


def euler_degenerate(row: list) -> bool:
    return abs(math.sin(row[SDV1_COLUMN + 1])) < GIMBAL_SIN_PHI


def column_name(index: int) -> str:
    """Name of a history column: 0 point, 1 step, 2 pnewdt, 3-8 stress, 9-44 tangent, 45- STATEV."""
    if index == 0:
        return "point"
    if index == 1:
        return "step"
    if index == 2:
        return "pnewdt"
    if index < 9:
        return ("s11", "s22", "s33", "s12", "s13", "s23")[index - 3]
    if index < 45:
        j, i = divmod(index - 9, 6)
        return f"ddsdde({i + 1},{j + 1})"
    return f"SDV{index - 45 + 1}"


@dataclass
class Mismatch:
    point: int
    step: int
    column: str
    ref: float
    actual: float

    @property
    def abs_diff(self) -> float:
        return abs(self.ref - self.actual)


def compare_histories(ref: list, actual: list) -> list[Mismatch]:
    """Mismatches between two histories (lists of rows of floats); empty means equal."""
    if len(ref) != len(actual):
        return [Mismatch(0, 0, f"record count {len(ref)} vs {len(actual)}", math.nan, math.nan)]
    found = []
    atol, rtol = tolerances()
    for r, a in zip(ref, actual):
        point, step = int(r[0]), int(r[1])
        if len(r) != len(a):
            found.append(Mismatch(point, step, f"row length {len(r)} vs {len(a)}", math.nan, math.nan))
            continue
        if (r[0], r[1]) != (a[0], a[1]):
            found.append(Mismatch(point, step, f"record id ({int(a[0])},{int(a[1])})", math.nan, math.nan))
            continue
        skip = ()
        if len(r) > SDV1_COLUMN + 2 and (euler_degenerate(r) or euler_degenerate(a)):
            skip = (SDV1_COLUMN, SDV1_COLUMN + 2)
        for index in range(2, len(r)):
            if index in skip:
                continue
            if not close(r[index], a[index], atol, rtol):
                found.append(Mismatch(point, step, column_name(index), r[index], a[index]))
    return found


@dataclass
class Report:
    cases_run: int = 0
    compared: list = field(default_factory=list)   # case ids, in order
    failures: list = field(default_factory=list)   # (case id, threads, [Mismatch] or str)
    notes: list = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.failures

    def format(self) -> str:
        lines = [f"{self.cases_run} runs compared, {len(self.failures)} differ."]
        if self.compared:
            lines.append("cases: " + ", ".join(self.compared))
        lines += [f"note: {n}" for n in self.notes]
        for case, threads, detail in self.failures:
            if isinstance(detail, str):
                lines.append(f"FAIL {case} ({threads} thread(s)): {detail}")
                continue
            worst = max((m.abs_diff for m in detail if math.isfinite(m.abs_diff)), default=math.nan)
            lines.append(f"FAIL {case} ({threads} thread(s)): {len(detail)} values differ, "
                         f"max abs difference {worst:.3e}")
            for m in detail[:MAX_LISTED]:
                lines.append(f"    point {m.point} step {m.step} {m.column}: "
                             f"baseline {m.ref!r} candidate {m.actual!r}")
            if len(detail) > MAX_LISTED:
                lines.append(f"    ... and {len(detail) - MAX_LISTED} more")
        if self.failures:
            lines.append("If this change is intended and validated, regenerate the baseline with "
                         "scripts/capture_baseline.py in the same pull request.")
        return "\n".join(lines)


def read_history_text(text: str) -> list:
    return [list(map(float, row)) for row in csv.reader(text.splitlines())]


def _select(cases: list, only) -> list:
    if not only:
        return cases
    known = {c["id"] for c in cases}
    unknown = [i for i in only if i not in known]
    if unknown:
        raise KeyError(f"unknown case id(s): {', '.join(unknown)}")
    return [c for c in cases if c["id"] in only]


def check_against_baseline(root: Path, baseline: Path, work: Path, fc: str = "gfortran",
                           only=None, threads=(1, 4)) -> Report:
    """Run the cases listed in `baseline`/manifest.json with the driver of `root`."""
    report = Report()
    manifest = json.loads((baseline / "manifest.json").read_text())
    current = capture.compiler_version(fc)
    if current != manifest["compiler"]:
        report.notes.append(f"compiler differs from the baseline ({current!r} vs "
                            f"{manifest['compiler']!r}); small differences may be compiler-related")
    work = work / f"run_{abs(hash(str(root)))}"
    work.mkdir(parents=True, exist_ok=True)
    for case in _select(manifest["cases"], only):
        path = baseline / case["file"]
        try:
            data = path.read_bytes()
            if hashlib.sha256(data).hexdigest() != case["sha256"]:
                raise ValueError("sha256 differs from the manifest")
            ref = read_history_text(gzip.decompress(data).decode())
        except (OSError, ValueError, EOFError, gzip.BadGzipFile) as error:
            report.failures.append((case["id"], "-", f"baseline file unusable: {error}"))
            continue
        report.compared.append(case["id"])
        for t in threads:
            report.cases_run += 1
            actual = read_history_text(capture.run_case(root, case, t, work, fc))
            mismatches = compare_histories(ref, actual)
            if mismatches:
                report.failures.append((case["id"], t, mismatches))
    return report


def check_against_ref(root: Path, ref: str, work: Path, fc: str = "gfortran", only=None,
                      threads=(1, 4)) -> Report:
    """Build and run git `ref` as the baseline, then compare the working tree against it."""
    cases = _select(capture.CASES, only)
    out = work / "ref_baseline"
    tree = work / "ref_tree"
    capture.git("worktree", "add", "--detach", str(tree), ref, cwd=root)
    try:
        capture.capture(tree, out, ref, fc, cases)
    finally:
        capture.git("worktree", "remove", "--force", str(tree), cwd=root)
    return check_against_baseline(root, out, work, fc=fc, threads=threads)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--baseline", type=Path, default=DEFAULT_BASELINE)
    parser.add_argument("--ref", help="compare against a freshly built git ref instead")
    parser.add_argument("--only", nargs="+", metavar="CASE")
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 4])
    parser.add_argument("--fc", default=os.environ.get("FC", "gfortran"))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="cp_check_") as tmp:
        try:
            if args.ref:
                report = check_against_ref(ROOT, args.ref, Path(tmp), args.fc, args.only, tuple(args.threads))
            else:
                report = check_against_baseline(ROOT, args.baseline, Path(tmp), args.fc, args.only,
                                                tuple(args.threads))
        except KeyError as error:
            print(error.args[0], file=sys.stderr)
            return 2
    print(report.format())
    if report.ok:
        print("OK: " + ("candidate equals the baseline within tolerance"
                        if not args.ref else f"candidate equals {args.ref} within tolerance"))
    return 0 if report.ok else 1


if __name__ == "__main__":
    sys.exit(main())
