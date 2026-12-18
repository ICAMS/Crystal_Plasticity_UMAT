"""T2: strict build (-fcheck, floating-point traps) of the fake UMAT driver.

The strict build finds problems the normal build hides. Known defects are
`expectedFailure` tests that name their item in docs/improvement-plan.md;
the fix removes the marker.

Run with: python3 -m unittest discover -s tests/strict -p 'test_*.py' -v
"""
from __future__ import annotations

import importlib.util
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
import subprocess
import unittest

ROOT = Path(__file__).resolve().parents[2]
FC = os.environ.get("FC", "gfortran")

spec = importlib.util.spec_from_file_location("fake_umat", ROOT / "scripts" / "run_fake_umat.py")
driver = importlib.util.module_from_spec(spec)
sys.modules["fake_umat"] = driver
spec.loader.exec_module(driver)

# Known defect C1: matmul result with N_slip (12) columns assigned to a 60-column array.
C1_ERROR = "Array bound mismatch for dimension 2 of array (60/12)"
RUNTIME_ERROR = re.compile(r"Fortran runtime error: (.*)")

MATERIALS = ("aluminum", "copper", "ferrite", "austenite")
LOADS = ("shearxy", "uz")
THREADS = (1, 4)


class StrictRuns(unittest.TestCase):
    """Builds the driver twice (full strict, strict without bounds) and runs the matrix on both."""

    longMessage = False   # report our short signature, not a dump of the solver log

    @classmethod
    def setUpClass(cls):
        cls.work = Path(tempfile.mkdtemp(prefix="cp_strict_"))
        cls.addClassCleanup(shutil.rmtree, cls.work, True)
        cls.full = cls.run_matrix("full", driver.STRICT_FLAGS)
        cls.no_bounds = cls.run_matrix("nobounds", driver.STRICT_FLAGS_NO_BOUNDS)

    @classmethod
    def run_matrix(cls, name, flags):
        folder = cls.work / name
        folder.mkdir()
        driver.tmpdir = folder          # keep compiler module files private
        base = dict(fc=FC, exe=folder / "driver", extra_flags=flags, steps=20, points=8,
                    strain=2e-3, dtime=1.0, temp=294.0, orientations="mixed",
                    order="natural", history=None)
        driver.build(SimpleNamespace(**base, threads=1, material="copper", load="uz"))
        results = {}
        for material in MATERIALS:
            for load in LOADS:
                for threads in THREADS:
                    args = SimpleNamespace(**{**base, "threads": threads,
                                              "material": material, "load": load})
                    try:
                        output = driver.run(args).stdout
                        code = 0
                    except subprocess.CalledProcessError as error:
                        output, code = error.stdout or "", error.returncode
                    results[(material, load, threads)] = (code, output)
        return results

    @staticmethod
    def signature(output):
        """Short description of a failed run: the error or signal and where it happened."""
        text = next(iter(RUNTIME_ERROR.findall(output)), None)
        if text is None:
            signal = re.search(r"Program received signal (\w+)[^\n]*", output)
            text = signal.group(0) if signal else "no error text in output"
        where = re.search(r"at (\S+\.f(?:90)?:\d+)", output)
        return text.strip() + (f" ({where.group(1)})" if where else "")

    @staticmethod
    def failures(results):
        return {key: (code, out) for key, (code, out) in results.items() if code != 0}

    @staticmethod
    def errors_in(results):
        return {m for _, out in results.values() for m in RUNTIME_ERROR.findall(out)}

    def describe(self, results):
        lines = []
        for key, (code, out) in sorted(self.failures(results).items()):
            lines.append(f"{key}: exit {code}: {self.signature(out)}")
        return "\n".join(lines[:8])

    def test_strict_build_without_bounds_check_is_clean(self):
        """Hard check today: FPE traps and the -fcheck options except bounds."""
        self.assertEqual(sorted(self.failures(self.no_bounds)), [], self.describe(self.no_bounds))
        self.assertEqual(self.errors_in(self.no_bounds), set())

    def test_full_strict_build_only_reports_known_defects(self):
        """Stops the C1 expectedFailure from hiding a new, unrelated failure."""
        unexpected = {e for e in self.errors_in(self.full) if C1_ERROR not in e}
        self.assertEqual(unexpected, set(), "new strict-build failure: " + "; ".join(sorted(unexpected)))
        for key, (code, out) in self.failures(self.full).items():
            self.assertIn(C1_ERROR, out, f"{key}: unexpected failure: {self.signature(out)}")

    @unittest.expectedFailure
    def test_full_strict_build_is_clean(self):
        """C1: array shape mismatch in cal_NRmatrix_ctx. Remove the marker when C1 is fixed."""
        self.assertEqual(sorted(self.failures(self.full)), [], self.describe(self.full))


if __name__ == "__main__":
    unittest.main()
