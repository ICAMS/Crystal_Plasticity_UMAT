"""T2: strict build (-fcheck, floating-point traps) of the fake UMAT driver.

The strict build finds problems the normal build hides. Known defects are
`expectedFailure` tests that name their item in docs/improvement-plan.md;
the fix removes the marker.

The standard materials run the context-based solver (`cal_NRmatrix_ctx`). The
synthetic `austenite_thermal` material (temperature coupling) runs the legacy
solver `cal_NRmatrix`, with a temperature ramp through the 300 K threshold.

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

RUNTIME_ERROR = re.compile(r"Fortran runtime error: (.*)")

MATERIALS = ("aluminum", "copper", "ferrite", "austenite", "austenite_thermal")
LOADS = ("shearxy", "uz")
THREADS = (1, 4)


class StrictRuns(unittest.TestCase):
    """Builds the driver with the strict flags and runs the matrix."""

    longMessage = False   # report our short signature, not a dump of the solver log

    @classmethod
    def setUpClass(cls):
        cls.work = Path(tempfile.mkdtemp(prefix="cp_strict_"))
        cls.addClassCleanup(shutil.rmtree, cls.work, True)
        cls.results = cls.run_matrix("strict", driver.STRICT_FLAGS)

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
                    extra = {}
                    if material == "austenite_thermal":
                        extra = {"temp": 250.0, "temp_end": 600.0}
                    args = SimpleNamespace(**{**base, "threads": threads, "material": material,
                                              "load": load, **extra})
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

    def test_strict_build_is_clean(self):
        """-fcheck=all and FPE traps: no runtime error for any case (C1 fixed)."""
        self.assertEqual(sorted(self.failures(self.results)), [], self.describe(self.results))
        self.assertEqual(self.errors_in(self.results), set())


if __name__ == "__main__":
    unittest.main()
