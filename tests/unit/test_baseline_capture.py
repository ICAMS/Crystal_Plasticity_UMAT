"""T0: the committed baseline of driver output from unmodified master.

The baseline records what the code did when it was captured. It does NOT
claim the numbers are physically correct (see docs/improvement-plan.md, T0).

Run with: python3 -m unittest discover -s tests/unit -p 'test_*.py' -v
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import json
import math
import os
import sys
import tempfile
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / "tests" / "regression" / "baseline"
RECORD_LEN = 283  # after the point and step ids: pnewdt, 6 stress, 36 tangent, 240 STATEV


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module   # dataclasses look the module up by name
    spec.loader.exec_module(module)
    return module


capture = load("capture_baseline", ROOT / "scripts" / "capture_baseline.py")
driver = load("fake_umat", ROOT / "scripts" / "run_fake_umat.py")


def read_history(path):
    with gzip.open(path, "rt") as stream:
        return [list(map(float, row)) for row in csv.reader(stream)]


class BaselineMatrix(unittest.TestCase):
    def test_case_matrix_is_the_agreed_one(self):
        cases = capture.CASES
        ids = [c["id"] for c in cases]
        self.assertEqual(len(ids), len(set(ids)), "duplicate case ids")
        regular = [c for c in cases if not c.get("expect_cutbacks")]
        grid = {(c["material"], c["load"], c["orientations"]) for c in regular
                if c["id"].startswith("grid_")}
        self.assertEqual(len(grid), 24)
        self.assertEqual({m for m, _, _ in grid},
                         {"aluminum", "copper", "ferrite", "austenite"})
        self.assertEqual({l for _, l, _ in grid}, {"shearxy", "uz", "shearyz"})
        self.assertEqual({o for _, _, o in grid}, {"same", "mixed"})
        self.assertEqual(sum(1 for c in cases if c.get("expect_cutbacks")), 1)
        self.assertEqual(sum(1 for c in cases if c.get("elastic")), 1)
        self.assertEqual(len(cases), 26)
        for c in cases:
            self.assertEqual(c["order"], "natural", "shuffled order is broken (T3)")
            self.assertEqual(c["points"], 8)
            self.assertIn(c["steps"], (10, 40))


class BaselineFiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = BASELINE / "manifest.json"
        if not path.exists():
            raise AssertionError(f"missing {path}; run scripts/capture_baseline.py")
        cls.manifest = json.loads(path.read_text())

    def test_manifest_documents_provenance(self):
        m = self.manifest
        for key in ("source_ref", "source_commit", "compiler", "flags",
                    "threads_checked", "note", "cases"):
            self.assertIn(key, m)
        self.assertIn("not verified correct", m["note"].lower())
        self.assertEqual(m["threads_checked"], [1, 4])

    def test_manifest_matches_case_matrix(self):
        self.assertEqual([c["id"] for c in self.manifest["cases"]],
                         [c["id"] for c in capture.CASES])
        for stored, expected in zip(self.manifest["cases"], capture.CASES):
            for key, value in expected.items():
                self.assertEqual(stored[key], value, f"{expected['id']}.{key}")

    def test_files_exist_and_hashes_match(self):
        on_disk = {p.name for p in BASELINE.glob("*.csv.gz")}
        self.assertEqual(on_disk, {c["file"] for c in self.manifest["cases"]})
        for c in self.manifest["cases"]:
            digest = hashlib.sha256((BASELINE / c["file"]).read_bytes()).hexdigest()
            self.assertEqual(digest, c["sha256"], c["id"])

    def test_every_case_has_full_finite_history(self):
        for c in self.manifest["cases"]:
            rows = read_history(BASELINE / c["file"])
            self.assertEqual(len(rows), c["points"] * c["steps"], c["id"])
            keys = {(int(r[0]), int(r[1])) for r in rows}
            self.assertEqual(len(keys), len(rows), f"{c['id']}: duplicate records")
            for r in rows:
                self.assertEqual(len(r) - 2, RECORD_LEN, c["id"])
                self.assertTrue(all(map(math.isfinite, r)), f"{c['id']}: nonfinite")

    def test_cutbacks_only_where_labelled(self):
        for c in self.manifest["cases"]:
            cut = sum(1 for r in read_history(BASELINE / c["file"]) if r[2] < 1.0)
            if c.get("expect_cutbacks"):
                self.assertGreater(cut, 0, f"{c['id']}: labelled case has no cutback")
            else:
                self.assertEqual(cut, 0, f"{c['id']}: unexpected cutbacks")

    def test_plasticity_is_exercised(self):
        # SDV167 (equivalent plastic strain) is 0-based column 2+1+6+36+166.
        col = 2 + 1 + 6 + 36 + 166
        for c in self.manifest["cases"]:
            if c.get("expect_cutbacks") or c.get("elastic"):
                continue
            peeq = max(r[col] for r in read_history(BASELINE / c["file"]))
            self.assertGreater(peeq, 0.0, f"{c['id']}: purely elastic, weak baseline")


class BaselineReproducible(unittest.TestCase):
    def test_one_case_regenerates_baseline(self):
        """Spot check: the capture path reproduces a stored file. Bit-identical on the machine
        that made the baseline; other CPUs round the last digits differently, so the same
        tolerance as the regression check applies (see scripts/check_baseline.py)."""
        manifest = json.loads((BASELINE / "manifest.json").read_text())
        case = next(c for c in manifest["cases"] if c["id"] == "grid_copper_shearxy_mixed")
        with tempfile.TemporaryDirectory(prefix="cp_baseline_") as work:
            lines = capture.run_case(ROOT, capture.CASES_BY_ID[case["id"]], threads=4,
                                     work=Path(work), fc=os.environ.get("FC", "gfortran"))
            check = load("check_baseline_for_capture", ROOT / "scripts" / "check_baseline.py")
            stored = gzip.open(BASELINE / case["file"], "rt").read()
            self.assertEqual(check.compare_histories(check.read_history_text(stored),
                                                     check.read_history_text(lines)), [])


if __name__ == "__main__":
    unittest.main()
