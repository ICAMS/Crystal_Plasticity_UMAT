"""T1: regression harness, candidate driver output against the committed baseline.

The baseline records current behaviour, not verified correctness
(docs/improvement-plan.md, T0/T1). A failure here means results moved: either
a bug, or a deliberate change that must regenerate the baseline in the same PR
(python3 scripts/capture_baseline.py).

Run with: python3 -m unittest discover -s tests/unit -p 'test_*.py' -v
"""
from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / "tests" / "regression" / "baseline"
FC = os.environ.get("FC", "gfortran")


def load(name, path):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


check = load("check_baseline", ROOT / "scripts" / "check_baseline.py")


def rows(*records):
    """History rows: [point, step, pnewdt, 6 stress, 36 tangent, 240 STATEV]."""
    return [list(r) for r in records]


def make_row(point=1, step=1, stress=0.0, sdv167=0.0, tangent=0.0, pnewdt=1.0):
    row = [float(point), float(step), pnewdt] + [stress] * 6 + [tangent] * 36 + [0.0] * 240
    row[2 + 1 + 6 + 36 + 166] = sdv167
    return row


SDV1 = 45   # column of SDV1; SDV1-3 are the Euler angles of Fe


def euler_row(phi1, big_phi, phi2):
    row = make_row()
    row[SDV1:SDV1 + 3] = [phi1, big_phi, phi2]
    return row


class EulerAngleGimbalLock(unittest.TestCase):
    """Fe is almost the identity in some loads, so Phi is near 0 and phi1, phi2 are only
    defined through their sum: different CPUs give (pi, Phi, -pi) or (-pi, Phi, pi)."""

    def test_sign_flip_with_phi_near_zero_is_not_a_difference(self):
        ref = rows(euler_row(3.141577405405486, 1.5e-4, -3.141583899693416))
        act = rows(euler_row(-3.1415774054491723, 1.5e-4, 3.1415838997568293))
        self.assertEqual(check.compare_histories(ref, act), [])

    def test_phi_itself_is_still_compared(self):
        ref = rows(euler_row(3.14, 1.5e-4, -3.14))
        act = rows(euler_row(-3.14, 2.5e-4, 3.14))
        self.assertEqual([m.column for m in check.compare_histories(ref, act)], ["SDV2"])

    def test_well_defined_angles_are_still_compared(self):
        ref = rows(euler_row(0.5, 0.8, 1.1))
        act = rows(euler_row(-0.5, 0.8, 1.1))
        self.assertEqual([m.column for m in check.compare_histories(ref, act)], ["SDV1"])

    def test_phi_near_pi_is_also_degenerate(self):
        ref = rows(euler_row(0.5, 3.1414, 1.1))
        act = rows(euler_row(-0.7, 3.1414, 2.0))
        self.assertEqual(check.compare_histories(ref, act), [])


class ToleranceFromEnvironment(unittest.TestCase):
    """CI runs on other CPUs than the machine that made the baseline (libm differs in the
    last digits), so the relative tolerance can be widened with BASELINE_RTOL."""

    def test_default_is_strict_and_override_widens(self):
        import os
        old = os.environ.pop("BASELINE_RTOL", None)
        try:
            self.assertEqual(check.tolerances(), (1e-10, 1e-10))
            os.environ["BASELINE_RTOL"] = "1e-8"
            self.assertEqual(check.tolerances(), (1e-10, 1e-8))
            self.assertTrue(check.close(28.0317792192, 28.0317792157, *check.tolerances()))
        finally:
            os.environ.pop("BASELINE_RTOL", None)
            if old is not None:
                os.environ["BASELINE_RTOL"] = old


class Tolerance(unittest.TestCase):
    def test_within_rule(self):
        # max(1e-10, 1e-10 * max(|ref|, |actual|))
        self.assertTrue(check.close(0.0, 0.9e-10))
        self.assertFalse(check.close(0.0, 1.1e-10))
        self.assertTrue(check.close(1e6, 1e6 + 0.9e-4))
        self.assertFalse(check.close(1e6, 1e6 + 1.1e-4))

    def test_symmetric_and_rejects_nonfinite(self):
        self.assertEqual(check.close(3.0, 3.0 + 1e-9), check.close(3.0 + 1e-9, 3.0))
        self.assertFalse(check.close(1.0, float("nan")))
        self.assertFalse(check.close(float("inf"), float("inf")))


class Compare(unittest.TestCase):
    def test_identical_histories_match(self):
        a = [make_row(1, 1, 5.0), make_row(1, 2, 6.0)]
        self.assertEqual(check.compare_histories(a, [r[:] for r in a]), [])

    def test_round_off_is_accepted(self):
        a = [make_row(stress=100.0)]
        b = [make_row(stress=100.0 + 5e-9)]
        self.assertEqual(check.compare_histories(a, b), [])

    def test_change_is_located_and_named(self):
        a = [make_row(1, 1), make_row(2, 1, stress=3.0)]
        b = [r[:] for r in a]
        b[1][3 + 3] = 3.001                      # s11 is column 3; s12 is column 6
        b[1][2 + 1 + 6 + 7] = 1.0                # tangent entry (2,2)
        b[0][2 + 1 + 6 + 36 + 166] = 0.5         # SDV167 of point 1
        found = {(m.point, m.step, m.column) for m in check.compare_histories(a, b)}
        self.assertIn((2, 1, "s12"), found)
        self.assertIn((2, 1, "ddsdde(2,2)"), found)
        self.assertIn((1, 1, "SDV167"), found)
        self.assertEqual(len(found), 3)

    def test_structure_differences_are_failures(self):
        a = [make_row(1, 1), make_row(1, 2)]
        self.assertTrue(check.compare_histories(a, a[:1]))
        swapped = [a[1], a[0]]
        self.assertTrue(check.compare_histories(a, swapped))
        short = [r[:-1] for r in a]
        self.assertTrue(check.compare_histories(a, short))

    def test_nan_is_a_failure(self):
        a = [make_row()]
        b = [make_row()]
        b[0][5] = float("nan")
        self.assertTrue(check.compare_histories(a, b))


class AgainstCommittedBaseline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.work = Path(tempfile.mkdtemp(prefix="cp_regression_"))
        cls.addClassCleanup(shutil.rmtree, cls.work, True)

    def test_candidate_reproduces_baseline(self):
        """The real regression test: every case, 1 and 4 threads, within tolerance."""
        report = check.check_against_baseline(ROOT, BASELINE, self.work, fc=FC)
        self.assertEqual(report.cases_run, 26 * 2)
        self.assertTrue(report.ok, report.format())

    def test_report_names_case_point_step_column_on_change(self):
        # A baseline with one value moved must fail, and the report must say where.
        bad = self.work / "perturbed"
        shutil.copytree(BASELINE, bad)
        target = bad / "grid_copper_shearxy_mixed.csv.gz"
        with gzip.open(target, "rt") as stream:
            lines = stream.read().splitlines()
        fields = lines[12].split(",")
        fields[3] = f"{float(fields[3]) * (1 + 1e-6):.17E}"      # s11
        lines[12] = ",".join(fields)
        target.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode(), mtime=0))
        manifest = json.loads((bad / "manifest.json").read_text())
        for c in manifest["cases"]:
            if c["id"] == "grid_copper_shearxy_mixed":
                import hashlib
                c["sha256"] = hashlib.sha256(target.read_bytes()).hexdigest()
        (bad / "manifest.json").write_text(json.dumps(manifest))
        report = check.check_against_baseline(
            ROOT, bad, self.work, fc=FC, only=["grid_copper_shearxy_mixed"], threads=(1,))
        self.assertFalse(report.ok)
        text = report.format()
        self.assertIn("grid_copper_shearxy_mixed", text)
        self.assertIn("s11", text)
        self.assertIn("point 2", text)    # record 13 of 10 steps per point: point 2, step 3
        self.assertIn("step 3", text)

    def test_corrupted_baseline_file_is_reported(self):
        bad = self.work / "corrupt"
        shutil.copytree(BASELINE, bad)
        target = bad / "grid_copper_shearxy_mixed.csv.gz"
        target.write_bytes(target.read_bytes()[:-20])
        report = check.check_against_baseline(
            ROOT, bad, self.work, fc=FC, only=["grid_copper_shearxy_mixed"], threads=(1,))
        self.assertFalse(report.ok)
        self.assertIn("baseline", report.format().lower())

    def test_compiler_difference_is_noted_when_results_move(self):
        bad = self.work / "othercompiler"
        shutil.copytree(BASELINE, bad)
        manifest = json.loads((bad / "manifest.json").read_text())
        manifest["compiler"] = "GNU Fortran (imaginary) 99.0"
        (bad / "manifest.json").write_text(json.dumps(manifest))
        report = check.check_against_baseline(
            ROOT, bad, self.work, fc=FC, only=["grid_copper_shearxy_mixed"], threads=(1,))
        self.assertTrue(report.ok)
        self.assertTrue(any("compiler" in n.lower() for n in report.notes), report.notes)


class AgainstGitRef(unittest.TestCase):
    def test_head_matches_itself(self):
        """Base-ref mode (for physics-neutral PRs): build a ref, run, compare."""
        with tempfile.TemporaryDirectory(prefix="cp_ref_compare_") as work:
            report = check.check_against_ref(ROOT, "HEAD", Path(work), fc=FC,
                                             only=["grid_copper_shearxy_mixed"])
            self.assertTrue(report.ok, report.format())
            self.assertEqual(report.cases_run, 2)   # 1 case x (1, 4) threads
            self.assertEqual(report.compared, ["grid_copper_shearxy_mixed"])


class CommandLine(unittest.TestCase):
    def test_exit_status_follows_result(self):
        script = ROOT / "scripts" / "check_baseline.py"
        ok = subprocess.run(["python3", str(script), "--only", "elastic_copper_ux_mixed",
                             "--threads", "1"], cwd=ROOT, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        self.assertEqual(ok.returncode, 0, ok.stdout)
        self.assertIn("elastic_copper_ux_mixed", ok.stdout)
        bad = subprocess.run(["python3", str(script), "--only", "no_such_case"],
                             cwd=ROOT, text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT)
        self.assertNotEqual(bad.returncode, 0)


if __name__ == "__main__":
    unittest.main()
