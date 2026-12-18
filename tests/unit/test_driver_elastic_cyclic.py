"""T4: analytic elastic checks, cyclic loading and temperature ramp of the fake driver.

Expected values come from the stiffness constants the driver passes in PROPS
(independent of the UMAT) and from the load schedule defined in this file.

Run with: python3 -m unittest discover -s tests/unit -p 'test_*.py' -v
"""
from __future__ import annotations

import csv
import importlib.util
import math
import os
import shutil
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[2]
FC = os.environ.get("FC", "gfortran")

spec = importlib.util.spec_from_file_location("fake_umat_t4", ROOT / "scripts" / "run_fake_umat.py")
driver = importlib.util.module_from_spec(spec)
sys.modules["fake_umat_t4"] = driver
spec.loader.exec_module(driver)

# (C11, C12, C44) in MPa as passed in PROPS by the driver.
STIFFNESS = {
    "aluminum": (247000.0, 147000.0, 125000.0),
    "copper": (247000.0, 147000.0, 125000.0),
    "ferrite": (247000.0, 147000.0, 125000.0),
    "austenite": (256500.0, 111100.0, 77200.0),
}
# Thermal austenite: austenite plus Qact and slopes (c11, c12, c44, Adir, crss0) per kelvin.
THERMAL_C11_REF, THERMAL_C11_SLOPE = 256500.0, 10.0

# Column indices of a history row: point, step, pnewdt, s11 s22 s33 s12 s13 s23, tangent, STATEV.
PNEWDT, STRESS, TANGENT, STATEV = 2, 3, 9, 45
PEEQ = STATEV + 166           # SDV167


def tangent(row):
    """Abaqus DDSDDE as a 6x6 list of lists (the history stores it column-major)."""
    return [[row[TANGENT + j * 6 + i] for j in range(6)] for i in range(6)]


def triangle(phase):
    """Independent definition of the cyclic schedule: 0 -> +1 -> -1 -> 0 per cycle."""
    f = phase - math.floor(phase)
    if f < 0.25:
        return 4 * f
    if f < 0.75:
        return 2 - 4 * f
    return 4 * f - 4


class DriverCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.work = Path(tempfile.mkdtemp(prefix="cp_t4_"))
        cls.addClassCleanup(shutil.rmtree, cls.work, True)
        driver.tmpdir = cls.work
        cls.exe = cls.work / "driver"
        cls.counter = 0
        driver.build(cls.args())

    @classmethod
    def args(cls, **changes):
        base = dict(fc=FC, exe=cls.exe, steps=2, points=1, threads=1, material="copper",
                    load="ux", strain=1e-6, dtime=1.0, temp=294.0, orientations="same",
                    order="natural", cycles=0.0, temp_end=None, history=None)
        return SimpleNamespace(**(base | changes))

    def history(self, **changes):
        type(self).counter += 1
        path = self.work / f"h{self.counter}.csv"
        driver.run(self.args(history=path, **changes))
        with path.open() as stream:
            return [list(map(float, row)) for row in csv.reader(stream)]


class ElasticResponse(DriverCase):
    EPS = 1e-6

    def assert_close(self, actual, expected, scale, msg):
        for i, (a, e) in enumerate(zip(actual, expected)):
            self.assertLessEqual(abs(a - e), 1e-5 * scale, f"{msg} component {i}: {a} vs {e}")

    def test_uniaxial_strain_gives_c11_and_c12(self):
        for material, (c11, c12, _) in STIFFNESS.items():
            for axis, load in enumerate(("ux", "uy", "uz")):
                with self.subTest(material=material, load=load):
                    row = self.history(material=material, load=load, strain=self.EPS)[-1]
                    expected = [c12 * self.EPS] * 3 + [0.0] * 3
                    expected[axis] = c11 * self.EPS
                    self.assert_close(row[STRESS:STRESS + 6], expected, c11 * self.EPS, "stress")

    def test_shear_gives_c44(self):
        for material, (c11, _, c44) in STIFFNESS.items():
            for index, load in ((3, "shearxy"), (4, "shearxz"), (5, "shearyz")):
                with self.subTest(material=material, load=load):
                    row = self.history(material=material, load=load, strain=self.EPS)[-1]
                    expected = [0.0] * 6
                    expected[index] = c44 * self.EPS
                    self.assert_close(row[STRESS:STRESS + 6], expected, c11 * self.EPS, "stress")

    def test_tangent_is_the_stiffness_matrix_and_symmetric(self):
        for material, (c11, c12, c44) in STIFFNESS.items():
            with self.subTest(material=material):
                d = tangent(self.history(material=material, load="shearxy")[-1])
                for i in range(6):
                    for j in range(6):
                        if i < 3 and j < 3:
                            expected = c11 if i == j else c12
                        else:
                            expected = c44 if i == j and i >= 3 else 0.0
                        self.assertLessEqual(abs(d[i][j] - expected), 1e-5 * c11, f"D[{i}][{j}]")
                        self.assertLessEqual(abs(d[i][j] - d[j][i]), 1e-6 * c11, f"asymmetry {i}{j}")

    def test_tangent_is_symmetric_for_every_orientation(self):
        for material in STIFFNESS:
            rows = self.history(material=material, load="shearxy", points=6,
                                orientations="mixed", steps=2)
            for row in rows:
                d = tangent(row)
                scale = max(abs(v) for line in d for v in line)
                worst = max(abs(d[i][j] - d[j][i]) for i in range(6) for j in range(6))
                self.assertLessEqual(worst, 1e-6 * scale, f"{material} point {int(row[0])}")

    def test_bulk_response_is_independent_of_crystal_orientation(self):
        # sigma_ii = (C11 + 2 C12) * eps for hydrostatic strain, and for the trace under
        # uniaxial strain, whatever the orientation (cubic bulk modulus is invariant).
        for material, (c11, c12, _) in STIFFNESS.items():
            bulk3 = c11 + 2 * c12
            for load, expected_trace in (("dilation", 3 * bulk3 * self.EPS), ("ux", bulk3 * self.EPS)):
                with self.subTest(material=material, load=load):
                    rows = [r for r in self.history(material=material, load=load, points=6,
                                                    orientations="mixed", steps=2) if r[1] == 2]
                    self.assertEqual(len(rows), 6)
                    for row in rows:
                        trace = sum(row[STRESS:STRESS + 3])
                        self.assertLessEqual(abs(trace - expected_trace), 1e-5 * bulk3 * self.EPS * 3,
                                             f"point {int(row[0])}")
                        if load == "dilation":
                            shear = max(abs(v) for v in row[STRESS + 3:STRESS + 6])
                            self.assertLessEqual(shear, 1e-5 * c11 * self.EPS, "dilation must not shear")

    def test_tangent_block_sum_is_orientation_invariant(self):
        # sum of the 3x3 normal block = 3 (C11 + 2 C12) for every orientation.
        for material, (c11, c12, _) in STIFFNESS.items():
            rows = self.history(material=material, load="shearxy", points=6, orientations="mixed", steps=2)
            for row in rows:
                d = tangent(row)
                total = sum(d[i][j] for i in range(3) for j in range(3))
                self.assertLessEqual(abs(total - 3 * (c11 + 2 * c12)), 1e-5 * c11,
                                     f"{material} point {int(row[0])}")


class CyclicLoading(DriverCase):
    def test_elastic_cycle_follows_the_schedule_and_returns_to_zero(self):
        amplitude, steps, cycles = 1e-6, 16, 2
        for material, (c11, _, c44) in STIFFNESS.items():
            with self.subTest(material=material):
                rows = self.history(material=material, load="shearxy", strain=amplitude,
                                    steps=steps, cycles=float(cycles))
                self.assertEqual(len(rows), steps)
                for k, row in enumerate(rows, start=1):
                    expected = c44 * amplitude * triangle(cycles * k / steps)
                    self.assertLessEqual(abs(row[STRESS + 3] - expected), 1e-5 * c11 * amplitude,
                                         f"step {k}")
                self.assertLessEqual(abs(rows[-1][STRESS + 3]), 1e-5 * c11 * amplitude)
                s12 = [r[STRESS + 3] for r in rows]
                self.assertGreater(max(s12), 0.9 * c44 * amplitude)
                self.assertLess(min(s12), -0.9 * c44 * amplitude)

    def test_uniaxial_cycle_reverses_stress(self):
        rows = self.history(material="copper", load="uz", strain=1e-6, steps=8, cycles=1.0)
        s33 = [r[STRESS + 2] for r in rows]
        self.assertGreater(s33[1], 0.0)      # step 2: phase 0.25, +amplitude
        self.assertLess(s33[5], 0.0)         # step 6: phase 0.75, -amplitude
        self.assertLessEqual(abs(s33[-1]), 1e-5 * 247000.0 * 1e-6)

    def test_zero_cycles_is_the_monotonic_load(self):
        mono = self.history(material="copper", load="shearxy", strain=2e-3, steps=10)
        explicit = self.history(material="copper", load="shearxy", strain=2e-3, steps=10, cycles=0.0)
        self.assertEqual(mono, explicit)
        self.assertGreater(mono[-1][STRESS + 3], mono[0][STRESS + 3])

    def test_plastic_reversal_completes_without_cutback(self):
        settings = {"aluminum": (3e-3, 40), "copper": (3e-3, 40), "ferrite": (3e-3, 40)}
        for material, (amplitude, steps) in settings.items():
            for orientations in ("same", "mixed"):
                with self.subTest(material=material, orientations=orientations):
                    rows = self.history(material=material, load="shearxy", strain=amplitude,
                                        steps=steps, cycles=2.0, points=6, orientations=orientations)
                    self.assertEqual(len(rows), 6 * steps)
                    for row in rows:
                        self.assertTrue(all(map(math.isfinite, row)), f"nonfinite at {row[:2]}")
                        self.assertGreaterEqual(row[PNEWDT], 1.0, f"cutback at {row[:2]}")
                    for point in range(1, 7):
                        mine = [r for r in rows if r[0] == point]
                        s12 = [r[STRESS + 3] for r in mine]
                        self.assertGreater(max(s12), 0.0)
                        self.assertLess(min(s12), 0.0, "stress must reverse sign")
                        peeq = [r[PEEQ] for r in mine]
                        self.assertGreater(peeq[-1], 0.0, "cycle must be plastic")
                        self.assertTrue(all(b >= a - 1e-15 for a, b in zip(peeq, peeq[1:])),
                                        "equivalent plastic strain must never decrease")


class TemperatureRamp(DriverCase):
    def test_ramp_does_not_change_a_temperature_independent_material(self):
        cold = self.history(material="copper", load="shearxy", strain=3e-3, steps=10)
        ramp = self.history(material="copper", load="shearxy", strain=3e-3, steps=10,
                            temp=294.0, temp_end=800.0)
        self.assertEqual(cold, ramp)

    def test_tangent_follows_the_start_of_increment_temperature(self):
        t0, t1, steps = 294.0, 700.0, 20
        rows = self.history(material="austenite_thermal", load="uz", strain=1e-6, steps=steps,
                            temp=t0, temp_end=t1)
        self.assertEqual(len(rows), steps)
        seen_hot = seen_cold = False
        for k, row in enumerate(rows, start=1):
            start_temp = t0 + (t1 - t0) * (k - 1) / steps
            expected = THERMAL_C11_REF - (THERMAL_C11_SLOPE * start_temp if start_temp > 300.0 else 0.0)
            seen_hot |= start_temp > 300.0
            seen_cold |= start_temp <= 300.0
            self.assertLessEqual(abs(tangent(row)[2][2] - expected), 1e-5 * THERMAL_C11_REF,
                                 f"step {k}, start temperature {start_temp}")
        self.assertTrue(seen_hot and seen_cold, "ramp must cross the 300 K threshold")

    def test_isothermal_thermal_material_tangent(self):
        for temp in (294.0, 400.0, 600.0):
            row = self.history(material="austenite_thermal", load="uz", strain=1e-6, temp=temp)[-1]
            expected = THERMAL_C11_REF - (THERMAL_C11_SLOPE * temp if temp > 300.0 else 0.0)
            self.assertLessEqual(abs(tangent(row)[2][2] - expected), 1e-5 * THERMAL_C11_REF, temp)

    @unittest.expectedFailure
    def test_elastic_stress_follows_temperature_dependent_moduli(self):
        """C5 / K2: the stress ignores the temperature-dependent moduli that the tangent uses."""
        eps = 1e-6
        row = self.history(material="austenite_thermal", load="uz", strain=eps, temp=600.0)[-1]
        expected = (THERMAL_C11_REF - THERMAL_C11_SLOPE * 600.0) * eps
        self.assertLessEqual(abs(row[STRESS + 2] - expected), 1e-5 * THERMAL_C11_REF * eps)


if __name__ == "__main__":
    unittest.main()
