"""T3: defects of the fake UMAT driver (docs/improvement-plan.md, item T3).

Run with: python3 -m unittest discover -s tests/unit -p 'test_*.py' -v
"""
from __future__ import annotations

import os
import resource
import subprocess
import tempfile
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]
UNIT = ROOT / "tests" / "unit"
FC = os.environ.get("FC", "gfortran")
FFLAGS = ["-fopenmp", "-frecursive", "-ffixed-line-length-132"]


def compile_(args, cwd=ROOT):
    subprocess.run([FC, *args], cwd=cwd, check=True)


class DriverTestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.work = Path(tempfile.mkdtemp(prefix="cp_driver_fixes_"))
        cls.addClassCleanup(lambda: subprocess.run(["rm", "-rf", str(cls.work)]))


class ShuffledOrderAndLayout(DriverTestCase):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.exe = cls.work / "layout"
        compile_([*FFLAGS, "-J", str(cls.work), str(UNIT / "driver_layout.f90"),
                  str(UNIT / "driver_layout_check.f90"), "-o", str(cls.exe)])

    def layout(self, n, shuffled):
        out = subprocess.run([str(self.exe), str(n), str(int(shuffled))], check=True,
                             text=True, stdout=subprocess.PIPE).stdout.splitlines()
        order = list(map(int, out[0].split()[1:]))
        mapping = [tuple(map(int, line.split()[1:])) for line in out[1:]]
        return order, mapping

    def test_natural_order_is_identity(self):
        for n in (1, 7, 24):
            self.assertEqual(self.layout(n, False)[0], list(range(1, n + 1)))

    def test_shuffled_order_is_a_permutation(self):
        for n in (1, 2, 3, 6, 24, 100, 1000):
            order, _ = self.layout(n, True)
            self.assertEqual(sorted(order), list(range(1, n + 1)), n)

    def test_shuffled_order_moves_points_everywhere(self):
        # The old formula 1 + mod(37*p+11, p) only moved the first 11 positions.
        order, _ = self.layout(24, True)
        self.assertTrue(any(order[i] != i + 1 for i in range(11, 24)),
                        "positions 12..24 are untouched")
        self.assertLess(sum(order[i] == i + 1 for i in range(24)), 6)

    def test_shuffled_order_is_deterministic(self):
        self.assertEqual(self.layout(50, True), self.layout(50, True))

    def test_points_spread_over_elements_and_gauss_points(self):
        _, mapping = self.layout(8000, False)
        pairs = {(noel, npt) for _, noel, npt in mapping}
        self.assertEqual(len(pairs), 8000, "each point needs its own (NOEL, NPT)")
        self.assertEqual({npt for _, _, npt in mapping}, set(range(1, 9)))
        self.assertLessEqual(max(noel for _, noel, _ in mapping), 8000)


class Portability(DriverTestCase):
    def test_getoutdir_is_portable(self):
        source = (UNIT / "umat_fake_driver.f90").read_text()
        stubs = self.work / "stubs.f90"
        stubs.write_text("subroutine getjobname" + source.split("subroutine getjobname", 1)[1])
        main = self.work / "main.f90"
        main.write_text("program p\n character(len=256) :: d\n integer :: n\n"
                        " call getoutdir(d,n)\n write(*,'(A)') d(1:n)\nend program p\n")
        exe = self.work / "outdir"
        compile_([str(main), str(stubs), "-o", str(exe)])
        with tempfile.TemporaryDirectory() as tmp:
            env = {**os.environ, "TMPDIR": tmp}
            out = subprocess.run([str(exe)], env=env, check=True, text=True,
                                 stdout=subprocess.PIPE).stdout.strip()
            self.assertEqual(out, tmp)
        env = {k: v for k, v in os.environ.items() if k != "TMPDIR"}
        out = subprocess.run([str(exe)], env=env, check=True, text=True,
                             stdout=subprocess.PIPE).stdout.strip()
        self.assertTrue(Path(out).is_dir(), out)
        self.assertNotEqual(out, "/private/tmp")


class DriverMemoryAndTemporaries(DriverTestCase):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.umat_obj = cls.work / "umat.o"
        compile_([*FFLAGS, "-c", "-J", str(cls.work), "src/umat.f", "-o", str(cls.umat_obj)])
        cls.checked = cls.build("checked", ["-fcheck=array-temps"])
        cls.plain = cls.build("plain", [])

    @classmethod
    def build(cls, name, flags):
        exe = cls.work / name
        compile_([*FFLAGS, *flags, "-I", str(cls.work), "-J", str(cls.work),
                  str(UNIT / "driver_layout.f90"), str(UNIT / "umat_fake_driver.f90"),
                  str(cls.umat_obj), "-o", str(exe)])
        return exe

    def run_driver(self, exe, steps, points, history="", limit=None):
        # args: steps points material load strain dtime temp orientations order history
        cmd = [str(exe), str(steps), str(points), "2", "4", "1e-3", "1", "294", "1", "0", history]
        env = {**os.environ, "OMP_NUM_THREADS": "2"}
        pre = (lambda: resource.setrlimit(resource.RLIMIT_AS, (limit, limit))) if limit else None
        return subprocess.run(cmd, env=env, text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, preexec_fn=pre)

    def test_no_array_temporaries_in_driver(self):
        hist = str(self.work / "h.csv")
        for history in ("", hist):
            result = self.run_driver(self.checked, 3, 8, history)
            self.assertEqual(result.returncode, 0, result.stdout[-500:])
            warnings = [l for l in result.stdout.splitlines() if "array temporary" in l.lower()]
            self.assertEqual(warnings, [], "\n".join(warnings[:5]))

    def test_history_is_allocated_only_when_requested(self):
        # Austenite sheared by 1e6 in a million steps cuts back at step 1, so the run
        # is quick, but a history array for a million steps (about 2 GB) would be
        # allocated up front.
        cmd = [str(self.plain), "1000000", "1", "4", "4", "1e6", "1", "294", "0", "0", ""]
        limit = 1 << 30
        result = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                env={**os.environ, "OMP_NUM_THREADS": "1"},
                                preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (limit, limit)))
        self.assertEqual(result.returncode, 0, result.stdout[-500:])

    def test_history_file_is_still_written_when_requested(self):
        hist = self.work / "h2.csv"
        result = self.run_driver(self.plain, 3, 8, str(hist))
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual(len(hist.read_text().splitlines()), 24)


if __name__ == "__main__":
    unittest.main()
