import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from snaperz import sweep
from wall_window import LONG, SHORT, Column, count, discover

HERE = Path(__file__).parent


def literal(n, t):
    x = (1,)*n
    visits = 0
    pulls, mass, pushes = [0]*n, [0]*n, [0]*n
    for _ in range(t):
        y = sweep(x)
        visits += y[-1]
        # The change of mass strictly left of a cut is the signed gate transfer.
        balance = 0
        for h in range(1, n):
            balance += y[h-1]-x[h-1]
            pulls[h] += balance > 0
            mass[h] += max(0, balance)
            pushes[h] += balance < 0
        x = y
    return visits, tuple(map(Column._make, zip(x, pulls, mass, pushes, strict=True)))


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class WindowCountTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.exe = Path(directory.name)/"window"
        subprocess.run(["g++", "-std=c++17", "-O3", HERE/"wall_window.cpp", "-o", cls.exe],
                       check=True)

    def compare(self, n, t, derive=False):
        result = count(self.exe, n, t, derive=derive)
        visits, columns = literal(n, t)
        self.assertEqual((result.width, result.visits), (n, visits))
        self.assertEqual(tuple(result.column(i) for i in range(n)), columns)
        self.assertEqual(result.totals(), tuple(map(sum, zip(*columns, strict=True))))

    def test_from_scratch(self):
        for t in (0, 1, 2, 5, 15, 16, 435, 436, 451, 452, 475, 500, 3000):
            self.compare(193+t%4, t, derive=True)
        for t in (0, 1, 11, 57, 455):
            self.compare(1, t)
        self.assertEqual(discover(475), SHORT)

    def test_short(self):
        for n in (31, 32, 63, 64, 95, 96, 127, 128, 129, 159, 160, 257, 512):
            self.compare(n, 475)
        n = 2**4000
        p = count(self.exe, n, 475)
        self.assertEqual(p.rule, SHORT)
        self.assertEqual(len(p.columns), 96)
        self.assertEqual(p.visits, 3)
        self.assertEqual(p.totals().pulls, 1777+(n//32-1)*1805)
        self.assertEqual(p.column(n-1), p.columns[-1])

    def test_long(self):
        n = 10**18
        p = count(self.exe, n, 246317)
        self.assertEqual(p.rule, LONG)
        self.assertEqual(len(p.columns), 6720)
        self.assertEqual(p.visits, 52073)
        self.assertEqual(p.totals(), (n, 28486109374999999903707, 68898687499999995064900,
                                      68893890624999995059993))
        self.assertEqual(p.column(10001), Column(3, 38017, 102550, 102547))
        block = p.columns[5376:5440]
        self.assertEqual(tuple(map(sum, zip(*block, strict=True))), (64, 1823111, 4409516, 4409209))

    def test_validation(self):
        for n, t in [(0, 1), (-1, 1), (2, -1), (1, 2**32), (True, 1)]:
            with self.assertRaises(ValueError):
                count(self.exe, n, t)
        p = count(self.exe, 1000, 1)
        for h in (-1, 1000):
            with self.assertRaises(ValueError):
                p.column(h)
        for args in ([], ["0", "1"], ["2", "-1"], ["2", "4294967296"]):
            run = subprocess.run([self.exe, *args], capture_output=True, check=False)
            self.assertEqual(run.returncode, 2)
