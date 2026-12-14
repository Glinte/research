"""Independent forward erasures for the inverse record census."""

import csv
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from local_score_obstruction import sector
from snaperz import states, sweep


def literal(n, paired):
    stride = 1 + paired
    end = (2, 0) if paired else (1,)
    total = max_gap = max_time = 0
    early = [0]*7
    for x in states(n*stride):
        if paired and sector(x) != 1:
            continue
        seen = set()
        gap = 0
        while x and x not in seen:
            seen.add(x)
            for _ in range(stride):
                x = sweep(x)
            if x[-stride:] == end:
                x = x[:-stride]
                if not gap:
                    gap = len(seen)
        if not x:
            total += 1
            max_gap = max(max_gap, gap)
            max_time = max(max_time, len(seen))
            for j in range(len(early)):
                early[j] += len(seen) <= n << j
    return [n, total, max_gap, max_time, *early]


def table(paired=False):
    name = "erasure-census-paired.csv" if paired else "erasure-census.csv"
    with (Path(__file__).parent / "results" / name).open() as file:
        rows = csv.reader(file)
        next(rows)
        return [list(map(int, row)) for row in rows]


class ErasureSplitTest(unittest.TestCase):
    def test_deficits(self):
        for paired, first, failures in [(False, (4, 3), [21, 22]),
                                        (True, (3, 5), [])]:
            e = [1] + [row[1] for row in table(paired)]
            powers = e
            for _ in range(1 + paired):
                powers = [sum(e[j]*powers[i-j] for j in range(i+1))
                          for i in range(len(e))]
            delta = [0] + [a-b for a, b in zip(powers, e[1:])]
            self.assertEqual(next((i, d) for i, d in enumerate(delta) if d), first)
            self.assertEqual([i for i, d in enumerate(delta) if d < 0], failures)

    def test_prime_split(self):
        x = (3, 0, 1, 0)
        self.assertEqual(sweep(sweep(sweep(x))), x)
        self.assertFalse(any((x[-1], sweep(x)[-1], sweep(sweep(x))[-1])))
        y = (1, x[0]+1) + x[1:] + (0,)
        for _ in range(13):
            self.assertTrue(y)
            y = sweep(y)
            if y[-1]:
                y = y[:-1]
        self.assertEqual(y, ())


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class ErasureCensusTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.binary = Path(tmp.name)/"census"
        subprocess.run(["g++", "-std=c++17", "-O2",
                        Path(__file__).with_name("erasure_census.cpp"),
                        "-o", cls.binary], check=True)

    def census(self, *args):
        data = subprocess.check_output([self.binary, *args], text=True)
        return [list(map(int, row)) for row in csv.reader(data.splitlines()[1:])]

    def test_exact(self):
        for args, paired, n in [((), False, 9), (("--paired",), True, 5)]:
            self.assertEqual(self.census(str(n), *args),
                             [literal(i, paired) for i in range(1, n+1)])

    def test_regression(self):
        self.assertEqual(self.census("15"), table()[:15])
        self.assertEqual(self.census("12", "--paired"), table(True)[:12])

    def test_invalid(self):
        for args in [(), ("0",), ("-1",), ("2x",), ("37",), ("19", "--paired"),
                     ("1", "two"), ("2", "--paired", "1")]:
            result = subprocess.run([self.binary, *args], capture_output=True)
            self.assertEqual(result.returncode, 2)
