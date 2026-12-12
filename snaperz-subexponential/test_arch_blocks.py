import shutil
import subprocess
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from arch_blocks import _window_targets, blocks, counts, windows
from periodic_tree import coefficients, split
from snaperz import states, sweep


class PeriodicArchTests(unittest.TestCase):
    def test_windows(self):
        for m in range(1, 8):
            # b=m gives an upward move at the last tick. b=m+1 is needed.
            self.assertIn("F"*m, _window_targets("D"*m))
        table = windows(9)
        self.assertEqual((len(table), sum(map(len, table.values()))), (13490, 37782))
        for p in (9, 10, 12, 14, 16):
            expected = blocks(p, 15, 0)
            for m in (1, 4, 9):
                self.assertEqual(blocks(p, 15, m), expected)

    def test_direct_counts(self):
        n = 9
        expected = [[Counter() for _ in range(n+1)] for _ in range(3)]
        for width in range(1, n+1):
            for x in states(width):
                orbit = [x]
                while len(orbit) <= 16:
                    y = sweep(orbit[-1])
                    if y == x:
                        erodible = len(list(split(orbit))) == 1
                        silent = all(w[-1] == 0 for w in orbit)
                        for p in range(len(orbit), 17, len(orbit)):
                            expected[0][width][p] += 1
                            expected[1][width][p] += erodible
                            expected[2][width][p] += silent
                        break
                    orbit.append(y)
        for p in range(1, 17):
            for table, got in zip(expected, counts(blocks(p, n)), strict=True):
                self.assertEqual(got, [1]+[row[p] for row in table[1:]], p)

    def test_flux_transfer(self):
        for p in range(1, 8):
            self.assertEqual(counts(blocks(p, 50))[0], coefficients(50, p))

    def test_known_blocks(self):
        b = blocks(4, 34)
        for i in range(6, 35, 2):
            self.assertEqual(b[i], {i//2-1: 4})
        self.assertEqual(blocks(3, 10)[4:], [{1: 3}]*7)
        self.assertEqual(counts(blocks(1, 0)), ([1], [1], [1]))

    @unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
    def test_overlap_certificate(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(__file__).with_name("arch_bound.cpp")
            exe = Path(tmp)/"arch-bound"
            subprocess.run(["g++", "-std=c++17", "-O3", src, "-o", exe], check=True)
            out = subprocess.check_output([exe], text=True)
        self.assertEqual(out, "931505 reachable, 438285 successful, "
                         "515895 vertices, 1206477 edges\n"
                         "5 M^30 1 <= 12 M^29 1, maximum count 891357939388\n")
