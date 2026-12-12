import shutil
import subprocess
import tempfile
import unittest
from itertools import pairwise, product
from pathlib import Path
from random import Random

from depth_layers import capped_inverse
from height_clip import CLOCKS, clip, clock, count, drive, free, obstruction


def brute(n, k):
    y = (0,)*(n-1)
    t = v = 0
    while True:
        v += y[-1] == 0
        y = capped_inverse(y, k)
        t += 1
        if not any(y):
            return t, v


class ClipTests(unittest.TestCase):
    def test_exact(self):
        for k in range(1, 5):
            for m in range(1, 6):
                for v in product(range(k+1), repeat=m):
                    if any(a > b+1 for a, b in pairwise(v)):
                        continue
                    u = free(v, k)
                    ok = set()
                    for r in range(k+1):
                        z = tuple(range(r, 0, -1))+(0,)
                        y = drive(z, k, v[-1])
                        self.assertEqual(y, capped_inverse(clip(v, r)+z, k)[m:])
                        if clip(u, y[0])+y == capped_inverse(clip(v, r)+z, k):
                            self.assertIsNone(obstruction(v, k, r))
                            ok.add(r)
                        else:
                            self.assertEqual(obstruction(v, k, r), r)
                    s = obstruction(v, k)
                    self.assertEqual(s is None, len(ok) == k+1)
                    self.assertNotIn(s, ok)

    def test_clocks(self):
        rng = Random(254)
        for k, entries in {1: {m: 1 << m.bit_length() for m in range(1, 37)},
                           **CLOCKS}.items():
            for m, p in entries.items():
                word = clock(m, k)
                self.assertEqual(len(word), p)
                for _ in range(2):
                    z = ()
                    for j in range(12):
                        z = (rng.randrange(min(k, (z[0] if z else 0)+1)+1),)+z
                    v = (0,)*m
                    y = v+z
                    for a in word:
                        self.assertEqual(y, clip(v, z[0])+z)
                        v = free(v, k)
                        z = drive(z, k, a)
                        y = capped_inverse(y, k)
                    self.assertEqual(y, (0,)*m+z)
                for n in range(m+1, m+4):
                    self.assertEqual(count(n, m, k), brute(n, k))

    def test_exits(self):
        for m, k, t in [(2, 4, 3), (16, 17, 17), (17, 17, 36),
                         (32, 32, 508), (24, 2, 42), (40, 8, 50405)]:
            v = (0,)*m
            for _ in range(1, t):
                self.assertIsNone(obstruction(v, k))
                v = free(v, k)
            self.assertIsNotNone(obstruction(v, k))
            with self.assertRaises(ValueError):
                clock(m, k)

    @unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
    def test_complete_table(self):
        src = Path(__file__).with_name('height_clip_check.cpp')
        with tempfile.TemporaryDirectory() as d:
            exe = Path(d)/'check'
            subprocess.run(['g++', '-std=c++17', '-O3', src, '-o', exe], check=True)
            out = subprocess.check_output([exe], text=True)
        clocks = [tuple(map(int, row.split()[1:]))
                  for row in out.splitlines() if row.startswith('clock ')]
        self.assertEqual(clocks, [(k, m, p) for k, entries in CLOCKS.items()
                                  for m, p in entries.items()])
        self.assertEqual(max(int(row.split('max=')[1]) for row in out.splitlines()
                             if row.startswith('k=')), 50357)
