"""Verify the spatial block reconstruction and literal factor measurements."""

import shutil
import subprocess
import tempfile
import unittest
from fractions import Fraction
from math import log2
from pathlib import Path

from snaperz import sweep


def lap(n):
    x = root = (n,) + (0,)*(n-1)
    rows = [root]
    while (x := sweep(x)) != root:
        rows.append(x)
    return rows[:1] + rows[:0:-1]


def advance(n, start, piles, change, *, split=None, time=None):
    """Use either both subblock changes or the single odd-block rule."""
    b = len(piles)
    flow = [0]*(b+1)
    for j in range(1, b):
        if (start + j) % n:
            left, right = piles[j-1:j+1]
            flow[j] = left*(right == 0) - (left > 0)
    if split is not None:
        flow[0] = flow[split] + change[0]
        flow[b] = flow[split] - change[1]
    else:
        paired = -(sum(piles) % 2)
        if (start + time) % 2:
            flow[b], flow[0] = paired, paired + change
        else:
            flow[0], flow[b] = paired, paired - change
    return tuple(x + flow[j] - flow[j+1] for j, x in enumerate(piles))


class ReplayTests(unittest.TestCase):
    def test_decoders(self):
        for n in range(2, 17):
            rows = lap(n)
            for t, row in enumerate(rows):
                after = rows[(t+1) % len(rows)]
                for start in range(n):
                    for b in range(1, n):
                        x = (row + row)[start:start+b]
                        y = (after + after)[start:start+b]
                        if b > 1:
                            m = b//2
                            changes = sum(y[:m])-sum(x[:m]), sum(y[m:])-sum(x[m:])
                            self.assertEqual(advance(n, start, x, changes, split=m), y)
                        if b % 2 and n % 2 == 0:
                            delta = sum(y) - sum(x)
                            self.assertEqual(advance(n, start, x, delta, time=t), y)

    def test_even_ambiguity(self):
        rows = [x[5:7] for x in lap(12)]
        for t in (14, 24):
            self.assertEqual(rows[t], (1, 1))
            self.assertEqual(list(map(sum, rows[t:t+6])), [2, 2, 2, 2, 2, 1])
        self.assertEqual((rows[15], rows[25]), ((2, 0), (1, 1)))


def score(word):
    n = len(word)
    return max(Fraction(len({word[i:i+k] for i in range(n-k+1)}), k)
               for k in range(1, n+1))


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class BlockMeasurements(unittest.TestCase):
    def test_all_intervals(self):
        with tempfile.TemporaryDirectory() as tmp:
            binary = Path(tmp)/"mass"
            source = Path(__file__).with_name("rank_block_mass.cpp")
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", binary], check=True)
            for n in range(2, 13):
                rows = lap(n)
                out = subprocess.check_output([binary, str(n)], text=True)
                *lines, summary = out.splitlines()
                measured = {}
                for line in lines:
                    b, j, count, k = map(int, line.split())
                    measured[b, j] = Fraction(count, k)
                expected = {
                    (b, j): score(tuple(sum(x[j:j+b]) for x in rows))
                    for b in range(1, n) for j in range(n-b+1)
                }
                self.assertEqual(measured, expected)
                mean, width, period, value = summary.split()
                self.assertEqual((mean, int(width), int(period)), ("mean", n, len(rows)))
                self.assertAlmostEqual(float(value), sum(map(log2, expected.values()))/len(lines))
