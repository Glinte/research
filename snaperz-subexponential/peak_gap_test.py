"""Run with python -m unittest peak_gap_test."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from eroding_prefix import erase_step
from facilitated_sweep import gaps
from peak_gap import eroded_rows, first_streak, forced_gaps, peaks
from snaperz import states, sweep


class SharedGapTest(TestCase):
    def test_runs(self):
        for n in range(1, 10):
            for x in states(n):
                for t, i, g in forced_gaps(gaps(x)[:-1]):
                    y = x
                    for _ in range(t):
                        y = inverse_sweep(y)
                    self.assertEqual(gaps(y)[i-1], g)

    def test_balanced_gaps_and_streaks(self):
        for n in range(2, 10):
            for x in states(n):
                for m in range(n):
                    if sum(x[:m]) != m:
                        continue
                    i = m + x[m]
                    g = gaps(x)[i-1]
                    t = first_streak(x[:m])
                    erased = x
                    for _ in range(t):
                        erased = erase_step(erased)
                    self.assertEqual(gaps(erased)[i-1], g+t)
                    if i == n:
                        continue
                    # The first pile after the cut has a right neighbour.
                    y = x
                    for _ in range(g-1):
                        y = inverse_sweep(y)
                    self.assertEqual(sum(y[:m+g-1]), m+g-1)
                    self.assertLess(y[m+g-1], n-(m+g-1))
                    self.assertGreaterEqual(first_streak(y[:m+g-1]), g-1)
                    y = x
                    for _ in range(t):
                        y = sweep(y)
                    self.assertEqual(gaps(y)[i-1], g+t)
                    self.assertEqual(sum(y[:m-t]), m-t)

    def test_streak_transfer(self):
        horizon = 5000
        bounds = dict(peaks(33, horizon))
        record = 0
        previous = previous_run = 0
        for k in range(1, 33):
            x = (1,) * k
            longest = t = run = 0
            while x:
                y = erase_step(x)
                run = run + 1 if len(y) < len(x) else 0
                longest = max(longest, run)
                x = y
                t += 1
            if k + 1 in bounds:
                record = bounds[k + 1].gap
            if t > previous and k > 1:
                self.assertGreaterEqual(record, previous_run+1)
            previous, previous_run = t, longest

    def test_thresholds(self):
        width = 32
        eroded = [(1,) * k for k in range(width + 1)]
        ordinary = eroded.copy()
        for t, (x, first) in enumerate(eroded_rows(width, 5000)):
            self.assertEqual(x, eroded[width])
            self.assertEqual(first, tuple(
                next(k for k, row in enumerate(eroded) if len(row) >= i)
                for i in range(1, len(x) + 1)))
            for i, g in enumerate(gaps(x), 1):
                if g >= 2:
                    self.assertLessEqual(first[i-1], i + t - g + 1)
            for k, row in enumerate(ordinary):
                size = min(k - 1, len(eroded[k]))
                if size > 0:
                    self.assertEqual(gaps(row)[:size], gaps(x)[:size])
            eroded = list(map(erase_step, eroded))
            ordinary = list(map(sweep, ordinary))
        self.assertFalse(eroded[width])

    def test_triangle(self):
        width = 80
        infinite = [(1,) * (2 * width)]
        for _ in range(width):
            infinite.append(sweep(infinite[-1]))
        u = ()
        ramp = (width,) + (0,) * (width - 1)
        for j in range(1, width + 1):
            u = inverse_sweep(u + (1,))
            ramp = inverse_sweep(ramp)
            self.assertEqual(u, ramp[:j])
            for i, g in enumerate(gaps(u), 1):
                other = gaps(infinite[j + 1 - i])[i - 1]
                self.assertEqual(max(1, g), max(1, other))

    def test_records(self):
        table = [(n, event.gap) for n, event in peaks(32, 5000)]
        self.assertEqual(table, [(2, 1), (3, 2), (5, 4), (8, 5),
                                 (16, 10), (32, 18)])
        self.assertEqual(list(peaks(1, 0)), [])


class PackedTest(TestCase):
    @classmethod
    def setUpClass(cls):
        temp = TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.exe = Path(temp.name) / "peak_gap"
        src = Path(__file__).with_name("peak_gap.cpp")
        subprocess.run(["g++", "-std=c++17", "-O3", src, "-o", cls.exe],
                       check=True)

    def packed(self, n, horizon):
        data = subprocess.check_output([self.exe, str(n), str(horizon)])
        return tuple(map(int, data.split()))

    def test_literal(self):
        for n in range(1, 70):
            x = (1,) * n
            want = (n, 0, 0, 0, 0)
            for t in range(521):
                if not x:
                    self.assertEqual(self.packed(n, 520), want)
                    break
                site = 0
                for i, g in enumerate(gaps(x)[:n-1], 1):
                    if g > want[1]:
                        want = (n, g, t, i, site)
                    site += g
                if t in (0, 1, 2, 520):
                    self.assertEqual(self.packed(n, t), want)
                x = erase_step(x)

    def test_large_records(self):
        self.assertEqual(self.packed(64, 439773), (64, 22, 54479, 22, 0))
        self.assertEqual(self.packed(224, 8717779), (224, 33, 8717779, 98, 56))
