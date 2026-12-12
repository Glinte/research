"""Run with python -m unittest peak_gap_four_count_test."""

from unittest import TestCase

from peak_gap_four_count import Counter, count
from peak_gap_kernel import EXPONENTS
from snaperz import sweep


def ordinary(width, mass):
    x = root = (mass,) + (0,) * (width-1)
    period = returns = mark = 0
    k = width-4
    while True:
        period += 1
        returns += int(not any(x[1:k+1]))
        if not any(x[1:-1]):
            mark += x[-1]
        x = sweep(x)
        if x == root:
            return period, returns, mark


def residual(counter, mass):
    x = root = counter.encode((mass, 0, 0, 0))
    clock = returns = mark = 0
    while True:
        clock += x[0]+1
        if x[1] == x[2] == 0:
            mark += x[3]-counter.offset[3]
        returns += 1
        x = counter.direct(x)
        if x == root:
            return clock, returns, mark


def answer(r):
    return r.period, r.returns, r.full_gap_mass


class FourCounterTest(TestCase):
    def test_walls(self):
        for width, n in [(8, 41), (12, 50), (20, 33)]:
            for mass in range(width, width+n):
                r = count(width, mass)
                self.assertEqual(answer(r), ordinary(width, mass))
                self.assertEqual(r.present, r.full_gap_mass == mass-width+1)
        self.assertTrue(count(12, 23).present)
        self.assertEqual(count(12, 23).period, 2808)

    def test_large_translations(self):
        for width, mass in [(12, 5000), (12, 10000), (20, 100009)]:
            k = width-4
            f = Counter(2*k-1, EXPONENTS[k])
            r = f.count(mass-k)
            self.assertGreater(r.skipped_core, 1000)
            self.assertEqual(answer(r), residual(f, mass-k))

    def test_general_exponents(self):
        for d, q in [(2, 4), (3, 5), (11, 6), (8, 7), (7, 17), (8, 21)]:
            f = Counter(d, q)
            for m in [11, 143, 375, 700]:
                r = f.count(m)
                self.assertEqual(answer(r), residual(f, m))

    def test_huge_mass(self):
        r = count(12, 10**18+7)
        self.assertEqual(r.period, 393822393822393824293436293436293134)
        self.assertEqual(r.returns, 787644787644787622)
        self.assertLess(r.core_calls, 1000)
        self.assertGreater(r.skipped_core, 10**17)
