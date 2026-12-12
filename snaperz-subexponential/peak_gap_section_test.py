"""All-width certificates for the first simultaneous adjacent contacts."""

from collections import Counter
import unittest

from peak_gap_section import EXCEPTION, cell, clock, first
from snaperz import sweep


def arrivals(n):
    x = (1,)*n
    result = []
    for t in range(1, 4864):
        x = sweep(x)
        if x[-1]:
            result.append(t)
            x = x[:-1]
    return result


def direct(m, k, limit):
    y = (1,)*(m+k)
    remaining = len(y)
    visits = 0
    for t in range(1, limit+1):
        y = sweep(y)
        visits += y[-1]
        if remaining and y[remaining-1]:
            remaining -= 1
        if y[m-1] == 1 and sum(y[:m]) == m:
            return t, remaining, visits, y
    raise ValueError((m, k, "missing return"))


class SectionTest(unittest.TestCase):
    def test_arrivals(self):
        for n in (64, 96):
            self.assertEqual(arrivals(n), list(range(436, 444)))
        for n in range(65, 96):
            self.assertLessEqual(len(arrivals(n)), 39)

    def test_representatives(self):
        counts = Counter()
        for m in range(1, 96):
            for k in range(1, 17):
                if (m, k) == (48, 12):
                    continue
                t, left, visits, y = direct(m, k, 3784)
                self.assertEqual(clock(m, k), t)
                counts[t] += 1
                if k == 16:
                    self.assertGreaterEqual(left, m)
                z = first(m, k)
                self.assertEqual(z.terminal, visits)
                self.assertEqual(z.entry(m-1), 1)
                self.assertEqual(z.entry(m), y[m])
        self.assertEqual(max(counts), 3784)
        self.assertEqual(counts[3784], 1)

    def test_exception(self):
        t, _, visits, y = direct(48, 12, 1165998)
        self.assertEqual((t, visits, y), (1165998, 38, EXCEPTION))
        z = first(48, 12)
        self.assertEqual((z.time, z.terminal), (t, visits))
        self.assertEqual(tuple(map(z.entry, range(60))), y)

    def test_random_access(self):
        for n in (65, 192, 257):
            x = (1,)*n
            for t in range(4864):
                if t in (0, 443, 4863):
                    for j in (0, 1, 63, 64, n//2, n-2, n-1):
                        self.assertEqual(x[j], cell(n, t, j))
                x = sweep(x)
        m = 32*10**100+16
        z = first(m, 12)
        self.assertEqual((z.time, z.entry(m-1)), (3784, 1))
        self.assertEqual(clock(48, 2**100), 1836)


if __name__ == "__main__":
    unittest.main()
