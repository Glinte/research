"""Replace just the closed row in a finite 01 source."""

from unittest import TestCase

from defect_front import front
from snaperz import states, sweep


def sources(n):
    rows = [(n,) + (0,)*(n-1)]
    while True:
        rows.append(sweep(rows[-1]))
        if rows[-1] == rows[0]:
            break
    for h in range(1, n):
        start = None
        for t, x in enumerate(rows):
            if x[h-1] == 0 and x[h]:
                if start is None:
                    start = t-1
            elif start is not None:
                yield h, rows[start:t+1]
                start = None


def closed_width(suffix):
    surplus = 0
    for i, a in enumerate(suffix):
        surplus += a-1
        if surplus < 0:
            return i
    return len(suffix)


class GraftingTests(TestCase):
    def test_packed(self):
        cases = set()
        for n in range(3, 16):
            for h, row in sources(n):
                x = row[0]
                r = closed_width(x[h:])
                self.assertGreater(r, 0)
                if n % 2 == 0:
                    self.assertEqual(r % 2, 0)
                    self.assertIsNone(front(row[1][h:h+r]))
                candidates = states(r) if r <= 6 else [(1,)*r, (r,)+(0,)*(r-1)]
                for v in candidates:
                    if n % 2 == 0 and front(v) is None:
                        if sweep(v)[0] % 2 != row[1][h] % 2:
                            v = sweep(v)
                        native = True
                    else:
                        native = False
                    y = x[:h] + v + x[h+r:]
                    self.assertGreater(y[h-1], 0)
                    if native:
                        self.assertIsNone(front(y))
                    cases.add((native, h+r < n))
                    for expected in row[1:-1]:
                        bit = v[0] == 1
                        y, v = sweep(y), sweep(v)
                        self.assertEqual(y, expected[:h] + v + expected[h+r:])
                        self.assertEqual(y[h-1], 0)
                        self.assertGreater(y[h], 0)
                        self.assertEqual(bit, h+1 == n or y[h+1] == 0)
                    self.assertGreater(sweep(y)[h-1], 0)
        self.assertEqual(len(cases), 4)
