"""Run with python -m unittest peak_gap_modes_test."""

from unittest import TestCase

from peak_gap_modes import check_table, mode_step
from peak_gap_wide import Wide


def translation(y, d, q, steps):
    x = y
    clock = 0
    for _ in range(steps):
        clock += x[0]+1
        x = mode_step(x, d, q)
    return tuple(a-b for a, b in zip(x, y)), clock


class ModesTest(TestCase):
    def test_table(self):
        for s in range(4, 10):
            for d, q in [(1, 0), (3, 1), (2, 2), (7, 5), (2, s), (7, s+1), (15, 15)]:
                self.assertGreater(check_table(s, d, q), 80)

    def test_displacements(self):
        for s in range(4, 20):
            for d, q in [(2, 2), (7, 5), (2, s), (9, s+5), (15, s+7)]:
                n = d+q
                f = Wide(s, d, q)
                chain = tuple((j+1)*f.threshold*100 for j in range(s))
                for t in range(n):
                    y = chain[:1]+(t,)+chain[2:]
                    if t == 0:
                        v, _ = translation(y, d, q, s*(s-1))
                        self.assertEqual(v, (0,)*s)
                    elif t in (1, d):
                        v, _ = translation(y, d, q, s-1)
                        self.assertEqual(sorted(v), [-d-1]+[0]*(s-2)+[d+1])
                    elif t < d:
                        l = s-1
                        m = l*(s-2)
                        v, _ = translation(y, d, q, m if s % 2 else 2*m)
                        drift = 2*t-d-1 if s % 2 else 0
                        self.assertEqual(v, (drift, 0)+tuple(
                            (-1)**j*drift for j in range(1, l)))
                    elif t < n-1:
                        h = n+d+1
                        v, clock = translation(y, d, q, 2*(s-1))
                        self.assertEqual(v, (h, 0, -h)+(0,)*(s-3))
                        self.assertEqual(clock, 2*sum(y)+2*s-1-n-d)
                    else:
                        v, _ = translation(y, d, q, s*(s-1))
                        self.assertEqual(v, (0,)*s)
