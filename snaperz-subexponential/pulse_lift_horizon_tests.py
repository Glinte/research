import unittest
from itertools import product

from pulse_lift_basins import clamp, packing_time
from pulse_lift_extension import sweep
from pulse_lift_horizon import (
    column, compositions, drop_schedule, durations, endpoint,
    expansion, middle, rank_bound, row, run,
)
from pulse_lift_packets import record
from pulse_lift_reverse import distance


class HorizonTests(unittest.TestCase):
    def test_middle_and_endpoint(self):
        for r in range(1, 7):
            for parts in product((3, 4), repeat=r):
                t = sum(parts)
                for m in (2*t+2, 2*t+7):
                    k = (1,)*(m-1)
                    x = middle(parts, m)
                    self.assertEqual(x[-t-1:], (3*r,)*(t+1))
                    a = tuple(x.count(i) for i in range(3*r))
                    events, core = record(a)
                    self.assertFalse(core)
                    shift = int(parts[0] == 4)
                    times = [2*j-shift for j in range(1, 3*r)]+[6*r-1-shift]
                    self.assertEqual([u for u, c in events], times)
                    self.assertEqual(events[-1][1], 1)
                    self.assertEqual(distance(x, k), m+6*r-3-shift)
                    v = row(parts, m)
                    self.assertEqual(len(v), m+2*t-3)
                    self.assertEqual(run((0,)*m, v), x)
                    y = x
                    for d in drop_schedule(parts):
                        prev = y[-1]
                        y = clamp(y, k)
                        self.assertEqual(prev-y[-1], d)
                    self.assertEqual(y, (0,)*m)
                    for d in durations(parts):
                        for i in range(1, d+1):
                            x = sweep(x, k)
                            self.assertEqual(x[-1] == x[-2], i == d)
                    self.assertEqual(x, endpoint(parts, m))
                    self.assertEqual(packing_time(sweep(x, k), k), m-1)
                    self.assertEqual(packing_time(clamp(x, k), k), m-1-parts[-1])

    def test_dense(self):
        for r in range(5):
            for ds in product((3, 4, 5), repeat=r):
                for a in (1, 2, 4):
                    for c in (1, 7):
                        x = tuple(i for i, d in enumerate((a,)+ds+(c,)) for _ in range(d))
                        self.assertEqual(packing_time(x, (1,)*(len(x)-1)), a+sum(ds))

    def test_signed_columns(self):
        for t in range(3, 13):
            m = 2*t+2
            words = list(compositions(t))
            self.assertEqual(len(words), rank_bound(t))
            for a in words:
                x = run((0,)*m, row(a, m))
                for b in words:
                    for packed in (True, False):
                        z = column(b, m, packed)
                        self.assertEqual(len(z), t+1+(m-2 if packed else 0))
                        total = 0
                        for sign, w in expansion(z):
                            y = run(x, w)
                            total += sign*int(y[-1] == (0 if packed else y[-2]))
                        self.assertEqual(total, -int(a == b))

    def test_validation(self):
        with self.assertRaises(ValueError):
            middle((3, 4), 15)
        with self.assertRaises(ValueError):
            endpoint((2,), 13)
        with self.assertRaises(ValueError):
            row((), 13)


if __name__ == '__main__':
    unittest.main()
