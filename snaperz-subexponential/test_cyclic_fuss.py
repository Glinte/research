import unittest
from itertools import product
from math import comb

from cyclic_fuss import (
    back_section,
    binary_return,
    code,
    column,
    lifts,
    parents,
    rotate,
    saturated,
    section,
    sweep,
)
from fuss_sweep import words
from height_rows import back
from orbit_lift_flow import flow, physical
from ring_dynamics import ring_inverse
from test_bulk_stationary import compositions


def difference(x):
    return tuple(v ^ x[i-1] for i, v in enumerate(x))


class Tests(unittest.TestCase):
    def test_closed_scan(self):
        for k, last in ((1, 8), (2, 6), (3, 5), (4, 4), (5, 4)):
            for m in range(1, last+1):
                profiles = {}
                for w in words(m, k):
                    d = tuple(k*i-v for i, v in enumerate(w))
                    for i in range(m):
                        profiles[rotate(d, i)] = set()
                self.assertEqual(len(profiles), comb((k+1)*m-1, m-1))
                for d in profiles:
                    if not max(d):
                        continue
                    v = sweep(d, k)
                    profiles[v].add(d)
                    if k <= 2:
                        a = column(d, k)
                        for _ in range(k):
                            a = back(a)
                        self.assertEqual(a, rotate(column(v, k), k))
                for d, group in profiles.items():
                    self.assertSetEqual(set(parents(d, k)), group)
                    self.assertEqual(len(group) != 1, saturated(d, k))
                    if not group:
                        self.assertEqual(d.count(0) % 2, 1)
                        child, = lifts(d, k)
                        self.assertEqual(len(child), 2*m)
                        self.assertEqual(sweep(child, k), d+d)
                    if max(d) <= 1:
                        y, t = section(d, k)
                        self.assertEqual(back_section(y, k), (d, t))

    def test_critical_conjugacy(self):
        for n in range(1, 9):
            seen, paired = set(), set()
            for x in compositions(n, n):
                d = code(x, 1)
                self.assertNotIn(d, seen)
                seen.add(d)
                if max(d):
                    self.assertEqual(code(ring_inverse(x), 1), sweep(d, 1))
                try:
                    v = code(x, 2)
                except ValueError:
                    continue
                paired.add(v)
                if max(v):
                    self.assertEqual(code(ring_inverse(ring_inverse(x)), 2), sweep(v, 2))
            if n % 2 == 0:
                self.assertEqual(len(paired), comb(3*n//2-1, n//2-1))
            else:
                self.assertFalse(paired)

    def test_first_return(self):
        for m in range(2, 9):
            for x in product((0, 1), repeat=m):
                if not any(x) or all(x):
                    continue
                e = difference(x)
                z = tuple((1-a, a) for a in e)
                self.assertEqual(code(rotate(physical(z), 1), 2), sweep(x, 2))
                y, t = binary_return(x, 2)
                self.assertEqual(binary_return(tuple(1-v for v in x), 2), (y, t))
                if not any(y):
                    self.assertTrue(all(e))
                    self.assertEqual(t, 1)
                    continue
                for i in range(2*t):
                    z = flow(z)
                    self.assertEqual(all(sum(a) == 1 for a in z), i == 2*t-1)
                self.assertEqual(tuple(a[1] for a in z), rotate(difference(y), t))


if __name__ == "__main__":
    unittest.main()
