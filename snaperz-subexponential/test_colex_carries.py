import unittest
from itertools import product
from random import Random

from colex_carries import Carries
from colex_sweep import Jumps
from snaperz import catalan_number, sweep


def literal(g, gates):
    p = visits = x = 0
    while True:
        p += 1
        visits += x < catalan_number(g.n-1)
        x = (x+1) % g.size
        for i in gates:
            x += g.jump(i, x)
        if not x:
            return p, visits


def ordinary(n):
    x = (1,)*n
    p = visits = 0
    while True:
        p += 1
        visits += x[-1]
        x = sweep(x)
        if x == (1,)*n:
            return p, visits


class CarryTests(unittest.TestCase):
    def test_subsets(self):
        for n in range(1, 10):
            g = Jumps(n)
            for mask in product((False, True), repeat=max(n-3, 0)):
                gates = [i for i, on in enumerate(mask, 3) if on]
                self.assertEqual(Carries(n, gates).count(), literal(g, gates))

    def test_repeated(self):
        rng = Random(835)
        for n in range(3, 10):
            g = Jumps(n)
            for _ in range(6):
                gates = [rng.randrange(1, n) for _ in range(rng.randrange(16))]
                self.assertEqual(Carries(n, gates).count(), literal(g, gates))

    def test_endpoints(self):
        for n in range(1, 22):
            self.assertEqual(Carries(n, range(1, n)).count(), ordinary(n))
        for n in (1, 12, 35, 57):
            self.assertEqual(Carries(n, ()).count(),
                             (catalan_number(n), catalan_number(n-1)))

    def test_powers(self):
        for n in (32, 96, 160):
            obj = Carries(n, [i for i in range(3, n) if i % 4])
            q = n//4
            self.assertEqual(obj.count(), (3 << q, 1 << (q-2)))
            self.assertLess(sum(obj.calls.values()), 4*n)
            self.assertGreater(obj.doublings, n)
