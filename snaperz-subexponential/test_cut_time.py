import unittest
from itertools import accumulate, product
from random import Random

from arithmetic_return_family import inverse_sweep
from cut_time import count, retime
from snaperz import catalan_number, states, sweep


def literal(x, d):
    y = x
    values = {0: tuple(accumulate(x))}
    for t in range(1, max(d, default=0)+1):
        y = sweep(y)
        values[t] = tuple(accumulate(y))
    y = x
    for t in range(-1, min(d, default=0)-1, -1):
        y = inverse_sweep(y)
        values[t] = tuple(accumulate(y))
    cuts = [0]+[values[t][i] for i, t in enumerate(d)]+[sum(x)]
    return tuple(cuts[i]-cuts[i-1] for i in range(1, len(cuts)))


def compatible(x, samples):
    """Literal membership in a sampled cylinder, for independent checks."""
    rows = {0: tuple(accumulate(x))}
    start = end = tuple(x)
    lo = hi = 0
    for i, t, s in samples:
        while t < lo:
            lo -= 1
            start = inverse_sweep(start)
            rows[lo] = tuple(accumulate(start))
        while hi < t:
            hi += 1
            end = sweep(end)
            rows[hi] = tuple(accumulate(end))
        if rows[t][i-1] != s:
            return False
    return True

class CutTimeTests(unittest.TestCase):
    def test_signed_changes(self):
        for n in range(2, 8):
            inputs = tuple(states(n))
            for steps in product((-1, 0, 1), repeat=n-2):
                profile = tuple(accumulate((0,)+steps))
                image = set()
                for x in inputs:
                    y = retime(x, profile)
                    self.assertEqual(y, literal(x, profile))
                    self.assertEqual(retime(y, profile, undo=True), x)
                    image.add(y)
                self.assertEqual(image, set(inputs))

    def test_arbitrary_shell(self):
        rng = Random(765)
        for n in range(1, 35):
            for _ in range(20):
                x = tuple(rng.randrange(10) for _ in range(n))
                d = tuple(accumulate(rng.choices((-1, 0, 1), k=n-1),
                                     initial=rng.randrange(-5, 6)))[:n-1]
                y = retime(x, d)
                self.assertEqual(y, literal(x, d))
                self.assertEqual(retime(y, d, undo=True), x)

    def test_too_steep(self):
        for k in range(2, 40):
            y = (2, 0, k+1)
            for _ in range(k):
                y = sweep(y)
            for d, x in (((0, k), (k+1, 0, 0)), ((0, -k), y)):
                self.assertLess(literal(x, d)[1], 0)
                with self.assertRaises(ValueError):
                    retime(x, d)

    def test_bridge_product(self):
        rng = Random(813)
        for n in range(1, 9):
            inputs = tuple(states(n))
            self.assertEqual(count(n, ()), len(inputs))
            for _ in range(30):
                d = list(accumulate(rng.choices((-1, 0, 1), k=n-1)))
                cuts = tuple(accumulate(literal(rng.choice(inputs), d)))
                samples = [(i+1, t, cuts[i]) for i, t in enumerate(d) if rng.randrange(2)]
                self.assertEqual(count(n, samples), sum(compatible(x, samples) for x in inputs))
        self.assertEqual(count(1000, [(300, 41, 300), (600, -231, 600)]),
                         catalan_number(300)**2*catalan_number(400))
        self.assertEqual(count(7, [(2, 1, 3), (2, 1, 2)]), 0)
        self.assertEqual(count(7, [(2, 1, 7), (3, 1, 4)]), 0)
        with self.assertRaises(ValueError):
            count(7, [(2, 0, 4), (5, 4, 6)])
