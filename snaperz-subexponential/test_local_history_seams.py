import unittest
from itertools import product
from math import lcm

from frontier_retention import untriangle
from frontier_rotation import decode
from local_history_seams import (PRICE, REGISTER, SPACING, certificate, parameters,
                                 positive)
from snaperz import sweep


def scanner(bit):
    """Two-letter tape (4,0) at its first active boundary."""
    z = REGISTER[bit] + (0,)*(12-len(REGISTER[bit]))
    code = (6,) + (1,)*SPACING + (0, 0) + untriangle(z)
    return (1,) + decode(code)


class ActiveSeams(unittest.TestCase):
    def test_instructions(self):
        self.assertTrue(certificate())

    def test_physical_timing(self):
        i = SPACING+1
        for b in (0, 1):
            x = scanner(b)
            self.assertEqual(len(x), sum(x))
            for _ in range(i+3):
                x = sweep(x)
            for row in positive(REGISTER[b], 4)[2]:
                self.assertEqual(x[i+2:i+2+len(row)], row)
                self.assertFalse(any(x[i+2+len(row):]))
                x = sweep(x)

    def test_neutral_passage(self):
        for z in product(range(4), repeat=5):
            s = (2, 2, 0) + z
            x = (1,) + s
            for expected in ((3, 0, 1), (2, 2, 0)):
                x, s = sweep(x), sweep(s)
                self.assertEqual(x[:3], expected)
                self.assertEqual(x[3:], s[2:])
            self.assertEqual(sweep(x), (1,) + sweep(s))

    def test_coupled_marker(self):
        i = SPACING+1
        w = i+13
        hits = {11 + 111*h + u: u % 3 for h in range(15) for u in range(48)}
        for a, b in product(range(2), repeat=2):
            left, right = scanner(a), scanner(b)
            for _ in range(i+2):
                left = sweep(left)
            joint = left[:w]+right
            for t in range(1, PRICE+4):
                joint = sweep(joint)
                left, right = sweep(left), sweep(right)
                self.assertFalse(any(left[w:]))
                expected = left[:w]+right
                if not a and t in hits:
                    u = hits[t]
                    self.assertEqual(left[w-1], 1)
                    if u < 2:
                        triple = ((3, 0, 1), (2, 2, 0))[u]
                        expected = left[:w-1] + triple + right[2:]
                self.assertEqual(joint, expected)

    def test_product_clock(self):
        for r in (1, 2, 3, 10, 100):
            data = parameters(r)
            self.assertEqual(data.period, lcm(*(data.turn*(j+1) for j in range(1, r+1))))
            self.assertGreaterEqual(data.min_endpoints*(r+1), 2**r)
            self.assertLess(data.active_width*r, data.width)
            self.assertEqual(data.cover, data.turn*(r+1))
