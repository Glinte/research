"""Finite-support and pumping checks for external divider controls."""

import unittest
from itertools import product

from divider_group import apply, drive


def step(x, bit, inverse=False):
    if inverse:
        old = []
        for a in x:
            carry = old[-1] == 0 if old else bit
            old.append((a-carry) % 4)
        return tuple(old)
    return tuple((a+(x[i-1] == 0 if i else bit)) % 4 for i, a in enumerate(x))


def run(x, word):
    for bit in word:
        x = step(x, bit)
    return x


class PaddingTest(unittest.TestCase):
    def test_support(self):
        for p in (1, 2, 3):
            for word in product(range(2), repeat=p):
                action = drive(p+2, word)
                for x in product(range(4), repeat=p+2):
                    y = x
                    for _ in range(p):
                        y = step(y, 0, inverse=True)
                    z = run(y, word)
                    self.assertEqual(z, apply(action, x))
                    self.assertEqual(z[p:], x[p:])

    def test_opposite_halves_and_prefix_order(self):
        # The rotation puts the inserted run first in chronological order.
        base = (1, 0, 0, 0)
        for tile in ((0,), (1,), (1, 0), (0, 1)):
            for phase in range(len(base)):
                u = base[phase:]+base[:phase]
                padded = tile*((256-len(base))//len(tile))+u
                self.assertNotEqual(padded[:128], padded[128:])
                for prefix in product(range(4), repeat=4):
                    x = prefix+(sum(prefix) % 4,)
                    y = x
                    for bit in reversed(tile*(4//len(tile))):
                        y = step(y, bit, inverse=True)
                    z = run(y, u)
                    self.assertEqual(z, run(x, padded))
                    self.assertEqual(z[4:], x[4:])
