from itertools import product
from unittest import TestCase

from height_rows import back, saturated
from height_window import graphs
from mass_kernel_saturation import (
    Readings, after, certificate, components, inequalities, repeats,
)


def direct(z, g):
    """Test the claimed reachability by uniquely descending from C(z)."""
    if all(z):
        return False
    y = tuple(a for bit in z for a in (2*bit, 1))
    for i in range(2*g):
        if not any(y):
            return False
        y = back(y)
        if i == 1 and not saturated(y):
            return False
    return set(y[::2]) <= {0, 2} and set(y[1::2]) == {1}


class SaturationTest(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tables = {info[0]: x for info, x in graphs()}

    def test_paired_successor(self):
        for g in range(1, 15):
            y = after(self.tables[g], g)
            for n in range(1, 8):
                for z in product((0, 1), repeat=n):
                    self.assertEqual(y.supports(z), direct(z, g), (g, z))

    def test_intersection(self):
        for g, j in [(3, 5), (7, 7), (15, 30), (7, 28)]:
            x, y = self.tables[g], self.tables[j]
            for opposite in (False, True):
                a = Readings(x).intersect(Readings(y), opposite)
                b = Readings(x, 1).intersect(Readings(y, 1), opposite)
                for n in range(1, 8):
                    for z in product((0, 1), repeat=n):
                        ok = x.supports(z) and y.supports(tuple(u ^ opposite for u in z))
                        self.assertEqual(a.supports(z), ok)
                        self.assertEqual(b.supports(z), ok)

    def test_repeated_shift(self):
        for g, j, expected in [(7, 21, False), (15, 30, True), (17, 17, True)]:
            x = Readings(after(self.tables[g], g), 2)
            y = x.intersect(Readings(self.tables[j], 2))
            z, = [a for a in components(y) if any(len(row) > 1 for row in a.edges)]
            self.assertEqual(repeats(z, g, g), expected)
            if expected:
                self.assertFalse(repeats(z, g, g-1))

    def test_full_certificate(self):
        isolated, successive, periodic, siblings = certificate()
        self.assertEqual(isolated, {1, 2, 4, 5, 6})
        self.assertEqual(successive, {(7, 21)})
        self.assertEqual(periodic, {
            (15, 15, 15), (15, 30, 15), (17, 17, 17), (18, 18, 18),
            (21, 21, 21), (30, 15, 15), (30, 30, 15),
        })
        self.assertEqual(siblings, {(7, 7), (7, 28)})
        self.assertTrue(inequalities())
