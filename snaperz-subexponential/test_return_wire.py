from itertools import product
import unittest

from arithmetic_return_family import CANONICAL_FAMILIES, Family, decode_canonical, inverse_sweep
from defect_front import front
from rank_group import scans
from return_wire import commutes, prescribe, previous
from sixteen_section import is_catalan
from snaperz import states


class ReturnWireTests(unittest.TestCase):
    def test_inverse(self):
        for d, q in product(range(3), repeat=2):
            f = Family(d, q)
            for n in range(1, 8):
                for x in states(n):
                    y, _ = f.step(x)
                    self.assertEqual(previous(f, y), x)

    def test_prescribed(self):
        for f in (Family(0, 0), Family(0, 2), Family(1, 0), Family(2, 1),
                  Family(3, 5), *list(CANONICAL_FAMILIES.values())[:-1]):
            for seq in product((4, 5, 6), repeat=3):
                x = prescribe(f, seq, 2)
                self.assertTrue(is_catalan(x))
                self.assertEqual(len(x), 10+3*sum(seq)+(3*f.constant-4)*len(seq))
                for a in seq:
                    y = previous(f, x)
                    self.assertEqual(f.step(y), (x, a+f.constant))
                    self.assertEqual(y[0], a)
                    x = y

    def test_sixteen_physical(self):
        f = CANONICAL_FAMILIES[16]
        seq = (6, 4, 10)
        x = prescribe(f, seq, 6)
        y = decode_canonical(x, 16)
        self.assertTrue(is_catalan(y))
        self.assertIsNone(front(y))
        self.assertEqual(y[:17], (20,)+(0,)*16)
        for a in seq:
            x = previous(f, x)
            self.assertEqual(x[0], a)
            for j in range(1, 467+a):
                y = inverse_sweep(y)
                self.assertEqual(y[0] >= 17 and not any(y[1:17]), j == 466+a)
                self.assertEqual(y[0] >= 17, j > 466)
            self.assertEqual(y, decode_canonical(x, 16))
            self.assertIsNone(front(y))

    def test_two_scans(self):
        for n in range(2, 10):
            a, b = scans(n)
            for x, u, v in zip(states(n), a, b):
                self.assertEqual(commutes(x), u == v, x)

    def test_invalid(self):
        for seq, p in (((), 0), ((3,), 2), ((4,), -1)):
            with self.assertRaises(ValueError):
                prescribe(Family(0, 1), seq, p)
