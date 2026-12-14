import unittest

from peak_gap_moments import activation_parts
from snaperz import states
from terminal_atom_growth import denominators, diagonal, differences
from terminal_atoms import cover
from terminal_boltzmann import compile_polynomials


def inverse_cover(x, allowance):
    blocks = activation_parts(x)
    if blocks is None:
        return False
    room = allowance-1
    for h, row in reversed(blocks):
        if h > room:
            return False
        room += len(row)
    return True


class GrowthTest(unittest.TestCase):
    def test_denominators(self):
        for h, d in enumerate(denominators(10, 9)):
            w = "0"*(h+1)
            p = compile_polynomials(h+1, target=w).polynomial(w)
            self.assertEqual(d, list(p)+[0]*(len(d)-len(p)))
            self.assertFalse(any(d[h+2:]))

    def test_diagonal(self):
        for u in (1, 2, 3, 5, 11):
            for m, k in enumerate(diagonal(8, u)):
                self.assertEqual(sum(cover(x, u) for x in states(m)), k)
                self.assertEqual(sum(inverse_cover(x, u) for x in states(m)), k)
        self.assertEqual(diagonal(19)[-1], diagonal(18, 2)[-1])

    def test_negative_difference(self):
        data = differences(11, 246)
        self.assertEqual([(i, h, k) for i, row in enumerate(data)
                          for h, k in enumerate(row) if k < 0],
                         [(11, h, -1) for h in range(242, 246)])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            diagonal(8, 0)
