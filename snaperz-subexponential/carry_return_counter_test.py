import unittest
from itertools import product

from carry_return_counter import circular, gate, inverse
from cyclic_fuss import parents
from fuss_sweep import inverse as reference_inverse, words


def sites(y, k, shift=0):
    row = [0]*(k*len(y))
    for i, h in enumerate(y):
        row[(k*i-h+shift) % len(row)] += 1
    return tuple(row)


class TestCounter(unittest.TestCase):
    def test_flux(self):
        for k, c, w in product(range(1, 7), range(65), range(16)):
            d, z = gate(c, w, k)
            self.assertEqual(c//k+w, d//k+z)

    def test_finite(self):
        for k, m in product(range(1, 6), range(1, 6)):
            for y in words(m, k):
                self.assertEqual(inverse(y, k), reference_inverse(y, k))

    def test_circular(self):
        for k, m in product(range(1, 5), range(1, 5)):
            for y in words(m, k):
                v = tuple(k*i-p for i, p in enumerate(y))
                row = sites(v, k)
                expected = [sites(x, k, 1) for x in parents(v, k)]
                for r in range(len(row)):
                    self.assertCountEqual(
                        circular(row[r:]+row[:r], k),
                        [z[r:]+z[:r] for z in expected],
                    )
                if not expected:
                    self.assertCountEqual(
                        circular(row+row, k),
                        [sites(x, k, 1) for x in parents(v+v, k)],
                    )


if __name__ == "__main__":
    unittest.main()
