import unittest
from itertools import product

from carry_return_counter import advance, circular, count, counters, decode, gate, inverse
from cyclic_fuss import parents
from fuss_sweep import count as reference_count
from fuss_sweep import sweep, inverse as reference_inverse, words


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

    def test_section(self):
        for k, m in product(range(1, 5), range(1, 6)):
            L = k*(m-1)
            for y in words(m, k):
                c = counters(y, k)
                masses = tuple(a//k for a in c)
                self.assertEqual(decode(masses, k), y)
                self.assertEqual(advance(c, k), counters(inverse(y, k), k))
                u = y
                for _ in range(L-1):
                    u = sweep(u, k)
                self.assertEqual(bool(masses[-1]), u[-1] == L)

    def test_count(self):
        for n in range(1, 29):
            for paired in (False, True):
                self.assertEqual(count(n, paired), reference_count(n))


if __name__ == "__main__":
    unittest.main()
