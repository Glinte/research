import unittest
from itertools import product

from carry_return_erosion import compatible, lengths
from cyclic_fuss import lifts, parents, ramps, saturated
from fuss_sweep import words


class TestErosion(unittest.TestCase):
    def test_one_step(self):
        for k, n in product(range(1, 5), range(1, 6)):
            for p in words(n, k):
                x = tuple(k*i-w for i, w in enumerate(p))
                u = lengths(x, k)
                self.assertEqual(not any(u), saturated(x, k))
                for y in lifts(x, k):
                    for i, v in enumerate(lengths(y, k)):
                        self.assertGreaterEqual(v, u[i % n]-1)
                        self.assertLessEqual(y[i], x[i % n]+1)
                        if u[i % n]:
                            self.assertGreater(y[i], 0)

    def test_doubling(self):
        for k, n in product(range(1, 4), range(1, 5)):
            for rest in product((0, 1), repeat=n-1):
                bits = (0,)+rest
                if bits.count(0) % 2 == 0:
                    continue
                old = ramps(bits, k)
                self.assertFalse(parents(old, k))
                x, = lifts(old, k)
                path = [x]
                while not saturated(path[-1], k):
                    x, = parents(path[-1], k)
                    path.append(x)
                h = len(path)-1
                self.assertLessEqual(max(old)//k+1, h+(k == 1))
                self.assertLessEqual(max(x)//k+1, 1+(h+1)//k)
                for j, y in enumerate(path):
                    self.assertTrue(compatible(y, k, j, h-j))
                    for i, u in enumerate(lengths(y, k)):
                        if u and u == h-j:
                            self.assertGreater(x[i], 0)


if __name__ == "__main__":
    unittest.main()
