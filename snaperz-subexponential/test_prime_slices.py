import unittest

from prime_slices import count, cut_return, prime, step, transfer, unpack
from snaperz import reference_count, states, sweep


class PrimeSlicesTests(unittest.TestCase):
    def test_sweep(self):
        for n in range(1, 11):
            for x in states(n):
                u, v = unpack(x)
                self.assertEqual(x, u+prime(v))
                self.assertEqual(unpack(sweep(x)), step(u, v))
        with self.assertRaises(ValueError):
            unpack(())
        with self.assertRaises(ValueError):
            step((1,), (), 0)

    def test_exchanges(self):
        for total in range(9):
            for m in range(total+1):
                for u in states(m):
                    for v in states(total-m):
                        a, w = u, v
                        for i in range(1, total+1):
                            if len(a) == i and a[-1] == 1:
                                a, w = a[:-1], (1,)+w
                            elif len(a) == i-1 and w[0] == 1:
                                a, w = a+(1,), w[1:]
                            if i >= m:
                                self.assertEqual((a, w), transfer(u, v, i))

    def test_cut_return(self):
        for total in range(9):
            for m in range(total+1):
                outputs = set()
                for u in states(m):
                    for v in states(total-m):
                        a, w, dt = cut_return(u, v)
                        self.assertNotIn((a, w), outputs)
                        outputs.add((a, w))
                        y, z = u, v
                        x = y+prime(z)
                        for i in range(1, dt+1):
                            y, z = step(y, z, m)
                            x = sweep(x)
                            self.assertEqual(sum(x[:m]) == m, i == dt)
                            self.assertEqual(len(y) == m, i == dt)
                            if i < dt:
                                self.assertEqual(x[-1], 0)
                        self.assertEqual((y, z), (a, sweep(w)))
                        self.assertEqual(x, a+sweep(prime(w)))

    def test_suffix(self):
        for n in range(1, 10):
            for m in range(n):
                for u in states(m):
                    for tail in states(n-m):
                        r = next(i for i in range(1, len(tail)+1)
                                 if sum(tail[:i]) == i)
                        _, v = unpack(tail[:r])
                        a, w, dt = cut_return(u, v)
                        x = u+tail
                        z = tail[r:]
                        for _ in range(1, dt):
                            x = sweep(x)
                            z = sweep(z)
                            self.assertGreater(sum(x[:m]), m)
                            self.assertEqual(x[m+r-1], 0)
                            self.assertEqual(x[m+r:], z)
                        self.assertEqual(sweep(x), a+sweep(prime(w)+z))

    def test_canonical(self):
        for n in range(1, 29):
            self.assertEqual(count(n), reference_count(n))
        with self.assertRaises(ValueError):
            count(0)
