from itertools import product
import unittest

from facilitated_sweep import fredkin_sweep
from ramp_matrix import diagonal, ramps
from snaperz import reference_count


class RampMatrixTests(unittest.TestCase):
    def test_splices(self):
        for n in range(3, 42):
            for shift in {0, -(n//5), n//5 if n>=8 else 0}:
                indices, rows, cols = ramps(n, shift)
                root = '1'*n+'0'*(n-1)
                for i in indices:
                    p, p1, q = rows[i]
                    self.assertTrue(all(len(w) == n+shift for w in rows[i]))
                    for j in indices:
                        s, s1, t = cols[j]
                        word = p+s
                        self.assertEqual(len(word), 2*n-1)
                        self.assertEqual(word.count('1'), n+j-i)
                        self.assertEqual(fredkin_sweep(word), p1+s1)
                        for step in range(2*i+j):
                            self.assertEqual(word == root, i == j and step == i)
                            self.assertEqual(word[-1], '0')
                            if step == i:
                                self.assertEqual(word, '1'*(n+j-i)+'0'*(n+i-j-1))
                            word = fredkin_sweep(word)
                        self.assertEqual(word, q+t)

    def test_diagonal_full_domain(self):
        for n in range(3, 9):
            count = reference_count(n)
            root = '1'*n+'0'*(n-1)
            for m, terminal in ((2, False), (2, True), (4, False), (11, False)):
                g, h = {}, {}
                # Give *every* alien cycle with zero cost modulo m
                # a nonzero slope indicator. Others get a free constant.
                for raw in product('01', repeat=2*n-1):
                    x = ''.join(raw)
                    if x in h:
                        continue
                    cycle = []
                    while True:
                        cycle.append(x)
                        x = fredkin_sweep(x)
                        if x == cycle[0]:
                            break
                    cost = [int(y[-1]) if terminal else 1 for y in cycle]
                    total = sum(cost)
                    active = (root in cycle or total % m == 0)
                    value = len(h) % m
                    for y, k in zip(cycle, cost):
                        g[y] = int(active and not terminal)
                        h[y] = value
                        value = (value+k*active-total*(y == root)) % m
                goal = count['epsilon'] if terminal else count['period'] % m
                d = diagonal(n, h.__getitem__, g.__getitem__, m)
                self.assertTrue(all(x == goal*(i == j)
                                    for i, row in enumerate(d)
                                    for j, x in enumerate(row)))

    def test_bad_width(self):
        with self.assertRaises(ValueError):
            ramps(2)


if __name__ == '__main__':
    unittest.main()
