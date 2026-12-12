import unittest

from arithmetic_return_family import inverse_sweep
from peak_gap_code import encode
from peak_gap_terminal import count as original
from snaperz import states, sweep
from terminal_recursion_growth import count, tree
from test_terminal_recursion_dyck import active


def post_right(x):
    j = active(x)
    return j > 0 and x[j] == 1 and x[j-1] > 0


class GrowthTests(unittest.TestCase):
    def test_orders(self):
        for r in range(2, 11):
            codes = {x: encode(x[:active(x)]) for x in states(r) if post_right(x)}
            leaves = sorted((x for x in codes if codes[x] is not None), key=codes.get)
            index = {x: i for i, x in enumerate(leaves)}
            t = tree(r)
            c = t.growth()
            self.assertEqual(len(leaves), len(t.runs))
            for i, x in enumerate(leaves):
                self.assertEqual(c.heights[i], active(x))
                y = sweep(x)
                s = g = 0
                while y not in index:
                    if active(y) == active(x):
                        g += 1
                    else:
                        s += 1
                    y = sweep(y)
                self.assertEqual((t.runs[i], t.stays[i], t.successor[i]),
                                 (s, g, index[y]))
                y = inverse_sweep(x)
                d = 1
                while active(y) < active(x):
                    d += 1
                    y = inverse_sweep(y)
                self.assertEqual(active(y), active(x))
                self.assertEqual(c.duration[i], d)

    def test_heads(self):
        for r in range(2, 11):
            c = tree(r).growth()
            t = c.grow()
            h = t.growth().heights
            base = [0]
            for g in c.stays:
                base.append(base[-1]+g+2)
            heads = {first+b: (i, b) for i, first in enumerate(base[:-1]) for b in (0, 1)}
            for u, state in heads.items():
                period = visits = 0
                while True:
                    period += 1+t.stays[u]+t.runs[u]
                    if h[u] == r:
                        visits += 1+t.stays[u]
                    u = t.successor[u]
                    if u in heads:
                        break
                self.assertEqual(c.advance(*state), (heads[u], period, visits))

    def test_packed(self):
        for n in range(2, 15):
            c = original(n)
            self.assertEqual(count(n), (c.period, c.visits))

    def test_validation(self):
        for n in (0, 1, 4.0):
            with self.assertRaises(ValueError):
                tree(n)
            with self.assertRaises(ValueError):
                count(n)


if __name__ == "__main__":
    unittest.main()
