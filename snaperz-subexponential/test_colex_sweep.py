import unittest
from random import Random

from colex_sweep import Jumps, increment, rank, state
from depth_layers import depths
from depth_layers import state as occupancy
from rank_contour import move
from snaperz import catalan_number, reference_count, states, sweep


def correction(x, i):
    y = move(depths(x), i)
    j = i-1-y[i-1]
    return occupancy(y) if any(v != 1 for v in x[:j]) else x


class ColexTests(unittest.TestCase):
    def test_increment(self):
        for n in range(1, 10):
            size = catalan_number(n)
            for x in states(n):
                u = rank(x)
                self.assertEqual(state(n, u), x)
                self.assertEqual(rank(increment(x)), (u+1) % size)
                for k in range(1, n):
                    self.assertEqual(u < catalan_number(k), x[k:] == (1,)*(n-k))

    def test_layers(self):
        for n in range(2, 9):
            grammar = Jumps(n)
            self.assertEqual(grammar.size, catalan_number(n))
            for x in states(n):
                u = rank(x)
                for i in range(1, n):
                    y = correction(x, i)
                    d = grammar.jump(i, u)
                    self.assertEqual(u+d, rank(y))
                    self.assertEqual(grammar.jump(i, u+d), -d)
                self.assertEqual(grammar.successor(u), rank(sweep(x)))

    def test_large(self):
        rng = Random(534)
        for n in (14, 28, 47):
            g = Jumps(n)
            self.assertLess(len(g.rules), 2*n**3)
            for _ in range(30):
                u = rng.randrange(g.size)
                x = state(n, u)
                self.assertEqual(rank(x), u)
                self.assertEqual(g.successor(u), rank(sweep(x)))
            self.assertEqual(g.successor(rank((n,)+(0,)*(n-1))),
                             rank((n-1, 1)+(0,)*(n-2)))

    def test_clock(self):
        for n in range(1, 23):
            self.assertEqual(Jumps(n).count(), reference_count(n))
