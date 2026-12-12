import unittest
from random import Random

from depth_layers import depths
from rank_contour import Tour, child, move, parent, switches, tree_step, tree_sweep
from snaperz import states, sweep


class RankContourTests(unittest.TestCase):
    def test_subtrees(self):
        for n in range(2, 10):
            t = Tour(n)
            counts = {}
            for d in sorted((depths(x) for x in states(n)), key=sum, reverse=True):
                counts[d] = 1+sum(counts[v] for j in range(1, n)
                                  if (v := child(d, j)) is not None)
                self.assertEqual(t.subtree(d), counts[d])
                y = t.one
                for i in switches(d):
                    y = child(y, i)
                self.assertEqual(y, d)
                if d != t.one:
                    k = parent(d)
                    self.assertLess(move(d, k)[k], d[k])

    def test_order(self):
        for n in range(2, 10):
            t = Tour(n)
            d = t.one
            for i in range(t.size):
                self.assertEqual(t.locate(d), (i*(n-1), i))
                self.assertEqual(t.state(i), d)
                for k in range(1, n):
                    self.assertEqual(not any(d[k:]), i < t.cat[k])
                if i < t.cat[n-1] and n > 2:
                    self.assertEqual(Tour(n-1).state(i), d[:-1])
                d = tree_sweep(d)
            self.assertEqual(d, t.one)
            self.assertEqual(t.locate(t.root).marks, t.size-n+1)

    def test_all_slots(self):
        for n in range(2, 8):
            t = Tour(n)
            d = t.one
            for k in range(t.slots):
                j = k % (n-1)+1
                self.assertEqual(t.locate(d, j), (k, (k+n-2)//(n-1)))
                self.assertEqual(t.slot(k), (d, j))
                self.assertEqual(t.slot(t.successor(k)), (move(d, j), j % (n-1)+1))
                d = tree_step(d, j)
            for x in states(n):
                k = t.locate(depths(x)).slot
                for _ in range(n-1):
                    k = t.successor(k)
                self.assertEqual(t.slot(k), (depths(sweep(x)), 1))

    def test_large(self):
        rng = Random(323)
        for n in (16, 29, 55, 96):
            t = Tour(n)
            for k in (t.slots-1, rng.randrange(t.slots)):
                d, i = t.slot(k)
                self.assertEqual(t.locate(d, i).slot, k)
            self.assertEqual(t.locate(t.root).marks, t.size-n+1)
