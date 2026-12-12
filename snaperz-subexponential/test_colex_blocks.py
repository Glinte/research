import unittest
from random import Random

from colex_blocks import Block, binary_sample
from colex_sweep import Jumps, ballot, rank, state


class FusedTests(unittest.TestCase):
    def test_orders(self):
        for n in range(2, 9):
            g = Jumps(n)
            for gates in ((), range(3, n), range(n-1, 0, -1),
                          list(range(n-1, 2, -3))*3, (n-1,)):
                layer = Block(n, gates)
                self.assertEqual(layer.size, g.size)
                for j in range(g.size):
                    r = j
                    for i in gates:
                        r += g.jump(i, r)
                    self.assertEqual(layer.successor(j), r)

    def test_subset(self):
        rng = Random(23)
        n = 30
        gates = (3, 5, 6, 4, 3)*17
        g = Jumps(n)
        layer = Block(n, gates)
        self.assertLess(layer.calls, 100000)
        for _ in range(100):
            j = r = rng.randrange(g.size)
            for i in gates:
                r += g.jump(i, r)
            self.assertEqual(layer.successor(j), r)

    def test_samples(self):
        for n in (4, 9, 14, 17, 26):
            g = Jumps(n)
            for last in range(3, n):
                for first in {1, last//2, last-1}:
                    size = min(last//3, (last-first+2)//2)
                    lengths = []
                    for j in range(size):
                        site = last-3*size+1+3*j
                        gate = last-2*size+2+2*j
                        lengths.append(ballot(site, gate))
                    shifts = set()
                    for bits in range(1 << size):
                        x = binary_sample(n, first, last, bits)
                        p = r = rank(x)
                        self.assertEqual(state(n, p), x)
                        for i in range(first, last+1):
                            r += g.jump(i, r)
                        shifts.add(r-p)
                        self.assertEqual(r-p, sum(w if bits >> j & 1 else -w
                                                  for j, w in enumerate(lengths)))
                    self.assertEqual(len(shifts), 1 << size)
