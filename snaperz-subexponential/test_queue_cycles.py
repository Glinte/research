import unittest
from itertools import product

from queue_cycles import cycles, drive, events, lifts
from ring_dynamics import predecessors, ring_inverse
from ring_spatial_basin import primitive_word
from snaperz import states


def least(x):
    return min(x[i:]+x[:i] for i in range(len(x)))


def direct(tile, t):
    seen = set()
    result = set()
    for x in product((0, 1), repeat=t):
        path = {}
        while x not in seen and x not in path:
            path[x] = len(path)
            x = drive(tile, x)
        if x in path:
            result.add(least(tuple(path)[path[x]:]))
        seen.update(path)
    return result


class CycleTests(unittest.TestCase):
    def test_arbitrary_bits(self):
        for n in range(1, 7):
            for x in states(n):
                for t in range(7):
                    observed = cycles(x, t)
                    self.assertEqual({least(v) for v, _ in observed}, direct(x, t))
                    for v, q in observed:
                        self.assertEqual(tuple(drive(x, a) for a in v), v[1:]+v[:1])
                        self.assertEqual(sum(map(len, q)), n*len(q))
                        self.assertEqual(len(q) & (len(q)-1), 0)

    def test_ring_bijection(self):
        for n in range(1, 7):
            for x in states(n):
                if primitive_word(x) != x:
                    continue
                frontier = {(x,)}
                for t in range(8):
                    more = set()
                    for q in frontier:
                        word = sum(q, ())
                        expected = set()
                        for y in predecessors(word*2):
                            u = primitive_word(y)
                            if u != (1,):
                                expected.add(least(u))
                        children = lifts(q)
                        self.assertEqual(len(children), len(expected))
                        self.assertEqual({least(c.tile()) for c in children}, expected)
                        for c in children:
                            y = c.tile()
                            self.assertEqual(primitive_word(y), y)
                            self.assertEqual(least(primitive_word(ring_inverse(y))), least(word))
                            more.add(c.queues)
                    frontier = more

    def test_two_paths(self):
        self.assertEqual([(t, kind, len(q)) for t, kind, q in events((1,), 1000)], [
            (0, 'double', 1), (1, 'double', 2), (5, 'double', 4),
            (15, 'double', 8), (303, 'split', 16),
            (451, 'double', 16), (623, 'double', 16)])
        cc = cycles((1,), 452)
        self.assertEqual([len(c) for c, q in cc], [32, 16])
        for c, q in cc:
            self.assertEqual(tuple(drive((1,), x) for x in c), c[1:]+c[:1])
            self.assertEqual(len(set(c)), len(c))
            indices = [1, 2, 6, 16]+([452] if len(c) == 32 else [])
            for j, x in enumerate(c):
                self.assertEqual(sum(x[t-1] << k for k, t in enumerate(indices)), j)

    def test_bad_arguments(self):
        for x in ((), (0, 2), (3, 0), (1, 2, -1), (True,)):
            with self.assertRaises(ValueError):
                cycles(x, 0)
        with self.assertRaises(ValueError):
            cycles((1,), -1)
