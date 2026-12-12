from itertools import product
import unittest

from frontier_carrier import (
    count, delete_layer, idle_passage, normalized, reduce_minimum, restore_layer, tick,
)


def compositions(n, m):
    if n == 1:
        yield (m,)
    else:
        for i in range(m+1):
            for tail in compositions(n-1, m-i):
                yield (i,) + tail


class CarrierTests(unittest.TestCase):
    def test_idle_identity(self):
        for size in range(1, 8):
            for w in product(range(4), repeat=size):
                w, _ = reduce_minimum(w)
                if not any(w):
                    continue
                v, layer = delete_layer(w)
                self.assertEqual(restore_layer(v, layer), w)
                x, length, mass = idle_passage(w)
                y, short, moved = idle_passage(v)
                self.assertTrue(normalized(x))
                residual, image = delete_layer(x)
                self.assertEqual((residual, image.size, image.modulus),
                                 (y, layer.size, layer.modulus))
                d = layer.size*short-2*moved
                wraps = sum(z < d for z in layer.positions)
                self.assertEqual((length, mass), (short+2*wraps, moved+layer.size*wraps))
                marks = sorted((z-d) % layer.modulus for z in layer.positions)
                self.assertEqual(image.positions, tuple(marks))

    def test_shells(self):
        for q in range(1, 10):
            for m in range(7):
                left = {(c,) + x for c in (0, 1) if c <= m for x in compositions(q, m-c)}
                while left:
                    root = x = next(iter(left))
                    length = idles = pickups = 0
                    while True:
                        left.remove(x)
                        length += 1
                        idles += int(x[:2] == (0, 0))
                        pickups += x[0]
                        x = tick(x)
                        if x == root:
                            break
                    lap = count(root[0], root[1:])
                    self.assertEqual((lap.length, lap.idles, lap.pickups),
                                     (length, idles, pickups))

    def test_large(self):
        m = 10**120
        self.assertEqual(count(0, (m, 0)).length, 2*m+1)
        self.assertEqual(count(1, (m, m, m)).length, 6)
        lap = count(0, (0, m, 0, m, 0, 2*m, 1, 1))
        self.assertGreater(lap.length, m*m)
        with self.assertRaises(ValueError):
            count(0, ())
        with self.assertRaises(ValueError):
            count(2, (1,))
