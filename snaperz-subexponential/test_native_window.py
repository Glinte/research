from collections import Counter
from itertools import product
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from defect_front import front
from native_window import (
    DRIVE, certificate, encode, geometry, minimum_width, special_timer, timer,
    timer_certificate, witness,
)
from snaperz import sweep
from through_queue import graph, words


class NativeWindowTests(unittest.TestCase):
    def test_code(self):
        delays, windows = certificate()
        self.assertEqual(delays, Counter(dict(zip(range(1, 16, 2),
                                                (24, 8, 8, 9, 7, 4, 4, 2)))))
        self.assertTrue(all(i >= 0 and j < 4 for i, j in windows))
        g, z, _ = graph(DRIVE, sector=1)
        self.assertEqual(set(words(g, z, 48)),
                         {encode(bits) for bits in product(range(2), repeat=7)})

    def test_timers(self):
        timer_certificate()
        for k in range(68, 232, 2):
            x = timer(k)
            self.assertIsNone(front(x))
            self.assertEqual(x[-1], 1)
            for i in range(1, k+1):
                x = inverse_sweep(x)
                self.assertEqual(x[-1], i == k)
        for size in (24, 25, 50, 93):
            x = special_timer(size)
            for i in range(1, 2*size+21):
                x = inverse_sweep(x)
                self.assertEqual(x[-1], i == 2*size+20)

    def test_splices(self):
        rng = Random(48)
        for k, returning in ((169, False), (170, True), (172, True),
                             (256, True), (338, True), (512, False)):
            head = 32 if k == 256 else 18
            n = minimum_width(k, head, returning)+(8 if k == 338 else 0)
            b = 7*geometry(k)[1]
            data = [(0,)*b, (1,)*b, tuple(rng.randrange(2) for _ in range(b))]
            cases = [witness(k, d, n, head, returning) for d in data]
            self.assertEqual(len({x[c:] for x, y, c in cases}), 1)
            self.assertEqual(len({y[:c] for x, y, c in cases}), 1)
            self.assertEqual(len({x[:c] for x, y, c in cases}), 3)
            self.assertEqual(len({y[c:] for x, y, c in cases}), 3)
            for x, y, c in cases:
                self.assertEqual(len(x), n)
                self.assertIsNone(front(x))
                self.assertIsNone(front(y))
                self.assertGreaterEqual(inverse_sweep(x)[0], head)
                self.assertEqual(inverse_sweep(x)[1:head], (0,)*(head-1))
                if returning:
                    self.assertEqual(y[-1], 1)
                for i in range(1, k+1):
                    y = sweep(y)
                    if returning:
                        self.assertEqual(y[-1], i == k)
                self.assertEqual(y, x)

    def test_guards(self):
        for k in (168, 169, 171):
            with self.assertRaises(ValueError):
                witness(k, (0,)*7)
        for kwargs in (dict(head=17), dict(n=701), dict(n=240)):
            with self.assertRaises(ValueError):
                witness(170, (0,)*7, **kwargs)
