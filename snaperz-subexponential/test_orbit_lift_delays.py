from collections import Counter
from itertools import product
from math import gcd
from random import Random
import unittest

from critical_shift import encode as right_code, shift
from orbit_lift_delays import (
    _edges, certificate, delay_graph, encode, first_count, period_counts,
)
from orbit_lift_returns import components, restrict
from orbit_lift_waves import reflect
from ring_dynamics import ring_inverse
from snaperz import states
from test_bulk_stationary import compositions


def advance(x, t):
    for _ in range(t):
        x = ring_inverse(x)
    return x


def direct(m, h):
    g = {(q, b): list(_edges((q, b), h))
         for b in range(1 << h) for q in states(m+b.bit_count())}
    return {v: edges for s in components(g)
            for v, edges in restrict(g, s).items()}


class DelayWaves(unittest.TestCase):
    def test_graph(self):
        for size in range(2, 8):
            for m in range(1, size):
                h = size-m
                g = delay_graph(m, h)
                self.assertEqual(g, direct(m, h))
                for s in components(g):
                    queue = []
                    v = next(iter(s))
                    for _ in range(len(s)):
                        queue.append(v[0])
                        (v, _), = g[v]
                    length = len(s)//gcd(h, len(s))
                    x = sum((queue[(-j*h) % len(s)] for j in range(length)), ())
                    self.assertEqual(advance(x, h), shift(x, m))

    def test_minimum(self):
        rows = certificate()
        self.assertEqual(len(rows), 27)
        self.assertEqual({w: s for w, s in rows.items() if s[1]},
                         {(3, 8): (28, 2)})

    def test_code_across_blocks(self):
        random = Random(31)
        for k in (1, 2, 5):
            bits = tuple(random.randrange(2) for _ in range(8*k))
            x = encode(bits)
            self.assertEqual(ring_inverse(x), shift(encode(shift(bits, 3)), -21))
            self.assertEqual(advance(x, 8), shift(x, 3))
            self.assertEqual(advance(x, 19), encode(shift(bits, 1)))
            y, p, r = reflect(x, 8, -3)
            self.assertEqual((p, r), (11, 3))
            self.assertEqual(advance(y, p), shift(y, -r))

    def test_period_counts(self):
        for right in (False, True):
            for n in range(1, 8):
                p, r = (11, 3) if right else (8, -3)
                total = sum(max(x) > 1 and advance(x, p) == shift(x, -r)
                            for x in compositions(n, n))
                self.assertEqual(first_count(n, right=right), total)
            encode_word = right_code if right else encode
            counts = Counter()
            size = 11 if right else 8
            for b in product((0, 1), repeat=size):
                x = encode_word(b)
                self.assertEqual(advance(x, 19), encode_word(shift(b, -1 if right else 1)))
                d = next(i for i in range(1, size+1) if b == shift(b, i))
                counts[19*d] += 57
            self.assertEqual(period_counts(57, right=right), counts)
            for n in (285, 570, 57*70):
                self.assertEqual(sum(period_counts(n, right=right).values()),
                                 first_count(n, right=right))
            self.assertEqual(first_count(57*10**500, right=right, modulus=13),
                             (10+57*pow(2, size*10**500, 13)) % 13)

    def test_invalid(self):
        for args in ((1, 0), (False, 1), (-1, 3)):
            with self.assertRaises(ValueError):
                delay_graph(*args)
        for b in ((), (1,), (2,)*8):
            with self.assertRaises(ValueError):
                encode(b)
