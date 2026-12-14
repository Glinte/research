"""Compare nested grammar operations with ordinary strings and huge known periods."""

from functools import cache
from operator import neg
from random import Random
import unittest

from carry_return_linear import first_nonzero
from carry_return_nested_words import NestedWords, UniformWords, small_prime_stride
from local_history_words import Progression
from test_carry_return_linear import repeat


def build(w, rng, data, depth=2):
    if len(data) <= 3 or not depth:
        return w.build(data)
    if rng.randrange(3):
        stride = rng.randrange(2, 6)
        return w.interleave(build(w, rng, data[i::stride], depth-1) for i in range(stride))
    split = rng.randrange(1, len(data))
    return w.join(build(w, rng, data[:split], depth), build(w, rng, data[split:], depth))


def literal(w, x):
    return [w.at(x, i) for i in range(w.size[x])]


def depth(w, root):
    @cache
    def visit(x):
        if w.children[x]:
            return max(map(visit, w.children[x]))
        if w.terminal(x):
            return 1+max(map(visit, w.value[x].lanes))
        return 0
    return visit(root)


class NestedTests(unittest.TestCase):
    table = NestedWords

    def test_domain(self):
        w = self.table()
        for lanes in ((), (w.letter(1), w.build([0, 0]))):
            with self.assertRaises(ValueError):
                w.interleave(lanes)
        x = w.interleave([w.build([1, 2, 3]), w.build([0, 1])])
        with self.assertRaises(IndexError):
            w.at(x, 5)

    def test_flatten(self):
        w = self.table()
        self.assertEqual(small_prime_stride(12, 3), 72)
        self.assertEqual(small_prime_stride(6, 9), 60)
        self.assertEqual(small_prime_stride(100, 1), 1)
        for bad in (0, -1, 1.5):
            with self.assertRaises(ValueError):
                small_prime_stride(10, bad)
            with self.assertRaises(ValueError):
                w.flatten(w.letter(1), bad)
        self.assertEqual(w.flatten(0, 3), 0)
        rng = Random(74)
        for _ in range(10):
            data = [rng.randrange(7) for _ in range(rng.randrange(10, 250))]
            x = build(w, rng, data, 4)
            for m in (1, 3, 5, 6, 12, 31, 255):
                self.assertEqual(literal(w, w.flatten(x, m)), data)
        x = repeat(w, w.build([0, 1, 2, 0, 3]), 1 << 24)
        for m in (2, 3, 5):
            x = w.interleave([w.image(x, neg)]+[x]*(m-1))
        self.assertEqual(depth(w, x), 3)
        y = w.flatten(x, small_prime_stride(30, 3))
        self.assertEqual(depth(w, y), 2)
        for _ in range(100):
            i = rng.randrange(w.size[x])
            self.assertEqual(w.at(x, i), w.at(y, i))
        x = w.build([0, 1, 2])
        for _ in range(9):
            x = w.interleave([x, w.image(x, neg)])
        self.assertEqual(depth(w, x), 9)
        y = w.flatten(x, small_prime_stride(512, 2))
        self.assertEqual(depth(w, y), 1)
        self.assertEqual(literal(w, x), literal(w, y))

    def test_views(self):
        rng = Random(2937)
        for _ in range(25):
            w = self.table()
            data = [rng.randrange(7) for _ in range(rng.randrange(50, 180))]
            x = build(w, rng, data, 3)
            self.assertEqual(literal(w, x), data)
            self.assertEqual(literal(w, w.image(x, neg)), list(map(neg, data)))
            for i in range(12):
                a, b = sorted(rng.randrange(len(data)+1) for _ in range(2))
                y = w.slice(x, a, b)
                self.assertEqual(literal(w, y), data[a:b])
                self.assertEqual(literal(w, w.sample(y, i, 12)), data[a:b][i::12])

    def test_near(self):
        rng = Random(384)
        for _ in range(80):
            w = self.table()
            data = [rng.randrange(2) for _ in range(rng.randrange(1, 20))]*10
            n = len(data)
            start = rng.randrange(n)
            stop = rng.randrange(start+1, n+1)
            pattern = data[start:stop]
            if rng.randrange(2):
                pattern[rng.randrange(len(pattern))] ^= 1
            x, y = [build(w, rng, content) for content in (pattern, data)]
            lo = max(0, start-rng.randrange(1, len(pattern)+1))
            hi = lo+len(pattern)
            matches = w.near(x, y, lo, hi)
            actual = [] if not matches else list(range(matches.first, matches.last+1, matches.step))
            want = [t for t in range(lo, hi+1) if data[t:t+len(pattern)] == pattern]
            self.assertEqual(actual, want)

    def test_first_errors(self):
        rng = Random(84)
        for _ in range(30):
            w = self.table()
            n = rng.randrange(10, 160)
            a = [rng.randrange(4) for _ in range(n)]
            b = [rng.randrange(2) for _ in range(n)]
            c = [-x-y for x, y in zip(a, b)]
            bad = rng.randrange(n)
            c[bad] += 4
            words = [build(w, rng, data) for data in (a, b, c)]
            self.assertEqual(first_nonzero(w, words), bad)
            self.assertEqual(first_nonzero(w, words, modulus=4), n)

    def test_out_of_order_errors(self):
        w = self.table()
        data = [0]*256
        # The interior length-64 dyadic block starting at 64 first visits
        # 64 mod 3, then the lane containing the earlier failure at 65.
        data[76], data[65] = 1, 6
        x = w.interleave(w.build(data[i::3]) for i in range(3))
        self.assertEqual(w.terminal_sum((x,), 0, len(data), x, None), 65)
        self.assertEqual(w.terminal_sum((x,), 0, len(data), x, 6), 76)
        self.assertEqual(first_nonzero(w, [x]), 65)
        self.assertEqual(first_nonzero(w, [x], binary=True), 76)

    def test_lane_intervals(self):
        rng = Random(5019)
        for _ in range(10):
            w = self.table()
            n = rng.randrange(120, 420)
            data = [rng.randrange(-3, 5) for _ in range(n)]
            inverse = [-x for x in data]
            for _ in range(8):
                inverse[rng.randrange(n)] += rng.choice((2, 3, 4))
            x = w.interleave(build(w, rng, data[i::3], 3) for i in range(3))
            y = w.interleave(build(w, rng, inverse[i::5], 2) for i in range(5))
            for modulus in (None, 2, 4, 6):
                a, b = sorted(rng.randrange(n+1) for _ in range(2))
                bad = next((i for i in range(a, b)
                            if (data[i]+inverse[i]) % (modulus or 99)), b)
                self.assertEqual(w.terminal_sum((x, y), a, b-a, x, modulus), bad-a)

    def test_interleaved_pulses(self):
        w = self.table()
        q = 1 << 8
        period = 2*q*(q+1)

        def pulses(step, times):
            return repeat(w, w.join(w.letter(1), repeat(w, w.letter(0), step-1)), times)

        x = w.interleave([pulses(q, q+1), pulses(q+1, q)])
        text = repeat(w, x, 1 << 8)
        a, b = w.slice(text, 0, 2*period), w.slice(text, 0, 4*period)
        self.assertEqual(w.near(a, b, 0, 2*period), Progression(0, 2*period, period))
        cut = period+17
        size = w.size[text]
        negative = w.join(w.image(w.slice(text, 0, cut), neg),
                          w.image(w.slice(text, cut, size), neg))
        self.assertEqual(first_nonzero(w, [text, negative]), size)
        late = w.join(w.slice(negative, 0, size-1), w.letter(1))
        self.assertEqual(first_nonzero(w, [text, late]), size-1)


class UniformTests(NestedTests):
    table = UniformWords

    def test_complete_match_views(self):
        rng = Random(107)
        for _ in range(10):
            w = self.table()
            data = [rng.randrange(4) for _ in range(250)]
            text = w.interleave(build(w, rng, data[i::3], 3) for i in range(3))
            pat = data[83:182]
            pattern = w.interleave(build(w, rng, pat[i::5], 2) for i in range(5))
            self.assertEqual(w.near(pattern, text, 63, 135), Progression(83, 83))
            for x, start, step, size in w.table.views:
                self.assertLess(start, step)
                self.assertEqual(size, len(range(start, w.size[x], step)))

    def test_composed_views(self):
        rng = Random(21367)
        w = self.table()
        for _ in range(20):
            data = [rng.randrange(6) for _ in range(243)]
            x = build(w, rng, data, 4)
            n = len(w.size)
            v = w.table
            for s in range(1, 14):
                start = rng.randrange(32)
                view = v.view(x, start, s, len(data[start::s]))
                inner = v.sample(view, 1, 3)
                self.assertEqual(literal(v, inner), data[start::s][1::3])
            # Recursive sampling leaves the original stored grammar alone.
            self.assertEqual(len(w.size), n)
