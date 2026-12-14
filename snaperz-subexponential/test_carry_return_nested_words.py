"""Compare nested grammar operations with ordinary strings and huge known periods."""

from operator import neg
from random import Random
import unittest

from carry_return_linear import first_nonzero
from carry_return_nested_words import NestedWords, UniformWords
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
