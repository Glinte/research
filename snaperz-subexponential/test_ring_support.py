from collections import defaultdict
from math import comb
import unittest

from ring_dynamics import ring_inverse
from ring_support import Impossible, Support
from support_history import support
from support_wave import horizon, pair
from test_bulk_stationary import compositions


def follow(x, length):
    history = []
    for _ in range(length):
        history.append(support(x))
        x = ring_inverse(x)
    return tuple(history), x


def rotation(x, i):
    return x[i:] + x[:i]


class RingSupportTests(unittest.TestCase):
    def test_exact_fibres(self):
        for n in range(1, 6):
            for m in range(8):
                xs = list(compositions(m, n))
                for length in (1, 2, 4):
                    by_word = defaultdict(list)
                    for x in xs:
                        word, y = follow(x, length)
                        by_word[word].append((x, y))
                    for word, pairs in by_word.items():
                        rule = Support.word(word)
                        self.assertEqual(rule.count(m), len(pairs))
                        self.assertEqual([rule.advance(x) for x, _ in pairs],
                                         [y for _, y in pairs])
                        if length > 1:
                            self.assertEqual(rule, Support.word(word[:1]) +
                                             Support.word(word[1:]))
                        if all(map(any, zip(*word))):
                            self.assertGreaterEqual(sum(rule.source), n)

    def test_periodic_fibres(self):
        for n in range(1, 6):
            for m in range(8):
                for length in (1, 2, 3, 5):
                    by_word = defaultdict(list)
                    for x in compositions(m, n):
                        word, y = follow(x, length)
                        seen = {x}
                        while y not in seen:
                            seen.add(y)
                            w, y = follow(y, length)
                            if word != w:
                                y = None
                                break
                        self.assertIn(y, (None, x))
                        by_word[word].append((x, len(seen) if y == x else 0))
                    for word, items in by_word.items():
                        rule = Support.word(word)
                        forever = [(x, k) for x, k in items if k]
                        try:
                            loop = rule.periodic()
                        except Impossible:
                            self.assertFalse(forever)
                        else:
                            self.assertEqual(loop.count(m), len(forever))
                            self.assertEqual(loop, loop.periodic())
                            for x, k in forever:
                                self.assertEqual(loop.advance(x), rule.advance(x))
                                self.assertEqual(loop.repeat(k).advance(x), x)
                                self.assertLessEqual(k, n)
                        for copies in (1, 2, 6):
                            self.assertEqual(rule.closed_count(m, copies),
                                             sum(copies % k == 0 for x, k in forever))

    def test_large_rotation(self):
        n = 111
        bits = (1, 1, 0) * (n//3)
        word = [rotation(bits, i) for i in range(3)]
        rule = Support.word(word)
        self.assertEqual(rule.periodic().source, (1, 2, 0) * (n//3))
        mass = n + 2**400
        k = 2*n//3
        self.assertEqual(rule.periodic().count(mass), comb(mass-n+k-1, k-1))
        self.assertEqual(rule.closed_count(mass, 1), 0)
        self.assertEqual(rule.closed_count(mass, k), rule.periodic().count(mass))
        x = (2**400+1,) + rule.source[1:]
        self.assertEqual(rule.repeat(k * 2**1000).advance(x), x)
        self.assertNotEqual(rule.repeat(k-1).advance(x), x)

    def test_sharp_horizon(self):
        for n in range(1, 9):
            for m in range(1, n+1):
                h = horizon(m)
                by_word = defaultdict(list)
                for x in compositions(m, n):
                    word, _ = follow(x, h)
                    by_word[word[:-1]].append((word[-1], x))
                ties = set()
                for endings in by_word.values():
                    self.assertEqual(len(endings), len({bits for bits, x in endings}))
                    if len(endings) >= 2:
                        ties.add(frozenset(x for bits, x in endings))
                if h > 1:
                    a, b = [v + (0,) * (n-m) for v in pair(m)]
                    expected = {frozenset((rotation(a, i), rotation(b, i)))
                                for i in range(n)}
                    self.assertLessEqual(expected, ties)
                    if m >= 7:
                        self.assertEqual(ties, expected)

    def test_rejections(self):
        a = Support.frame([1, 0])
        b = Support.frame([0, 0])
        for fn in (lambda: b + a, lambda: a + b,
                   lambda: Support.word([]), lambda: Support.frame([1, 2]),
                   lambda: a + Support.frame([1]), lambda: a.advance([1]),
                   lambda: a.advance([1, 1]), lambda: a.repeat(-1),
                   lambda: a.closed_count(1, 0), lambda: a.count(-1)):
            with self.assertRaises(ValueError):
                fn()


if __name__ == "__main__":
    unittest.main()
