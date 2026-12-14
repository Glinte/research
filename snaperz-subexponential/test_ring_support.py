from collections import defaultdict
from math import comb
import unittest

from ring_dynamics import ring_inverse
from ring_support import (Impossible, Support, largest_fibre, lifetime,
                          paired_bounds, paired_corridor, paired_count)
from local_score_obstruction import sector, good_pair
from itertools import product
from snaperz import states
from cut_reflection import inverse_sweep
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

    def test_mark_lifetimes(self):
        for m in range(1, 11):
            longest = [0] * (m+1)
            for x in states(m):
                marks = [i for i, v in enumerate(x) if v]
                frames = 0
                while marks:
                    frames += 1
                    k = len(marks)
                    longest[k] = max(longest[k], frames)
                    moved = []
                    for j in marks:
                        if j+1 < m and x[j+1]:
                            moved.append(j)
                        elif x[j] > 1:
                            moved.append(j+1)
                    x, marks = inverse_sweep(x), moved
            for k in range(1, m+1):
                self.assertEqual(max(longest[k:]), lifetime(m, k))

    def test_maximum_at_every_horizon(self):
        for m in range(1, 9):
            counts = [largest_fibre(m, h).size for h in range(1, 2*m+1)]
            for ordinary, rows in [(True, states(m)), (False, compositions(m, m)),
                                   (False, compositions(m, m+1))]:
                groups = [defaultdict(int) for _ in counts]
                step = inverse_sweep if ordinary else ring_inverse
                for x in rows:
                    key = 0
                    for g in groups:
                        for a in x:
                            key = (key << 1) | bool(a)
                        g[key] += 1
                        x = step(x)
                self.assertEqual(counts, [max(g.values()) for g in groups])

    def test_sharp_witnesses(self):
        for m in range(1, 37):
            for h in range(1, horizon(m)+1):
                witness = largest_fibre(m, h)
                self.assertEqual(witness.size == 1, h == horizon(m))
                x = list(witness.base)
                if witness.extras:
                    x[witness.sites[0]] += witness.extras
                word, _ = follow(tuple(x) + (0,), h)
                rule = Support.word(word)
                self.assertEqual(rule.count(m), witness.size)
                for i in witness.sites:
                    x = list(witness.base)
                    x[i] += witness.extras
                    rule.advance(tuple(x) + (0,))
                    self.assertTrue(all(sum(x[:j]) >= j for j in range(1, m+1)))

    def test_paired_corridor(self):
        for d in range(1, 6):
            expected = None
            for bits in product(range(2), repeat=d):
                x, site, h = paired_corridor(bits)
                self.assertEqual(len(x), 130*d+2)
                self.assertEqual(sector(x), 1)
                self.assertEqual(sum(x), len(x))
                masks = []
                for t in range(h):
                    masks.append(bytes(support(x)))
                    if t % 12 == 0:
                        self.assertEqual(x[site], 2+2*bits[t//12])
                    x = inverse_sweep(x)
                if expected is not None:
                    self.assertEqual(masks, expected)
                expected = masks

    def test_paired_ordinary_maxima(self):
        for m in range(2, 13, 2):
            groups = [defaultdict(int) for _ in range(2*m)]
            for x in states(m):
                if sector(x) is None:
                    continue
                key = 0
                for g in groups:
                    key = (key << m) + sum(1 << i for i, a in enumerate(x) if a)
                    g[key] += 1
                    x = inverse_sweep(x)
            for h, g in enumerate(groups, 1):
                lower, upper = paired_bounds(m, h)
                self.assertLessEqual(lower, max(g.values()))
                self.assertGreaterEqual(upper, max(g.values()))

    def test_paired_ring_counts(self):
        for n in (2, 4, 6):
            for m in range(0, 11, 2):
                counts = defaultdict(int)
                for x in compositions(m, n):
                    if any(all(good_pair(x[i], x[(i+1) % n])
                               for i in range(s, n, 2)) for s in (0, 1)):
                        word, y = follow(x, 3*n-2)
                        counts[word] += 1
                for word, count in counts.items():
                    rule = Support.word(word)
                    self.assertEqual(paired_count(rule, m), count)
                    if not all(word[-1]):
                        k = sum(j >= 0 for j in rule.destination)
                        self.assertLessEqual(k, max(0, m-n))

    def test_perpetual_pairs(self):
        for d in range(1, 11):
            x = tuple(map(int, "0031021304")) * d
            word, y = follow(x, 10)
            self.assertEqual(x, y)
            self.assertEqual(len(set(word)), 10)
            loop = Support.word(word).periodic()
            self.assertEqual(loop.source, tuple(map(int, "0021011203")) * d)
            free = [i for i, j in enumerate(loop.destination) if j >= 0]
            self.assertEqual(free, [i for i in range(10*d) if i % 10 in (2, 5, 7, 9)])
            self.assertEqual([loop.destination[i] for i in free], free[2:]+free[:2])
            for u in range(9):
                self.assertEqual(paired_count(loop, 14*d+2*u), comb(u+4*d-1, u))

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
