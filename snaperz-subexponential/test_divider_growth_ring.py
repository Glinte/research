import unittest
from itertools import product

from divider_growth_ring import (
    basin,
    forward,
    gap_bound,
    preimages,
    rotate_history,
    to_history,
    to_ring,
)
from divider_order import pulses


class RingTests(unittest.TestCase):
    def test_preimages(self):
        for d in range(1, 6):
            by_target = {x: set() for x in product(range(4), repeat=d)}
            for ring in by_target:
                by_target[forward(ring)].add(ring)
            for x, expected in by_target.items():
                self.assertEqual(set(preimages(x)), expected)
                self.assertEqual(len(expected), 2*(sum(x) % 2 == 0) if max(x) < 2 else 1)

    def test_bijection(self):
        for width in (1, 2, 3, 4, 6, 8, 12):
            fixed = set()
            for h in range(10):
                for tail in product(range(2), repeat=h):
                    word = (1,)+tail
                    x = word
                    for _ in range(width):
                        x = rotate_history(x)
                    if x == word:
                        fixed.add(word)
            recovered = set()
            for h, x in basin(width):
                if h <= 10:
                    word = to_history(x)
                    self.assertEqual(len(word), h)
                    self.assertEqual(to_ring(word, width), x)
                    recovered.add(word)
            self.assertEqual(recovered, fixed)

    def test_period_reduction(self):
        for d, length, depth in ((1, 1, 1), (2, 7, 4), (4, 119, 29), (8, 12879, 607)):
            tree = list(basin(d))
            self.assertEqual((len(tree), max(t for t, _ in tree)), (length, depth))
            self.assertEqual(set(basin(3*d)), {(t, x*3) for t, x in tree})

    def test_diagonals(self):
        for r in range(5):
            for z in product(range(4), repeat=r):
                p, w = list(pulses(z))[-1]
                for t in range(p):
                    if w >> t & 1 == 0:
                        continue
                    starts = r == 0 or w >> ((t-1) % p) & 1 == 0
                    # Rephase the incoming state to this chosen diagonal.
                    state = list(z)
                    for _ in range(t):
                        state = [(b-(i == 0 or state[i-1] == 3)) % 4
                                 for i, b in enumerate(state)]
                    history = tuple(w >> ((t+s) % p) & 1 for s in range(13))
                    for n, (q, u) in enumerate(list(pulses(tuple(state)+(0,)*7))[r+1:], 1):
                        history = rotate_history(history)
                        self.assertEqual(history, tuple(u >> ((n+s) % q) & 1
                                                        for s in range(13)))
                        gap = next(s for s in range(1, q+1) if u >> ((n-s) % q) & 1)
                        self.assertGreaterEqual(gap, gap_bound(n, starts))


if __name__ == "__main__":
    unittest.main()
