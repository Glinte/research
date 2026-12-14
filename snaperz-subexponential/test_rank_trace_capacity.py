"""Exhaustive tests of the finite-window current code."""

import unittest
from itertools import accumulate

from carry_return_activation import positions
from defect_front import front
from local_history import inverse
from rank_cover import contacts
from rank_trace_capacity import (
    components,
    current,
    decode_chunks,
    encode,
    encode_chunk,
    replay,
)
from snaperz import states


class MovieTests(unittest.TestCase):
    def test_components_and_cost(self):
        tags = set()
        for n in range(1, 10):
            for start in states(n):
                rows = [start]
                for _ in range(6):
                    rows.append(inverse(rows[-1]))
                for q in (1, 3, 6):
                    window = rows[: q + 1]
                    weights = []
                    for a, b, x in components(window):
                        w = len(x)
                        weights.append(w)
                        self.assertGreaterEqual(w, b - a)
                        self.assertTrue(
                            all(v >= i for i, v in enumerate(accumulate(x), 1))
                        )
                        if front(start) is None:
                            self.assertIsNone(front(x))
                        seen = 0
                        for row in window:
                            self.assertEqual(x, row[a:b] + (0,) * (w - b + a))
                            seen |= contacts(positions(x))
                            x = inverse(x)
                        self.assertEqual(seen, (1 << w) - 2)
                    self.assertEqual(sum(weights), n)
                    r = 5
                    codes, large = encode_chunk(window, r)
                    self.assertEqual(large, sum(w for w in weights if w >= r))
                    self.assertLessEqual(sum(map(len, codes)), 6 * (n * r + q * large))
                    for cut, code in enumerate(codes):
                        tags.add(code[:2])
                        self.assertEqual(
                            list(decode_chunks(code, q, q)),
                            [current(row, cut) for row in window[:-1]],
                        )
        self.assertEqual(tags, {"0", "10", "11"})

    def test_replay(self):
        for n in range(1, 9):
            for start in states(n):
                for a, b in {(0, n), (n // 4, n - n // 4), (0, 1), (n - 1, n)}:
                    for q, r in ((2, 1), (3, 5), (7, n + 1)):
                        movie = encode(start, (a, b), 11, q, r)
                        i = len(movie.prefix)
                        j = n - len(movie.suffix)
                        self.assertTrue(a <= i < j <= b)
                        row = start
                        view = list(replay(movie, 11, q))
                        self.assertEqual(len(view), 12)
                        for left, right in view:
                            self.assertEqual((left, right), (row[:i], row[j:]))
                            row = inverse(row)
