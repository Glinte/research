"""Checks of all-width extremal supplies using literal binary sweeps."""

from collections import deque
from itertools import product
from unittest import TestCase

from binary_clamp import advance, constrained_return, erasure_bound
from snaperz import reference_count


class BinaryClamp(TestCase):
    def test_all_reachable_comparisons(self):
        for width in range(1, 11):
            words = map("".join, product("01", repeat=width))
            seen = {(word, word) for word in words}
            todo = deque(seen)
            while todo:
                upper, other = todo.popleft()
                self.assertTrue(other.startswith(upper.rstrip("1")))
                successor = advance(upper, "1")
                for supply in "01":
                    pair = successor, advance(other, supply)
                    if pair not in seen:
                        seen.add(pair)
                        todo.append(pair)

    def test_free_supply(self):
        for n in range(1, 21):
            period = reference_count(n)["period"]
            for width in range(n, 2 * n + 2):
                predicted = erasure_bound(n, width) if width <= 2 * n else period
                word = "1" * n + "0" * (width - n)
                for t in range(1, predicted + 1):
                    word = advance(word, "1")
                    self.assertEqual(word.startswith("1" * n), t == predicted)

    def test_constrained_returns(self):
        for n in range(1, 15):
            values = [constrained_return(n, width) for width in range(n, 2 * n)]
            self.assertEqual(values, sorted(values))
            self.assertEqual(values[-1], reference_count(n)["period"])
            for s, value in enumerate(values[:-1]):
                self.assertGreaterEqual(value, erasure_bound(n, n + s + 2))
