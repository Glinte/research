"""Independent physical checks for the invisible suffix and phase witnesses."""

from math import lcm
from random import Random
import unittest

from head_observation import SEALED_CYCLE, hidden_suffix, separating_window, weighted_witness
from reset_word_grammar import Grammar
from snaperz import states, sweep


def lap(root):
    result, state = [], root
    while True:
        result.append(state)
        state = sweep(state)
        if state == root:
            return result


class HeadObservationTests(unittest.TestCase):
    def test_autonomous_prefix_for_all_small_suffixes(self):
        for phase, prefix in enumerate(SEALED_CYCLE):
            self.assertEqual(sweep(prefix), SEALED_CYCLE[(phase + 1) % 3])
            self.assertEqual(prefix[-1], 0)
            for width in range(1, 9):
                for suffix in states(width):
                    self.assertEqual(sweep(prefix + suffix), sweep(prefix) + sweep(suffix))

    def test_product_period_and_observation(self):
        for width in range(1, 14):
            suffix = (width,) + (0,) * (width - 1)
            suffix_lap = lap(suffix)
            root = hidden_suffix(suffix, copies=2)
            full = lap(root)
            self.assertEqual(len(full), lcm(3, len(suffix_lap)))
            for time, state in enumerate(full):
                self.assertEqual(state[:8], SEALED_CYCLE[time % 3] * 2)
                self.assertEqual(state[8:], suffix_lap[time % len(suffix_lap)])

    def test_identical_prefix_histories_different_periods(self):
        short = lap(hidden_suffix(SEALED_CYCLE[0]))
        long = lap(hidden_suffix((4, 0, 0, 0)))
        self.assertEqual((len(short), len(long)), (3, 6))
        for time in range(30):
            self.assertEqual(short[time % 3][:4], long[time % 6][:4])

    def test_canonical_orbits_avoid_the_sealed_prefix(self):
        for width in range(5, 14):
            canonical = lap((width,) + (0,) * (width - 1))
            self.assertTrue(all(x[:4] not in SEALED_CYCLE for x in canonical))

    def test_exact_windows_against_all_phase_pairs(self):
        rng = Random(20261106)
        for length in range(2, 60):
            word = [99] + [rng.randrange(1, 5) for _ in range(length - 1)]
            longest = 0
            for i in range(length):
                for j in range(i):
                    common = 0
                    while word[(i + common) % length] == word[(j + common) % length]:
                        common += 1
                    longest = max(longest, common)
            result = separating_window(word)
            self.assertEqual(result["window"], longest + 1)
            i, j = result["matching_pair"]
            self.assertTrue(all(word[(i + t) % length] == word[(j + t) % length]
                                for t in range(longest)))
            self.assertNotEqual(word[(i + longest) % length], word[(j + longest) % length])

    def test_weighted_witness_against_expanded_head(self):
        word = [9, 1, 2, 1, 2, 1, 3]
        result = weighted_witness(word)
        grammar = Grammar()
        root = grammar.from_word(word)
        inflated, start = grammar.inflate(root)
        first, second = result["physical_start_times"]
        match = result["matching_physical_sweeps"]
        for time in range(match):
            self.assertEqual(inflated.head_pair(start, first + time)[0],
                             inflated.head_pair(start, second + time)[0])
        self.assertNotEqual(inflated.head_pair(start, first + match)[0],
                            inflated.head_pair(start, second + match)[0])

    def test_invalid_input_and_singleton(self):
        self.assertEqual(separating_window([1]), {"window": 1, "matching_pair": None})
        for word in ([], [1, 1], [1, 2, 1, 2]):
            with self.assertRaises(ValueError):
                separating_window(word)
        for suffix in ((), (0, 2), (-1, 3), (3, 0)):
            with self.assertRaises(ValueError):
                hidden_suffix(suffix)


if __name__ == "__main__":
    unittest.main()
