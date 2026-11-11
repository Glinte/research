from itertools import product
from random import Random
import unittest

from reset_clock_sums import (
    evaluate_clocks, factor, head_from_clocks, positive_support_bound,
    project_to_period, reset_word, signed_bounds, signed_prime_power_optimum,
    sparse_twice_prime_optimum,
)
from modular_clock_audit import head_lap


def brute_binary_tree(word):
    """Enumerate every internal cumulative label independently of the DP."""
    size = len(word)
    nodes = [(m, r) for m in (1, 2, 4) if m < size for r in range(m)]
    labels = set(word) | {0}
    best = 2 * size
    for assignment in product(labels, repeat=len(nodes)):
        values = dict(zip(nodes, assignment))
        cost = 0
        for (modulus, residue), value in values.items():
            parent = 0 if modulus == 1 else values[modulus // 2, residue % (modulus // 2)]
            cost += value != parent
        cost += sum(word[t] != values[size // 2, t % (size // 2)] for t in range(size))
        best = min(best, cost)
    return best


class ResetClockSumTests(unittest.TestCase):
    def test_signed_tree_optimizer_matches_exhaustive_labels(self):
        words = list(product((-1, 0, 1), repeat=4))
        rng = Random(11)
        words += [tuple(rng.randrange(-1, 2) for _ in range(8)) for _ in range(20)]
        for word in words:
            result = signed_prime_power_optimum(word)
            self.assertEqual(result["minimum_clocks"], brute_binary_tree(word))
            self.assertEqual(evaluate_clocks(len(word), result["clocks"]), word)
            self.assertTrue(all(r["clock_count_lower_bound"] <= result["minimum_clocks"]
                                for r in signed_bounds(word)))

    def test_negative_clocks_can_save_terms(self):
        word = (1, 1, 1, 1, 1, 1, 1, 0)
        result = signed_prime_power_optimum(word)
        self.assertEqual(result["minimum_clocks"], 2)
        self.assertTrue(any(c < 0 for _, _, c in result["clocks"]))

    def test_arbitrary_modulus_projection_preserves_a_periodic_sum(self):
        clocks = [(6, r, 2) for r in (0, 2, 4)] + [(3, r, -1) for r in range(3)]
        projected = project_to_period(2, clocks)
        for time in range(30):
            value = sum(c for m, r, c in clocks if time % m == r)
            self.assertEqual(value, evaluate_clocks(2, projected)[time % 2])
        self.assertEqual(project_to_period(2, [(6, 0, 3)]), [(2, 0, 1)])
        # The last projection is only an average, not equality to a nonperiodic input.

    def test_prime_frequency_shortcut_and_twice_prime_certificate(self):
        prime_word = (0, 2, 0, 0, 3)
        self.assertEqual(signed_prime_power_optimum(prime_word)["minimum_clocks"], 2)
        word = (2, 0, 0, 0, 0, 2, 0, 0, 0, 0)
        result = sparse_twice_prime_optimum(word)
        self.assertEqual(result["minimum_clocks"], 1)
        self.assertEqual(evaluate_clocks(10, result["clocks"]), word)
        self.assertIsNone(sparse_twice_prime_optimum((1,) * 10))

    def test_certified_bounds_never_exceed_given_clock_count(self):
        rng = Random(5)
        for _ in range(100):
            clocks = [(rng.choice((1, 2, 3, 6)), 0, rng.randrange(-3, 4)) for _ in range(5)]
            clocks = [(m, rng.randrange(m), c) for m, _, c in clocks if c]
            word = evaluate_clocks(6, clocks)
            self.assertTrue(all(r["clock_count_lower_bound"] <= len(clocks) for r in signed_bounds(word)))
            positive = [(m, r, abs(c)) for m, r, c in clocks]
            self.assertLessEqual(positive_support_bound(evaluate_clocks(6, positive))[
                "clock_count_lower_bound"], len(positive))

    def test_twice_prime_sparse_certificate_against_parity_search(self):
        def two_values_cost(a, b):
            return min(int(c != 0) + int(a != c) + int(b != c) for c in (0, a, b))

        for word in product((-1, 0, 1), repeat=6):
            result = sparse_twice_prime_optimum(word)
            if result is None:
                continue
            best = 6
            for even, odd in product(range(-3, 4), repeat=2):
                score = two_values_cost(even, odd)
                for r in range(3):
                    a = word[r] - (even if r % 2 == 0 else odd)
                    b = word[r + 3] - (even if (r + 3) % 2 == 0 else odd)
                    score += two_values_cost(a, b)
                best = min(best, score)
            self.assertEqual(result["minimum_clocks"], best)

    def test_canonical_head_reconstruction_including_huge_times(self):
        for width in (3, 5, 9, 10, 11):
            heads = head_lap(width)
            word = reset_word(heads)
            result = signed_prime_power_optimum(word)
            for time in list(range(3 * len(heads))) + [10 ** 60 + 7]:
                self.assertEqual(head_from_clocks(width, time, result["clocks"]), heads[time % len(heads)])

    def test_scope_rejections_and_factorization(self):
        self.assertEqual(factor(439822), {2: 1, 219911: 1})
        with self.assertRaises(ValueError):
            signed_prime_power_optimum((0,) * 6)
        with self.assertRaises(ValueError):
            positive_support_bound((0, -1))


if __name__ == "__main__":
    unittest.main()
