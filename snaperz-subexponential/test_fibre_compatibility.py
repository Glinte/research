"""Physical identity minors and a compact nonlinear compatibility decoder."""

from itertools import product
import unittest

from fibre_compatibility import (bits, minimum_degree, monomial_count,
                                 partial_compatibility_count, physical_controls,
                                 product_compatibility, rank_certificate)
from fibre_readout import PackedFibre


class FibreCompatibilityTests(unittest.TestCase):
    def test_identity_entries_use_actual_physical_readouts(self):
        for length in range(1, 8):
            words = tuple(product((0, 1), repeat=length))
            for left in words:
                witness = PackedFibre.from_bits(length + 2, length, left)
                actual, _ = physical_controls(witness.physical_at(0), length + 2, length)
                for right in words:
                    self.assertEqual(product_compatibility(actual, right), int(left == right))

    def test_literal_rank_certificates_include_unbalanced_splits(self):
        for retained, removed in ((3, 5), (6, 4), (9, 3), (8, 10)):
            result = rank_certificate(retained, removed)
            size = 1 << min(retained - 2, removed)
            self.assertEqual(result["identity_minor_order"], size)
            self.assertEqual(result["literal_distinct_readouts"], size)
            self.assertEqual(result["work"]["physical_sweeps"], size * result["readout_steps"])

    def test_partial_aggregate_counts_against_all_words(self):
        for length in range(1, 8):
            words = tuple(product((0, 1), repeat=length))
            for observations in product((None, 0, 1), repeat=length):
                queries = [(i, bit) for i, bit in enumerate(observations) if bit is not None]
                expected = sum(all(word[i] == bit for i, bit in queries) for word in words)
                self.assertEqual(partial_compatibility_count(length, queries), expected)
        self.assertEqual(partial_compatibility_count(20, [(3, 1), (3, 1)]), 1 << 19)
        self.assertEqual(partial_compatibility_count(20, [(3, 1), (3, 0)]), 0)

    def test_degree_bounds_have_exact_capacity_witnesses(self):
        for length in range(1, 65):
            self.assertEqual(minimum_degree(length, 1), (1 << length) - 1)
            for features in (2, length, length * length):
                degree = minimum_degree(length, features)
                self.assertLess(monomial_count(features, degree - 1), 1 << length)
                self.assertGreaterEqual(monomial_count(features, degree), 1 << length)

    def test_product_formula_in_small_characteristics(self):
        for modulus in (2, 3, 5):
            for x, y in product((0, 1), repeat=2):
                self.assertEqual((1 - x - y + 2*x*y) % modulus, int(x == y))

    def test_large_compact_decoder_and_aggregate_do_not_enumerate(self):
        length = 1022
        word = bits((1 << 1000) + 17, length)
        self.assertEqual(product_compatibility(word, word), 1)
        changed = word[:777] + (1 - word[777],) + word[778:]
        self.assertEqual(product_compatibility(word, changed), 0)
        self.assertEqual(partial_compatibility_count(length, [(1000, 1), (7, 0)]), 1 << 1020)

    def test_validation_and_ambiguity(self):
        with self.assertRaises(ValueError):
            rank_certificate(20, 18, max_words=100)
        with self.assertRaises(ValueError):
            physical_controls((1, 1, 1), 2, 1)
        for method, args in ((bits, (4, 2)), (product_compatibility, ((1,), (True,))),
                             (monomial_count, (-1, 2)), (minimum_degree, (2, 0)),
                             (partial_compatibility_count, (2, [(2, 0)]))):
            with self.assertRaises(ValueError):
                method(*args)


if __name__ == "__main__":
    unittest.main()
