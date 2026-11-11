from fractions import Fraction
import json
from pathlib import Path
import unittest

from relaxed_power_filters import (
    binary_rank, collision_audit, explicit_hash_matrix, hash_profile,
    matrix_rank, survivor_report,
)


class RelaxedPowerFilterTests(unittest.TestCase):
    def test_exact_rank_distinguishes_characteristics(self):
        matrix = [[1, 1, 0], [1, 0, 1], [0, 1, 1]]
        self.assertEqual(matrix_rank(matrix), 3)
        self.assertEqual(matrix_rank(matrix, 2), 2)
        self.assertEqual(matrix_rank(matrix, 3), 3)
        self.assertEqual(matrix_rank([[Fraction(1, 3), 1], [1, 3]]), 1)
        self.assertEqual(matrix_rank([]), 0)
        self.assertEqual(matrix_rank([[0, 0, 1], [0, 0, 2]]), 1)

    def test_sound_nonsymmetric_and_uneven_survivors(self):
        # The average and maximum row budgets are not interchangeable.
        matrix = [[1, 1, 1, 1], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
        report = survivor_report(matrix)
        self.assertEqual(report['average_survivors'], [7, 4])
        self.assertEqual(report['maximum_survivors'], 4)
        self.assertEqual(report['rational_rank'], 4)
        self.assertFalse(report['real_bound_is_tight'])

    def test_hash_equality_cases_and_dependent_chain(self):
        for width in range(1, 6):
            for t in range(width+1):
                rows = [1 << j for j in range(t)]
                base = explicit_hash_matrix(width, rows)
                dependent = rows+rows+[sum(rows)]
                self.assertEqual(base, explicit_hash_matrix(width, dependent))
                report = survivor_report(base)
                self.assertEqual(report['rational_rank'], 1 << t)
                self.assertEqual(report['maximum_survivors'], 1 << (width-t))
                self.assertTrue(report['real_bound_is_tight'])
                self.assertEqual(binary_rank(width, dependent), t)

    def test_exact_collision_probability(self):
        row = collision_audit(3, 2)
        self.assertEqual(row['full_rank_maps'], 42)
        self.assertEqual(row['collision_probability'], [1, 7])
        self.assertEqual(row['collision_counts'], [6]*7)
        self.assertEqual(collision_audit(3, 3)['collision_probability'], [0, 1])

    def test_randomized_mixture_bound_and_symbolic_large_control(self):
        # A nonconstant random dimension still obeys the reciprocal bound.
        n = 16
        dimensions = [1, 2, 8]
        weights = [Fraction(1, 3), Fraction(1, 2), Fraction(1, 6)]
        mean_d = sum(w*d for w, d in zip(weights, dimensions))
        mean_b = sum(w*Fraction(n, d) for w, d in zip(weights, dimensions))
        self.assertGreaterEqual(mean_d*mean_b, n)
        self.assertGreater(mean_b, Fraction(n)/mean_d)
        profile = hash_profile(128, [1 << j for j in range(8)]*128)
        self.assertEqual(profile['row_tests'], 1024)
        self.assertEqual(profile['independent_tests'], 8)
        self.assertEqual(int(profile['survivors_per_label']), 1 << 120)
        self.assertEqual(int(profile['dimension_times_survivors']), 1 << 128)
        self.assertFalse(profile['explicit_label_enumeration'])

    def test_validation_and_saved_audit(self):
        for matrix in ([], [[0]], [[1, 2], [0, 1]], [[1, 1]]):
            with self.assertRaises(ValueError):
                survivor_report(matrix)
        for prime in (1, 4, -3):
            with self.assertRaises(ValueError):
                matrix_rank([[1]], prime)
        with self.assertRaises(ValueError):
            binary_rank(3, [8])
        with self.assertRaises(ValueError):
            explicit_hash_matrix(9, ())
        with self.assertRaises(ValueError):
            collision_audit(5, 2)
        saved = json.loads((Path(__file__).with_name('results')/'relaxed-power-filter-tradeoff.json').read_text())
        self.assertEqual(sum(x['sound_matrices_checked'] for x in saved['exhaustive_controls']), 4165)
        self.assertEqual(saved['collision_probability_controls'][4], collision_audit(3, 2))
        self.assertEqual(saved['physical_witness_control']['cross_pairs'], 16)


if __name__ == '__main__':
    unittest.main()
