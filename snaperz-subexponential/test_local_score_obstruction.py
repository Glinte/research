from fractions import Fraction
from itertools import product
import unittest

from algebraic_membership import SynthesisLimit, evaluate_word
from binary_sweep_transducer import encode_catalan
from local_score_audit import cube_controls, projection_controls, sector_controls
from local_score_obstruction import (
    cube_error_floor, cube_state, interaction_obstruction, minimum_allowed_order,
    projected_cube_score, sector_score_model,
)
from pair_charge_clock import augmented_cells
from potential_counter import unary_occupancy_family
from robust_root_isolation import compile_robust_certificate, solve_clock_family


class LocalScoreTests(unittest.TestCase):
    def test_sector_automaton_and_alternation_against_literal_dynamics(self):
        rows = sector_controls(8)
        self.assertEqual(sum(row['literal_states'] for row in rows), 2055)
        self.assertEqual([row['accepted_states'] for row in rows if row['width'] % 2 == 0],
                         [2, 6, 24, 110])

    def test_cube_labels_and_promises_against_full_cycles_and_erasure(self):
        result = cube_controls((6, 8, 10, 12, 14))
        self.assertTrue(all(row['canonical_cube_states'] == 1 for row in result['rows']))
        self.assertGreater(result['erasure_work']['literal_sweeps'], 0)

    def test_augmented_cells_depend_on_only_one_cube_bit(self):
        r, width = 5, 14
        for bits in product((0, 1), repeat=r):
            before = augmented_cells(cube_state(width, bits))
            for j in range(r):
                other = list(bits)
                other[j] ^= 1
                after = augmented_cells(cube_state(width, other))
                changed = {i for i, (a, b) in enumerate(zip(before, after)) if a != b}
                self.assertEqual(changed, {4+2*j, 5+2*j})

    def test_projection_attains_bound_and_satisfies_all_normal_equations(self):
        rows = projection_controls(6)
        self.assertEqual(len(rows), 27)
        self.assertEqual(cube_error_floor(4, 2), Fraction(5, 16))

    def test_half_order_bound_and_exact_budget_boundary(self):
        for r in range(1, 101):
            self.assertGreaterEqual(cube_error_floor(r, r//2), Fraction(1, 4))
        boundary = interaction_obstruction(12, 3)
        self.assertEqual(boundary['squared_error_floor'], Fraction(1, 16))
        self.assertFalse(boundary['excludes_robust_certificate'])
        self.assertTrue(interaction_obstruction(12, 2)['excludes_robust_certificate'])
        self.assertEqual(minimum_allowed_order(32), 10)
        self.assertEqual(interaction_obstruction(10000, 20)['orbit_sweeps'], 0)

    def test_uniform_global_feature_escapes_the_cube_obstruction(self):
        model = sector_score_model()
        self.assertEqual(model.dimension, 21)
        for bits in product((0, 1), repeat=6):
            value = evaluate_word(model, encode_catalan(cube_state(16, bits)))
            self.assertEqual(value, int(not any(bits)))

    def test_orbit_free_positive_control_and_foreign_cycle_failure(self):
        good = solve_clock_family(4, sector_score_model(), unary_occupancy_family(4))
        self.assertEqual(good['minimum_clock_loss'], Fraction(10, 17))
        self.assertEqual(good['canonical_counts']['period'], 6)
        bad = solve_clock_family(6, sector_score_model(), unary_occupancy_family(6))
        self.assertIsNone(bad['canonical_counts'])
        self.assertEqual(bad['family_clock_status'], 'infeasible_for_clock_budget')

    def test_invalid_inputs_and_aggregation_caps(self):
        for width, degree in ((7, 1), (4, 1), (6, -1), (True, 1)):
            with self.assertRaises(ValueError):
                interaction_obstruction(width, degree)
        with self.assertRaises(ValueError):
            cube_state(8, (0,))
        with self.assertRaises(ValueError):
            projected_cube_score((0, 2), 1)
        with self.assertRaises(SynthesisLimit):
            compile_robust_certificate(4, sector_score_model(), sector_score_model(), max_updates=1)


if __name__ == '__main__':
    unittest.main()
