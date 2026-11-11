from fractions import Fraction
import unittest

from algebraic_membership import Poly, SynthesisLimit, generic_automaton, root_only_model, sum_model
from invariant_score_audit import (
    abstract_cycle_controls, compare, normalized_projection_controls,
    paid_foreign_score_control, uniform_synthesis,
)
from invariant_score_counter import (
    _EliminationWork, _affine_restriction, _quadratic_space,
    compile_invariant_score, solve_invariant_family,
)
from local_score_obstruction import normalized_clock_obstruction, sector_score_model
from potential_counter import affine_span, constant_model, unary_occupancy_family
from robust_root_audit import paid_models


class InvariantScoreTests(unittest.TestCase):
    def test_second_moment_compiler_matches_literal_symbolic_dynamics(self):
        from algebraic_membership import generic_pair
        for n, d, e in ((1, 1, 1), (2, 1, 2), (3, 1, 1)):
            compare(n, *generic_pair(d, e), symbolic=True)

    def test_uniform_nonboolean_score_succeeds_with_wrong_cubic_rounding(self):
        result = uniform_synthesis(4, Fraction(1, 5))
        self.assertEqual(result['score_parameters'], [Fraction(4, 5), 0])
        self.assertEqual(result['minimum_clock_residual'], Fraction(386, 425))
        self.assertEqual(result['canonical_counts']['period'], 6)
        self.assertEqual(result['result']['squared_cardinality'], Fraction(158, 25))
        old = result['fully_approximate_control']
        self.assertEqual(old['booleanity'], Fraction(128, 625))
        self.assertEqual(old['cubic_cardinality'], Fraction(854, 125))
        self.assertFalse(old['canonical_certified'])
        self.assertEqual(result['feature_constructor_orbit_sweeps'], 0)

    def test_flooring_is_required_instead_of_nearest_integer(self):
        result = paid_foreign_score_control()['result']
        self.assertEqual(result['squared_cardinality'], Fraction(62, 9))
        self.assertEqual(result['canonical_counts']['period'], 6)

    def test_general_cycles_include_signed_scores_and_foreign_fixed_points(self):
        result = abstract_cycle_controls(80)
        self.assertGreaterEqual(result['certified_cases'], 40)
        self.assertGreater(result['cases_with_foreign_fixed_points'], 0)

    def test_every_check_is_needed_and_clock_budget_is_strict(self):
        zero = constant_model(0)
        for score in (zero, constant_model(1), root_only_model()):
            self.assertFalse(compile_invariant_score(4, score, zero)['canonical_certified'])
        score, clock, _ = paid_models(4)
        boundary = compile_invariant_score(4, score, sum_model(clock, root_only_model()))
        self.assertEqual(boundary['clock_residual'], 1)
        self.assertFalse(boundary['canonical_certified'])

    def test_full_affine_minimizer_space_including_singular_directions(self):
        x, y, z = (Poly.variable(3, i) for i in range(3))
        work = _EliminationWork(1000)
        f = (x+y-1)**2+(z-2)**2
        space = _quadratic_space(f, work)
        self.assertEqual(space['minimum'], 0)
        self.assertEqual(space['rank'], 2)
        self.assertEqual(_affine_restriction(f, space['origin'], space['directions']), 0)
        j = _affine_restriction((x-3)**2+(y+1)**2, space['origin'], space['directions'])
        self.assertEqual(_quadratic_space(j, work)['minimum'], Fraction(1, 2))

    def test_empty_parameter_blocks_and_complete_family_exclusions(self):
        fixed = solve_invariant_family(1, constant_model(), constant_model(0))
        self.assertEqual(fixed['canonical_counts']['pulses'], 1)
        fixed_score = solve_invariant_family(4, sector_score_model(), unary_occupancy_family(4))
        self.assertEqual(fixed_score['canonical_counts']['period'], 6)
        no_clock = solve_invariant_family(1, affine_span([constant_model()]), constant_model(0))
        self.assertEqual(no_clock['canonical_counts']['period'], 1)
        no_score = solve_invariant_family(4, affine_span([root_only_model()]), unary_occupancy_family(4))
        self.assertEqual(no_score['minimum_feasibility_loss'], Fraction(2, 3))
        self.assertEqual(no_score['reason'], 'no_exact_invariant_normalized_score')
        bad_clock = uniform_synthesis(6)
        self.assertEqual(bad_clock['reason'], 'minimum_clock_residual_at_least_one')

    def test_normalized_cube_bound_and_strict_boundary(self):
        self.assertEqual(len(normalized_projection_controls(5)), 20)
        boundary = normalized_clock_obstruction(10, 1)
        self.assertEqual(boundary['clock_residual_floor'], 1)
        self.assertTrue(boundary['excludes_invariant_score_certificate'])
        self.assertEqual(normalized_clock_obstruction(12, 4)['clock_residual_floor'], 0)

    def test_nonlinear_families_and_resource_caps_do_not_produce_conclusions(self):
        with self.assertRaises(ValueError):
            compile_invariant_score(4, constant_model(), constant_model(), max_updates=0)
        with self.assertRaises(ValueError):
            solve_invariant_family(2, generic_automaton(1), constant_model(0))
        with self.assertRaises(SynthesisLimit):
            solve_invariant_family(4, affine_span([sector_score_model()]),
                                   unary_occupancy_family(4), max_elimination_updates=1)
        with self.assertRaises(SynthesisLimit):
            compile_invariant_score(4, constant_model(), constant_model(), max_updates=1)


if __name__ == '__main__':
    unittest.main()
