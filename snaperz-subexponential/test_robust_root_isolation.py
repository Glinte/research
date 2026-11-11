from fractions import Fraction
import unittest

from algebraic_membership import (
    Automaton, Poly, SynthesisLimit, color_family, generic_automaton, generic_pair,
    root_only_model,
)
from approximate_potential import nearest_integer
from potential_counter import affine_span, constant_model, unary_occupancy_family
from robust_root_audit import (
    CHECK_KEYS, abstract_cycle_checks, countercontrols, direct_certificate, paid_models,
    perturbed_control, unary_clock_control,
)
from robust_root_isolation import compile_robust_certificate, loss_certificate, solve_clock_family
from robust_root_synthesis import (
    _minimize_clock_block, compile_reduced_problem, instantiate_reduced_problem,
)
from snaperz import states, sweep


class RobustRootTests(unittest.TestCase):
    def test_numeric_and_symbolic_compiler_matches_literal_residuals(self):
        for n, d, e in ((1, 1, 1), (3, 1, 1), (2, 1, 2)):
            score, clock = generic_pair(d, e)
            result = compile_robust_certificate(n, score, clock)
            direct = direct_certificate(n, score, clock)
            for key in CHECK_KEYS:
                self.assertEqual(result[key], direct[key])
            self.assertIsNone(result['canonical_certified'])

    def test_abstract_cycles_and_snaperz_fixed_point_bound(self):
        result = abstract_cycle_checks(80)
        self.assertGreaterEqual(result['certified_cases'], 40)
        self.assertGreater(result['foreign_fixed_point_cases'], 0)
        for n in range(2, 8):
            self.assertTrue(all(sweep(x) != x for x in states(n)))
        self.assertFalse(loss_certificate(0, 0, 1, Fraction(3, 4))['canonical_certified'])
        self.assertTrue(loss_certificate(0, 0, 1, Fraction(3, 4), 2)['canonical_certified'])

    def test_each_check_rejects_its_countercontrol(self):
        rows = countercontrols()
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(row['result']['canonical_counts'] is None for row in rows))
        self.assertTrue(all(row['result']['certificate']['count_error_bound'] is None for row in rows))
        self.assertFalse(loss_certificate(0, Fraction(1, 2), 1, 0, 2)['canonical_certified'])
        self.assertFalse(loss_certificate(0, 0, 1, Fraction(9, 8), 2)['canonical_certified'])

    def test_fixed_budget_counts_with_old_energy_test_failing(self):
        for n in (2, 5, 8):
            row = perturbed_control(n)
            self.assertTrue(row['result']['certificate']['combined_budget_certified'])
            self.assertEqual(row['old_potential_loss'], Fraction(1, 32))
            if n >= 5:
                self.assertFalse(row['old_membership_energy_test'])
            self.assertGreater(row['constructor_work']['orbit_sweeps'], 0)

    def test_positive_unary_clock_minimum_and_flux_is_not_the_count(self):
        row = unary_clock_control(4)
        self.assertEqual(row['minimum_clock_loss'], Fraction(10, 17))
        self.assertEqual(row['canonical_counts']['period'], 6)
        self.assertEqual(nearest_integer(row['result']['optimal_root_flux']), 5)
        self.assertFalse(row['result']['certificate']['combined_budget_certified'])
        failed = unary_clock_control(5)
        self.assertEqual(failed['family_clock_status'], 'infeasible_for_clock_budget')
        self.assertIsNone(failed['canonical_counts'])

    def test_eliminate_clock_parameters_and_reverify_minimizers(self):
        canonical, _, _ = paid_models(4)
        score = affine_span([canonical, constant_model()])
        clock = unary_occupancy_family(4)
        problem = compile_reduced_problem(4, score, clock)
        self.assertEqual(problem['score_variables'], 2)
        self.assertEqual(problem['eliminated_clock_variables'], 14)
        self.assertEqual(problem['degrees']['minimum_combined_loss'], 4)
        for point in ([1, 0], [1, Fraction(1, 100)], [0, 1]):
            result = instantiate_reduced_problem(problem, score, clock, point)
            self.assertEqual(result['result']['clock_residual'],
                             problem['polynomials']['minimum_clock_loss'].evaluate(point))
        good = instantiate_reduced_problem(problem, score, clock, [1, 0])
        self.assertEqual(good['result']['canonical_counts']['period'], 6)

    def test_clock_offsets_singular_directions_and_constant_clock(self):
        score = affine_span([constant_model()])
        root = root_only_model()
        doubled = Automaton(root.matrices, root.alpha, {i: 2*v for i, v in root.beta.items()})
        clock = affine_span([root, root, constant_model()], offset=doubled)
        problem = compile_reduced_problem(2, score, clock)
        theta = Poly.variable(1, 0)
        self.assertEqual(problem['clock_coefficients'], [theta-2, theta*0, theta*0])
        self.assertEqual(problem['elimination_work']['normal_equation_rank'], 1)
        self.assertEqual(problem['polynomials']['minimum_clock_loss'], 0)
        self.assertEqual(instantiate_reduced_problem(problem, score, clock, [1])['result']['canonical_counts']['period'], 2)
        fixed = compile_reduced_problem(3, score, constant_model(0))
        self.assertEqual(fixed['eliminated_clock_variables'], 0)
        self.assertEqual(fixed['polynomials']['minimum_clock_loss'], 4*theta**2)

    def test_uniform_color_family_is_excluded_without_labels(self):
        score = color_family(Poly.variable(1, 0))
        problem = compile_reduced_problem(4, score, unary_occupancy_family(4))
        bound = problem['unconstrained_clock_lower_bound']
        self.assertEqual(bound['minimum'], Fraction(95, 17))
        self.assertTrue(bound['excludes_entire_certificate_family'])
        self.assertFalse(problem['nonlinear_feasibility_solved'])

    def test_nonlinear_score_can_keep_its_parameters_without_clock_variables(self):
        score, clock = generic_automaton(1), unary_occupancy_family(2)
        with self.assertRaises(ValueError):
            compile_reduced_problem(2, score, clock)
        problem = compile_reduced_problem(2, score, clock, require_linear_score=False)
        self.assertGreater(problem['degrees']['booleanity'], 4)
        result = instantiate_reduced_problem(problem, score, clock, [1, 1, 1, 1])
        self.assertEqual(result['result']['canonical_counts']['period'], 2)

    def test_invalid_clock_blocks_and_resource_caps_are_inconclusive(self):
        theta, eta = Poly.variable(2, 0), Poly.variable(2, 1)
        for loss in ((theta*eta-1)**2, (eta**2-theta)**2, theta*eta):
            with self.assertRaises(ValueError):
                _minimize_clock_block(loss, 1)
        with self.assertRaises(SynthesisLimit):
            compile_robust_certificate(4, constant_model(), constant_model(), max_updates=1)
        with self.assertRaises(SynthesisLimit):
            compile_reduced_problem(2, affine_span([constant_model()]), unary_occupancy_family(2),
                                    max_elimination_updates=1)
        with self.assertRaises(ValueError):
            solve_clock_family(2, generic_automaton(1), unary_occupancy_family(2))
        with self.assertRaises(ValueError):
            loss_certificate(0.0, 0, 1, 0)
        with self.assertRaises(ValueError):
            loss_certificate(0, 0, 1, -1)


if __name__ == '__main__':
    unittest.main()
