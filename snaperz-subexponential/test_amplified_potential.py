from fractions import Fraction
from math import comb
import unittest

from algebraic_membership import Automaton, SynthesisLimit, Work, evaluate_word, generic_automaton, moment
from amplified_potential import (
    count_from_potential, majority_coefficients, normalized_score, sharpening_plan,
    sweep_composition,
)
from amplified_potential_audit import (
    evaluate_polynomial, large_moment_control, literal_sums, paid_amplification_control,
)
from binary_sweep_transducer import encode_catalan
from potential_counter import compile_potential, constant_model
from snaperz import catalan_number, states, sweep
from symmetric_moments import SymmetricTransfer, polynomial_sums


class AmplifiedPotentialTests(unittest.TestCase):
    def test_multiplicity_factors_and_signed_sums(self):
        model = Automaton(([{0: 2, 1: 3}, {0: 5, 1: 7}],
                           [{0: 1, 1: -1}, {0: -2, 1: 1}]),
                          {0: 1, 1: 2}, {0: 3, 1: -5})
        transfer = SymmetricTransfer(model, Work(10000), 100)
        self.assertEqual(transfer.row(0, ((0, 1), (1, 1))),
                         {((0, 2),): 10, ((0, 1), (1, 1)): 29, ((1, 2),): 21})
        self.assertEqual(transfer.initial([0, 0, 1]),
                         {((0, 2),): 1, ((0, 1), (1, 1)): 4, ((1, 2),): 4})
        coefficients = [Fraction(1, 2), -2, 0, Fraction(1, 3), 1]
        for n in range(1, 5):
            result = polynomial_sums(n, model, coefficients)
            literal, terminal, _ = literal_sums(n, model, coefficients)
            self.assertEqual((result['sum'], result['terminal_sum']), (literal, terminal))

    def test_symbolic_moments_equal_ordered_tensor_coefficients(self):
        model = generic_automaton(2)
        result = polynomial_sums(2, model, [0, 0, 1])
        self.assertEqual(result['sum'], moment(2, model, 2, Work(100000)))
        self.assertEqual(result['terminal_sum'], moment(2, model, 2, Work(100000), terminal=True))

    def test_sweep_composition_and_root_normalization(self):
        h = Automaton(([{0: 1, 1: 2}, {0: -1}], [{1: 1}, {0: 2}]),
                      {0: 1}, {0: 1, 1: Fraction(-1, 2)})
        composed, _ = sweep_composition(h)
        self.assertEqual(composed.dimension, 4*h.dimension)
        for n in range(1, 6):
            period = compile_potential(n, h)['period_readout']
            g, _ = normalized_score(h, period)
            self.assertEqual(g.dimension, 5*h.dimension+2)
            for x in states(n):
                word, after = encode_catalan(x), encode_catalan(sweep(x))
                self.assertEqual(evaluate_word(composed, word), evaluate_word(h, after))
                expected = evaluate_word(h, after)-evaluate_word(h, word)+period*int(x[0] == n)
                self.assertEqual(evaluate_word(g, word), expected)

    def test_amplifiers_inside_and_outside_unit_interval(self):
        self.assertEqual(majority_coefficients(3), [0, 0, 3, -2])
        for radius in (Fraction(0), Fraction(1, 8), Fraction(1, 4)):
            plan = sharpening_plan(14, radius, max_degree=200)
            self.assertLess(plan['aggregate_error_squared'], Fraction(1, 4))
            bound = plan['aggregate_error_squared']/14**2
            for target in (0, 1):
                for multiple in (-1, Fraction(-1, 2), 0, Fraction(1, 2), 1):
                    z = target+multiple*radius
                    error = evaluate_polynomial(plan['coefficients'], z)-target
                    self.assertLessEqual(error*error, bound)

    def test_canonical_count_when_raw_rounding_fails(self):
        result = paid_amplification_control(4)
        self.assertEqual(result['canonical_counts']['period'], 6)
        self.assertEqual(result['amplifier']['degree'], 9)
        self.assertFalse(result['raw_rounding_certificate']['all_certified'])
        self.assertGreater(result['constructor_work']['orbit_sweeps'], 0)

    def test_high_moment_uses_multisets(self):
        row = large_moment_control(width=8, degree=50)
        self.assertEqual(row['work']['uniform_multiset_bound'], comb(52, 50))
        self.assertLessEqual(row['work']['constructed_multisets'], comb(52, 50))
        self.assertEqual(row['work']['ordered_tensor_states_at_top_degree'], 2**50)
        constant = polynomial_sums(5, constant_model(), [7])
        self.assertEqual(constant['sum'], 7*catalan_number(5))
        self.assertEqual(constant['terminal_sum'], 7*catalan_number(4))

    def test_direct_branch_insufficient_gap_and_caps(self):
        self.assertEqual(count_from_potential(1, constant_model())['status'], 'certified_direct')
        insufficient = count_from_potential(4, constant_model())
        self.assertEqual(insufficient['status'], 'insufficient_margin')
        self.assertIsNone(insufficient['canonical_counts'])
        with self.assertRaises(SynthesisLimit):
            sharpening_plan(100, Fraction(49, 100), max_degree=5)
        with self.assertRaises(SynthesisLimit):
            polynomial_sums(4, constant_model(), [0, 1], max_updates=1)
        with self.assertRaises(SynthesisLimit):
            polynomial_sums(4, constant_model(), [0, 1], max_multisets=1)
        with self.assertRaises(SynthesisLimit):
            polynomial_sums(4, constant_model(), [0, 0, 1], max_degree=1)
        with self.assertRaises(ValueError):
            polynomial_sums(4, constant_model(), [0.5])
        with self.assertRaises(ValueError):
            sharpening_plan(100, 0.1)
        with self.assertRaises(ValueError):
            majority_coefficients(2)


if __name__ == '__main__':
    unittest.main()
