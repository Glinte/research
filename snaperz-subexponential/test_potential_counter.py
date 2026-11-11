from fractions import Fraction
import json
from pathlib import Path
import unittest

from algebraic_membership import (
    Automaton, Poly, SynthesisLimit, Work, evaluate_word, generic_automaton,
    root_only_model, weighted_trie,
)
from binary_sweep_transducer import encode_catalan
from potential_counter import (
    affine_span, compile_potential, constant_model, pair_occupancy_family,
    power_correlation, solve_linear_family, substitute_model, unary_occupancy_family,
)
from potential_counter_audit import CHECK_KEYS, direct_potential
from snaperz import states, sweep, reference_count


class PotentialCounterTests(unittest.TestCase):
    def test_loss_identity_and_symbolic_coefficients(self):
        for dimension, width in ((1, 1), (1, 4), (2, 2)):
            model = generic_automaton(dimension)
            compiled, direct = compile_potential(width, model), direct_potential(width, model)
            for key in CHECK_KEYS:
                self.assertEqual(compiled[key], direct[key])
        self.assertEqual(compile_potential(8, generic_automaton(1))['loss'], 2)

    def test_two_layer_correlation_and_input_terminal_section(self):
        left = Automaton(([{0: 2}], [{0: 3}]), {0: 1}, {0: 1})
        right = Automaton(([{0: 1, 1: -1}, {0: 2}], [{1: 1}, {0: -1, 1: 1}]),
                          {0: 1}, {0: Fraction(1, 2), 1: 1})
        for n in range(1, 6):
            for steps in range(3):
                for terminal in (False, True):
                    total = 0
                    for state in states(n):
                        if terminal and not state[-1]:
                            continue
                        target = state
                        for _ in range(steps):
                            target = sweep(target)
                        total += evaluate_word(left, encode_catalan(state))*evaluate_word(right, encode_catalan(target))
                    self.assertEqual(power_correlation(n, left, right, steps, Work(100000), terminal), total)

    def test_exact_quadratic_synthesis_and_positive_minimum(self):
        family = affine_span([root_only_model()])
        result = solve_linear_family(2, family)
        self.assertEqual(result['parameters'], [1])
        self.assertEqual(result['canonical_counts']['period'], 2)
        failed = solve_linear_family(4, family)
        self.assertEqual(failed['status'], 'infeasible_in_family')
        self.assertEqual(failed['minimum_loss'], Fraction(3, 2))
        self.assertEqual(failed['parameters'], [Fraction(1, 2)])
        self.assertIsNone(failed['canonical_counts'])
        offset = root_only_model()
        offset = Automaton(offset.matrices, offset.alpha, {i: 2*v for i, v in offset.beta.items()})
        shifted = solve_linear_family(2, affine_span([root_only_model()], offset=offset))
        self.assertEqual(shifted['parameters'], [-1])

    def test_singular_feature_span_and_nonlinear_rejection(self):
        repeated = affine_span([root_only_model(), root_only_model(), constant_model()])
        result = solve_linear_family(2, repeated)
        self.assertEqual(result['solver_work']['normal_equation_rank'], 1)
        self.assertEqual(result['solver_work']['free_parameters'], 2)
        self.assertEqual(result['status'], 'certified')
        theta = Poly.variable(1, 0)
        root = root_only_model()
        nonlinear = Automaton(root.matrices, root.alpha, {i: value*theta**2 for i, value in root.beta.items()})
        with self.assertRaises(ValueError):
            solve_linear_family(2, nonlinear)

    def test_feature_architectures_match_literal_cell_statistics(self):
        for n in (2, 3, 4):
            unary_labels = [(i, a) for i in range(n) for a in range(n-i+1)]
            unary_values = [(i+1)*a*a-2 for i, a in unary_labels]
            unary = substitute_model(unary_occupancy_family(n), unary_values)
            pair_labels = [(i, a, j, b) for i in range(n) for a in range(n-i+1)
                           for j in range(i+1, n) for b in range(n-j+1)]
            pair_values = [(i+1)*(j+2)*(a-b) for i, a, j, b in pair_labels]
            pair = substitute_model(pair_occupancy_family(n), pair_values)
            for state in states(n):
                self.assertEqual(evaluate_word(unary, encode_catalan(state)),
                                 sum((i+1)*a*a-2 for i, a in enumerate(state)))
                self.assertEqual(evaluate_word(pair, encode_catalan(state)),
                                 sum((i+1)*(j+2)*(state[i]-state[j]) for i in range(n) for j in range(i+1, n)))

    def test_global_synthesis_of_a_nontrivial_canonical_component(self):
        result = solve_linear_family(4, pair_occupancy_family(4))
        self.assertEqual(result['status'], 'certified')
        self.assertEqual(result['canonical_counts']['period'], 6)
        self.assertEqual(result['canonical_counts']['terminal_one_visits'], 1)
        self.assertEqual(result['canonical_counts']['pulses'], 9)
        unary = solve_linear_family(4, unary_occupancy_family(4))
        self.assertEqual(unary['minimum_loss'], Fraction(34470, 45373))
        self.assertIsNone(unary['canonical_counts'])

    def test_phase_control_and_constant_gauge(self):
        for n in (1, 4, 8):
            root = state = (n,)+(0,)*(n-1)
            words = []
            while True:
                words.append(encode_catalan(state))
                state = sweep(state)
                if state == root:
                    break
            p = len(words)
            values = {word: 7+(0 if i == 0 else i-p) for i, word in enumerate(words)}
            result = compile_potential(n, weighted_trie(values))
            self.assertTrue(result['canonical_certified'])
            for key, value in reference_count(n).items():
                self.assertEqual(result['canonical_counts'][key], value)
            if n > 1:
                values[words[-1]] += 1
                self.assertFalse(compile_potential(n, weighted_trie(values))['canonical_certified'])

    def test_limits_and_saved_synthesis(self):
        with self.assertRaises(SynthesisLimit):
            compile_potential(5, root_only_model(), max_updates=1)
        with self.assertRaises(ValueError):
            power_correlation(2, constant_model(), constant_model(), 3, Work(1000))
        with self.assertRaises(ValueError):
            compile_potential(0, constant_model())
        saved = json.loads((Path(__file__).with_name('results')/'potential-only-counting.json').read_text())
        rows = saved['exact_synthesis_controls']
        self.assertEqual(rows[-1]['family'], 'pair')
        self.assertEqual(rows[-1]['canonical_counts']['period'], 13)
        self.assertTrue(all(row['constructor_orbit_sweeps'] == 0 for row in rows))
        self.assertEqual(len(saved['signed_rational_controls']), 45)


if __name__ == '__main__':
    unittest.main()
