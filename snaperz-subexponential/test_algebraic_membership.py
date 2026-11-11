from fractions import Fraction
import json
from pathlib import Path
import unittest

from algebraic_membership import (
    Automaton, Poly, SynthesisLimit, color_family, compile_certificate,
    evaluate_word, generic_automaton, root_only_model, compile_root_isolation,
    generic_pair, trie_model, weighted_trie,
)
from algebraic_membership_audit import VALUES, canonical_trie_control, color_solution, direct_certificate
from binary_sweep_transducer import encode_catalan
from snaperz import catalan_number, states, sweep, reference_count
from template_synthesis import prefix_color


class AlgebraicMembershipTests(unittest.TestCase):
    def test_polynomial_arithmetic_and_exact_substitution(self):
        x, y = Poly.variable(2, 0), Poly.variable(2, 1)
        self.assertEqual((x+y)**2, x*x+2*x*y+y*y)
        self.assertEqual((x-y)*(x+y), x*x-y*y)
        self.assertEqual(((x+y)**3).evaluate([Fraction(1, 2), -2]), Fraction(-27, 8))
        self.assertEqual(x-x, 0)
        with self.assertRaises(ValueError):
            x+0.5
        with self.assertRaises(ValueError):
            x+Poly.variable(1, 0)

    def test_all_state_signed_and_symbolic_certificates(self):
        models = [generic_automaton(1),
                  Automaton(([{0: 1, 1: -1}, {0: 2}], [{1: 1}, {0: -1, 1: 1}]),
                            {0: 1, 1: -1}, {0: Fraction(1, 2), 1: 1})]
        for width in range(1, 5):
            for model in models:
                compiled = compile_certificate(width, model)
                direct = direct_certificate(width, model)
                for key in VALUES:
                    self.assertEqual(compiled[key], direct[key])
        model = generic_automaton(2)
        direct, compiled = direct_certificate(1, model), compile_certificate(1, model)
        for key in VALUES:
            self.assertEqual(compiled[key], direct[key])

    def test_terminal_emission_and_terminal_one_restriction(self):
        model = Automaton(([{0: 2}], [{0: 3}]), {0: 1}, {0: 1})
        for n in range(1, 7):
            result = compile_certificate(n, model)
            self.assertEqual(result['invariance'], 0)
            self.assertEqual(result['sweep_correlation'], catalan_number(n)*36**n)
            self.assertEqual(result['terminal_one_count'], catalan_number(n-1)*6**n)

    def test_known_color_language_and_exact_parameter_solution(self):
        model = color_family(Fraction(1, 2))
        for n in range(3, 7):
            for state in states(n):
                self.assertEqual(evaluate_word(model, encode_catalan(state)),
                                 1-Fraction(1, 2)*prefix_color(state[:3]))
        control = color_solution(50)
        self.assertEqual(control['minimum_cardinality'], 903535939906125234488584272)
        self.assertEqual(control['minimum_terminal_count'], 232934219513742506137280370)
        self.assertEqual(control['real_feasible_parameters'], [0, 1])
        self.assertEqual(control['orbit_sweeps'], 0)
        half = compile_certificate(4, model)
        self.assertEqual(half['booleanity'], Fraction(3, 16))
        self.assertEqual(half['invariance'], half['root_equation'])
        self.assertEqual(half['invariance'], 0)

    def test_root_containment_and_invariance_do_not_isolate_cycle(self):
        root = compile_certificate(8, root_only_model())
        self.assertEqual((root['cardinality'], root['booleanity'], root['root_equation']), (1, 0, 0))
        self.assertEqual(root['invariance'], 2)
        one_cycle = canonical_trie_control(4)
        two_cycles = canonical_trie_control(4, extra_cycle=True)
        self.assertEqual(one_cycle['accepted_states'], 6)
        self.assertEqual(two_cycles['accepted_states'], 9)
        self.assertEqual(one_cycle['canonical_period'], two_cycles['canonical_period'])
        self.assertTrue(one_cycle['canonical_certified'])
        self.assertFalse(two_cycles['canonical_certified'])
        self.assertEqual(two_cycles['root_isolation_error'], 12)

    def test_phase_potential_certifies_counts_and_detects_corruption(self):
        for n in (1, 2, 4, 8):
            root = state = (n,)+(0,)*(n-1)
            words = []
            while True:
                words.append(encode_catalan(state))
                state = sweep(state)
                if state == root:
                    break
            indicator = trie_model(words)
            p = len(words)
            values = {word: (0 if phase == 0 else phase-p) for phase, word in enumerate(words)}
            result = compile_root_isolation(n, indicator, weighted_trie(values))
            self.assertTrue(result['canonical_certified'])
            for key, value in reference_count(n).items():
                self.assertEqual(result['canonical_counts'][key], value)
            shifted = {word: value+7 for word, value in values.items()}
            self.assertTrue(compile_root_isolation(n, indicator, weighted_trie(shifted))['canonical_certified'])
            if n > 1:
                values[words[1]] += 1
                broken = compile_root_isolation(n, indicator, weighted_trie(values))
                self.assertFalse(broken['canonical_certified'])
                self.assertEqual(broken['root_isolation'], 2)

    def test_clock_equation_needs_invariance_and_independent_parameters(self):
        zero = Automaton(([{0: 1}], [{0: 1}]), {0: 1}, {})
        result = compile_root_isolation(8, root_only_model(), zero)
        self.assertEqual(result['root_isolation'], 0)
        self.assertEqual(result['invariance'], 2)
        self.assertFalse(result['canonical_certified'])
        indicator, potential = generic_pair(1, 1)
        self.assertEqual(indicator.alpha[0].variables, 8)
        self.assertNotEqual(indicator.alpha[0], potential.alpha[0])
        result = compile_root_isolation(2, indicator, potential)
        self.assertIsNone(result['canonical_certified'])
        f = result['cardinality']*Fraction(1, 2)
        self.assertEqual(result['root_isolation'], 2*f*f)

    def test_caps_validation_and_saved_audit(self):
        with self.assertRaises(SynthesisLimit):
            compile_certificate(5, root_only_model(), max_updates=1)
        with self.assertRaises(ValueError):
            compile_certificate(0, root_only_model())
        with self.assertRaises(ValueError):
            Automaton(([{0: 0.5}], [{0: 1}]), {0: 1}, {0: 1})
        saved = json.loads((Path(__file__).with_name('results')/'algebraic-membership-synthesis.json').read_text())
        self.assertEqual(saved['color_family_solutions'][2], color_solution(50))
        self.assertEqual(saved['unrestricted_two_state_width_two']['variables'], 12)
        self.assertEqual(len(saved['signed_rational_controls']), 36)


if __name__ == '__main__':
    unittest.main()
