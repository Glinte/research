from collections import Counter
from fractions import Fraction
from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from scalar_counter import _advance
from snaperz import catalan_number, states
from terminal_boltzmann import (PolynomialLimit, boltzmann_transition, compile_polynomials,
                                critical_tail, evaluate, extend_frontier, path_polynomial)
from terminal_window_counts import boundary_transition, compile_windows, suffix_history


class BoltzmannTests(unittest.TestCase):
    def test_frontier_against_full_cones(self):
        for k in range(1, 8):
            for state in states(k + 1):
                frontier, code, mass = (), 0, 0
                for j, a in enumerate(reversed(state[1:])):
                    frontier, bit = extend_frontier(frontier, a)
                    code |= bit << j
                    mass += a
                    self.assertEqual(sum(frontier), mass)
                self.assertEqual(format(code, f'0{k}b'), suffix_history(state[1:]))

    def test_direct_polynomials_and_all_small_widths(self):
        for k in range(1, 10):
            direct, previous = compile_polynomials(k), compile_windows(k)
            self.assertEqual(direct.coefficients, previous.coefficients)
            self.assertEqual(direct.work['complete_suffixes'], catalan_number(k + 1))
            self.assertEqual(direct.work['frontier_attempts'], sum(catalan_number(j + 1) for j in range(1, k + 1)))
            self.assertEqual(direct.work['frontier_gates'], sum((j - 1) * catalan_number(j + 1) for j in range(1, k + 1)))
            for bits in product('01', repeat=k):
                word = ''.join(bits)
                p, q = previous.normal_form(word)
                self.assertEqual(p, {0: -1} if word == '0' * k else {})
                self.assertEqual({i: c for i, c in enumerate(direct.polynomial(word)) if c}, q)
                self.assertEqual(direct.count(word, 0), int(word == '0' * k))
                for n in range(1, 13):
                    self.assertEqual(direct.count(word, n), previous.count(word, n))

    def test_target_pruning_and_caps(self):
        all_words = compile_polynomials(8)
        for word in ('00000000', '11111111', '10000001', '10101010', '11011011'):
            direct = compile_polynomials(8, target=word)
            self.assertEqual(direct.polynomial(word), all_words.polynomial(word))
            self.assertLess(direct.work['frontier_attempts'], all_words.work['frontier_attempts'])
            with self.assertRaises(ValueError):
                direct.count('1' * 8 if word != '1' * 8 else '0' * 8, 9)
        for caps in ({'max_frontiers': 10}, {'max_gates': 10}):
            with self.assertRaises(PolynomialLimit) as raised:
                compile_polynomials(8, **caps)
            self.assertGreater(raised.exception.work['frontier_attempts'], 0)

    def test_path_kernel_and_geometric_survival_formula(self):
        for h in range(30):
            for r in (Fraction(1, 5), Fraction(1, 3), Fraction(2, 5)):
                z, ratio = r * (1 - r), r / (1 - r)
                self.assertEqual(evaluate(path_polynomial(h), z), ((1 - r) ** (h + 2) - r ** (h + 2)) / (1 - 2 * r))
                self.assertEqual(sum(boltzmann_transition(h, a, z) for a in range(h + 2)), 1)
                for a in range(h + 2):
                    h_next = h + 1 - a
                    expected = ((1 - r) * r ** a * (1 - ratio ** (h_next + 2))
                                / (1 - ratio ** (h + 2)))
                    self.assertEqual(boltzmann_transition(h, a, z), expected)
            for a in range(h + 2):
                self.assertEqual(boltzmann_transition(h, a, Fraction(1, 4)), boundary_transition(h, a))

    def test_zero_separator_is_permanent(self):
        for n in range(6):
            for state in states(n):
                ordinary, inverse = list(state), state
                padded, inv_padded = [2, 0, 0, *state, 0], (2, 0, 0, *state, 0)
                for _ in range(8):
                    self.assertEqual(tuple(padded[3:-1]), tuple(ordinary))
                    self.assertEqual(inv_padded[3:-1], inverse)
                    self.assertEqual(padded[-1], 0)
                    self.assertEqual(inv_padded[-1], 0)
                    _advance(ordinary)
                    _advance(padded)
                    inverse, inv_padded = inverse_sweep(inverse), inverse_sweep(inv_padded)

    def test_critical_mixture_tail_and_polynomial_state_collision(self):
        total = Fraction()
        for n in range(100):
            total += Fraction(catalan_number(n), 2 * 4 ** n)
            self.assertEqual(1 - total, critical_tail(n))
        pair, triple = compile_polynomials(2), compile_polynomials(3)
        self.assertEqual(pair.polynomial('01'), pair.polynomial('10'))
        self.assertNotEqual(triple.polynomial('010'), triple.polynomial('100'))

    def test_invalid_inputs(self):
        for k in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                compile_polynomials(k)
        for z in (Fraction(1, 3), -1, 0.25, True):
            with self.assertRaises(ValueError):
                boltzmann_transition(1, 0, z)
        with self.assertRaises(ValueError):
            compile_polynomials(3, target='1001')


if __name__ == '__main__':
    unittest.main()
