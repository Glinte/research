"""Independent gate, erasure, and arithmetic checks of clock witnesses."""

from itertools import accumulate
from math import comb
import unittest

from arithmetic_return_family import inverse_sweep
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from scalar_clock_congruence import (integer_valued_degree_bound, interior_witness,
                                     linear_clock_target, section_witness)
from scalar_clock_congruence_audit import audit
from snaperz import sweep
from template_synthesis import prefix_color


def check_first_wait(test, target, expected):
    state = target
    for elapsed in range(1, expected + 1):
        after = inverse_sweep(state)
        test.assertEqual(sweep(after), state)  # independent forward gates
        test.assertEqual(after[-1] == 1, elapsed == expected)
        state = after


class ScalarClockCongruenceTests(unittest.TestCase):
    def assert_promised(self, state):
        self.assertEqual(sum(state), len(state))
        self.assertTrue(all(mass >= i for i, mass in enumerate(accumulate(state), 1)))
        self.assertEqual(prefix_color(state[:3]), 0)
        self.assertEqual(second_color(state), 0)

    def test_section_parity_witnesses_and_root_membership(self):
        classifier = ErasureClassifier()
        for width in (*range(7, 40), 100, 1000):
            left, right, clocks = section_witness(width)
            self.assertEqual(tuple(a % 2 for a in left), tuple(a % 2 for a in right))
            self.assertNotEqual(clocks[0] % 2, clocks[1] % 2)
            for state, clock in zip((left, right), clocks):
                self.assertEqual(len(state), width)
                self.assertEqual(state[-1], 1)
                self.assert_promised(state)
                check_first_wait(self, state, clock)
                if width <= 12:
                    self.assertEqual(classifier.classify(state)[0], 0)

    def test_residue_witnesses_and_degree_parameters(self):
        classifier = ErasureClassifier()
        for modulus in range(2, 17):
            for extra in (5, 6, 13):
                left, right, clocks = interior_witness(modulus + extra, modulus)
                self.assertEqual(tuple(a % modulus for a in left),
                                 tuple(a % modulus for a in right))
                self.assertEqual(clocks, (modulus, modulus - 1))
                for state, clock in zip((left, right), clocks):
                    self.assert_promised(state)
                    check_first_wait(self, state, clock)
                    if len(state) <= 12:
                        self.assertEqual(classifier.classify(state)[0], 0)
        for width in (9, 10, 13, 14, 21, 22, 100, 1000):
            bound = integer_valued_degree_bound(width)
            self.assertEqual(bound & (bound - 1), 0)
            self.assertLessEqual(bound, width - 5)
            self.assertGreater(bound, (width - 5) / 2)

    def test_linear_clock_control_and_phase_identities(self):
        for trailing in (*range(3, 32), 100, 250):
            state = linear_clock_target(trailing)
            for elapsed in range(1, 2 * trailing + 8):
                state = inverse_sweep(state)
                self.assertEqual(state[-1] == 1, elapsed == 2 * trailing + 7)
                if elapsed <= trailing - 1:
                    expected = ((elapsed, 1, 1, 1, 2)
                                + (1,) * (trailing - 1 - elapsed) + (0,) * elapsed)
                    self.assertEqual(state, expected)
                if trailing <= elapsed <= trailing + 3:
                    j = elapsed - trailing
                    self.assertEqual(state, (trailing + j,) + (1,) * (3 - j)
                                     + (0,) * (j + 1) + (1,) + (0,) * (trailing - 2))
                if elapsed == trailing + 8:
                    self.assertEqual(state, (3, 1, 0, 0, trailing) + (0,) * (trailing - 1))

    def test_binomial_congruence_and_an_explicit_rational_escape(self):
        for exponent in range(1, 6):
            modulus = 2**exponent
            for x in range(modulus):
                for degree in range(modulus):
                    self.assertEqual(comb(x + modulus, degree) % 2,
                                     comb(x, degree) % 2)
            self.assertNotEqual(comb(modulus, modulus) % 2, comb(0, modulus) % 2)
        left, right, clocks = section_witness(20)
        for state, clock in zip((left, right), clocks):
            # Division by two fits just this witness pair; it is not a
            # universal clock formula, and is outside the excluded class.
            self.assertEqual((44 - 9 * state[-7]) // 2, clock)

    def test_validation(self):
        for n in (0, 6, 7.0):
            with self.assertRaises(ValueError):
                section_witness(n)
        for args in ((6, 2), (9, 1), (9, 5), (9, 2.0)):
            with self.assertRaises(ValueError):
                interior_witness(*args)
        with self.assertRaises(ValueError):
            linear_clock_target(2)

    def test_certificate_work_and_first_hit_words(self):
        result = audit(section_widths=(7, 15), interior_widths=(9,), linear_runs=(3,))
        work = result['literal_verification_work']
        self.assertEqual(work['inverse_sweeps'], 2 * (4 + 13) + 4 + 3 + 13)
        self.assertEqual(work['forward_verification_sweeps'], work['inverse_sweeps'])
        self.assertEqual(work['forward_verification_gates'], work['inverse_gates'])
        self.assertGreater(result['independent_small_membership_work']['literal_sweeps'], 0)
        for row in result['section_parity_pairs'][0]['witnesses']:
            self.assertEqual(row['positive_time_terminal_word'],
                             '0' * (row['verified_first_hit'] - 1) + '1')


if __name__ == '__main__':
    unittest.main()
