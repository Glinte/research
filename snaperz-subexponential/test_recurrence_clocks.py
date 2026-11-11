from itertools import product
import unittest

from recurrence_clocks import (
    AuditLimit, add, evaluate, integer_roots, multiply,
    step_clock_candidates, supplied_clock_recurrence,
)


class RecurrenceClockTests(unittest.TestCase):
    def test_sturm_roots_against_exhaustive_small_polynomials(self):
        for degree in range(1, 5):
            for coefficients in product((-1, 0, 1), repeat=degree + 1):
                if not coefficients[-1]:
                    continue
                got = integer_roots(coefficients, -8, 8)['roots']
                self.assertEqual(got, [t for t in range(-8, 9) if evaluate(coefficients, t) == 0])

    def test_repeated_boundary_noninteger_and_huge_roots(self):
        p = (1,)
        for factor in ((0, 1), (-1, 1), (-1, 1), (2, 1), (-3, 2), (1, 0, 1)):
            p = multiply(p, factor)
        self.assertEqual(integer_roots(p, -2, 2)['roots'], [-2, 0, 1])
        self.assertEqual(integer_roots(p, 1, 1)['roots'], [1])
        self.assertEqual(integer_roots(p, 2, 2)['roots'], [])
        huge = 10**100 + 17
        row = integer_roots((-huge, 1), 0, 10**200)
        self.assertEqual(row['roots'], [huge])
        self.assertLess(row['work']['visited_intervals'], 1400)
        self.assertEqual(row['work']['integer_leaf_checks'], 1)

    def test_complete_candidate_sets_against_literal_step_sequences(self):
        polys = ((), (1,), (-1,), (0, 1), (-1, 1), (-2, 1))
        for order in range(3):
            for coefficients in product(polys, repeat=order + 1):
                if not any(coefficients):
                    continue
                expected = []
                for delay in range(1, 9):
                    if all(sum(evaluate(p, t) * int(t + j < delay)
                               for j, p in enumerate(coefficients)) == 0
                           for t in range(delay + order + 2)):
                        expected.append(delay)
                result = step_clock_candidates(coefficients, 8)
                self.assertEqual(result['candidate_clocks'], expected)

    def test_last_sample_root_is_necessary_but_not_sufficient(self):
        row = step_clock_candidates(((-7, 1), (1,)), 100)
        self.assertEqual(row['leading_polynomial_integer_roots'], [7])
        self.assertEqual(row['status'], 'inconsistent')
        self.assertEqual(row['candidate_clocks'], [])

    def test_ambiguity_and_omitted_initial_shifts_are_reported(self):
        p = multiply((-3, 1), (-10, 1))
        row = step_clock_candidates((p, tuple(-a for a in p)), 100)
        self.assertEqual(row['status'], 'ambiguous')
        self.assertEqual(row['candidate_clocks'], [4, 11])
        shifted = step_clock_candidates(((), ()) + supplied_clock_recurrence(11), 100)
        self.assertEqual(shifted['candidate_clocks'], [1, 2, 13])

    def test_large_supplied_clock_is_extracted_without_simulating_ticks(self):
        delay = 10**60 + 12345
        row = step_clock_candidates(supplied_clock_recurrence(delay), 10**100)
        self.assertEqual(row['candidate_clocks'], [delay])
        self.assertEqual(row['status'], 'unique_candidate')
        self.assertEqual(row['work']['all_one_polynomial_checks'], 0)
        self.assertEqual(row['work']['transition_equation_checks'], 1)
        self.assertLess(row['work']['visited_intervals'], 700)

    def test_long_constant_prefix_does_not_certify_the_recurrence(self):
        actual_delay, fitted_delay = 100, 23
        coefficients = supplied_clock_recurrence(fitted_delay)
        for t in range(20):
            self.assertEqual(sum(evaluate(p, t) * int(t + j < actual_delay)
                                 for j, p in enumerate(coefficients)), 0)
        self.assertEqual(step_clock_candidates(coefficients, 1000)['candidate_clocks'], [23])
        t = actual_delay - 1
        self.assertNotEqual(sum(evaluate(p, t) * int(t + j < actual_delay)
                                for j, p in enumerate(coefficients)), 0)

    def test_validation_and_caps(self):
        for coefficients in (((), ()), ((1.0,),), ((True,),)):
            with self.assertRaises(ValueError):
                step_clock_candidates(coefficients, 10)
        with self.assertRaises(AuditLimit):
            integer_roots((1,) * 66, 0, 10)
        with self.assertRaises(AuditLimit):
            step_clock_candidates(((1,),), 1 << 4096)
        with self.assertRaises(ValueError):
            integer_roots((), 0, 10)


if __name__ == '__main__':
    unittest.main()
