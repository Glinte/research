from collections import Counter
from fractions import Fraction
import random
import unittest
from unittest.mock import patch

from arithmetic_return_family import inverse_sweep
from exceptional_return_sampling import bound_report, bounds, classify, density_interval, sample_exception
from snaperz import catalan_number, states
from terminal_boltzmann import PolynomialLimit, compile_polynomials


def literal_return(source):
    x, time = source, 0
    while True:
        x = inverse_sweep(x)
        time += 1
        if x[-1]:
            return time, x


class ExceptionalSamplingTests(unittest.TestCase):
    def test_classifier_and_count_formula_against_actual_returns(self):
        windows = {k: compile_polynomials(k, target='0' * k) for k in range(1, 9)}
        for n in range(2, 10):
            hard, clocks = 0, 0
            for prefix in states(n - 1):
                source = prefix + (1,)
                certificate = classify(source)
                clock, _ = literal_return(source)
                self.assertEqual(certificate['exceptional'], clock > certificate['minimum_clock'])
                if certificate['exceptional']:
                    hard += 1
                    clocks += clock
            formula = catalan_number(n - 2) - sum(
                windows[k].count('0' * k, n - k - 1) for k in range(1, n))
            self.assertEqual(hard, formula)
            if n >= 5:
                self.assertGreaterEqual(hard, catalan_number(n - 5))
                self.assertLessEqual(Fraction(catalan_number(n - 3), hard),
                                     bounds(n)['expected_proposals_upper_bound'])
                self.assertLessEqual(Fraction(clocks, hard), bounds(n)['expected_clock_upper_bound'])

    def test_fixed_suffix_witness(self):
        for n in range(7):
            for prefix in states(n):
                source = prefix + (2, 0, 1, 1, 1)
                certificate = classify(source)
                self.assertTrue(certificate['exceptional'])
                self.assertEqual(certificate['trailing_ones'], 3)
                self.assertEqual(certificate['prefix_first_one_time'], 1)

    def test_charged_rejection_and_exact_endpoint(self):
        work = Counter()
        with patch('exceptional_return_sampling.sample_source', side_effect=[(1,) * 5, (2, 0, 1, 1, 1)]):
            record = sample_exception(5, random.Random(0), proposal_cap=2, work=work)
        self.assertEqual(record['proposals'], 2)
        self.assertEqual(record['clock'], 9)
        self.assertEqual(record['endpoint'], (3, 0, 0, 1, 1))
        self.assertEqual(record['parity'], 1)
        self.assertEqual(work['minimum_clock_rejections'], 1)
        self.assertEqual(work['filter_inverse_sweeps'], 1)
        self.assertEqual(work['return_gates'], 36)

    def test_caps_do_not_supply_false_labels(self):
        self.assertEqual(sample_exception(5, random.Random(0), proposal_cap=0),
                         dict(status='selection_limit', proposals=0))
        with patch('exceptional_return_sampling.sample_source', return_value=(1,) * 5):
            self.assertEqual(sample_exception(5, random.Random(0), proposal_cap=3)['status'], 'selection_limit')
        with patch('exceptional_return_sampling.sample_source', return_value=(2, 0, 1, 1, 1)):
            record = sample_exception(5, random.Random(0), sweep_cap=0)
        self.assertEqual(record['status'], 'censored')
        self.assertEqual(record['clock_lower_bound'], 5)
        self.assertNotIn('clock', record)
        self.assertNotIn('endpoint', record)

    def test_bounds_and_density_enclosures(self):
        for n in (5, 6, 16, 50, 4096, 10 ** 100):
            result = bounds(n, 10, 2000)
            self.assertLess(result['expected_proposals_upper_bound'], 16)
            self.assertLess(result['expected_clock_upper_bound'], 1024)
            self.assertLessEqual(result['selection_failure_probability_bound'], Fraction(15, 16) ** 10)
        previous = density_interval(1)
        for k in range(2, 6):
            current = density_interval(k)
            self.assertGreaterEqual(current['lower'], previous['lower'])
            self.assertLessEqual(current['upper'], previous['upper'])
            self.assertLessEqual(current['upper'] - current['lower'], Fraction(1, 4 ** (k + 1)))
            previous = current
        self.assertLess(previous['lower'], Fraction(56234, 10 ** 7))
        self.assertGreater(previous['upper'], Fraction(56234, 10 ** 7))
        with self.assertRaises(PolynomialLimit) as failure:
            density_interval(10, max_frontiers=20)
        self.assertEqual(failure.exception.work['frontier_attempts'], 20)
        report = bound_report(4096, 1000, 10000)
        self.assertLess(len(report['selection_failure_probability_bound']), 100)
        base = 1 - 1 / bounds(4096)['expected_proposals_upper_bound']
        self.assertEqual(report['selection_failure_probability_bound'], f'({base})^1000')

    def test_inputs(self):
        for n in (0, 4, True, 5.0):
            with self.assertRaises(ValueError):
                sample_exception(n, random.Random(0))
        for source in ((), (2, 1), (0, 1), (True,)):
            with self.assertRaises(ValueError):
                classify(source)
        with self.assertRaises(ValueError):
            bounds(5, -1)


if __name__ == '__main__':
    unittest.main()
