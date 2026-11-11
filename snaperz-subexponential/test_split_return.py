import unittest

from snaperz import reference_count, states, sweep
from split_return import (count_product_return, join_section, literal_k,
                          product_step, split_first_prime)


class SplitReturnTests(unittest.TestCase):
    def test_product_identity_on_whole_small_domains(self):
        for n in range(1, 9):
            for x in states(n):
                first, second = split_first_prime(x)
                self.assertEqual(join_section(first, second), x)
                output, duration, trace = product_step(x)
                self.assertEqual(output, literal_k(x))
                self.assertEqual(duration, x[0])
                self.assertEqual(len(trace), duration)
                self.assertTrue(set(trace) <= {0, 1})

    def test_complete_cycles_against_literal_k_and_product_traces(self):
        for n in range(1, 9):
            remaining = set(states(n))
            while remaining:
                start = x = min(remaining)
                steps = clock = visits = 0
                while True:
                    remaining.remove(x)
                    following = literal_k(x)
                    product, duration, trace = product_step(x)
                    self.assertEqual(following, product)
                    steps += 1
                    clock += duration
                    visits += sum(trace)
                    x = following
                    if x == start:
                        break
                result = count_product_return(start, max_sweeps=10000)
                self.assertEqual(result['status'], 'complete')
                self.assertEqual((result['k_period'], result['weighted_period'], result['terminal_visits']),
                                 (steps, clock, visits))

    def test_canonical_factor_retains_width_clock_and_parity(self):
        for n in range(1, 25):
            root = (n,) + (0,) * (n - 1)
            first, second = split_first_prime(root)
            self.assertEqual(sweep(first), root)
            self.assertEqual(second, ())
            result = count_product_return(root)
            reference = reference_count(n)
            self.assertEqual(result['factor_widths'], [n, 0])
            self.assertEqual(result['weighted_period'], reference['period'])
            self.assertEqual(result['statistics']['source_sweeps'], reference['period'])
            epsilon = result['terminal_parity'] if n >= 2 else 0
            self.assertEqual(epsilon, reference['epsilon'])

    def test_parity_asymmetry_and_coupling_counterexample(self):
        a = count_product_return((5, 0, 0, 0, 0, 4, 0, 0, 0))
        b = count_product_return((4, 0, 0, 0, 5, 0, 0, 0, 0))
        self.assertEqual(a['weighted_period'], b['weighted_period'])
        self.assertEqual(a['terminal_parity'], 1)
        self.assertEqual(b['terminal_parity'], 0)
        root = (3, 0, 0)
        self.assertEqual(sweep(literal_k(root)), (1, 1, 1))
        self.assertEqual(literal_k(sweep(root)), root)

    def test_budget_is_charged_across_both_factors(self):
        state = (13,) + (0,) * 12 + (16,) + (0,) * 15
        limited = count_product_return(state, max_sweeps=130)
        self.assertEqual(limited['status'], 'source_sweep_limit')
        self.assertEqual(limited['statistics']['source_sweeps'], 130)
        self.assertEqual(limited['statistics']['factors_completed'], 1)
        self.assertNotIn('weighted_period', limited)
        done = count_product_return(state, max_sweeps=595)
        self.assertEqual(done['status'], 'complete')
        self.assertEqual(done['statistics']['source_sweeps'], 595)
        self.assertEqual(done['weighted_period'], 129 * 466)
        for bad in (0, -1, True):
            with self.assertRaises(ValueError):
                count_product_return(state, max_sweeps=bad)
        with self.assertRaises(ValueError):
            join_section((2, 0), ())


if __name__ == '__main__':
    unittest.main()
