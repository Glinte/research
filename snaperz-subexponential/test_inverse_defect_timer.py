from collections import Counter
import unittest

from arithmetic_return_family import inverse_sweep
from inverse_defect_timer import (clock_certificate, evaluate, normalize, pair_run_clock,
                                  pair_run_return, recognize, source)
from snaperz import states


class InverseDefectTimerTests(unittest.TestCase):
    def test_every_small_prefix_and_both_parities(self):
        for a in range(6):
            for u in states(a):
                for m in range(6):
                    for length in range(3, 8):
                        x = source(u, m, length)
                        normal = normalize(u, m, length)
                        result = evaluate(u, m, length)
                        first = None
                        for t in range(1, m + length + 1):
                            x = inverse_sweep(x)
                            if t == m + 1:
                                self.assertEqual(x, normal['endpoint'])
                            if x[-1] and first is None:
                                first = t
                        if result['status'] == 'complete':
                            self.assertEqual(first, m + length)
                            self.assertEqual(x, result['endpoint'])
                        else:
                            self.assertIsNone(first)
                            self.assertNotIn('endpoint', result)
                            self.assertNotIn('clock', result)

    def test_recognizer_and_scope(self):
        for n in range(1, 9):
            for x in states(n):
                parsed = recognize(x)
                if parsed:
                    self.assertEqual(source(parsed['prefix'], parsed['m'], parsed['length']), x)
        self.assertIsNone(recognize((1, 1, 1)))
        self.assertIsNone(recognize((4, 0, 0, 0)))

    def test_repeated_pairs_first_return(self):
        for k in range(1, 17):
            for length in (3, 4, 7, 13):
                n = 2 * k + length
                x = (2, 0) * k + (1,) * length
                work = Counter()
                result = pair_run_return(k, length, work)
                for t in range(1, 2 * n):
                    x = inverse_sweep(x)
                    if t == n - 1:
                        self.assertEqual(x, source((), 2 * k, length))
                    self.assertEqual(bool(x[-1]), t == 2 * n - 1)
                self.assertEqual(x, result['endpoint'])
                self.assertEqual(work['inverse_evaluations'], n)
                self.assertEqual(work['inverse_gates'], (n - 1) * (n - 2) // 2 + 2 * k - 1)

    def test_failed_branch_may_be_finite_or_infinite(self):
        quiet = source((), 1, 3)
        x = quiet
        for _ in range(3):
            x = inverse_sweep(x)
            self.assertEqual(x[-1], 0)
        self.assertEqual(x, quiet)
        finite = source((1, 1), 0, 3)
        x = finite
        for t in range(1, 9):
            x = inverse_sweep(x)
            self.assertEqual(bool(x[-1]), t == 8)
        self.assertEqual(evaluate((1, 1), 0, 3)['status'], 'longer_or_infinite')
        self.assertEqual(evaluate((2, 0), 0, 3)['clock'], 3)

    def test_binary_parameter_scalar_queries(self):
        m, length = 10 ** 100, 10 ** 90 + 3
        self.assertEqual(clock_certificate((), m, length)['clock'], m + length)
        self.assertEqual(clock_certificate((1,), m, length)['clock_lower_bound'], m + length + 1)
        self.assertEqual(pair_run_clock(m, length), 4 * m + 2 * length - 1)

    def test_input_validation(self):
        for u, m, length in [((0, 1), 0, 3), ((2,), 0, 3), ((), -1, 3), ((), 0, 2), ((), True, 3)]:
            with self.assertRaises(ValueError):
                source(u, m, length)
        with self.assertRaises(ValueError):
            pair_run_clock(0, 3)


if __name__ == '__main__':
    unittest.main()
