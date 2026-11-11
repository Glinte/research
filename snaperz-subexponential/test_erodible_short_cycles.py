"""Independent orbit/erasure checks of the spatial promise and certificates."""

from collections import Counter
import unittest

from erodible_short_cycles import (all_width_certificate, core_refined_counts,
                                   erodible_fixed_counts)
from eroding_prefix import ErasureClassifier
from short_cycle_count import fixed_counts
from snaperz import states, sweep


class ErodibleShortCyclesTests(unittest.TestCase):
    def test_full_domains_and_core_convolution(self):
        classifier = ErasureClassifier()
        expected = {p: [[1]] for p in range(1, 9)}
        for n in range(1, 11):
            counts = {p: Counter() for p in expected}
            for x in states(n):
                core, _ = classifier.classify(x)
                y = x
                for p in expected:
                    y = sweep(y)
                    if y == x:
                        counts[p][core] += 1
            for p in expected:
                expected[p].append([counts[p][k] for k in range(n+1)])
        for p, rows in expected.items():
            self.assertEqual(core_refined_counts(10, p), rows)
            self.assertEqual(erodible_fixed_counts(10, p), [row[0] for row in rows])
            self.assertEqual(fixed_counts(10, p), list(map(sum, rows)))

    def test_all_width_polynomials(self):
        cases = {
            1: [1, 1], 2: [1, 1, 2], 3: [1, 1], 4: [1, 1, 2],
            5: [1, 1, 0, 5, 5, 5], 6: [1, 1, 2, 0, 6],
            7: [1, 1], 8: [1, 1, 2],
        }
        for period, polynomial in cases.items():
            certificate = all_width_certificate(period)
            self.assertEqual(certificate["status"], "finite_polynomial")
            self.assertEqual(certificate["coefficients"], polynomial)
            self.assertEqual(certificate["maximum_width"], len(polynomial)-1)
            self.assertEqual(erodible_fixed_counts(15, period),
                             polynomial+[0]*(16-len(polynomial)))

    def test_budget_is_not_a_finiteness_certificate(self):
        result = all_width_certificate(5, max_configurations=1)
        self.assertEqual(result["status"], "configuration_budget")
        self.assertNotIn("coefficients", result)
        self.assertNotIn("maximum_width", result)

    def test_erasure_can_exceed_the_closed_period(self):
        classifier = ErasureClassifier()
        x = (1, 1, 2, 0, 1)
        y = x
        times = []
        for _ in range(5):
            core, time = classifier.classify(y)
            self.assertEqual(core, 0)
            times.append(time)
            y = sweep(y)
        self.assertEqual(y, x)
        self.assertGreater(min(times), 5)


if __name__ == "__main__":
    unittest.main()
