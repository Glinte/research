"""Checks of the signature theorem against arbitrary cycles and literal laps."""

from itertools import permutations
import unittest

from arithmetic_return_family import Family
from return_period_sieve import (cycle_length_interval, family_parameter_sieve,
                                 period_candidates, sieve)
from snaperz import reference_count, states, sweep


class ReturnPeriodSieveTests(unittest.TestCase):
    def test_all_permutations_through_dimension_three(self):
        for dimension in (2, 3):
            domain = list(states(dimension))
            root = domain.index((dimension,) + (0,) * (dimension - 1))
            for permutation in permutations(range(len(domain))):
                for base in range(1, 6):
                    current, period, steps = root, 0, 0
                    while True:
                        period += domain[current][0] + base - 1
                        steps += 1
                        current = permutation[current]
                        if current == root:
                            break
                    low, high = cycle_length_interval(base, period, dimension)
                    self.assertLessEqual(low, steps)
                    self.assertGreaterEqual(high, steps)

    def test_all_root_cycle_subsets_at_dimension_four(self):
        heads = [x[0] for x in states(4) if x != (4, 0, 0, 0)]
        for subset in range(1 << len(heads)):
            chosen = [head for i, head in enumerate(heads) if subset >> i & 1]
            steps = len(chosen) + 1
            for base in (1, 467):
                period = steps * (base - 1) + 4 + sum(chosen)
                low, high = cycle_length_interval(base, period, 4)
                self.assertLessEqual(low, steps)
                self.assertGreaterEqual(high, steps)

    def test_two_cell_rule_is_exact(self):
        for base in range(1, 100):
            for target in range(1, 2 * base + 4):
                interval = cycle_length_interval(base, target, 2)
                self.assertEqual(interval is not None, target in (base + 1, 2 * base + 1))

    def test_pulse_conversion_keeps_the_true_midpoint_choice(self):
        for width in range(1, 25):
            result = reference_count(width)
            self.assertIn(result["period"], period_candidates(width, result["pulses"]))
        self.assertEqual(period_candidates(18, 451), (234, 468))
        self.assertEqual(period_candidates(19, 919), (937,))
        self.assertEqual(period_candidates(19, 918), (468, 936))

    def test_canonical_rejection_survives_unknown_midpoints(self):
        candidates = {18: period_candidates(18, 451), 19: period_candidates(19, 918)}
        result = sieve(17, candidates)
        self.assertEqual(result["status"], "rejected_by_periods")
        self.assertEqual(result["checks"][0]["dimension"], 2)
        self.assertEqual(result["orbit_sweeps"], 0)

    def test_sparse_data_and_no_evidence_are_distinct(self):
        self.assertEqual(sieve(30, {31: (100,)})["status"], "insufficient_data")
        self.assertEqual(sieve(30, {33: (500,)})["status"], "insufficient_data")
        result = sieve(30, {31: (100,), 33: (150,)})
        self.assertEqual(result["status"], "rejected_by_periods")
        self.assertEqual(result["checks"][0]["dimension"], 3)

    def test_known_families_and_two_extra_offsets(self):
        periods = {n: reference_count(n)["period"] for n in range(2, 25)}
        expected = {1: (1, 0), 2: (3, 1), 3: (5, 0), 4: (7, 5),
                    8: (15, 15), 16: (31, 435)}
        for removed, pair in expected.items():
            result = family_parameter_sieve(removed, periods)
            self.assertEqual(result["surviving_parameters"], [pair])
            self.assertGreater(result["work"]["states_constructed"], 0)
        for removed in (7, 15):
            result = family_parameter_sieve(removed, periods)
            self.assertEqual(result["status"], "rejected_by_periods")
            self.assertEqual(result["stages"][-1]["dimension"], 4)

    def test_parameter_budget_is_inconclusive(self):
        result = family_parameter_sieve(30, {31: 10**100})
        self.assertEqual(result["status"], "parameter_budget")
        self.assertNotIn("surviving_parameters", result)

    def test_one_zero_normalization_and_first_return(self):
        for dimension in range(1, 8):
            for state in states(dimension):
                physical = (state[0] + 1, 0) + state[1:]
                following, duration = Family(1, 0).step(state)
                for time in range(1, duration + 1):
                    physical = sweep(physical)
                    self.assertEqual(physical[0] >= 2 and physical[1] == 0,
                                     time == duration)
                self.assertEqual(physical, (following[0] + 1, 0) + following[1:])

    def test_validation(self):
        for args in ((0, 1, 2), (1, 0, 2), (1, 1, 1)):
            with self.assertRaises(ValueError):
                cycle_length_interval(*args)
        for args in ((0, 1), (1, 0), (2.0, 3)):
            with self.assertRaises(ValueError):
                period_candidates(*args)


if __name__ == "__main__":
    unittest.main()
