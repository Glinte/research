from collections import Counter
from fractions import Fraction
import random
import unittest

from arithmetic_return_family import inverse_sweep
from bulk_power import (expected_weighted_sweeps_bound, geometric_tail,
                        query_pointed, sample_query, uniform_weighted_sweeps_bound)
from bulk_renewal import pointed_probability
from snaperz import states


def reference_cycle(source):
    x, orbit = tuple(source), []
    while not orbit or x != source:
        orbit.append(x)
        x = inverse_sweep(x)
    return orbit


def reference_query(orbit, offset, time):
    if offset == len(orbit[0]):
        return 0, 0
    quotient, remainder = divmod(time, len(orbit))
    visits = quotient * sum(x[offset] == 1 for x in orbit)
    visits += sum(x[offset] == 1 for x in orbit[:remainder])
    return orbit[remainder][offset], visits


class BulkPowerTests(unittest.TestCase):
    def test_all_small_pointed_states_and_period_boundaries(self):
        for n in range(8):
            for x in states(n):
                orbit = reference_cycle(x)
                p = len(orbit)
                for t in sorted({0, 1, max(0, p - 1), p, p + 1, 7 * p + 2}):
                    for j in range(n + 1):
                        work = Counter()
                        result = query_pointed(x, j, t, work)
                        self.assertEqual((result['value'], result['one_visits']), reference_query(orbit, j, t))
                        sweeps = work['discovery_sweeps'] + work['replay_sweeps']
                        self.assertLessEqual(sweeps, 2 * min(t, p))
                        self.assertEqual(work['inverse_gates'], max(n - 1, 0) * sweeps)
                        if j < n and t >= p:
                            self.assertEqual(result['block_period'], p)

    def test_huge_times_and_source_observation_convention(self):
        for x in ((1,), (2, 0), (1, 2, 1, 0), (8,) + (0,) * 7):
            orbit = reference_cycle(x)
            for j in range(len(x) + 1):
                t = 10 ** 200 + 319
                result = query_pointed(x, j, t)
                self.assertEqual((result['value'], result['one_visits']), reference_query(orbit, j, t))
        self.assertEqual(query_pointed((2, 0), 1, 1)['one_visits'], 0)
        self.assertEqual(query_pointed((2, 0), 1, 1)['value'], 1)

    def test_tail_formulas_and_finite_bound_identity(self):
        for ratio in (Fraction(0), Fraction(1, 4), Fraction(2, 3)):
            for power in (0, 1, 2):
                for cutoff in range(9):
                    tail = geometric_tail(ratio, cutoff, power)
                    next_tail = geometric_tail(ratio, cutoff + 1, power)
                    self.assertEqual(tail - next_tail, (cutoff + 1) ** power * ratio ** (cutoff + 1))
        for q in (Fraction(1, 20), Fraction(1, 8), Fraction(2, 5)):
            lam = 4 * q * (1 - q)
            for t in (1, 3, 4, 15, 16, 127):
                cutoff = (t.bit_length() - 1) // 2
                for power in (0, 1, 2):
                    # Expand beyond the split and retain the exact remaining tail.
                    end = cutoff + 10
                    partial = sum(m ** power * lam ** m * min(t, 4 ** m) for m in range(1, end + 1))
                    direct = 2 * (1 - 2 * q) * (partial + t * geometric_tail(lam, end, power))
                    self.assertEqual(expected_weighted_sweeps_bound(q, t, power), direct)

    def test_actual_ensemble_work_below_proved_bound(self):
        for q in (Fraction(1, 20), Fraction(1, 8), Fraction(1, 4)):
            for t in (0, 1, 7, 31):
                actual = [Fraction(0)] * 3
                for n in range(7):
                    for x in states(n):
                        for j in range(n + 1):
                            work = Counter()
                            query_pointed(x, j, t, work)
                            sweeps = work['discovery_sweeps'] + work['replay_sweeps']
                            probability = pointed_probability(q, x, j)
                            for power in (0, 1, 2):
                                actual[power] += probability * n ** power * sweeps
                for power in (0, 1, 2):
                    self.assertLessEqual(actual[power], expected_weighted_sweeps_bound(q, t, power))
        self.assertEqual(uniform_weighted_sweeps_bound(Fraction(1, 20)), Fraction(95, 4))
        self.assertEqual(uniform_weighted_sweeps_bound(Fraction(1, 16)), 420)
        self.assertIsNone(uniform_weighted_sweeps_bound(Fraction(1, 4)))

    def test_exact_sampler_integration_and_no_size_cutoff(self):
        rng = random.Random(5701)
        for q, t in ((Fraction(0), 10 ** 100), (Fraction(1, 20), 10 ** 100),
                     (Fraction(1, 4), 137), (Fraction(49, 100), 2)):
            for _ in range(12):
                record = sample_query(q, t, rng)
                x, j = record['sample']['state'], record['sample']['offset']
                if t <= 137:
                    y, visits = x, 0
                    for _ in range(t):
                        visits += j < len(y) and y[j] == 1
                        y = inverse_sweep(y)
                    value = y[j] if j < len(y) else 0
                else:
                    value, visits = reference_query(reference_cycle(x), j, t)
                self.assertEqual((record['result']['value'], record['result']['one_visits']), (value, visits))

    def test_validation(self):
        for state, offset, time in (((0, 2), 0, 1), ((1,), True, 1), ((1,), 2, 1),
                                    ((1,), 0, -1), ((1,), 0, True)):
            with self.assertRaises(ValueError):
                query_pointed(state, offset, time)
        for q in (Fraction(-1, 10), Fraction(1, 2)):
            with self.assertRaises(ValueError):
                expected_weighted_sweeps_bound(q, 10)
        with self.assertRaises(ValueError):
            expected_weighted_sweeps_bound(Fraction(1, 4), 10, 3)


if __name__ == '__main__':
    unittest.main()
