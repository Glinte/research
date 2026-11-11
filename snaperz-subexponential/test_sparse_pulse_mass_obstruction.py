import itertools
import random
import unittest
from math import comb, lcm

from modular_pulse_filters import Pulse
from sparse_pulse_mass_obstruction import (mass_ball_capacities, one_hot_clock_profiles,
                                           one_hot_clock_row, profile_capacity_filter,
                                           uniform_piece_bound)


class SparsePulseMassTests(unittest.TestCase):
    def test_mass_ball_bound_including_reference_vectors_with_wrong_mass(self):
        rng = random.Random(42)
        for n in range(1, 5):
            balls = mass_ball_capacities(n)
            self.assertEqual(balls, tuple(sum(comb(n, j)*comb(n+j, j) for j in range(d+1))
                                         for d in range(n+1)))
            rows = [row for row in itertools.product(range(n+1), repeat=n) if sum(row) <= n]
            for _ in range(20):
                reference = tuple(rng.randrange(n+1) for _ in range(n))
                for radius in range(n+1):
                    count = sum(sum(x != y for x, y in zip(row, reference)) <= radius for row in rows)
                    self.assertLessEqual(count, balls[radius])

    def test_arbitrary_decoders_and_correlated_pulses_respect_profile_bound(self):
        rng = random.Random(163)
        for pairs in (1, 2, 3):
            n = 2*pairs
            for _ in range(25):
                profiles, decoders = [], []
                for _ in range(pairs):
                    pulses = tuple(Pulse(rng.randrange(1, 13), rng.randrange(-20, 20))
                                   for _ in range(rng.randrange(1, 4)))
                    profiles.extend((pulses, pulses))
                    decoders.append(tuple(rng.randrange(2) for _ in range(1 << len(pulses))))
                rows = []
                for time in range(-7, 120):
                    row = []
                    for j, decoder in enumerate(decoders):
                        pulses = profiles[2*j]
                        mask = sum(pulse.at(time) << i for i, pulse in enumerate(pulses))
                        value = decoder[mask]
                        row.extend((2-value, value))
                    rows.append(tuple(row))
                result = profile_capacity_filter(n, profiles, -7, 120)
                self.assertLessEqual(len(set(rows)), result["distinct_rows_upper_bound"])
                if result["status"] == "excluded":
                    self.assertLess(len(set(rows)), len(rows))

    def test_injective_catalan_clock_products_are_not_excluded(self):
        for moduli in ((1,), (2, 3), (3, 4), (2, 3, 5), (2, 3, 5, 7, 11)):
            profiles, period = one_hot_clock_profiles(moduli)
            result = profile_capacity_filter(len(profiles), profiles, 0, period)
            self.assertEqual(result["status"], "not_excluded")
            self.assertEqual(result["distinct_rows_upper_bound"], period)
            if period <= 30:
                rows = [one_hot_clock_row(profiles, t) for t in range(period)]
                self.assertEqual(len(set(rows)), period)
                for row in rows:
                    self.assertEqual(sum(row), len(profiles))
                    self.assertTrue(all(sum(row[:i]) >= i for i in range(1, len(row)+1)))
            bound = uniform_piece_bound(len(profiles), len(profiles), 10)
            self.assertGreaterEqual(bound["injective_interval_length_upper_bound"], period)

    def test_huge_common_period_is_not_a_sufficient_escape(self):
        a, n = 1 << 64, 132
        A, B = Pulse(a, a-1), Pulse(a+1, a)
        profiles = ((B,), (A,), (B,), (A,))+((),)*(n-4)
        self.assertEqual(lcm(A.modulus, B.modulus), a*(a+1))
        result = profile_capacity_filter(n, profiles, 0, a*(a+1))
        self.assertEqual(result["status"], "excluded")
        self.assertLess(result["distinct_rows_upper_bound"], a*(a+1))
        self.assertEqual(result["work"]["time_positions_enumerated"], 0)
        uniform = uniform_piece_bound(n, 4, 12)
        self.assertLess(uniform["injective_interval_length_upper_bound"], a*(a+1))

    def test_empty_features_duplicates_and_budgets(self):
        result = profile_capacity_filter(4, ((),)*4, 0, 2)
        self.assertEqual((result["status"], result["distinct_rows_upper_bound"]), ("excluded", 1))
        A = Pulse(7, 3)
        once = profile_capacity_filter(2, ((A,), (A,)), 0, 20)
        repeated = profile_capacity_filter(2, ((A, A), (A, A)), 0, 20)
        self.assertEqual(once["distinct_rows_upper_bound"], repeated["distinct_rows_upper_bound"])
        self.assertEqual(repeated["coordinate_pulse_occurrences"], 2)
        self.assertEqual(uniform_piece_bound(100, 0, 100)["injective_interval_length_upper_bound"], 1)
        for result in (profile_capacity_filter(4, ((),)*4, 0, 10, max_width=2),
                       profile_capacity_filter(4, ((),)*4, 0, 10, max_work=1),
                       uniform_piece_bound(100, 100, 1, max_radius_terms=2),
                       uniform_piece_bound(100, 1, 1000, max_threshold=10)):
            self.assertEqual(result["status"], "inconclusive")
            self.assertNotIn("distinct_rows_upper_bound", result)
            self.assertNotIn("injective_interval_length_upper_bound", result)


if __name__ == "__main__":
    unittest.main()
