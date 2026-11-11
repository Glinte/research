"""Independent exhaustive tests of the relaxed controller optimum."""

import unittest

from return_controller import (minimum_controller, prime_certificate,
                               two_mode_fit, two_section_witness,
                               verify_controller_witness)


class ReturnControllerTests(unittest.TestCase):
    def test_optimizer_against_exhaustive_cycle_counts(self):
        expected = {}
        cap, max_p, max_q = 8, 30, 60
        for k in range(1, cap + 1):
            for b in range(1, k + 1):
                for d in range(1, max_p // b + 1):
                    for s in range(1, k + 1):
                        for z in range(k + 1):
                            p, q = b * d, s * (d + 1) + z * d
                            if q <= max_q:
                                expected.setdefault((p, q), k)
        for p in range(1, max_p + 1):
            for q in range(2, max_q + 1):
                result = minimum_controller(p, q, cap)
                if (p, q) in expected:
                    self.assertEqual(result["status"], "exact_two_width_minimum")
                    self.assertEqual(result["witness"]["controller_states"], expected[p, q])
                    self.assertTrue(verify_controller_witness(p, q, result["witness"]))
                else:
                    self.assertEqual(result["status"], "no_model_within_cap")
                    self.assertEqual(result["lower_bound"], cap + 1)

    def test_divisible_period_lower_bound(self):
        for p in range(1, 101):
            for multiple in range(1, 5):
                if p * multiple < 2:
                    continue
                result = minimum_controller(p, multiple * p, 1000)
                k = result["witness"]["controller_states"]
                self.assertGreaterEqual(k * k, p)

    def test_prime_drop_minimum(self):
        for p in (2, 3, 5, 7, 13, 31, 101):
            for q in range(2, p + 1):
                result = minimum_controller(p, q, p)
                self.assertEqual(result["witness"]["controller_states"], p)
        for p, q in ((11279, 4702), (201661, 37586)):
            self.assertTrue(prime_certificate(p)["prime"])
            result = minimum_controller(p, q, p)
            self.assertEqual(result["witness"]["controller_states"], p)

    def test_canonical_removed_seventeen_needs_twenty_six_modes(self):
        self.assertEqual(minimum_controller(468, 936, 25)["status"], "no_model_within_cap")
        result = minimum_controller(468, 936, 26)
        self.assertEqual(result["witness"], {
            "controller_states": 26, "constant": 25, "base_cycle_modes": 18,
            "head_two_states": 26, "head_one_states": 9})

    def test_mode_dependent_constants_fit_every_small_pair(self):
        for p in range(1, 101):
            for q in range(2, 101):
                result = two_mode_fit(p, q)
                constants = result["mode_constants"]
                self.assertGreaterEqual(min(constants), 0)
                for cycle, period, root_head in ((result["base_root_cycle"], p, 1),
                                                  (result["next_root_cycle"], q, 2)):
                    self.assertEqual(cycle[0], (root_head, 0))
                    self.assertEqual(len(set(cycle)), len(cycle))
                    self.assertEqual(sum(head + constants[mode] for head, mode in cycle), period)

    def test_two_section_failure_is_on_the_physical_root_cycle(self):
        result = two_section_witness()
        self.assertEqual([row["physical_time"] for row in result["trace"]],
                         [0, 473, 940, 1408, 1875])
        self.assertIsNone(result["trace"][2]["mode"])
        self.assertEqual([row["duration"] for row in result["induced_excursions"]],
                         [473, 935, 467])

    def test_prime_certificate_and_invalid_witness(self):
        result = prime_certificate(201663)
        self.assertFalse(result["prime"])
        self.assertEqual(201663 % result["factor"], 0)
        witness = minimum_controller(468, 936, 26)["witness"]
        self.assertFalse(verify_controller_witness(468, 937, witness))

    def test_validation(self):
        for parameters in ((0, 2, 10), (1, 1, 10), (1, 2, 0), (1.0, 2, 10)):
            with self.assertRaises(ValueError):
                minimum_controller(*parameters)
        with self.assertRaises(ValueError):
            two_mode_fit(2, 1)


if __name__ == "__main__":
    unittest.main()
