import unittest

from common_reversal import common_reversors, inverse_permutation, reversal_certificate
from common_reversal_audit import (
    brute_force_search_control, direct_certificate_controls,
    exhaustive_action_controls, reversal_scope_controls,
)


class CommonReversalTests(unittest.TestCase):
    def test_exact_fixed_subset_and_two_step_contradiction(self):
        record = direct_certificate_controls(64)
        self.assertEqual(record["fixed_point_checks"], 2*(64*65//2-3))
        self.assertEqual(record["square_checks"], 4*61)

    def test_every_root_image_in_small_catalan_actions(self):
        record = exhaustive_action_controls(7)
        self.assertEqual(record["catalan_states_constructed"], 624)
        for row in record["actions"]:
            self.assertEqual(row["reversors_found"], 2 if row["width"] == 2 else 1 if row["width"] == 3 else 0)

    def test_search_agrees_with_literal_bijection_enumeration(self):
        self.assertEqual(brute_force_search_control()["candidate_bijections_checked"], 576)

    def test_single_sweep_and_orientation_copy_escape(self):
        record = reversal_scope_controls(6)
        self.assertEqual(record["single_sweep_reversor_checks"], 195)
        self.assertEqual(record["two_copy_reversor_checks"], 780)
        self.assertEqual(record["reversed_excursion_checks"], 585)
        self.assertGreater(record["nonzero_endpoint_corrections"], 0)

    def test_large_width_certificate_does_not_construct_states_or_periods(self):
        for interface in ("sweep_tail", "gate_tail", "adjacent_gates"):
            record = reversal_certificate(10**100, interface)
            self.assertTrue(record["same_domain_reversal_excluded"])
            self.assertFalse(record["canonical_period_computed"])
            self.assertLessEqual(len(record["image_after_square_prefix"]), 4)
        self.assertFalse(reversal_certificate(3)["same_domain_reversal_excluded"])
        self.assertTrue(reversal_certificate(3)["root_fixing_reversal_excluded"])
        self.assertFalse(reversal_certificate(2)["root_fixing_reversal_excluded"])

    def test_invalid_or_nontransitive_tables_do_not_prove_absence(self):
        for width in (0, -1, True, 2.5):
            with self.assertRaises(ValueError):
                reversal_certificate(width)
        with self.assertRaises(ValueError):
            reversal_certificate(2, "adjacent_gates")
        with self.assertRaises(ValueError):
            common_reversors(((0, 1),))
        with self.assertRaises(ValueError):
            inverse_permutation((0, 0))
        with self.assertRaises(ValueError):
            common_reversors(((1, 0), (0,)))


if __name__ == "__main__":
    unittest.main()
