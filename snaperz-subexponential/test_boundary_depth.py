"""Checks of the positive compiler ceiling and signed escape controls."""

from itertools import product
import unittest

from boundary_depth_audit import induction_trace, positive_audit, rotate_tail
from boundary_word_induction import Op, Tables, lift_word, simplify


class BoundaryDepthTests(unittest.TestCase):
    def test_complete_positive_unit_words(self):
        expected = {0: 25622, 1: 1798, 2: 933, 3: 148}
        for normalized in (False, True):
            result = positive_audit(normalize_tail=normalized)
            self.assertEqual(result["words"], 28501)
            self.assertEqual(result["depth_histogram"], expected)

    def test_single_exchange_formula_including_binary_powers(self):
        for r, s in product((0, 1, 2, 7, 10**100), repeat=2):
            word = (Op("P", r), Op("E"), Op("P", s))
            expected_depth = 2 if r+s == 0 else 3 if r+s == 1 else 1
            for normalized in (False, True):
                result = induction_trace(word, normalize_tail=normalized)
                self.assertEqual(result["status"], "unsupported")
                self.assertEqual(result["successful_levels"], expected_depth)

    def test_tail_only_is_separate_from_missing_rule(self):
        result = induction_trace((Op("P", 10**100),))
        self.assertEqual(result["status"], "tail_only")
        self.assertEqual(result["successful_levels"], 0)
        self.assertEqual(induction_trace((Op("A"),))["status"], "unsupported")
        self.assertEqual(induction_trace((Op("E"),), max_levels=1)["status"], "level_limit")

    def test_signed_words_escape_the_positive_ceiling(self):
        words = [(Op("P"), Op("E", -1), Op("E", -1)),
                 (Op("P", 3), Op("E", -1), Op("P", -1), Op("E", -1))]
        for word, depth in zip(words, (4, 5)):
            result = induction_trace(word, normalize_tail=True)
            self.assertEqual(result["successful_levels"], depth)
            self.assertEqual(result["status"], "unsupported")

    def test_lifts_add_depth_without_changing_the_residual_problem(self):
        word = (Op("A"),)
        for level in range(11):
            result = induction_trace(word, normalize_tail=True)
            self.assertEqual(result["successful_levels"], level)
            self.assertEqual(result["source_step_factor"], 1)
            self.assertEqual(result["residual_word"], [("A", 1)])
            word = lift_word(word)

    def test_tail_conjugacy_preserves_weighted_endpoint_identity(self):
        # Moving an executed leading P^r to the end conjugates by P^r.
        # Its constant signed clocks cancel, and P fixes the root.
        tables = Tables(5)
        for r in (-7, 1, 4):
            for middle in [(Op("E"), Op("P", 2)),
                           (Op("E", -1), Op("P"), Op("E"), Op("A", -2))]:
                word = simplify((Op("P", r),) + middle)
                rotated = rotate_tail(word)
                for state in tables.states:
                    shifted, _ = tables.execute((Op("P", -r),), state)
                    target, duration = tables.execute(word, shifted)
                    target, _ = tables.execute((Op("P", r),), target)
                    self.assertEqual(tables.execute(rotated, state), (target, duration))


if __name__ == "__main__":
    unittest.main()
