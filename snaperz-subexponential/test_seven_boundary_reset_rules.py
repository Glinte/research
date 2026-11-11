from collections import Counter
import unittest

from seven_boundary_drift_certificate import verify_drifts
from seven_boundary_reset_audit import arithmetic_return, ordinary_return
from seven_boundary_reset_rules import compiled_rules, first_return, verify_partition


class SevenResetTests(unittest.TestCase):
    def test_unbounded_compilation_and_partition(self):
        self.assertEqual(len(verify_drifts()), 10)
        rules, work = compiled_rules()
        verify_partition(rules)
        self.assertEqual(Counter(rule.small_a for rule in rules), {4: 17, 5: 16, 6: 16})
        self.assertEqual(work['maximum_operations'], 148)
        self.assertEqual(work['maximum_jumps'], 4)

    def test_all_rules_against_ordinary_first_returns(self):
        rules, _ = compiled_rules()
        for rule in rules:
            for offset in (0, 20, 44):
                b, c = (low + offset if high is None else low for low, high in rule.bounds)
                self.assertEqual(rule.apply(b, rule.small_a, c), ordinary_return(b, rule.small_a, c))

    def test_binary_numeric_differential_controls(self):
        rules, _ = compiled_rules()
        for rule in rules:
            b, c = (low + 4 * 2**1000 if high is None else low for low, high in rule.bounds)
            work = Counter()
            self.assertEqual(rule.apply(b, rule.small_a, c), arithmetic_return(b, rule.small_a, c, work))
            self.assertLessEqual(work['operations'], 148)

    def test_six_reset_formula_and_nonclosure(self):
        for b in (18, 19, 22, 10**100 + 3):
            for c in (19, 20, 23, 10**100 + 7):
                self.assertEqual(first_return(b, 6, c),
                                 dict(endpoint=(1, 1, c-1, 1, b+6, 1, 1), elapsed=5*b+4*c+88,
                                      terminal_visits=21, head_one_returns=30))
        self.assertEqual(first_return(18, 5, 24)['endpoint'], (1, 1, 17, 1, 5, 25, 1))

    def test_guards_and_rule_domains(self):
        for b, a, c in ((17, 4, 20), (18, 3, 20), (18, 4, 18), (True, 4, 20)):
            with self.assertRaises(ValueError):
                first_return(b, a, c)
        rule = compiled_rules()[0][0]
        with self.assertRaises(ValueError):
            rule.apply(0, rule.small_a, 0)


if __name__ == '__main__':
    unittest.main()
