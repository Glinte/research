import unittest
from collections import Counter

from eight_prefix_four_audit import core_formula, ordinary_core_return, reference, three_phase_formula
from eight_prefix_four_controller import compiled_rules, count_until_core, first_core_return, route


class EightPrefixControllerTests(unittest.TestCase):
    def test_unbounded_rules_and_controller_closure(self):
        rules, bulk = compiled_rules()
        self.assertEqual(len(rules), 43)
        self.assertEqual(sum(rule.pre_states for rule in rules.values())+bulk.pre_states, 176)
        self.assertEqual(sum(any(route(key)[2]) for key in rules), 12)
        for key in rules:
            prefix, lap, _ = route(key)
            self.assertFalse(prefix)
            self.assertLessEqual(len(lap), 12)
            for large in (64, 65, 100):
                point = tuple(key[1] if i == key[0] else large for i in range(4))
                self.assertEqual(count_until_core(*point), reference(point, ordinary=True))

    def test_all_binary_modes(self):
        for key in compiled_rules()[0]:
            point = tuple(key[1] if i == key[0] else (i+1)*2**300+100 for i in range(4))
            drift = route(key)[2]
            if any(drift):
                decreasing = next(i for i, delta in enumerate(drift) if delta < 0)
                point = tuple(100 if i == decreasing else x for i, x in enumerate(point))
            self.assertEqual(count_until_core(*point), reference(point, cap=1000))

    def test_lower_threshold(self):
        self.assertEqual(compiled_rules(16), compiled_rules())
        for key in compiled_rules(16)[0]:
            for large in (16, 17, 30):
                point = tuple(key[1] if i == key[0] else large for i in range(4))
                self.assertEqual(count_until_core(*point, bound=16), reference(point, ordinary=True, bound=16))
        for point in ((3, 10, 100, 200), (1, 1, 200, 300), (20, 1, 2, 200)):
            self.assertEqual(first_core_return(*point, bound=16), ordinary_core_return(point, Counter(), bound=16))
        for bad in (15, True, 16.0):
            with self.assertRaises(ValueError):
                count_until_core(1, 1, 1, 1, bound=bad)

    def test_enormous_drift_and_final_partial_lap(self):
        for residue in range(10):
            d, work = 64+residue+10*2**1000, Counter()
            self.assertEqual(count_until_core(3, 68, 78, d, work), three_phase_formula(68, 78, d))
            self.assertEqual(work['summed_controller_laps'], 2**1000)
            self.assertEqual(work['explicit_controller_steps'], 2 if residue < 2 else 3)

    def test_bulk_minimal_periods_and_core(self):
        for point in ((10, 16, 16, 2), (10, 17, 16, 3), (100, 100, 100, 100), (1, 1, 1, 1)):
            self.assertEqual(count_until_core(*point), reference(point, ordinary=True))
        self.assertEqual(count_until_core(10, 16, 16, 2)['prefix_returns'], 1)
        self.assertEqual(count_until_core(10, 17, 16, 3)['prefix_returns'], 2)
        self.assertEqual(count_until_core(1, 1, 1, 1)['elapsed'], 0)

    def test_guards(self):
        for point in ((0, 1, 1, 1), (1, -1, 1, 1), (True, 1, 1, 1)):
            with self.assertRaises(ValueError):
                count_until_core(*point)
        with self.assertRaises(ValueError):
            first_core_return(100, 100, 100, 100)

    def test_positive_core_return(self):
        for d in (74, 75, 76, 83, 100, 173):
            point = (94, d+4, 9, 56)
            self.assertEqual(first_core_return(*point), ordinary_core_return(point, Counter()))
            self.assertEqual(first_core_return(*point), core_formula(d))
        for residue in range(10):
            d = 84+residue+10*2**1000
            self.assertEqual(first_core_return(94, d+4, 9, 56), core_formula(d))


if __name__ == '__main__':
    unittest.main()
