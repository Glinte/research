from collections import Counter
import unittest

from seven_boundary_a3_audit import ordinary_return
from seven_boundary_a3_rules import compiled_rules, first_return
from seven_boundary_cycles import boundary_return
from seven_boundary_numeric import first_return as numeric_return


class A3RuleTests(unittest.TestCase):
    def test_complete_unbounded_compilation(self):
        groups, work = compiled_rules()
        self.assertEqual(len(groups), 144)
        self.assertEqual(work['rules'], 153)
        self.assertEqual(work['maximum_operations'], 1805)
        self.assertEqual(work['maximum_clock_degree'], 3)
        self.assertEqual(work['maximum_visits_degree'], 2)

    def test_ordinary_first_return_on_every_rule(self):
        for pieces in compiled_rules()[0].values():
            for piece in pieces:
                original = tuple(low for low, _ in piece.box)
                self.assertEqual(piece.apply(original), ordinary_return(original[1], original[4]))

    def test_binary_numeric_differential_controls(self):
        for pieces in compiled_rules()[0].values():
            for piece in pieces:
                original = tuple(low+12*2**1000 if high is None else low for low, high in piece.box)
                work = Counter()
                self.assertEqual(piece.apply(original), numeric_return(original[1], 3, original[4], work))
                self.assertLessEqual(work['operations'], 1805)

    def test_old_residue_formula_and_long_exception(self):
        for q in (5, 6, 25, 2**100+5):
            for c in (19, 20, 44, 2**100+19):
                self.assertEqual(first_return(4*q-2, c), boundary_return(q, 3, c))
        result = first_return(100003, 200000)
        self.assertEqual(result['endpoint'], (1, 1, 100003, 1, 2, 200001, 1))
        self.assertEqual(result['elapsed'], 1125330021100242)

    def test_guards_residues_and_explicit_caps(self):
        for args in ((17, 20), (18, 18), (True, 20)):
            with self.assertRaises(ValueError):
                first_return(*args)
        piece = compiled_rules()[0][0, 0][0]
        original = [low for low, _ in piece.box]
        original[1] += 1
        with self.assertRaises(ValueError):
            piece.apply(original)
        with self.assertRaises(RuntimeError):
            numeric_return(18, 3, 19, cap=1)


if __name__ == '__main__':
    unittest.main()
