"""Check noncommutative identities and replay exact presentation witnesses."""

import copy
import unittest

from ordered_product_invariants import (eliminate, inverse, presentation, reduce_word,
                                        relation_reduce, solve_letter, substitute, verify_certificate)


class OrderedProductTests(unittest.TestCase):
    def test_free_group_rules_keep_order(self):
        self.assertEqual(reduce_word((1, 2, -2, -1)), ())
        self.assertEqual(reduce_word((1, 2, -1, -2)), (1, 2, -1, -2))
        self.assertEqual(relation_reduce((1, 2, 2, -1)), (2, 2))
        for w in ((1, 3, 2), (1, -3, 2), (1, 2, -3, -1)):
            replacement = solve_letter(w, 3)
            self.assertEqual(substitute(w, 3, replacement), ())
            self.assertEqual(reduce_word(w + inverse(w)), ())

    def test_all_four_base_presentations_are_trivial(self):
        for color in (None, 0):
            for n in (5, 6):
                template, _, relations = presentation(n, color)
                certificate = eliminate(template.variables, relations)
                verify_certificate(template.variables, relations, certificate)
                self.assertTrue(certificate["trivial"])
                bad = copy.deepcopy(certificate)
                bad["steps"][0]["replacement"] += (template.variables + 1,)
                with self.assertRaises(AssertionError):
                    verify_certificate(template.variables, relations, bad)

    def test_length_four_leaves_exactly_an_involution(self):
        for color in (None, 0):
            template, _, relations = presentation(4, color)
            certificate = eliminate(template.variables, relations)
            verify_certificate(template.variables, relations, certificate)
            [g] = certificate["remaining_generators"]
            self.assertEqual(set(certificate["remaining_relations"]), {(g, g), (-g, -g)})
            self.assertFalse(certificate["trivial"])

    def test_solver_does_not_promote_abelianization_to_a_group_certificate(self):
        # a^2=b^3=(ab)^5=1 has trivial abelianization but admits the
        # nonidentity permutations a=(12)(34), b=(135).
        from modular_invariant_obstruction import integer_left_inverse
        self.assertIsNotNone(integer_left_inverse([[2, 0], [0, 3], [5, 5]]))
        a, b = (1, 0, 3, 2, 4), (2, 1, 4, 3, 0)
        identity = tuple(range(5))
        def product(x, y):
            return tuple(x[y[i]] for i in range(5))
        for permutation, order in ((a, 2), (b, 3), (product(a, b), 5)):
            power = identity
            for _ in range(order):
                power = product(power, permutation)
            self.assertEqual(power, identity)
        self.assertNotEqual(a, identity)
        relations = [(1, 1), (2, 2, 2), (1, 2) * 5]
        certificate = eliminate(2, relations)
        self.assertEqual(certificate["remaining_generators"], [1, 2])
        self.assertFalse(certificate["trivial"])
        verify_certificate(2, relations, certificate)


if __name__ == "__main__":
    unittest.main()
