from collections import Counter
import unittest

from local_density import bounded_words, compact_cycles
from local_range_reduction import (add_scaled, catalan_lift, clean, defect_profile,
                                   conservation_witness, evaluate, last_coordinate_witness,
                                   normalized_profile, peel_certificate)
from sixteen_section import is_catalan
from snaperz import sweep


class LocalRangeReductionTests(unittest.TestCase):
    def test_symbolic_identity_on_every_small_prefix(self):
        for support in range(2, 8):
            for prefix in bounded_words(support-1, 5):
                for u, v in ((0, 1), (2, 0), (1, 4)):
                    proof = peel_certificate(prefix, u, v)
                    self.assertLessEqual(len(proof['steps']), sum(prefix[1:])+1)
                    self.assertLessEqual(len(proof['steps']), support-1)
                    self.assertLessEqual(proof['maximum_probe_mass'],
                                         sum(prefix)+max(u, v)+support-1)

    def test_normalization_and_catalan_lift_are_formal_identities(self):
        for support in range(1, 6):
            for word in bounded_words(support+1, 3):
                if word[0] == 0:
                    self.assertEqual(normalized_profile(word[:support]), {})
                embedded, root = catalan_lift(word, support)
                self.assertTrue(is_catalan(embedded) and is_catalan(root))
                lifted = Counter(defect_profile(embedded, support))
                add_scaled(lifted, defect_profile(root, support), -1)
                self.assertEqual(clean(lifted), defect_profile(word, support))

    def test_nonlinear_gauge_normalizes_to_mass(self):
        for support in range(2, 6):
            def density(word):
                gauge = lambda v: sum((i+1)*a**5 for i, a in enumerate(v))**2
                return 7*word[0]+gauge(word[1:])-gauge(word[:-1])
            for word in bounded_words(support, 5):
                self.assertEqual(evaluate(normalized_profile(word), density), 7*word[0])

    def test_compact_cycle_indicators_supply_genuine_catalan_violations(self):
        for support, mass in ((3, 4), (4, 6), (6, 12)):
            for cycle in compact_cycles(support, mass):
                patterns = set(cycle)
                density = lambda word: int(word in patterns)
                witness = None
                for phase in cycle:
                    witness = last_coordinate_witness(phase[:-1], phase[-1],
                                                       phase[-1]+1, density)
                    if witness is not None:
                        break
                self.assertIsNotNone(witness)
                self.assertTrue(is_catalan(witness['before']))
                self.assertEqual(sweep(witness['before']), witness['after'])
                self.assertNotEqual(witness['defect'], 0)
                self.assertLessEqual(len(witness['before']), witness['mass_bound'])

    def test_large_occupancies_are_exact_not_a_fitted_cutoff(self):
        for prefix in ((10**40, 0, 1, 1), (3, 10**30, 2, 0),
                       (7, 0, 0, 1), (5, 1, 1, 1, 1)):
            proof = peel_certificate(prefix, 10**50+7, 10**60+11)
            self.assertLessEqual(len(proof['steps']), 5)

    def test_arbitrary_nonmass_windows_have_exact_counterexamples(self):
        examples = []
        for support in range(1, 7):
            def density(word):
                return (sum((i+1)*a*a for i, a in enumerate(word))
                        +word[0]*word[-1]+int(word[0] == 2)) if any(word) else 0
            for modulus in (None, 2, 4, 6, 17):
                for window in bounded_words(support, 4):
                    result = conservation_witness(window, density, modulus=modulus)
                    if result is None:
                        continue
                    reduce = (lambda x: x) if modulus is None else (lambda x: x % modulus)
                    before = result['catalan_before']
                    after = result['catalan_after']
                    x = before['prefix']+(0,)*before['trailing_zeros']
                    y = after['prefix']+(0,)*after['trailing_zeros']
                    self.assertTrue(is_catalan(x) and is_catalan(y))
                    self.assertEqual(sweep(x), y)
                    self.assertEqual(reduce(evaluate(defect_profile(x, support), density)),
                                     result['catalan_defect'])
                    self.assertNotEqual(result['catalan_defect'], 0)
                    examples.append(result)
        self.assertTrue(any(row['work'].get('unary_bisections', 0) for row in examples))
        self.assertTrue(any(any(step['kind'] == 'lifted_range_difference'
                               for step in row['reduction_trace']) for row in examples))

    def test_huge_mass_counterexample_stays_compressed(self):
        size = 10**100+17
        result = conservation_witness((size, 0, 0, 0),
                                      lambda w: w[0]+int(w[0] >= size))
        self.assertIsNotNone(result)
        self.assertEqual(result['full_catalan_materializations'], 0)
        self.assertLessEqual(result['work']['unary_bisections'], size.bit_length())
        self.assertLessEqual(len(result['catalan_before']['prefix']), 12)
        self.assertGreater(result['catalan_before']['width'], size)
        self.assertEqual(result['catalan_defect'], 1)

    def test_no_false_witness_for_mass_and_gauge(self):
        for support in range(1, 6):
            def density(word):
                gauge = lambda v: sum((i+2)*a**3 for i, a in enumerate(v))**2
                return 5*word[0]+gauge(word[1:])-gauge(word[:-1])
            for window in bounded_words(support, 4):
                self.assertIsNone(conservation_witness(window, density))


if __name__ == '__main__':
    unittest.main()
