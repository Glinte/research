from fractions import Fraction
import unittest

from local_density import (bounded_words, nearest_charge, nearest_probes,
                           nearest_certificate, modular_rank_certificate)
from sixteen_section import is_catalan
from snaperz import sweep


class LocalDensityTests(unittest.TestCase):
    def test_all_probes_are_actual_catalan_transitions(self):
        for cap in range(3, 21):
            rows = list(nearest_probes(cap))
            self.assertEqual(len(rows), cap*(cap-1)+2)
            for _, before, after in rows:
                self.assertTrue(is_catalan(before) and is_catalan(after))
                self.assertEqual(sweep(before), after)

    def test_arbitrary_nonlinear_gauges_and_moduli(self):
        for modulus in (None, 2, 4, 6, 17):
            def density(a, b):
                return 7*a+(b**5-3*b**2)-(a**5-3*a**2)
            result = nearest_certificate(18, density, modulus=modulus)
            self.assertTrue(result['is_mass_plus_gauge'])
            self.assertIsNone(result['first_witness'])
            self.assertEqual(nearest_charge((2, 0, 7, 1, 0, 3), density), 7*13)

    def test_bad_densities_supply_replayable_witnesses(self):
        for a in range(9):
            for b in range(9-a):
                if a == b == 0:
                    continue
                def density(x, y):
                    return int((x, y) == (a, b))
                result = nearest_certificate(8, density)
                witness = result['first_witness']
                if witness:
                    self.assertEqual(sweep(witness['before']), witness['after'])
                    self.assertNotEqual(nearest_charge(witness['after'], density),
                                        nearest_charge(witness['before'], density))

    def test_exact_rational_stability_bound(self):
        cap = 8
        def density(a, b):
            return 3*a+b**3-a**3+Fraction((a*b+2*a+b) % 7, 19) if a+b else 0
        result = nearest_certificate(cap, density)
        epsilon, c = result['maximum_probe_defect'], result['mass_coefficient']
        self.assertGreater(epsilon, 0)
        for state in bounded_words(6, cap):
            mass = sum(state)
            self.assertLessEqual(abs(nearest_charge(state, density)-c*mass), 7*mass*epsilon)

    def test_finite_support_rank_and_an_inconclusive_control(self):
        for support, cap in ((2, 6), (3, 6), (4, 8)):
            result = modular_rank_certificate(support, cap)
            self.assertTrue(result['mass_and_gauge_only'])
            self.assertEqual(result['rank'], len(result['independent_inputs']))
        control = modular_rank_certificate(4, 6)
        self.assertFalse(control['mass_and_gauge_only'])


if __name__ == '__main__':
    unittest.main()
