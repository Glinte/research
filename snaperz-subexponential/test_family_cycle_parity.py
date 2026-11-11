import unittest

from arithmetic_return_family import exchange
from family_cycle_parity import family_cycle_parities, total_family_weight
from family_cycle_parity_audit import catalogue, fixed_count_congruence
from snaperz import catalan_number, states, sweep


class FamilyCycleParityTests(unittest.TestCase):
    def test_complete_signed_family_cycles_and_weights(self):
        for n in range(1, 9):
            catalogue(n)

    def test_independent_reflection_count_congruence(self):
        self.assertEqual(fixed_count_congruence(200), 800)

    def test_first_return_endpoint_duration_and_head_sum(self):
        for n in range(1, 8):
            mass = 0
            for x in states(n):
                source = (1,) + x
                y = sweep(source)
                elapsed = 1
                while y[0] != 1:
                    y = sweep(y)
                    elapsed += 1
                    self.assertLessEqual(elapsed, n + 1)
                self.assertEqual(elapsed, x[0] + 1)
                self.assertEqual(y, (1,) + exchange((x[0],) + sweep(x[1:])))
                mass += x[0]
            self.assertEqual(mass, catalan_number(n + 1) - catalan_number(n))

    def test_large_binary_inputs_without_domain_construction(self):
        n = 2**10000
        d, q = 2**12000 + 1, -(2**11000 + 1)
        for width in (n, n - 1, n - 2):
            self.assertEqual(family_cycle_parities(width, d, q)['all_cycles_mod2'], 1)
        self.assertEqual(family_cycle_parities(n - 3, d, q)['all_cycles_mod2'], 0)
        self.assertEqual(family_cycle_parities(n - 2, d, q)['weight_signed_determinant'], 1)
        self.assertEqual(family_cycle_parities(n, d, q)['weight_signed_determinant'], -1)
        self.assertEqual(family_cycle_parities(n, d, q + 1)['weight_signed_determinant'], 1)

    def test_width_two_overlap_and_width_one_exception(self):
        for d in range(-2, 3):
            for q in range(-2, 3):
                self.assertEqual(family_cycle_parities(1, d, q),
                                 dict(all_cycles_mod2=1, even_step_cycles_mod2=0,
                                      odd_weight_cycles_mod2=(1 + d + q) % 2,
                                      permutation_sign=1,
                                      weight_signed_determinant=(-1)**((1+d+q) % 2)))
                self.assertEqual(family_cycle_parities(2, d, q)['all_cycles_mod2'], (q + 1) % 2)
                self.assertEqual(total_family_weight(1, d, q), 1 + d + q)

    def test_validation(self):
        for args in ((0, 1, 1), (-1, 1, 1), (True, 1, 1), (3, 1.5, 1), (3, 1, False)):
            with self.assertRaises(ValueError):
                family_cycle_parities(*args)
            with self.assertRaises(ValueError):
                total_family_weight(*args)


if __name__ == '__main__':
    unittest.main()
