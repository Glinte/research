from math import gcd, lcm
import unittest

from linear_orbit_obstruction import factor_integer, faithful_cyclotomic_degree
from rational_readout_bounds import (
    AuditLimit, carmichael, certificate, cyclotomic_step, period_envelope,
    permutation_order_degree, projective_marker, scaled_prime_control,
)


class RationalReadoutTests(unittest.TestCase):
    def test_carmichael_against_all_units(self):
        for modulus in range(1, 150):
            orders = []
            for base in range(1, modulus):
                if gcd(base, modulus) != 1:
                    continue
                value, order = base % modulus, 1
                while value != 1:
                    value = value * base % modulus
                    order += 1
                orders.append(order)
            self.assertEqual(carmichael(modulus), lcm(*orders) if orders else 1)

    def test_permutation_degree_by_independent_cycle_cover(self):
        for order in range(1, 121):
            cost = {1: 0}
            for length in range(2, order + 1):
                if order % length:
                    continue
                for covered, old in list(cost.items()):
                    target = lcm(covered, length)
                    cost[target] = min(cost.get(target, 10**9), old + length)
            self.assertEqual(permutation_order_degree(order), cost[order])

    def test_large_canonical_arithmetic_certificates(self):
        self.assertEqual(certificate(201661)['rational_linear_dimension_floor'], 201660)
        self.assertEqual(certificate(439822)['factorization'], {2: 1, 219911: 1})
        self.assertEqual(certificate(439822)['rational_linear_dimension_floor'], 219910)
        self.assertEqual(certificate(115318)['prime_dimension_floor'], 8236)

    def test_bounds_do_not_reject_finite_rational_cyclotomic_models(self):
        for period in range(2, 1001):
            dimension = faithful_cyclotomic_degree(period)
            bounds = certificate(period)
            self.assertLessEqual(bounds['rational_linear_dimension_floor'], dimension)
            self.assertEqual(period_envelope(dimension) % period, 0)
            self.assertLessEqual(period_envelope(dimension), 1 << (6 * dimension + 4))

    def test_nonperiodic_latent_controls_attain_the_prime_floor(self):
        for prime in (3, 5, 7, 11, 17):
            result = scaled_prime_control(prime)
            self.assertEqual(result['rational_dimension'], certificate(prime)['prime_dimension_floor'])

    def test_projective_marker_is_scale_invariant_on_control_phases(self):
        for prime in (3, 5, 7):
            d = prime - 1
            vector = (1,) + (0,) * (d - 1)
            for phase in range(prime):
                for scale in (-13, -1, 1, 17):
                    self.assertEqual(projective_marker(tuple(scale * x for x in vector)), int(phase == 0))
                vector = cyclotomic_step(vector)
            self.assertEqual(vector, (1,) + (0,) * (d - 1))

    def test_composite_period_can_be_larger_than_rational_dimension(self):
        # This refutes an overstrong d>=p-1 extension of the prime statement.
        a, b = (1, 0), (1, 0, 0, 0)
        for t in range(45):
            self.assertEqual(projective_marker(a) * projective_marker(b), int(t % 15 == 0))
            a, b = cyclotomic_step(a, 2), cyclotomic_step(b, 3)
        self.assertEqual(certificate(15)['rational_linear_dimension_floor'], 4)
        self.assertLess(len(a) + len(b), 15 - 1)

    def test_validation_and_explicit_audit_caps(self):
        for period in (0, -1, True, 2.0):
            with self.assertRaises(ValueError):
                certificate(period)
        with self.assertRaises(AuditLimit):
            certificate(10**20)
        with self.assertRaises(AuditLimit):
            period_envelope(10001)
        with self.assertRaises(ValueError):
            scaled_prime_control(9)
        with self.assertRaises(ZeroDivisionError):
            projective_marker((0, 0))


if __name__ == '__main__':
    unittest.main()
