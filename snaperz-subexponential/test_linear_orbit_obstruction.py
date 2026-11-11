"""Independent finite checks for the linear orbit bounds."""

from fractions import Fraction
from math import lcm
import unittest

from linear_orbit_obstruction import (binary_linear_bound, cyclic_rank_mod_prime,
    cyclic_rank_over_rationals,
    factor_integer, faithful_cyclotomic_degree, minimum_polynomial_marker_dimension,
    multiplicative_order_certificate, polynomial_marker_capacity, totient)


def direct_rank(matrix, modulus):
    matrix = [[v % modulus for v in row] for row in matrix]
    rank = 0
    for column in range(len(matrix[0])):
        pivot = next((r for r in range(rank, len(matrix)) if matrix[r][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][column], -1, modulus)
        matrix[rank] = [v * inverse % modulus for v in matrix[rank]]
        for row in range(rank + 1, len(matrix)):
            coefficient = matrix[row][column]
            matrix[row] = [(v - coefficient * w) % modulus
                           for v, w in zip(matrix[row], matrix[rank])]
        rank += 1
    return rank


def rational_rank(matrix):
    matrix = [[Fraction(value) for value in row] for row in matrix]
    rank = 0
    for column in range(len(matrix[0])):
        pivot = next((r for r in range(rank, len(matrix)) if matrix[r][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        divisor = matrix[rank][column]
        matrix[rank] = [v / divisor for v in matrix[rank]]
        for row in range(rank + 1, len(matrix)):
            coefficient = matrix[row][column]
            matrix[row] = [v - coefficient * w for v, w in zip(matrix[row], matrix[rank])]
        rank += 1
    return rank


class LinearOrbitTests(unittest.TestCase):
    def test_literal_head_orbit_and_explicit_cap(self):
        from linear_orbit_audit import head_orbit
        from snaperz import reference_count
        for width in range(1, 13):
            record = head_orbit(width)
            self.assertEqual({key: record[key] for key in ("period", "epsilon", "pulses")},
                             reference_count(width))
            self.assertEqual(record["heads"].count(width), 1)
        record = head_orbit(35, max_sweeps=10)
        self.assertEqual(record["status"], "sweep_limit")
        self.assertNotIn("period", record)
        self.assertNotIn("heads", record)

    def test_cyclotomic_minimum_against_lcm_cover_dynamic_program(self):
        for period in range(1, 161):
            costs = {1: 0}
            for order in range(2, period + 1):
                if period % order:
                    continue
                for covered, cost in list(costs.items()):
                    target = lcm(covered, order)
                    costs[target] = min(costs.get(target, period + 1), cost + totient(order))
            self.assertEqual(faithful_cyclotomic_degree(period), costs[period])

    def test_order_certificates_against_literal_modular_cycles(self):
        for modulus in range(3, 150, 2):
            value, count = 2 % modulus, 1
            while value != 1:
                value = 2 * value % modulus
                count += 1
            certificate = multiplicative_order_certificate(2, modulus)
            self.assertEqual(certificate["order"], count)
            self.assertTrue(all(v != 1 for v in certificate["proper_prime_divisor_powers"].values()))

    def test_width_35_prime_and_binary_dimension_certificate(self):
        self.assertEqual(factor_integer(201661), {201661: 1})
        self.assertEqual(faithful_cyclotomic_degree(201661), 201660)
        self.assertEqual(binary_linear_bound(201661)["dimension_lower_bound"], 201660)

    def test_unipotent_binary_control(self):
        # A size-s Jordan block I+N has order the least power of two >=s.
        for exponent in range(1, 8):
            size = binary_linear_bound(2**exponent)["dimension_lower_bound"]
            self.assertEqual(size, 2**(exponent - 1) + 1)
            self.assertTrue(2**(exponent - 1) < size <= 2**exponent)

    def test_marker_dimension_is_a_rank_bound_over_every_test_field(self):
        for period in range(1, 33):
            sequence = [1] + [0] * (period - 1)
            for modulus in (2, 3, 101):
                self.assertEqual(cyclic_rank_mod_prime(sequence, modulus)["rank"], period)

    def test_polynomial_gcd_rank_against_matrix_elimination(self):
        for period in range(1, 19):
            sequences = [[(i * i + 3 * i + 7) % 11 for i in range(period)],
                         [int(i % 3 == 0) for i in range(period)], [0] * period]
            for sequence in sequences:
                matrix = [[sequence[(i + j) % period] for j in range(period)]
                          for i in range(period)]
                for modulus in (2, 5, 101):
                    self.assertEqual(cyclic_rank_mod_prime(sequence, modulus)["rank"],
                                     direct_rank(matrix, modulus))

    def test_composite_period_does_not_force_full_head_rank(self):
        # 3 + 2 cos(2*pi*t/6): positive integers with a unique maximum.
        sequence = [5, 4, 2, 1, 2, 4]
        self.assertEqual(cyclic_rank_mod_prime(sequence)["rank"], 3)
        self.assertEqual(1 + faithful_cyclotomic_degree(6), 3)

    def test_primitive_energies_against_rational_matrix_rank(self):
        for period in range(1, 14):
            for sequence in ([0] * period, [1] * period,
                             [(i*i + 3*i + 7) % 11 for i in range(period)],
                             [int(i % 3 == 0) for i in range(period)]):
                matrix = [[sequence[(i+j) % period] for j in range(period)]
                          for i in range(period)]
                result = cyclic_rank_over_rationals(sequence)
                self.assertEqual(result["rank"], rational_rank(matrix))
                self.assertEqual(sum(r["primitive_energy"] for r in result["orders"]),
                                 period * sum(value*value for value in sequence))

    def test_reset_sawtooth_and_unique_maximum_do_not_force_full_rank(self):
        sequence = [3, 2, 1, 2, 1, 1]
        self.assertEqual(sequence.count(max(sequence)), 1)
        for i, value in enumerate(sequence):
            if value > 1:
                self.assertEqual(sequence[(i+1) % len(sequence)], value - 1)
        result = cyclic_rank_over_rationals(sequence)
        self.assertEqual(result["rank"], 5)
        self.assertEqual([r["order"] for r in result["orders"] if not r["primitive_energy"]], [2])

    def test_polynomial_decoder_dimension_and_growing_degree_escape(self):
        for period in range(1, 100):
            for degree in (1, 2, 3, 4):
                dimension = minimum_polynomial_marker_dimension(period, degree)
                self.assertGreaterEqual(polynomial_marker_capacity(dimension, degree), period)
                if dimension:
                    self.assertLess(polynomial_marker_capacity(dimension - 1, degree), period)
        # F_2 companion of X^3+X+1: seven distinct nonzero phases.
        state, orbit = (1, 0, 0), []
        while state not in orbit:
            orbit.append(state)
            a, b, c = state
            state = (b, c, a ^ b)
        self.assertEqual(state, orbit[0])
        self.assertEqual(len(orbit), 7)
        self.assertEqual([a * (1-b) * (1-c) for a, b, c in orbit], [1, 0, 0, 0, 0, 0, 0])


if __name__ == "__main__":
    unittest.main()
