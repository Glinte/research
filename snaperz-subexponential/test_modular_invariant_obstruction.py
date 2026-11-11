"""Integral certificates, their exceptional modulus, and cycle constructions."""

import unittest

from modular_invariant_obstruction import (SHIELDED, binary_kernel, coprime_cycle_seeds,
                                          exact_cycle, integer_left_inverse, literal_equations,
                                          verify_left_inverse)
from snaperz import states, sweep


class ModularInvariantTests(unittest.TestCase):
    def test_integer_certificates_and_corruption(self):
        verify_left_inverse([[2], [3]], integer_left_inverse([[2], [3]]))
        self.assertIsNone(integer_left_inverse([[2], [4]]))
        for n, color in ((2, None), (3, None), (5, None), (6, None), (5, 0), (6, 0)):
            _, _, matrix = literal_equations(n, color=color)
            proof = integer_left_inverse(matrix)
            self.assertIsNotNone(proof)
            verify_left_inverse(matrix, proof)
            proof[0] = [0] * len(matrix)
            with self.assertRaises(AssertionError):
                verify_left_inverse(matrix, proof)

    def test_width_four_modular_exception_is_a_real_invariant(self):
        template, inputs, matrix = literal_equations(4)
        self.assertIsNone(integer_left_inverse(matrix))
        basis = binary_kernel(matrix)
        self.assertEqual(len(basis), 1)
        def value(x):
            return sum(basis[0][j] * c for j, c in template.path_features(x).items()) % 2
        self.assertEqual({value(x) for x in inputs}, {0, 1})
        for x in inputs:
            self.assertEqual(value(x), value(sweep(x)))

    def test_coprime_cycles_and_independent_concatenation(self):
        for period, blocks in SHIELDED.items():
            for seed in blocks.values():
                exact_cycle(seed, period, shielded=True)
                for tail in states(4):
                    self.assertEqual(sweep(seed + tail), sweep(seed) + sweep(tail))
        for n in (4, 5, 6, 7, 11, 12, 17, 31, 100, 256):
            for period, seed in coprime_cycle_seeds(n):
                self.assertEqual(len(seed), n)
                exact_cycle(seed, period)

    def test_streaming_equations_agree_with_literal_binary_equations(self):
        class BinarySystem:
            def __init__(self, variables):
                self.variables, self.pivots, self.rows, self.inconsistent = variables, {}, 0, False
            def add(self, row):
                self.rows += 1
                bits = sum(1 << j for j, v in row.items() if v % 2)
                while bits:
                    pivot = (bits & -bits).bit_length() - 1
                    if pivot not in self.pivots:
                        self.pivots[pivot] = bits
                        break
                    bits ^= self.pivots[pivot]
        for n in range(2, 10):
            template, _, matrix = literal_equations(n)
            streaming, _ = template.equations(system_factory=BinarySystem)
            self.assertEqual(template.variables - len(streaming.pivots), len(binary_kernel(matrix)))


if __name__ == "__main__":
    unittest.main()
