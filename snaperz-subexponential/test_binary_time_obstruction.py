"""Exact residue and canonical controls for digit-indexed time models."""

from itertools import product
import unittest

from binary_time_obstruction import (cross_query, digits, from_digits,
                                     is_prime_trial, parameters,
                                     power_two_return, witness)
from binary_time_obstruction_audit import TimeDiagram, literal_columns
from scalar_fibre_audit import modular_rank
from snaperz import sweep


class BinaryTimeTests(unittest.TestCase):
    def test_full_identity_submatrices_in_multiple_bases(self):
        for base in (2, 3, 4, 6, 10):
            for period in range(1, 41):
                p = parameters(period, base)
                rows = [witness(period, i, base) for i in range(p['coprime_part'])]
                for i, a in enumerate(rows):
                    self.assertNotEqual(a['prefix_digits'][0], 0)
                    self.assertEqual(len(a['prefix_digits']), p['prefix_digits'])
                    self.assertEqual(len(a['suffix_digits']), p['suffix_digits'])
                    for j, b in enumerate(rows):
                        value = a['prefix'] * p['suffix_power'] + b['suffix']
                        word = a['prefix_digits'] + b['suffix_digits']
                        self.assertEqual(from_digits(word, base), value)
                        self.assertEqual(value % period == 0, i == j)
                        self.assertLessEqual(value, p['maximum_cross_query'])
                if base == 2:
                    self.assertLessEqual(p['maximum_cross_query'], 7 * period**2)

    def test_large_witnesses_without_matrix_enumeration(self):
        for period, base in ((201661, 2), (439822, 2), ((2**30) * (10**40 + 7), 2),
                             ((2**80) * (3**40) * 101, 6)):
            q = parameters(period, base)['coprime_part']
            indices = sorted({0, q // 2, q - 1})
            for i, j in product(indices, repeat=2):
                self.assertEqual(cross_query(period, i, j, base) % period == 0, i == j)
        self.assertEqual(parameters(439822)['coprime_part'], 219911)
        self.assertTrue(is_prime_trial(201661))
        self.assertTrue(is_prime_trial(219911))

    def test_prime_odd_part_head_matrices_on_actual_root_cycles(self):
        for n in (3, 4, 5, 6, 7, 9, 12):
            root = (n,) + (0,) * (n - 1)
            state, heads = root, []
            while not heads or state != root:
                heads.append(state[0])
                state = sweep(state)
            p = parameters(len(heads))
            q, smooth = p['coprime_part'], p['smooth_part']
            self.assertTrue(is_prime_trial(q))
            matrix = [[heads[((p['prefix_power'] + i) * p['suffix_power'] + smooth * j)
                             % len(heads)] for j in range(q)] for i in range(q)]
            self.assertEqual(modular_rank(matrix), q)

    def test_power_two_escape_and_leading_zero_conventions(self):
        for exponent in range(9):
            for value in range(512):
                word = digits(value)
                self.assertEqual(power_two_return(word, exponent), value % (2**exponent) == 0)
                self.assertEqual(power_two_return((0, 0) + word, exponent),
                                 power_two_return(word, exponent))
        for exponent in (100, 1000):
            self.assertTrue(power_two_return((1,) + (0,) * exponent, exponent))
            self.assertFalse(power_two_return((1,) + (0,) * (exponent - 1), exponent))
        self.assertEqual(parameters(2**1000)['coprime_part'], 1)

    def test_validation(self):
        for args in ((0, 2), (4, 1), (4.0, 2)):
            with self.assertRaises(ValueError):
                parameters(*args)
        with self.assertRaises(ValueError):
            witness(12, 3)
        with self.assertRaises(ValueError):
            digits(4, 2, 2)
        with self.assertRaises(ValueError):
            from_digits((0, 2), 2)

    def test_both_diagram_orders_and_caps_exhaustively_on_small_cycles(self):
        for width in range(1, 10):
            columns, work = literal_columns(width)
            self.assertEqual(work['literal_inverse_sweeps'], len(columns[0]))
            self.assertEqual(work['stored_occupancy_bytes'], width * len(columns[0]))
            for order, cap in product(('msb', 'lsb'), (None, 1, 2)):
                diagram = TimeDiagram(len(columns[0]), order)
                for column in columns:
                    diagram.append_column(column, cap)
                self.assertEqual(diagram.reachable_count(), len(diagram.nodes))
                for i, column in enumerate(columns):
                    for time in range(1 << diagram.dimensions):
                        expected = -1 if time >= len(column) else column[time]
                        if cap is not None and expected >= 0:
                            expected = min(expected, cap)
                        self.assertEqual(diagram.evaluate(i, time), expected)


if __name__ == '__main__':
    unittest.main()
