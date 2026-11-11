from itertools import product
from math import lcm
import unittest

from gate_group import (dimension_bound, gate_power, isolating_exponent,
                        least_block, permute_cycle, relation_difference,
                        root_cycle, word_to_ones)
from snaperz import states


def literal_gate(state, i):
    result = list(state)
    if result[i] == 1:
        result[i], result[i + 1] = result[i + 1] + 1, 0
    elif result[i] >= 2:
        result[i] -= 1
        result[i + 1] += 1
    return tuple(result)


class GateGroupTests(unittest.TestCase):
    def test_gate_powers_against_literal_gates(self):
        for n in range(2, 8):
            for x in states(n):
                for i in range(n - 1):
                    y = x
                    for exponent in range(n + 1):
                        self.assertEqual(gate_power(x, i, exponent), y)
                        y = literal_gate(y, i)
                    self.assertEqual(gate_power(gate_power(x, i), i, -1), x)
                    self.assertEqual(gate_power(x, i, 10**50 + 17),
                                     gate_power(x, i, (10**50 + 17) % lcm(*range(1, n + 1))))

    def test_transitive_gate_words(self):
        for n in range(1, 9):
            for x in states(n):
                word = word_to_ones(x)
                self.assertLessEqual(len(word), n - 1)
                y = x
                for i, count in word:
                    for _ in range(count):
                        self.assertGreaterEqual(y[i], 2)
                        y = literal_gate(y, i)
                self.assertEqual(y, (1,) * n)
                self.assertEqual(sum(k for _, k in word),
                                 n * (n - 1) // 2 - sum(i * a for i, a in enumerate(x)))

    def test_isolated_prime_cycles(self):
        for p in (2, 3, 5, 7):
            exponent = isolating_exponent(p)
            self.assertEqual(exponent % p, 1)
            self.assertTrue(all(exponent % k == 0 for k in range(1, p)))
            cycle = root_cycle(p)
            support = set(cycle)
            moved = []
            for x in states(p):
                y = gate_power(x, 0, exponent)
                if x in support:
                    self.assertEqual(y, literal_gate(x, 0))
                    moved.append(x)
                else:
                    self.assertEqual(y, x)
            self.assertEqual(set(moved), support)

    def test_independent_block_closure(self):
        # An imprimitive control prevents an always-full implementation.
        block, _ = least_block(((1, 2, 3, 0),), 0, 2)
        self.assertEqual(block, (0, 2))
        for p in (3, 5, 7):
            domain = tuple(states(p))
            index = {x: i for i, x in enumerate(domain)}
            generators = tuple(tuple(index[literal_gate(x, i)] for x in domain)
                               for i in range(p - 1))
            root = index[(p,) + (0,) * (p - 1)]
            for other in range(len(domain)):
                if other != root:
                    block, _ = least_block(generators, root, other)
                    self.assertEqual(len(block), len(domain))

    def test_all_field_relation_certificate(self):
        for characteristic in (0, 2, 3, 5):
            for c in product((-1, 0, 1), repeat=5):
                reduced = tuple(a % characteristic for a in c) if characteristic else c
                if len(set(reduced)) == 1:
                    continue
                certificate = relation_difference(c, characteristic)
                first = permute_cycle(c, certificate['first_cycle'])
                w = tuple(a - b for a, b in zip(first, c))
                second = permute_cycle(w, certificate['second_cycle'])
                difference = tuple(a - b for a, b in zip(second, w))
                if characteristic:
                    difference = tuple(a % characteristic for a in difference)
                self.assertEqual(difference, certificate['difference'])
                self.assertEqual(sum(bool(a) for a in difference), 2)
                self.assertNotEqual(difference, (0,) * 5)

    def test_tail_restriction_and_bounds(self):
        for n in (5, 6, 8, 10, 16, 35, 50, 128, 1000):
            row = dimension_bound(n)
            self.assertGreater(row['prime_tail_width'], n // 2)
            self.assertEqual(row['linear_dimension_at_least'], row['prime_tail_states'] - 1)
        prefix = (1,)
        for x in states(7):
            for i in range(6):
                self.assertEqual(literal_gate(prefix + x, i + 1),
                                 prefix + literal_gate(x, i))
        for value in (1, 4, 6, 8):
            with self.assertRaises(ValueError):
                isolating_exponent(value)
        with self.assertRaises(ValueError):
            gate_power((0, 2), 0)
        with self.assertRaises(ValueError):
            relation_difference((1,) * 5)


if __name__ == '__main__':
    unittest.main()
