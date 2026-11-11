from fractions import Fraction
from itertools import combinations, permutations
import unittest

from oracle_counting import (
    ConedCatalanOracle, catalan_parameters, extend_partial_permutation, membership_coupling_bound,
)
from snaperz import states, sweep


def two_cycle_oracle(long_cycle, short_cycle):
    cycles = (tuple(long_cycle), tuple(short_cycle))
    locations = {label: (cycle, i) for cycle in cycles for i, label in enumerate(cycle)}
    def power(exponent, label):
        cycle, i = locations[label]
        return cycle[(i + exponent) % len(cycle)]
    return power, lambda label: label in cycles[0]


class OracleCountingTests(unittest.TestCase):
    def test_partial_permutation_extensions(self):
        for count in range(4):
            for inputs in combinations(range(4), count):
                for outputs in permutations(range(4), count):
                    mapping, inverse = extend_partial_permutation(inputs, outputs)
                    for a, b in zip(inputs, outputs):
                        self.assertEqual(mapping[a], b)
                    for a in range(4):
                        b = mapping.get(a, a)
                        self.assertEqual(inverse.get(b, b), a)

    def test_complete_small_conjugacy_cone_and_padding(self):
        power, member = two_cycle_oracle((0, 5, 2, 7, 1, 6, 3), (4,))
        model = ConedCatalanOracle(4, 3, power, member)
        self.assertEqual(model.work['constructor_power_queries'], 4)
        for a, b in zip(model.cone, model.cone[1:]):
            self.assertEqual(sweep(a), b)
            self.assertEqual(model.power(1, a), b)
        self.assertEqual(model.cone[model.half_cone], model.root)
        for label in range(8):
            state = model.state_from_source(label)
            self.assertEqual(model.source_from_state(state), label)
            self.assertEqual(model.member(state), member(label))
            for exponent in (0, 1, 2, 7, 8, 10**30 + 17):
                self.assertEqual(model.power(exponent, state), model.state_from_source(power(exponent, label)))
        padding = [x for x in states(4) if model.source_from_state(x) is None]
        self.assertEqual(len(padding), 6)
        for x in padding:
            self.assertFalse(model.member(x))
            self.assertEqual(model.power(10**20, x), x)
        self.assertEqual(model.power(7, model.root), model.root)
        self.assertTrue(any(model.power(1, x) != sweep(x) for x in states(4)))

    def test_lower_bound_scale_is_not_a_finite_lower_bound(self):
        for n in (4, 8, 16, 32, 64, 128):
            row = catalan_parameters(n, n*n)
            self.assertLessEqual(row['source_states'], row['catalan_states'])
            self.assertLess(row['catalan_states'], 8 * row['source_states'])
            self.assertEqual(row['source_label_bits'] % 3, 0)
            self.assertGreaterEqual(row['source_states'], row['root_cone_states'])
            self.assertEqual(row['asymptotic_scale_squared'],
                             Fraction(row['small_cycle_bound'], n*n))

    def test_membership_coupling_bound_and_exhaustive_fresh_probes(self):
        size, short_size = 8, 1
        for probes in range(4):
            # Conditional on root zero being long, a fixed set of fresh
            # probes has the exact same law as adaptively chosen unseen names.
            outside = list(combinations(range(1, size), short_size))
            hit = sum(bool(set(c) & set(range(1, probes + 1))) for c in outside)
            conditional = Fraction(hit, len(outside))
            unconditional_upper = Fraction(short_size, size) + conditional
            self.assertLessEqual(unconditional_upper,
                                 membership_coupling_bound(size, probes, short_size))
        self.assertEqual(membership_coupling_bound(8, 4, 1), 1)
        self.assertEqual(membership_coupling_bound(8, 0, 1), Fraction(1, 8))

    def test_invalid_promises_are_rejected(self):
        power, member = two_cycle_oracle((0, 1, 2), (3, 4, 5, 6, 7))
        with self.assertRaises(ValueError):
            ConedCatalanOracle(4, 3, power, member)
        with self.assertRaises(ValueError):
            extend_partial_permutation((0, 0), (1, 2))
        with self.assertRaises(ValueError):
            catalan_parameters(16, 1)
        with self.assertRaises(ValueError):
            membership_coupling_bound(8, -1, 1)


if __name__ == '__main__':
    unittest.main()
