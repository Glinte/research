import unittest

from joint_factor_obstruction import (cyclic_word_period, factor_statistics,
                                      membership_factor_bound, observable_factor,
                                      sparse_cyclic_period)
from recursive_invariant_obstruction import leading_one_return
from snaperz import states, sweep


class JointFactorTests(unittest.TestCase):
    def test_root_and_clock_readouts_force_lossless_shared_factors(self):
        for n in range(1, 9):
            domain = list(states(n))
            index = {x: i for i, x in enumerate(domain)}
            a = [index[sweep(x)] for x in domain]
            f = [index[leading_one_return(x)[0]] for x in domain]
            for observation in [[int(x[0] == n) for x in domain],
                                [x[0]+1 for x in domain]]:
                _, result = observable_factor([a, f], observation)
                self.assertTrue(result['jointly_transitive'])
                self.assertEqual(result['factor_states'], len(domain))

    def test_single_generator_has_a_nontrivial_root_marker_factor(self):
        domain = list(states(8))
        index = {x: i for i, x in enumerate(domain)}
        a = [index[sweep(x)] for x in domain]
        root = [int(x[0] == 8) for x in domain]
        _, result = observable_factor([a], root)
        self.assertEqual(result['factor_states'], 31)  # p_8 phases plus all other cycles.
        self.assertFalse(result['jointly_transitive'])

    def test_constant_readout_permits_a_one_state_shared_factor(self):
        domain = list(states(6))
        index = {x: i for i, x in enumerate(domain)}
        maps = [[index[sweep(x)] for x in domain],
                [index[leading_one_return(x)[0]] for x in domain]]
        _, result = observable_factor(maps, [0]*len(domain))
        self.assertEqual(result['factor_states'], 1)
        self.assertEqual(result['fibre_size_counts'], {132: 1})

    def test_uniform_fibre_bound_can_be_attained_without_a_singleton_readout(self):
        maps = [[(i+1) % 6 for i in range(6)], [(i+2) % 6 for i in range(6)]]
        labels = [i % 3 for i in range(6)]
        observation = [int(i in (0, 3)) for i in range(6)]
        result = factor_statistics(maps, labels, observation)
        self.assertTrue(result['jointly_transitive'])
        self.assertEqual(result['fibre_size_counts'], {2: 3})
        with self.assertRaises(ValueError):
            factor_statistics(maps, labels, [int(i == 0) for i in range(6)])
        with self.assertRaises(ValueError):
            factor_statistics(maps, [0, 0, 1, 1, 1, 1])

    def test_canonical_readout_bound_and_input_validation(self):
        result = membership_factor_bound(31, 1568)
        self.assertEqual(result['fibre_size_divides'], 7)
        self.assertEqual(result['minimum_factor_states'], 2077805148460987)
        for n, accepted in [(0, 1), (3, 0), (3, 6)]:
            with self.assertRaises(ValueError):
                membership_factor_bound(n, accepted)
        with self.assertRaises(ValueError):
            observable_factor([[0, 0]], [0, 1])

    def test_cyclic_period_against_direct_divisors(self):
        from itertools import product
        for length in range(1, 10):
            for word in product((0, 1), repeat=length):
                expected = next(k for k in range(1, length+1)
                                if length % k == 0
                                and all(word[i] == word[i % k] for i in range(length)))
                self.assertEqual(cyclic_word_period(word), expected)
                self.assertEqual(sparse_cyclic_period(length, [i for i, value in enumerate(word) if value]),
                                 expected)

    def test_sparse_clock_can_have_a_small_arithmetic_description(self):
        length = 10**100+7
        self.assertEqual(sparse_cyclic_period(length, [0, 31]), length)
        self.assertEqual(sparse_cyclic_period(10**100, [0, 5*10**99]), 5*10**99)
        for marks in [[2, 1], [1, 1], [-1], [10]]:
            with self.assertRaises(ValueError):
                sparse_cyclic_period(10, marks)


if __name__ == '__main__':
    unittest.main()
