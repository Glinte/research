from math import prod
import unittest

from free_word_period import WorkLimit
from hierarchical_clock_models import (binary_tree_endomorphisms, check_prefix_updates,
    encode_phase, increment, prefix_period_profile, shared_branch_bound, single_cycle_bound)
from snaperz import states, sweep
from sweep_tail_group import tail_sweep


def supplied_generators(width):
    domain = tuple(states(width))
    index = {state: i for i, state in enumerate(domain)}
    return domain, tuple(tuple(index[action(state)] for state in domain)
                         for action in (sweep, tail_sweep))


def small_cycle_codes():
    """Five-branch hierarchy for A alone on all fourteen width-four states."""
    domain, generators = supplied_generators(4)
    action = generators[0]
    codes = [None]*len(domain)
    cycle_number = 0
    for start in range(len(domain)):
        if codes[start] is not None:
            continue
        current, orbit = start, []
        while not orbit or current != start:
            orbit.append(current)
            current = action[current]
        radices = single_cycle_bound(len(orbit))['attaining_radices']
        for phase, current in enumerate(orbit):
            digits = encode_phase(phase, radices)
            codes[current] = (cycle_number,)+digits+(0,)*(2-len(digits))
        cycle_number += 1
    return tuple(codes), generators


class HierarchicalClockTests(unittest.TestCase):
    def test_sharp_single_orbit_bounds_against_independent_factor_dp(self):
        best = [0, 0]
        for period in range(2, 101):
            best.append(min(d+best[period//d] for d in range(2, period+1)
                            if period % d == 0))
        for period in range(1, 101):
            cert = single_cycle_bound(period)
            radices = cert['attaining_radices']
            self.assertEqual(prod(radices), period)
            self.assertEqual(cert['minimum_sum_nontrivial_ratios'], best[period])
            orbit = [encode_phase(t, radices) for t in range(period)]
            for i, code in enumerate(orbit):
                self.assertEqual(increment(code, radices), orbit[(i+1) % period])
            profile = prefix_period_profile(orbit)
            self.assertEqual(profile['periods'][-1], period)
            self.assertEqual(profile['nontrivial_ratio_sum'], best[period])

    def test_noninjective_binary_maps_still_have_only_two_power_cycles(self):
        maps = noninjective = transient_starts = 0
        for action in binary_tree_endomorphisms(2):
            maps += 1
            noninjective += len(set(action)) < len(action)
            for start in range(4):
                current, seen = start, {}
                while current not in seen:
                    seen[current] = len(seen)
                    current = action[current]
                transient_starts += seen[current] > 0
                self.assertIn(len(seen)-seen[current], (1, 2, 4))
        self.assertEqual((maps, noninjective), (64, 56))
        self.assertGreater(transient_starts, 0)

    def test_shared_scope_is_stronger_than_one_sweep(self):
        codes, generators = small_cycle_codes()
        alone = check_prefix_updates(codes, generators[:1])
        self.assertTrue(alone['compatible'])
        self.assertEqual(alone['marked_trie_maximum_branching'], 5)
        self.assertFalse(check_prefix_updates(codes, generators)['compatible'])
        self.assertEqual(shared_branch_bound(4)['first_informative_split_at_least'], 14)
        # A flat star, even under arbitrary unary padding, attains the bound.
        for width in range(2, 7):
            domain, generators = supplied_generators(width)
            star = [(0, 0, i) for i in range(len(domain))]
            result = check_prefix_updates(star, generators)
            self.assertTrue(result['compatible'])
            self.assertEqual(result['marked_trie_maximum_branching'], len(domain))
            self.assertEqual(shared_branch_bound(width)['first_informative_split_at_least'],
                             len(domain))

    def test_asynchronous_binary_prefix_replacement_escapes(self):
        code = ('0', '10', '110', '1110', '1111')
        def step(word):
            for i, prefix in enumerate(code):
                if word.startswith(prefix):
                    return code[(i+1) % len(code)]+word[len(prefix):]
            raise AssertionError('complete prefix code did not match')
        for tail in ('00000000', '10110010'):
            current, orbit = code[0]+tail, []
            for _ in code:
                orbit.append(current)
                current = step(current)
            self.assertEqual(current, orbit[0])
            self.assertEqual(len(set(orbit)), 5)
            with self.assertRaises(ValueError):
                prefix_period_profile(orbit)

    def test_large_arithmetic_radix_is_not_an_explicit_table(self):
        period = 10**100+7
        self.assertEqual(increment((period-1,), (period,)), (0,))
        self.assertEqual(encode_phase(period-1, (period,)), (period-1,))
        binary = (2,)*256
        self.assertEqual(increment(encode_phase(2**256-1, binary), binary), (0,)*256)

    def test_invalid_models_and_arithmetic_caps(self):
        with self.assertRaises(ValueError):
            prefix_period_profile([(0, 0), (0, 1), (1, 0)])
        with self.assertRaises(WorkLimit):
            single_cycle_bound(201661, cap=1)
        for bad in (False, 0, 1, 2.5):
            with self.assertRaises(ValueError):
                shared_branch_bound(bad)
        with self.assertRaises(ValueError):
            increment((2,), (2,))
        with self.assertRaises(ValueError):
            encode_phase(1, (True,))
        with self.assertRaises(ValueError):
            list(binary_tree_endomorphisms(4))


if __name__ == '__main__':
    unittest.main()
