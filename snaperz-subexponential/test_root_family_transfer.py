import copy
from itertools import product
import re
import unittest

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import DeterministicAutomaton, is_root_composition
from canonical_anchor_filters import BlockProfile, anchor_certificate, anchor_outputs
from joint_sector_filters import sector_root_states
from local_score_obstruction import sector
from root_family_transfer import (
    analyze_growth, build_transfer, construct_growth_survivor, count_sequence,
    powered_count, two_anchor_only_filter, verify_growth, verify_transfer,
)
from snaperz import states


def one_long_run_filter():
    return DeterministicAutomaton((0, 0, 2, 2, 2, 5), (1, 4, 3, 5, 4, 5)), {0, 1, 2, 3, 4}


class RootFamilyTransferTests(unittest.TestCase):
    def test_literal_counts_and_terminal_readout(self):
        models = [(DeterministicAutomaton((0,), (0,)), {0}),
                  (DeterministicAutomaton((0, 1, 1), (2, 0, 2)), {1}),
                  (DeterministicAutomaton((1, 2, 0), (1, 0, 2)), {0, 2}),
                  two_anchor_only_filter(), one_long_run_filter()]
        for model, accepted in models:
            transfer = build_transfer(model, accepted)
            verify_transfer(transfer)
            sequence = count_sequence(transfer, 8)
            self.assertEqual(sequence['status'], 'complete')
            for m in range(9):
                family = [(1,)*4+x for x in sector_root_states(2*m)]
                kept = [x for x in family if model.read(x) in accepted]
                self.assertEqual(sequence['counts'][m], len(kept))
                self.assertEqual(sequence['terminal_one_counts'][m], sum(x[-1] for x in kept))
                powered = powered_count(transfer, m)
                self.assertEqual(powered['count'], len(kept))
                self.assertEqual(powered['terminal_one_count'], sum(x[-1] for x in kept))

    def test_independent_profile_control(self):
        for zero in product(range(2), repeat=2):
            for one in product(range(2), repeat=2):
                model = DeterministicAutomaton(zero, one)
                profile = BlockProfile(model, 24)
                start = model.read((1,)*4)
                for mask in range(4):
                    accepted = {s for s in range(2) if mask >> s & 1}
                    transfer = build_transfer(model, accepted)
                    report = analyze_growth(transfer)
                    verify_growth(transfer, report)
                    sequence = count_sequence(transfer, 12)
                    expected = [sum(profile.counts[m][start][t] for t in accepted) for m in range(13)]
                    self.assertEqual(sequence['counts'], expected)

    def test_exponential_witnesses_are_distinct_physical_states(self):
        model, accepted = deterministic_sector_model()
        transfer = build_transfer(model, accepted)
        report = analyze_growth(transfer)
        self.assertEqual(verify_growth(transfer, report)['classification'], 'exponential')
        family = set()
        for choices in product((0, 1), repeat=6):
            x = construct_growth_survivor(transfer, report, choices)['source']
            self.assertTrue(is_root_composition(x))
            self.assertEqual(sector(x), 0)
            self.assertIn(model.read(x), accepted)
            family.add(x)
        self.assertEqual(len(family), 64)
        self.assertEqual(len({len(x) for x in family}), 1)

    def test_polynomial_degree_two(self):
        model, accepted = one_long_run_filter()
        transfer = build_transfer(model, accepted)
        report = analyze_growth(transfer)
        self.assertEqual(verify_growth(transfer, report), {'classification': 'polynomial', 'polynomial_degree': 2})
        result = count_sequence(transfer, 80)
        self.assertEqual(result['counts'], [1+m*(m-1)//2 for m in range(81)])
        self.assertEqual(powered_count(transfer, 10000)['count'], 1+10000*9999//2)

    def test_zero_and_finite_support(self):
        zero = build_transfer(DeterministicAutomaton((0,), (0,)), set())
        self.assertEqual(verify_growth(zero, analyze_growth(zero))['classification'], 'zero')
        word = '10'*6
        dead = len(word)+1
        tables = [[i+1 if i < len(word) and word[i] == letter else dead
                   for i in range(dead+1)] for letter in '01']
        finite = build_transfer(DeterministicAutomaton(tuple(tables[0]), tuple(tables[1])), {len(word)})
        report = analyze_growth(finite)
        self.assertEqual(verify_growth(finite, report), {'classification': 'finite_support', 'maximum_halfwidth': 1})
        self.assertEqual(count_sequence(finite, 6)['counts'], [0, 1, 0, 0, 0, 0, 0])

    def test_two_anchor_counterexample_language_and_scope(self):
        model, accepted = two_anchor_only_filter()
        for length in range(11):
            for bits in product('01', repeat=length):
                word = ''.join(bits)
                current = model.start
                for bit in bits:
                    current = (model.one if bit == '1' else model.zero)[current]
                self.assertEqual(current in accepted, re.fullmatch(r'(?:10)*|101*0*', word) is not None)
        for n in range(3, 9):
            kept = {x for x in states(n) if model.read(x) in accepted}
            self.assertEqual(kept, {(1,)*n, (1, n-1)+(0,)*(n-2)})
        for n in range(4, 31, 2):
            self.assertTrue(set(anchor_outputs(model, n).values()) <= accepted)
            self.assertNotIn(model.read((n,)+(0,)*(n-1)), accepted)
            self.assertEqual(anchor_certificate(model, n)['status'], 'inconclusive')
        transfer = build_transfer(model, accepted)
        report = analyze_growth(transfer)
        self.assertEqual(verify_growth(transfer, report), {'classification': 'polynomial', 'polynomial_degree': 0})
        self.assertEqual(powered_count(transfer, 1000000)['count'], 1)

    def test_large_exact_count_without_width_iteration(self):
        transfer = build_transfer(DeterministicAutomaton((0,), (0,)), {0})
        result = powered_count(transfer, 100000)
        self.assertEqual(result['count'], 1 << 99999)
        self.assertEqual(result['terminal_one_count'], 1 << 99998)
        self.assertLess(result['integer_products'], 300)

    def test_caps_and_tampering(self):
        model = DeterministicAutomaton((0,), (0,))
        for kwargs in ({'max_states': 1}, {'max_edges': 1}):
            partial = build_transfer(model, {0}, **kwargs)
            self.assertEqual(partial['status'], 'budget')
            with self.assertRaises(ValueError):
                analyze_growth(partial)
        transfer = build_transfer(model, {0})
        self.assertEqual(count_sequence(transfer, 20, max_updates=1)['status'], 'budget')
        self.assertEqual(powered_count(transfer, 20, max_products=1)['status'], 'budget')
        bad = copy.deepcopy(transfer)
        bad['rows'][0][0][1] += 1
        with self.assertRaises(ValueError):
            verify_transfer(bad)
        report = analyze_growth(transfer)
        bad = copy.deepcopy(report)
        bad['closed_walks'][1] = bad['closed_walks'][0]
        with self.assertRaises(ValueError):
            verify_growth(transfer, bad)
        model, accepted = one_long_run_filter()
        transfer = build_transfer(model, accepted)
        bad = analyze_growth(transfer)
        bad['polynomial_degree'] = 0
        with self.assertRaises(ValueError):
            verify_growth(transfer, bad)


if __name__ == '__main__':
    unittest.main()
