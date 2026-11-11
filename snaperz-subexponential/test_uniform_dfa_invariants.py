import copy
import unittest

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import DeterministicAutomaton
from binary_sweep_transducer import decode_composition, is_dyck
from root_family_transfer import two_anchor_only_filter
from snaperz import states, sweep
from uniform_dfa_invariants import (
    compile_uniform_invariants, expand_summary_witness, invariant_score_family, minimum_filter_growth,
    readout_certificate, verify_uniform_certificate,
)


def single_root_exception(width):
    word = '1'*width+'0'*width
    dead = len(word)+1
    tables = [[i+1 if i < len(word) and word[i] == bit else dead
               for i in range(dead+1)] for bit in '01']
    model = DeterministicAutomaton(tuple(tables[0]), tuple(tables[1]))
    return model, set(range(model.size))-{len(word)}


class UniformInvariantTests(unittest.TestCase):
    def test_final_flush_preserves_mass_and_width_colors(self):
        for model in (DeterministicAutomaton((0, 1, 2), (1, 2, 0)),
                      DeterministicAutomaton((1, 0), (0, 1))):
            record = compile_uniform_invariants(model)
            verify_uniform_certificate(record)
            self.assertTrue(all(edge['states'][0] == edge['states'][1] for edge in record['sweep_edges']))
            self.assertEqual(len(record['all_width']['components']), model.size)
            self.assertEqual(record['eventual']['minimum_accepting'], list(range(model.size)))

    def test_nonconstant_sector_invariant_on_even_widths(self):
        model, accepted = deterministic_sector_model()
        record = compile_uniform_invariants(model, 2, [0])
        verify_uniform_certificate(record)
        original = readout_certificate(record, accepted)
        self.assertTrue(original['all_width_invariant'])
        self.assertTrue(original['all_width_root_normalized'])
        realized = {edge['states'][0] for edge in record['sweep_edges']}
        minimum = set(record['eventual']['minimum_accepting'])
        self.assertEqual(minimum, accepted & realized)
        self.assertFalse(readout_certificate(record, {min(minimum)})['eventually_invariant'])
        growth = minimum_filter_growth(record)
        self.assertEqual(growth['growth']['classification'], 'exponential')

    def test_sparse_anchor_rule_fails_eventual_soundness(self):
        model, accepted = two_anchor_only_filter()
        record = compile_uniform_invariants(model)
        verify_uniform_certificate(record)
        result = readout_certificate(record, accepted)
        self.assertFalse(result['eventually_invariant'])
        self.assertFalse(result['eventually_root_normalized'])
        self.assertIsNone(result['soundness_cutoff'])
        forced = minimum_filter_growth(record)
        self.assertTrue(forced['enumeration_obstructed_for_every_normalized_invariant_readout'])
        self.assertEqual(forced['soundness_cutoff'], 3)

    def test_exact_finite_exception_cutoffs(self):
        for width in (2, 4, 8, 20):
            model, accepted = single_root_exception(width)
            record = compile_uniform_invariants(model)
            verify_uniform_certificate(record)
            result = readout_certificate(record, accepted)
            self.assertFalse(result['all_width_invariant'])
            self.assertFalse(result['all_width_root_normalized'])
            self.assertTrue(result['eventually_invariant'])
            self.assertTrue(result['eventually_root_normalized'])
            self.assertEqual(result['soundness_cutoff'], width+1)
            self.assertEqual(record['eventual']['readout']['soundness_cutoff'], width+1)
            self.assertEqual(record['all_width']['readout']['soundness_cutoff'], 1)
            for edge in result['violating_sweep_edges']:
                witness = expand_summary_witness(record, edge['witness'], maximum=True)
                self.assertEqual(witness['width'], width)
                x = decode_composition(witness['word'])[:-1]
                self.assertNotEqual(model.read(x) in accepted, model.read(sweep(x)) in accepted)

    def test_width_residue_excludes_finite_exception(self):
        model, accepted = single_root_exception(4)
        for modulus, residues in ((2, [1]), (3, [0, 2])):
            record = compile_uniform_invariants(model, modulus, residues)
            verify_uniform_certificate(record)
            result = readout_certificate(record, accepted)
            self.assertTrue(result['all_width_invariant'])
            self.assertTrue(result['all_width_root_normalized'])
            self.assertEqual(result['soundness_cutoff'], 1)

    def test_literal_edges_and_normalized_filters(self):
        models = [two_anchor_only_filter()[0], deterministic_sector_model()[0],
                  single_root_exception(4)[0], DeterministicAutomaton((1, 2, 0), (1, 0, 2))]
        for model in models:
            record = compile_uniform_invariants(model, 2, [0])
            edges = {tuple(row['states']): row['maximum_width'] for row in record['sweep_edges']}
            for n in range(2, 9, 2):
                for x in states(n):
                    y = sweep(x)
                    pair = model.read(x), model.read(y)
                    self.assertIn(pair, edges)
                    self.assertTrue(edges[pair] is None or n <= edges[pair])
                    for mode in ('all_width', 'eventual'):
                        accepted = set(record[mode]['minimum_accepting'])
                        if n >= record[mode]['readout']['soundness_cutoff']:
                            self.assertEqual(pair[0] in accepted, pair[1] in accepted)
                for mode in ('all_width', 'eventual'):
                    if n >= record[mode]['readout']['soundness_cutoff']:
                        self.assertIn(model.read((n,)+(0,)*(n-1)), record[mode]['minimum_accepting'])

    def test_expanded_first_derivations_are_actual_dyck_edges(self):
        model = DeterministicAutomaton((1, 2, 0), (1, 0, 2))
        record = compile_uniform_invariants(model)
        for edge in record['sweep_edges']:
            witness = expand_summary_witness(record, edge['witness'])
            self.assertTrue(is_dyck(witness['word']))
            x = decode_composition(witness['word'])[:-1]
            self.assertEqual([model.read(x), model.read(sweep(x))], edge['states'])
        finite_model, _ = single_root_exception(4)
        finite = compile_uniform_invariants(finite_model)
        edge = next(e for e in finite['sweep_edges'] if e['maximum_width'] == 4)
        self.assertEqual(expand_summary_witness(finite, edge['witness'], maximum=True, max_width=2)['status'], 'budget')

    def test_exported_complete_score_family_feeds_exact_clock_solver(self):
        from fractions import Fraction
        from invariant_score_counter import solve_invariant_family
        from potential_counter import unary_occupancy_family
        model, _ = deterministic_sector_model()
        record = compile_uniform_invariants(model, 2, [0])
        score, metadata = invariant_score_family(record)
        self.assertEqual(metadata['valid_from_width'], 1)
        self.assertFalse(metadata['canonical_isolation_certified'])
        result = solve_invariant_family(4, score, unary_occupancy_family(4))
        self.assertEqual(result['status'], 'certified')
        self.assertEqual(result['minimum_clock_residual'], Fraction(10, 17))
        self.assertEqual(result['canonical_counts']['period'], 6)
        self.assertEqual(result['canonical_counts']['terminal_one_visits'], 1)
        self.assertEqual(result['canonical_counts']['pulses'], 9)
        larger = solve_invariant_family(6, score, unary_occupancy_family(6))
        self.assertEqual(larger['status'], 'infeasible_in_family')
        self.assertIsNone(larger['canonical_counts'])
        self.assertGreater(larger['minimum_clock_residual'], 1)

    def test_free_score_components_need_later_cutoff_than_minimum_filter(self):
        from algebraic_membership import evaluate_word
        from binary_sweep_transducer import encode_catalan
        # A complete foreign three-cycle at width four. Its three final
        # states are separately free in the eventual score family, while
        # the minimum Boolean filter rejects all three equally.
        words = ('10110100', '11100100', '11011000')
        prefixes = sorted({w[:i] for w in words for i in range(len(w)+1)}, key=lambda w: (len(w), w))
        ids, dead = {w: i for i, w in enumerate(prefixes)}, len(prefixes)
        tables = [tuple([ids.get(w+bit, dead) for w in prefixes]+[dead]) for bit in '01']
        model = DeterministicAutomaton(*tables)
        record = compile_uniform_invariants(model)
        verify_uniform_certificate(record)
        self.assertEqual(record['eventual']['readout']['soundness_cutoff'], 2)
        self.assertEqual(record['eventual']['family_soundness_cutoff'], 5)
        eventual, metadata = invariant_score_family(record)
        self.assertEqual(metadata['valid_from_width'], 5)
        all_width, all_metadata = invariant_score_family(record, 'all_width')
        self.assertEqual(all_metadata['valid_from_width'], 1)
        for word in words:
            x = decode_composition(word)[:-1]
            following = encode_catalan(sweep(x))
            self.assertIn(following, words)
            self.assertNotEqual(evaluate_word(eventual, word), evaluate_word(eventual, following))
            self.assertEqual(evaluate_word(all_width, word), evaluate_word(all_width, following))
        for x in states(5):
            self.assertEqual(evaluate_word(eventual, encode_catalan(x)), 1)

    def test_tampering_and_caps(self):
        model = DeterministicAutomaton((0,), (0,))
        for kwargs in ({'max_combined_states': 1}, {'max_summaries': 1}, {'max_productions': 1}, {'max_attempts': 1}):
            partial = compile_uniform_invariants(model, **kwargs)
            self.assertEqual(partial['status'], 'budget')
            with self.assertRaises(ValueError):
                verify_uniform_certificate(partial)
        partial = compile_uniform_invariants(DeterministicAutomaton((0, 1), (1, 0)), max_root_summaries=1)
        self.assertEqual(partial['status'], 'budget')
        original = compile_uniform_invariants(model)
        for mutate in (
            lambda r: r['summaries'].pop(),
            lambda r: r['summary_width_bounds'].__setitem__(0, 1),
            lambda r: r['root_width_bounds'].__setitem__(0, 1),
            lambda r: r['eventual']['minimum_accepting'].clear(),
            lambda r: r['sweep_edges'][0].__setitem__('maximum_width', 1),
        ):
            record = copy.deepcopy(original)
            mutate(record)
            with self.assertRaises(ValueError):
                verify_uniform_certificate(record)
        for args in ((0, None), (2, [2])):
            with self.assertRaises(ValueError):
                compile_uniform_invariants(model, *args)


if __name__ == '__main__':
    unittest.main()
