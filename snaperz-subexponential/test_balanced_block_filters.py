import copy
import json
from pathlib import Path
import unittest

from balanced_block_filters import (
    DeterministicAutomaton, block_certificate, certified_count,
    construct_false_positive, universal_reversible_bound, verify_block_certificate,
)
from balanced_block_filter_audit import (
    exhaustive_small_automata, literal_controls, reversible_four_state_control, sector_control, symbolic_bounds,
)


def json_form(value):
    return json.loads(json.dumps(value))


class BalancedBlockFilterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.saved = json.loads(Path(__file__).with_name('results').joinpath(
            'balanced-block-filter-obstruction.json').read_text())

    def test_exhaustive_small_singular_and_reversible_models(self):
        rows = exhaustive_small_automata()
        self.assertEqual(json_form(rows), self.saved['exhaustive_small_automata'])
        self.assertEqual(sum(r['transition_pairs'] for r in rows), 746)
        self.assertEqual(rows[2]['counts']['singular_certified'], 673)
        self.assertEqual(rows[2]['counts']['singular_inconclusive'], 20)
        self.assertEqual(sum(r['counts'].get('reversible_certified', 0) for r in rows), 41)

    def test_all_four_state_permutation_pairs_pass(self):
        result = reversible_four_state_control()
        self.assertEqual(result['permutation_pairs_verified'], 576)
        self.assertLessEqual(result['maximum_fixed_blocks'], 16)
        self.assertEqual(json_form(result), self.saved['four_state_reversible_control'])

    def test_literal_families_are_distinct_foreign_states_with_canonical_readouts(self):
        rows = literal_controls()
        self.assertEqual(json_form(rows), self.saved['literal_families'])
        self.assertEqual(sum(r['distinct_states_checked'] for r in rows), 3920)
        periodic = next(r for r in rows if r['name'] == 'singular_period_three')
        self.assertTrue(any(int(length) > 0 for length in periodic['all_one_padding_lengths']))
        self.assertTrue(all(int(length) % 3 == 0 for length in periodic['all_one_padding_lengths']))
        entry = next(r for r in rows if r['name'] == 'singular_nonempty_entry')
        self.assertGreater(len(entry['certificate']['prefix_blocks']), 1)
        self.assertGreater(entry['certificate']['all_one_transient'], 0)

    def test_sector_needs_a_different_guard_and_restricted_alphabet(self):
        result = sector_control()
        self.assertEqual(result['deterministic_states'], 22)
        self.assertEqual(result['full_four_cell_alphabet_status'], 'inconclusive')
        self.assertEqual(result['literal_false_positives_checked'], 432)
        self.assertEqual(json_form(result), self.saved['sector_control'])

    def test_symbolic_bounds_do_not_enumerate_the_large_family(self):
        result = symbolic_bounds()
        self.assertEqual(result, self.saved['symbolic_count_bounds'])
        self.assertEqual(result['materialized_control']['false_positive_lower_bound'], 14**16)
        for row in result['symbolic_large_cases']:
            self.assertFalse(row['full_power_materialized'])
            self.assertEqual(row['canonical_orbit_sweeps'], 0)
            self.assertEqual(row['blocks_enumerated'], 0)
        self.assertEqual(universal_reversible_bound(3, 35)['status'], 'inconclusive')
        self.assertEqual(universal_reversible_bound(3, 36)['false_positive_lower_bound'], 1)

    def test_capped_and_inconclusive_searches_are_not_certificates(self):
        trivial = DeterministicAutomaton((0,), (0,))
        capped = [block_certificate(trivial, max_blocks=1),
                  block_certificate(trivial, guard_cycle_cap=1),
                  block_certificate(DeterministicAutomaton((0, 1, 2), (1, 2, 0)), max_vertices=1)]
        for result in capped:
            self.assertEqual(result['status'], 'budget')
            with self.assertRaises(ValueError):
                verify_block_certificate(result)
        sample = self.saved['exhaustive_small_automata'][2]['inconclusive_models'][0]
        result = block_certificate(DeterministicAutomaton(tuple(sample['zero']), tuple(sample['one'])))
        self.assertEqual(result['status'], 'inconclusive')
        with self.assertRaises(ValueError):
            verify_block_certificate(result)

    def test_corrupted_foreign_and_graph_certificates_are_rejected(self):
        original = self.saved['literal_families'][2]['certificate']
        for field in ('guard_cycle', 'component', 'period', 'fixed_blocks', 'alphabet', 'reversibility'):
            result = copy.deepcopy(original)
            if field == 'guard_cycle':
                result['guard_cycle'][1] = result['guard_cycle'][0]
            elif field == 'component':
                result['component_vertices'].pop()
            elif field == 'period':
                result['phase_period'] += 1
            elif field == 'fixed_blocks':
                result['fixed_blocks'] += 1
            elif field == 'alphabet':
                result['blocks'][0] = result['blocks'][1]
            else:
                result['binary_transitions_reversible'] = True
            with self.assertRaises(ValueError, msg=field):
                verify_block_certificate(result)

    def test_width_and_literal_choice_requirements_are_enforced(self):
        record = self.saved['literal_families'][2]['certificate']
        threshold = verify_block_certificate(record)['minimum_width']
        with self.assertRaises(ValueError):
            certified_count(record, threshold-1)
        with self.assertRaises(ValueError):
            construct_false_positive(record, threshold+4, [])
        with self.assertRaises(ValueError):
            block_certificate(DeterministicAutomaton((0,), (0,)), guard=(4, 0, 0, 0))
        with self.assertRaises(ValueError):
            block_certificate(DeterministicAutomaton((0,), (0,)), blocks=[(1, 1, 1, 1)])
        with self.assertRaises(ValueError):
            DeterministicAutomaton((0, 2), (0, 1))


if __name__ == '__main__':
    unittest.main()
