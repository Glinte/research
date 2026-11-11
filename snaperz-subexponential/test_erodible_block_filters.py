import copy
import json
from pathlib import Path
import unittest

from balanced_block_filters import (
    DeterministicAutomaton, block_certificate, certified_count, construct_false_positive,
    is_root_composition, root_composition_states, verify_block_certificate,
)
from erodible_block_filter_audit import (
    literal_repairs, root_language_controls, small_model_controls, stronger_promise_controls, symbolic_controls,
)
from erodible_block_filters import (
    erodible_certificate, root_factors, universal_erodible_bound, verify_erodible_witness,
)
from eroding_prefix import ErasureClassifier
from snaperz import states


def json_form(value):
    return json.loads(json.dumps(value))


class ErodibleBlockFilterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.saved = json.loads(Path(__file__).with_name('results').joinpath(
            'erodible-block-filter-obstruction.json').read_text())

    def test_root_language_has_unique_factorizations_and_the_claimed_count(self):
        for n in range(7):
            generated = set(root_composition_states(n))
            self.assertEqual(generated, {x for x in states(n) if is_root_composition(x)})
            for x in generated:
                parts = root_factors(x)
                rebuilt = tuple(a for p in parts for a in (p,)+(0,)*(p-1))
                self.assertEqual(rebuilt, x)
        for bad in ((0,), (2, 1), (2, 1, 0), (True,), (2, False)):
            self.assertFalse(is_root_composition(bad))
            with self.assertRaises(ValueError):
                root_factors(bad)

    def test_small_root_families_are_independently_erased(self):
        result = root_language_controls()
        self.assertEqual(result, self.saved['root_language_controls'])
        self.assertEqual(sum(r['root_compositions_checked'] for r in result['root_language_rows']), 1024)
        self.assertEqual(sum(r['erodible_noncanonical_states_checked'] for r in result['guard_rows']), 43)
        self.assertGreater(result['paid_erasure_work']['literal_sweeps'], 0)

    def test_complete_finite_transition_table_audit(self):
        result = small_model_controls()
        self.assertEqual(json_form(result), self.saved['finite_model_controls'])
        self.assertEqual(sum(r['transition_pairs'] for r in result['through_three_states']), 746)
        self.assertEqual(result['four_state_permutations']['pairs_checked'], 576)
        self.assertTrue(all(r['counts'].get('reversible_inconclusive', 0) == 0 for r in result['through_three_states']))

    def test_literal_repairs_preserve_erodibility_colors_and_nonmembership(self):
        result = literal_repairs()
        self.assertEqual(json_form(result), self.saved['literal_families'])
        self.assertEqual(sum(r['literal_promised_false_positives'] for r in result), 9216)
        periodic = next(r for r in result if r['name'] == 'reversible_period_five')
        self.assertEqual(periodic['verification']['phase_period'], 5)
        self.assertTrue(all(int(k) % 5 == 0 for k in periodic['all_one_padding_blocks']))
        self.assertTrue(all(r['erasure_sweeps'] == r['canonical_orbit_sweeps'] == 0 for r in result))

    def test_even_width_scope_is_enforced(self):
        record = self.saved['literal_families'][0]['certificate']
        threshold = verify_block_certificate(record)['minimum_width']
        with self.assertRaises(ValueError):
            certified_count(record, threshold+1)
        with self.assertRaises(ValueError):
            construct_false_positive(record, threshold+1, [])
        with self.assertRaises(ValueError):
            universal_erodible_bound(3, 101)
        with self.assertRaises(ValueError):
            universal_erodible_bound(3, 100, 7)
        self.assertEqual(universal_erodible_bound(3, 52)['status'], 'inconclusive')
        self.assertEqual(universal_erodible_bound(3, 54)['false_positive_lower_bound'], 1)

    def test_arbitrary_erodible_concatenation_is_not_used(self):
        classifier = ErasureClassifier()
        self.assertEqual(classifier.classify((2, 1, 0))[0], 0)
        self.assertEqual(classifier.classify((1, 2, 1, 0))[0], 4)
        blocks = list(root_composition_states(6))+[(2, 1, 0, 1, 1, 1)]
        with self.assertRaises(ValueError):
            erodible_certificate(DeterministicAutomaton((0,), (0,)), blocks=blocks)
        shielded = block_certificate(DeterministicAutomaton((0,), (0,)))
        with self.assertRaises(ValueError):
            verify_erodible_witness(shielded, (1, 2, 1, 0))

    def test_mutating_the_domain_contract_is_rejected(self):
        original = self.saved['literal_families'][0]['certificate']
        for mutation in ('parity', 'guard', 'block', 'completeness'):
            result = copy.deepcopy(original)
            if mutation == 'parity':
                result['required_width_parity'] = 1
            elif mutation == 'guard':
                result['erodible_guard'][0] = 2
            elif mutation == 'block':
                result['blocks'][0] = [2, 1, 0, 1, 1, 1]
            else:
                result['complete_root_composition_alphabet'] = False
            with self.assertRaises(ValueError, msg=mutation):
                verify_block_certificate(result)
        budget = erodible_certificate(DeterministicAutomaton((0,), (0,)), block_width=20, max_blocks=10)
        self.assertEqual(budget['status'], 'budget')
        with self.assertRaises(ValueError):
            verify_block_certificate(budget)

    def test_sector_escape_and_finite_joint_promise_are_kept_separate(self):
        result = stronger_promise_controls()
        self.assertEqual(json_form(result), self.saved['stronger_promise_controls'])
        self.assertEqual(result['root_block_graph_status'], 'inconclusive')
        self.assertEqual([r['erodible_sector_states'] for r in result['finite_erodible_sector_rows']],
                         [2, 6, 14, 44, 150, 500])
        self.assertEqual([r['canonical_period'] for r in result['finite_erodible_sector_rows']],
                         [2, 6, 14, 30, 32, 34])
        self.assertTrue(all(r['erodible_sector_joint_color_states'] == r['erodible_sector_states']
                            for r in result['finite_erodible_sector_rows']))
        self.assertEqual(result['paid_canonical_sweeps'], 118)

    def test_large_family_counts_are_symbolic_and_orbit_free(self):
        result = symbolic_controls()
        self.assertEqual(result, self.saved['symbolic_bounds'])
        self.assertEqual(result['large_symbolic_cases'][-1]['log2_false_positive_lower_bound'], 986013)
        self.assertEqual(result['materialized_control']['false_positive_lower_bound'], 1 << 35)
        self.assertTrue(all(r['erasure_sweeps'] == r['canonical_orbit_sweeps'] == 0 for r in result['large_symbolic_cases']))


if __name__ == '__main__':
    unittest.main()
