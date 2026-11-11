import copy
from fractions import Fraction
import json
from pathlib import Path
import unittest

from algebraic_membership_audit import record
from arithmetic_return_family import inverse_sweep
from invertible_score_audit import (
    amplification_control, context_controls, finite_validation_counterexample, nonlinear_readout_control,
    padding_controls,
    recurrence_control, recurrence_weight_controls, singular_control, verify_group_certificate,
)
from invertible_score_obstruction import (
    finite_group_partition_audit, indexed_state, is_ballot,
    positive_height_context, verify_partition_record,
)
from snaperz import states, sweep
from uniform_spectral_obstruction import BinaryGeneralLinear


class InvertibleScoreTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.saved = json.loads(Path(__file__).with_name('results').joinpath(
            'uniform-invertible-score-obstruction.json').read_text())

    def test_ballot_prefixes_and_inverse_sweeps_preserve_surplus(self):
        checked = 0
        for width in range(2, 5):
            for surplus in range(5):
                for padded in states(width+surplus):
                    if any(padded[width:]):
                        continue
                    x = padded[:width]
                    self.assertTrue(is_ballot(x, surplus))
                    self.assertTrue(is_ballot(sweep(x), surplus))
                    self.assertTrue(is_ballot(inverse_sweep(x), surplus))
                    self.assertEqual(sweep(inverse_sweep(x)), x)
                    checked += 1
        self.assertGreater(checked, 100)

    def test_positive_height_contexts_and_padding_boundaries(self):
        self.assertEqual(context_controls()['cases'], 1215)
        for kwargs in ({'height': -1}, {'height': 0, 'insertion': 2},
                       {'height': 0, 'left_padding': 1}):
            with self.assertRaises(ValueError):
                positive_height_context((), (), **kwargs)
        with self.assertRaises(ValueError):
            positive_height_context((0, 2), (), 1)
        item = positive_height_context((), (), 1)
        invalid = item['prefix_predecessor']+(2, 0)+item['suffix_predecessor']+(0,)
        self.assertNotEqual(sweep(invalid), item['prefix_image']+(1, 1)+item['suffix_image']+(0,))

    def test_nonclass_polynomial_has_an_invertible_recurrence(self):
        result = recurrence_control()
        self.assertEqual(result['recurrence_degree'], 20)
        self.assertNotEqual(result['recurrence_coefficients'][-1], 0)
        self.assertNotEqual(*result['conjugate_readout_values'])

    def test_complete_finite_group_certificates_use_no_readout_symmetry(self):
        result = verify_group_certificate(self.saved['finite_group_readout_partition'])
        self.assertEqual(result['ordered_pairs_verified'], 28224)
        self.assertEqual(result['literal_forest_edges_replayed'], 19690)
        self.assertEqual(result['full_catalan_domains_enumerated_by_verifier'], 0)

    def test_nonconstant_finite_invariant_fails_at_the_next_width(self):
        result = finite_validation_counterexample(self.saved['finite_group_readout_partition'], nonconstant=True)
        self.assertEqual(result['invariance_verified_through_width'], 7)
        self.assertEqual(result['failure_width'], 8)
        self.assertEqual(result['validated_readout_populations'][3]['positive_readouts'], 11)
        self.assertNotEqual(result['before_readout'], result['after_readout'])
        self.assertEqual(record(result), self.saved['nonconstant_finite_width_control'])

    def test_late_visibility_control_is_labeled_as_zero_on_its_validation_domain(self):
        result = finite_validation_counterexample(self.saved['finite_group_readout_partition'])
        self.assertEqual(result['invariance_verified_through_width'], 11)
        self.assertEqual(result['failure_width'], 12)
        self.assertTrue(all(row['positive_readouts'] == 0 for row in result['validated_readout_populations']))
        self.assertEqual(len(result['readout_monomial_masks']), 16)

    def test_singular_and_nonpolynomial_escapes_are_real(self):
        result = singular_control()
        self.assertEqual(result['zero_and_one_matrix_ranks'], [6, 14])
        self.assertTrue(all(row['distinct_readouts'] == [0, 1] for row in result['rows']))
        self.assertEqual(nonlinear_readout_control()['distinct_words_verified'], 1023)

    def test_width_coefficient_lifts_remain_invertible(self):
        result = recurrence_weight_controls()
        self.assertEqual(sum(row['literal_word_comparisons'] for row in result), 192)
        self.assertTrue(all(row['both_lifted_transitions_invertible'] for row in result))

    def test_an_invariance_error_is_copied_to_distinct_catalan_states(self):
        result = amplification_control(self.saved['finite_group_readout_partition'])
        self.assertEqual(sum(row['distinct_literal_states'] for row in result['literal_family_controls']), 63)
        self.assertEqual(result['symbolic_family_bounds'][0]['padding_blocks'], 19)
        self.assertGreaterEqual(result['symbolic_family_bounds'][0]['total_invariance_loss_lower_bound'], Fraction(1, 2))
        self.assertEqual(result['symbolic_family_bounds'][1]['literal_family_states_enumerated'], 0)

    def test_padding_all_group_pairs_and_foreign_prefix_cycle(self):
        result = padding_controls(self.saved['finite_group_readout_partition'])
        self.assertEqual(result['ordered_pairs_covered'], 28224)
        self.assertEqual(result['pair_classes_checked'], 197)
        base = ((1, 2, 1, 0), (3, 0, 1, 0), (2, 2, 0, 0))
        for n in range(4, 30):
            x = base[0]+(1,)*(n-4)
            for t in range(9):
                self.assertEqual(x[:4], base[t % 3])
                self.assertTrue(is_ballot(x, 0))
                self.assertLess(x[0], n)
                x = sweep(x)

    def test_incomplete_and_corrupted_finite_certificates_are_not_accepted(self):
        result = finite_group_partition_audit(1)
        self.assertEqual(result['status'], 'incomplete')
        with self.assertRaises(ValueError):
            verify_group_certificate(result)
        group = BinaryGeneralLinear(3)
        item = copy.deepcopy(next(x for x in self.saved['finite_group_readout_partition']['classes']
                                  if x['spanning_sweep_edge_indices']))
        item['spanning_sweep_edge_indices'].append(item['spanning_sweep_edge_indices'][0])
        with self.assertRaises(ValueError):
            verify_partition_record(group, item)
        with self.assertRaises(ValueError):
            indexed_state(-1, 4)
        for index, x in enumerate(x for n in range(1, 6) for x in states(n)):
            self.assertEqual(indexed_state(index, 5), x)


if __name__ == '__main__':
    unittest.main()
