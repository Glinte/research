import copy
from fractions import Fraction
import json
from pathlib import Path
import unittest

from algebraic_membership_audit import record as json_record
from fixed_width_reversible import (
    extend_root_contexts, filter_survivor_bound, neutral_filler, residue_certificate,
    verify_residue_certificate,
)
from fixed_width_reversible_audit import (
    filter_controls, finite_width_controls, grammar_range, larger_control, replication_controls,
    small_group_certificates,
)
from fixed_width_reversible import residue_range
from snaperz import sweep
from uniform_spectral_obstruction import BinaryGeneralLinear


class FixedWidthReversibleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.saved = json.loads(Path(__file__).with_name('results').joinpath(
            'fixed-width-reversible-obstruction.json').read_text())
        cls.group = BinaryGeneralLinear(2)
        cls.certificates = cls.saved['small_group']['certificates']

    def test_complete_forests_cover_every_generator_pair_and_residue(self):
        result = small_group_certificates()
        self.assertEqual(json_record(result), self.certificates)
        self.assertEqual(sum(r['simultaneous_conjugacy_multiplicity'] for r in result), 36)
        self.assertEqual(sum(len(r['forest']) for r in result), 84)
        self.assertEqual(max(r['verification']['exact_collapse_from_width'] for r in result), 74)
        self.assertTrue(all(r['work']['canonical_orbit_sweeps'] == 0 for r in result))
        self.assertTrue(all(r['work']['full_catalan_domains_enumerated'] == 0 for r in result))

    def test_range_including_width_residue_agrees_with_independent_grammar(self):
        for u, v, _ in self.group.pair_classes():
            for modulus in (1, 2, 5):
                self.assertEqual(residue_range(self.group, u, v, modulus),
                                 grammar_range(self.group, u, v, modulus))

    def test_filler_works_at_every_admissible_multiple(self):
        for certificate in self.certificates:
            verification = verify_residue_certificate(self.group, certificate)
            minimum = certificate['modulus']*verification['commutator_order']
            for step in range(4):
                width = minimum+step*certificate['modulus']
                filler = neutral_filler(self.group, certificate['u'], certificate['v'], width)
                self.assertEqual(len(filler), width)
                self.assertEqual(sweep(filler)[-1], 0)
            for bad in (minimum-1, minimum-certificate['modulus']):
                with self.assertRaises(ValueError):
                    neutral_filler(self.group, certificate['u'], certificate['v'], bad)

    def test_forest_error_copies_are_disjoint_at_one_width(self):
        result = replication_controls(self.certificates)
        self.assertEqual(sum(r['distinct_literal_states'] for r in result), 336)
        self.assertEqual(json_record(result), self.saved['literal_fixed_width_replication'])
        self.assertTrue(any(r['forest_error_energy'] > 0 for r in result))
        self.assertTrue(all(r['replicated_total_loss'] == 4*r['forest_error_energy'] for r in result))

    def test_finite_literal_checks_retain_their_width_scope(self):
        result = finite_width_controls(self.certificates)
        self.assertEqual(result['literal_model_state_pairs'], 22605)
        self.assertEqual(result, self.saved['finite_width_controls'])

    def test_nonconstant_small_width_invariant_fails_after_literal_lifting(self):
        result = larger_control(self.saved['larger_nonconstant_control']['certificate'])
        self.assertEqual(result['generated_subgroup_order'], 24)
        self.assertTrue(result['small_width_control']['nonconstant'])
        self.assertEqual(result['small_width_control']['literal_states'], 14)
        self.assertNotEqual(result['large_width_failure']['before_readout'],
                            result['large_width_failure']['after_readout'])
        self.assertEqual(json_record(result), self.saved['larger_nonconstant_control'])

    def test_context_extension_finishes_a_capped_search_without_claiming_cap_success(self):
        group = BinaryGeneralLinear(3)
        partial = residue_certificate(group, 1, 2, max_summaries=100, max_width=8)
        self.assertEqual(partial['status'], 'incomplete')
        with self.assertRaises(ValueError):
            verify_residue_certificate(group, partial)
        result = extend_root_contexts(group, partial, rounds=2)
        verified = verify_residue_certificate(group, result)
        self.assertEqual(verified['verified_forest_edges'], 396)
        self.assertEqual(result, self.saved['larger_nonconstant_control']['certificate'])
        self.assertEqual(partial['status'], 'incomplete')  # no mutation of cached evidence

    def test_capped_or_corrupt_certificates_are_rejected(self):
        incomplete = residue_certificate(self.group, 0, 1, max_summaries=1, max_width=3)
        with self.assertRaises(ValueError):
            verify_residue_certificate(self.group, incomplete)
        original = next(r for r in self.certificates if r['forest'])
        for mutation in ('residue', 'width', 'products', 'duplicate', 'missing', 'bound'):
            record = copy.deepcopy(original)
            if mutation == 'residue':
                record['forest'][0]['residue'] = (record['forest'][0]['residue']+1) % record['modulus']
            elif mutation == 'width':
                record['forest'][0]['width'] += 1
            elif mutation == 'products':
                record['forest'][0]['before'] = record['forest'][0]['after']
            elif mutation == 'duplicate':
                record['forest'].append(record['forest'][0])
            elif mutation == 'missing':
                record['forest'] = []
                record['maximum_witness_width'] = 0
            else:
                record['maximum_witness_width'] += 1
            with self.assertRaises(ValueError, msg=mutation):
                verify_residue_certificate(self.group, record)

    def test_trivial_group_and_robust_budget_constants(self):
        group = BinaryGeneralLinear(1)
        certificate = residue_certificate(group, 0, 0)
        self.assertEqual(verify_residue_certificate(group, certificate)['verified_forest_edges'], 0)
        self.assertGreater(3*Fraction(5, 8)**2, Fraction(9, 8))
        self.assertEqual(self.saved['small_group']['maximum_robust_certificate_exclusion_threshold'], 650)

    def test_sound_filters_have_the_claimed_crossing_and_foreign_state_bounds(self):
        result = filter_controls(self.certificates)
        self.assertEqual(result['all_sound_boolean_filters_checked_at_width_four'], 256)
        self.assertGreater(result['nonzero_tight_crossing_bounds'], 0)
        self.assertEqual(sum(r['distinct_foreign_states'] for r in result['foreign_prefix_controls']), 591)
        self.assertEqual(result['symbolic_large_width_bound']['width'], 1514)
        self.assertEqual(result['symbolic_large_width_bound']['false_positive_lower_bound'], 104858)
        self.assertEqual(json_record(result), self.saved['sound_filter_controls'])
        certificate = next(c for c in self.certificates if c['forest'])
        with self.assertRaises(ValueError):
            filter_survivor_bound(self.group, certificate, 4)
        group = BinaryGeneralLinear(1)
        trivial = residue_certificate(group, 0, 0)
        self.assertEqual(filter_survivor_bound(group, trivial, 4)['false_positive_lower_bound'], 3)


if __name__ == '__main__':
    unittest.main()
