from itertools import product
import json
from pathlib import Path
import unittest

from arithmetic_return_family import inverse_sweep
from binary_sweep_transducer import binary_power, encode_catalan
from cubic_boolean_invariants import second_color
from erodible_power_obstruction import SEED, audit_width, construct, first_event_probe, verify
from eroding_prefix import ErasureClassifier, erase_step
from scalar_counter import _advance
from snaperz import states
from template_synthesis import prefix_color


class ErodiblePowerObstructionTests(unittest.TestCase):
    def test_seed_is_a_canonical_phase_with_seven_consecutive_deletions(self):
        state = (7,)+(0,)*6
        for _ in range(7):
            state = inverse_sweep(state)
        self.assertEqual(state, SEED)
        self.assertEqual(prefix_color(state[:3]), 0)
        self.assertEqual(second_color(state), 0)
        for n in range(7, 0, -1):
            state = erase_step(state)
            self.assertEqual(len(state), n-1)
        self.assertEqual(state, ())

    def test_birth_and_idle_branch_on_every_small_parent_ending_in_two_ones(self):
        for n in range(2, 9):
            for parent in states(n):
                if parent[-2:] != (1, 1):
                    continue
                for bit in (0, 1):
                    state = inverse_sweep(parent+(1,))
                    if bit:
                        self.assertEqual(state[-1], 0)
                        state = inverse_sweep(state)
                    for _ in range(3):
                        state = inverse_sweep(state+(1,))
                    self.assertEqual(state[-2:], (1, 1))
                    self.assertEqual(len(state), n+4)
                    actual = ''
                    for _ in range(4+bit):
                        after = erase_step(state)
                        actual += str(int(len(after) < len(state)))
                        state = after
                    self.assertEqual(actual, '11101' if bit else '1111')
                    self.assertEqual(state, parent)

    def test_both_completed_inputs_have_zero_core_and_root_colors(self):
        classifier = ErasureClassifier(max_states=500000)
        for r in range(1, 4):
            for bits in product((0, 1), repeat=r):
                record = construct(bits)
                for suffix in record['suffixes']:
                    source = record['prefix']+suffix
                    self.assertEqual(classifier.classify(source)[0], 0)
                    self.assertEqual(prefix_color(source[:3]), 0)
                    self.assertEqual(second_color(source), 0)
                    # Independent in-place physical sweep implementation.
                    target = list(source)
                    for _ in range(record['power']):
                        _advance(target)
                    self.assertEqual(encode_catalan(target),
                                     binary_power(encode_catalan(source), record['power']))

    def test_common_completions_distinguish_every_signature_and_allow_padding(self):
        for r in range(1, 7):
            for padding in (0, 3):
                row = audit_width(r, padding)
                self.assertEqual(row['distinct_output_residuals'], 2**r)
                self.assertEqual(row['completed_input_checks'], 2**(r+1))
                self.assertEqual(row['input_cut'], 8*r+16)
                self.assertEqual(row['output_common_prefix_length'], 3*r+9)

    def test_linear_erasure_claim_is_only_for_the_encoded_prefix(self):
        record = construct((0,))
        classifier = ErasureClassifier()
        self.assertEqual(classifier.classify(record['prefix']), (0, 13))
        self.assertEqual(classifier.classify(record['prefix']+(1, 1)), (0, 49))
        self.assertGreater(49, record['power'])

    def test_exponent_interval_and_doubling_stage_cover_every_large_width(self):
        for n in range(16, 1025):
            power = 1 << (n.bit_length()-1)
            r = (power-9)//5
            self.assertLessEqual(4*r+10, n)
            self.assertLessEqual(5*r+9, power)
            self.assertLessEqual(power, 8*r+16)
            self.assertGreaterEqual(10*r, n-30)
        for r in (1, 3, 5):
            for power in (5*r+9, 5*r+10, 8*r+16):
                row = audit_width(r, padding=2, power=power)
                self.assertEqual(row['distinct_output_residuals'], 2**r)
                self.assertEqual(row['output_common_prefix_length'], 8*r+18-power)
        for power in (13, 25, True, 14.5):
            with self.assertRaises(ValueError):
                construct((0,), power=power)

    def test_saved_large_certificates_and_input_validation(self):
        saved = json.loads(Path(__file__).with_name('results').joinpath(
            'erodible-power-obstruction.json').read_text())
        self.assertEqual(saved['controls'][-1]['distinct_output_residuals'], 1024)
        self.assertEqual(saved['controls'][-1]['width'], 50)
        self.assertEqual(saved['doubling_controls'][-1]['power'], 64)
        self.assertEqual(saved['doubling_controls'][-1]['distinct_output_residuals'], 2048)
        self.assertEqual(saved['first_event_finite_controls'][-1][
            'certified_finite_transducer_state_bound'], 4096)
        for record in saved['large_single_certificates']:
            generated = construct(record['bits'], padding=3)
            self.assertEqual(list(generated['prefix']), record['prefix'])
            self.assertEqual(generated['erasure_word'], record['erasure_word'])
            self.assertEqual(str(2**len(record['bits'])), record['proved_state_bound'])
            verify(generated)
        for bits, padding in (((), 0), ((2,), 0), ((0,), -1), ((0,), True)):
            with self.assertRaises(ValueError):
                construct(bits, padding)

    def test_first_event_probe_keeps_finite_claims_and_nonconstant_prefixes(self):
        for r in (1, 3, 6):
            row = first_event_probe(r)
            self.assertEqual(row['distinct_normalized_output_pairs'], 2**r)
            self.assertTrue(row['observed_delay_equals_prefix_H_plus_width_plus_one'])
        example = row['first_non_all_one_common_prefix']
        self.assertIn('0', example['common_prefix'])
        record = construct(example['bits'])
        for suffix, wait, word in zip(record['suffixes'], example['waits'], example['endpoint_words']):
            state = list(record['prefix']+suffix)
            for elapsed in range(1, wait+1):
                _advance(state)
                self.assertEqual(state[-1], int(elapsed == wait))
            self.assertEqual(encode_catalan(state[:-1]), word)
        with self.assertRaises(TimeoutError):
            first_event_probe(1, wait_limit=1)


if __name__ == '__main__':
    unittest.main()
