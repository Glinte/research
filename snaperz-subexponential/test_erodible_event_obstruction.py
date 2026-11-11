from itertools import product
import json
from pathlib import Path
import unittest

from arithmetic_return_family import inverse_sweep
from binary_sweep_transducer import binary_power, encode_catalan
from erodible_event_obstruction import SUFFIXES, audit_width, construct, verify
from eroding_prefix import ErasureClassifier
from first_deletion_obstruction import literal_event
from scalar_counter import _advance
from snaperz import states, sweep


class ErodibleEventObstructionTests(unittest.TestCase):
    def test_head_changes_on_every_small_catalan_sweep(self):
        for n in range(2, 10):
            for state in states(n):
                self.assertNotEqual(state[0], sweep(state)[0])

    def test_two_completion_identities_for_all_small_parents_ending_in_two_ones(self):
        for n in range(2, 9):
            for parent in states(n):
                if parent[-2:] != (1, 1):
                    continue
                middle = inverse_sweep(parent+(1,))
                prefix = inverse_sweep(middle)
                self.assertEqual(middle[-2:], (1, 0))
                self.assertEqual(inverse_sweep(middle+(1, 1)), prefix+(2, 0))
                expected = (middle+(1, 1), parent+(2, 0, 1))
                for index, suffix in enumerate(SUFFIXES):
                    wait, target = literal_event(prefix+suffix, 2)
                    self.assertEqual(wait, index+1)
                    self.assertEqual(target[:-1], expected[index])
                self.assertNotEqual(expected[0][0], expected[1][0])

    def test_both_completed_inputs_erode_independently(self):
        classifier = ErasureClassifier(max_states=1000000)
        for r in range(1, 4):
            for bits in product((0, 1), repeat=r):
                for padding in (0, 1):
                    record = construct(bits, padding)
                    for suffix in SUFFIXES:
                        self.assertEqual(classifier.classify(record['prefix']+suffix)[0], 0)

    def test_every_signature_has_a_distinct_normalized_output_pair(self):
        for r in range(1, 8):
            for padding in (0, 1, 4):
                row = audit_width(r, padding)
                self.assertEqual(row['distinct_normalized_output_pairs'], 2**r)
                self.assertEqual(row['width'], 2*r+10+padding)
                self.assertEqual(row['work']['literal_event_sweeps'], 3*2**r)
        for n in range(12, 1025):
            r = (n-10)//2
            self.assertIn(n-(2*r+10), (0, 1))

    def test_a_supplied_clock_allows_the_constant_depth_power_interface(self):
        # The lower bound must not be read as a known-clock obstruction.
        for bits in ((0,), (1, 0, 1), (1,)*8):
            record = construct(bits)
            checked = verify(record)
            for suffix, clock, expected in zip(SUFFIXES, checked['waits'], checked['endpoints']):
                source = record['prefix']+suffix
                word = binary_power(encode_catalan(source), clock)
                self.assertEqual(word[-2:], '10')
                self.assertEqual(word[:-2], encode_catalan(expected))
                state = list(source)
                for t in range(1, clock+1):
                    _advance(state)
                    self.assertEqual(state[-1], int(t == clock))
                self.assertEqual(tuple(state[:-1]), expected)

    def test_saved_certificates_and_input_validation(self):
        saved = json.loads(Path(__file__).with_name('results').joinpath(
            'erodible-event-obstruction.json').read_text())
        self.assertEqual(saved['controls'][-1]['width'], 34)
        self.assertEqual(saved['controls'][-1]['distinct_normalized_output_pairs'], 4096)
        for item in saved['large_single_certificates']:
            record = construct(item['bits'], item['padding'])
            checked = verify(record)
            self.assertEqual(list(record['prefix']), item['prefix'])
            self.assertEqual([list(x) for x in checked['endpoints']], item['endpoints'])
            self.assertEqual(str(2**len(item['bits'])), item['proved_state_bound'])
        for bits, padding in (((), 0), ((2,), 0), ((0,), -1), ((0,), True)):
            with self.assertRaises(ValueError):
                construct(bits, padding)


if __name__ == '__main__':
    unittest.main()
