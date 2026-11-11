import json
from pathlib import Path
import unittest

from binary_sweep_transducer import decode_composition, encode_catalan
from canonical_membership import normalize_to_section
from eroding_prefix import erase_step
from filtered_power_rank import (
    BUFFER, SEED, SEED_WORD, audit_width, construct_prefix, rank_witness,
    seed_certificate, verify,
)
from scalar_counter import _advance
from snaperz import sweep


class FilteredPowerRankTests(unittest.TestCase):
    def test_independent_seed_certificate(self):
        state, actual, deficit, deletions = list(SEED), '', 0, 0
        while state:
            self.assertLess(len(actual), 468)
            _advance(state)
            bit = int(state[-1] == 1)
            if bit:
                state.pop()
            actual += str(bit)
            deletions += bit
            deficit = max(deficit, len(actual)-2*deletions)
        self.assertEqual(actual, SEED_WORD)
        self.assertEqual((len(actual), deficit, deletions), (467, 445, 19))
        self.assertEqual(BUFFER % 4, 0)
        self.assertGreater(BUFFER, deficit)
        self.assertEqual(seed_certificate()['maximum_run_deficit'], deficit)

    def test_reverse_ancestry_and_balanced_extension(self):
        record = construct_prefix((1, 0, 1))
        prefix = record['prefix']
        # A nonerodible continuation is allowed in the section lemma.
        source = prefix+(1, 2, 1, 0)
        growing, shrinking = source, prefix
        for _ in range(record['section_time']):
            growing, shrinking = sweep(growing), erase_step(shrinking)
            self.assertEqual(growing[:len(shrinking)], shrinking)
        self.assertEqual(shrinking, SEED)
        self.assertEqual(growing[:len(SEED)], SEED)

    def test_full_physical_power_and_independent_section_oracle(self):
        record = rank_witness((1,), padding=2)
        source = decode_composition(record['input_head']+record['input_tail'])[:-1]
        target = source
        for _ in range(record['power']):
            target = sweep(target)
        self.assertEqual(encode_catalan(target), record['output_head']+record['output_tail'])
        # Check the existing membership implementation on both ends, rather
        # than just copying the constructor's ancestry assertion.
        for state in (source, target):
            for section in (2, 3, 4, 8, 16):
                self.assertEqual(normalize_to_section(state, section)['status'], 'in_suspension')
        verify(record)

    def test_identity_crosses_and_upper_power_endpoint(self):
        row = audit_width(2, power=952, padding=1)
        self.assertEqual(row['identity_submatrix_size'], 4)
        self.assertEqual(row['valid_cross_pairs_checked'], 16)
        self.assertEqual(row['cut'], 952)

    def test_all_width_and_dyadic_parameters(self):
        for n in range(1394, 20000):
            r = (n-1385)//9
            k = 5*r+917
            self.assertGreaterEqual(r, 1)
            self.assertLessEqual(4*r+468+k, n)
            self.assertLessEqual(k, 8*r+936)
            if n >= 2048:
                k = 1 << ((n//2).bit_length()-1)
                r = (k-917)//5
                self.assertGreaterEqual(r, 1)
                self.assertLessEqual(4*r+468+k, n)
                self.assertLessEqual(5*r+917, k)
                self.assertLessEqual(k, 8*r+936)
                self.assertGreaterEqual(20*r, n-3700)

    def test_validation_and_saved_controls(self):
        for bits in ((), (2,), (True,), ('0',)):
            with self.assertRaises(ValueError):
                construct_prefix(bits)
        for power in (921, 945, True):
            with self.assertRaises(ValueError):
                rank_witness((0,), power=power)
        with self.assertRaises(ValueError):
            rank_witness((0,), padding=-1)
        for r in (0, 9, True):
            with self.assertRaises(ValueError):
                audit_width(r)
        saved = json.loads((Path(__file__).with_name('results')/'filtered-power-rank.json').read_text())
        self.assertEqual(saved['seed_certificate'], seed_certificate())
        self.assertEqual(saved['controls'][0], audit_width(1))
        self.assertEqual(saved['large_single_certificates'][-1]['power'], 1024)


if __name__ == '__main__':
    unittest.main()
