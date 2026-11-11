import json
from pathlib import Path
import unittest

from arithmetic_return_family import decode_canonical, tail_power
from binary_sweep_transducer import decode_composition, encode_catalan, is_dyck
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from first_deletion_obstruction import (
    contexts, deterministic_audit, guard, guarded_phase, literal_event, rank_audit,
)
from scalar_counter import _advance
from snaperz import states
from template_synthesis import prefix_color


class FirstDeletionObstructionTests(unittest.TestCase):
    def test_every_guarded_phase_and_first_event(self):
        for m in range(1, 8):
            for original in states(m):
                for delay in (1, 2, 3, 6):
                    source = guard(original, delay)
                    self.assertEqual(len(source), m+2*delay+4)
                    self.assertTrue(is_dyck(encode_catalan(source)))
                    full, inner = list(source), list(original)
                    for elapsed in range(delay+1):
                        self.assertEqual(tuple(full), guarded_phase(inner, delay, elapsed))
                        self.assertEqual(full[-1], int(elapsed == delay))
                        if elapsed < delay:
                            _advance(full)
                            _advance(inner)
                    self.assertEqual(literal_event(source, delay), (delay, tuple(full)))

    def test_binary_contexts_and_endpoint_projection(self):
        for delay in (1, 2, 7, 32):
            for original in ((1,), (4, 0, 0, 0), (1, 2, 0), (2, 0, 1)):
                in_left, in_right, out_left, out_right = contexts(delay)
                source = guard(original, delay)
                self.assertEqual(encode_catalan(source), in_left+encode_catalan(original)+in_right)
                elapsed, target = literal_event(source, delay)
                inner = list(original)
                for _ in range(elapsed):
                    _advance(inner)
                self.assertEqual(encode_catalan(target), out_left+encode_catalan(inner)+out_right)
                self.assertEqual(target[delay+2:delay+2+len(original)], tuple(inner))
                deleted_right = contexts(delay, delete=True)[-1]
                self.assertEqual(encode_catalan(target[:-1]), out_left+encode_catalan(inner)+deleted_right)

    def test_guard_starts_inside_root_colors_and_sixteen_zero_section(self):
        for original in ((1,), (2, 0), (1, 1), (3, 0, 0), (1, 2, 0)):
            for delay in (1, 2, 14, 15, 16, 32):
                source = guard(original, delay)
                if delay >= 2:
                    self.assertEqual(prefix_color(source[:3]), 0)
                    self.assertEqual(second_color(source), 0)
                in_section = source[0] >= 17 and source[1:17] == (0,)*16
                self.assertEqual(in_section, delay >= 15)
                if in_section:
                    # Normalize the actual physical section, then invert its
                    # tail conjugacy. This is stronger than testing the prefix.
                    residual = tail_power((source[0]-16,)+source[17:], 15)
                    self.assertTrue(is_dyck(encode_catalan(residual)))
                    self.assertEqual(decode_canonical(residual, 16), source)
                    elapsed, target = literal_event(source, delay)
                    inner = list(original)
                    for _ in range(delay):
                        _advance(inner)
                    self.assertEqual(elapsed, delay)
                    self.assertEqual(target, guarded_phase(inner, delay, delay))

    def test_deterministic_residuals_with_common_input_suffixes(self):
        for delay in range(1, 6):
            for padding in (0, 3):
                record = deterministic_audit(delay, padding)
                self.assertEqual(record['distinct_residuals'], 2**delay)
                self.assertEqual(record['width'], 9*delay+6+padding)

    def test_rank_witnesses_have_valid_off_diagonal_outputs(self):
        for delay, size in ((2, 2), (3, 3), (4, 6), (5, 10), (6, 20)):
            for padding in (0, 4):
                record = rank_audit(delay, padding)
                self.assertEqual(record['identity_submatrix_size'], size)
                self.assertEqual(record['valid_cross_pairs_checked'], size*size)
                self.assertEqual(record['cut'], 13*delay+6)

    def test_finite_first_deletion_does_not_promise_complete_erodibility(self):
        source = guard((1, 1), 1)
        self.assertEqual(literal_event(source, 1)[0], 1)
        core, emptying_time = ErasureClassifier().classify(source)
        self.assertEqual(core, 6)
        self.assertIsNone(emptying_time)

    def test_saved_counts_and_input_validation(self):
        result = json.loads(Path(__file__).with_name('results').joinpath(
            'first-deletion-obstruction.json').read_text())
        self.assertEqual(result['deterministic_controls'][-1]['distinct_residuals'], 128)
        self.assertEqual(result['rank_controls'][-1]['identity_submatrix_size'], 70)
        for delay in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                guard((1,), delay)
        with self.assertRaises(ValueError):
            guard((0, 2), 1)
        with self.assertRaises(ValueError):
            guarded_phase((1,), 2, 3)


if __name__ == '__main__':
    unittest.main()
