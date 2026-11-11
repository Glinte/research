import json
from itertools import product
from pathlib import Path
import unittest

from binary_sweep_transducer import decode_composition, encode_catalan
from cubic_boolean_invariants import second_color
from erodible_power_rank import append_root_certificate, audit_width, rank_witness
from eroding_prefix import ErasureClassifier
from first_deletion_obstruction import literal_event
from snaperz import states, sweep
from template_synthesis import prefix_color


class ErodiblePowerRankTests(unittest.TestCase):
    def test_root_append_identity_and_core_preservation(self):
        classifier = ErasureClassifier()
        for n in range(7):
            for parent in states(n):
                for k in range(1, 6):
                    append_root_certificate(parent, k)
                    source = parent+(k,)+(0,)*(k-1)
                    self.assertEqual(classifier.classify(source)[0],
                                     classifier.classify(parent)[0])
        # A shielded parent stays shielded; the lemma is not an erodibility
        # claim for all root-suffixed inputs.
        for k in (1, 2, 7):
            source = (1, 2, 1, 0)+(k,)+(0,)*(k-1)
            self.assertEqual(classifier.classify(source)[0], 4)
        # Core preservation does not supply a simple forward event clock,
        # even when the appended root is wider than the parent's horizon.
        parent, k = (1, 2, 0), 7
        self.assertEqual(classifier.classify(parent), (0, 6))
        self.assertEqual(literal_event(parent+(k,)+(0,)*(k-1), 500)[0], 306)
        # Nor does every root suffix become an all-one suffix at the first
        # event. That tempting transfer from power rank to event rank fails.
        clock, endpoint = literal_event(parent+(5, 0, 0, 0, 0), 100)
        self.assertEqual((clock, endpoint), (52, (2, 0, 1, 2, 0, 1, 1, 1)))
        self.assertNotEqual(endpoint[-5:], (1,)*5)

    def test_independent_complete_powers_and_erodibility(self):
        classifier = ErasureClassifier()
        for r in range(1, 4):
            for bits in product((0, 1), repeat=r):
                record = rank_witness(bits)
                source = decode_composition(record['input_head']+record['input_tail'])[:-1]
                state = source
                for _ in range(record['power']):
                    state = sweep(state)
                self.assertEqual(encode_catalan(state), record['output_head']+record['output_tail'])
                self.assertEqual(record['output_head'], '1'*record['cut'])
                for x in (source, state):
                    self.assertEqual(classifier.classify(x)[0], 0)
                    self.assertEqual(prefix_color(x[:3]), 0)
                    self.assertEqual(second_color(x), 0)

    def test_crosses_padding_and_power_range(self):
        for r, padding, power in ((1, 0, None), (3, 5, None), (4, 1, 48)):
            result = audit_width(r, power, padding)
            self.assertEqual(result['identity_submatrix_size'], 2**r)
            self.assertEqual(result['valid_cross_pairs_checked'], 4**r)
        for n in range(32, 10000):
            k = 1 << ((n//2).bit_length()-1)
            r = (k-9)//5
            self.assertGreaterEqual(r, 1)
            self.assertLessEqual(4*r+8+k, n)
            self.assertLessEqual(5*r+9, k)
            self.assertLessEqual(k, 8*r+16)
            self.assertGreaterEqual(20*r, n-60)

    def test_saved_small_controls(self):
        saved = json.loads((Path(__file__).with_name('results')/'erodible-power-rank.json').read_text())
        self.assertEqual(audit_width(2), saved['controls'][1])
        self.assertEqual(saved['dyadic_controls'][-1]['power'], 64)
        self.assertEqual(saved['dyadic_controls'][-1]['identity_submatrix_size'], 2048)


if __name__ == '__main__':
    unittest.main()
