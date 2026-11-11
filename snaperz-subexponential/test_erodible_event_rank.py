import json
from itertools import product
from pathlib import Path
import unittest

from arithmetic_return_family import inverse_sweep
from binary_sweep_transducer import decode_composition, encode_catalan
from erodible_event_rank import audit_width, rank_witness, root
from eroding_prefix import ErasureClassifier
from event_fiber_counting import endpoint_table
from snaperz import states, sweep


class ErodibleEventRankTests(unittest.TestCase):
    def test_root_delay_for_every_small_two_step_prefix(self):
        tested = 0
        for m in range(1, 8):
            for y in states(m):
                first = sweep(y)
                if first[-1] or not sweep(first)[-1]:
                    continue
                for q in range(3, 13):
                    x = y+root(q)
                    for _ in range(q):
                        x = sweep(x)
                        self.assertEqual(x[-1], 0)
                    tested += 1
        self.assertGreater(tested, 100)
        # q=2 is deliberately excluded: the root is already all ones at t=1.
        self.assertEqual(sweep((1, 1)+root(2))[-1], 1)
        # The two-step prefix condition cannot simply be dropped.
        x = (4, 0, 0, 0)+root(3)
        self.assertEqual(sweep(sweep(x))[-1], 1)

    def test_small_timers_and_complete_erodibility(self):
        classifier = ErasureClassifier()
        for q in range(3, 6):
            for k in range(1, q+1):
                inner = (1, 1)+root(q)
                source = inner+root(k+1)
                state = source
                for time in range(1, k+1):
                    inner = sweep(inner)
                    state = sweep(state)
                    self.assertEqual(state, inner+(k+1-time,)+(1,)*time+(0,)*(k-time))
                    self.assertEqual(state[-1], int(time == k))
                self.assertEqual(classifier.classify(source)[0], 0)
                self.assertEqual(classifier.classify(state)[0], 0)

    def test_independent_literal_first_events(self):
        for r in range(1, 6):
            for bits in product((0, 1), repeat=r):
                record = rank_witness(bits, padding=3)
                state = decode_composition(record['input_head']+record['input_tail'])[:-1]
                for time in range(1, record['power']+1):
                    state = sweep(state)
                    self.assertEqual(state[-1], int(time == record['power']))
                self.assertEqual(encode_catalan(state), record['output_head']+record['output_tail'])

    def test_crosses_padding_and_all_width_parameters(self):
        for r, k, padding in ((2, None, 0), (3, 40, 7), (4, 48, 1)):
            result = audit_width(r, k, padding)
            self.assertEqual(result['identity_submatrix_size'], 2**r)
            self.assertEqual(result['valid_cross_pairs_checked'], 4**r)
        for n in range(41, 10000):
            r = (n-27)//14
            k = 5*r+9
            padding = n-(4*r+2*k+9)
            self.assertGreaterEqual(r, 1)
            self.assertGreaterEqual(padding, 0)
            self.assertLess(padding, 14)

    def test_full_fibre_sizes_and_preceding_section(self):
        for k in range(1, 4):
            source = (1, 1)+root(3)+root(k+1)
            target = source
            for _ in range(k):
                target = sweep(target)
            table, _ = endpoint_table(len(source))
            self.assertEqual(sum(y == target for y in table.values()), 2*k)
        for bits in ((0,), (1,), (1, 0, 1, 0)):
            record = rank_witness(bits, padding=2)
            target = decode_composition(record['output_head']+record['output_tail'])[:-1]
            k = record['power']
            section = target
            for _ in range(2*k):
                section = inverse_sweep(section)
            self.assertEqual(section[-1], 1)
            state = section
            for time in range(1, 2*k+1):
                state = sweep(state)
                self.assertEqual(state[-1], int(time == 2*k))
            self.assertEqual(state, target)
            self.assertEqual(record['full_fibre_size'], 2*k)

    def test_saved_controls_and_invalid_parameters(self):
        saved = json.loads((Path(__file__).with_name('results')/'erodible-event-rank.json').read_text())
        self.assertEqual(audit_width(2), saved['controls'][1])
        for kwargs in ({'bits': ()}, {'bits': (0,), 'padding': -1},
                       {'bits': (0,), 'power': 13}):
            with self.assertRaises(ValueError):
                rank_witness(**kwargs)


if __name__ == '__main__':
    unittest.main()
