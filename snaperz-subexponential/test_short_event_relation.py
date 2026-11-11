import json
from itertools import product
from pathlib import Path
import unittest

from binary_sweep_transducer import binary_sweep, encode_catalan
from erodible_event_obstruction import construct
from short_event_relation import (
    ONE_FINAL, STATE_COUNT, count_preimages, one_step, relation_value,
)
from snaperz import states, sweep


class ShortEventRelationTests(unittest.TestCase):
    def test_seven_state_relation_against_binary_sweep(self):
        for length in range(1, 7):
            words = [''.join(bits) for bits in product('01', repeat=length)]
            for source in words:
                actual = binary_sweep(source)
                for target in words:
                    state = 0
                    for a, b in zip(source, target):
                        state = one_step(state, a, b)
                        if state is None:
                            break
                    accepted = state is not None and state in ONE_FINAL
                    self.assertEqual(accepted, target == actual)

    def test_every_small_input_output_pair(self):
        for n in range(1, 7):
            domain = list(states(n))
            targets = [x for x in domain if x[-1] == 1]
            counts = {y: 0 for y in targets}
            for source in domain:
                one = sweep(source)
                two = sweep(one)
                actual = one if one[-1] else two if two[-1] else None
                for target in targets:
                    value = relation_value(encode_catalan(source), encode_catalan(target))
                    self.assertEqual(value, int(target == actual))
                    counts[target] += value
            for target, expected in counts.items():
                counted, work = count_preimages(encode_catalan(target))
                self.assertEqual(counted, expected)
                self.assertEqual(work['catalan_states_enumerated'], 0)

    def test_truncation_does_not_recover_a_long_gap(self):
        self.assertEqual(count_preimages('10'*4)[0], 2)
        x = (1,)*4
        state, period = x, 0
        while not period or state != x:
            state = sweep(state)
            period += 1
        self.assertEqual(period, 6)
        self.assertEqual(relation_value('10'*4, '10'*4), 0)

    def test_same_families_as_the_exponential_deterministic_bound(self):
        signatures = [bits for r in range(1, 7) for bits in product((0, 1), repeat=r)]
        signatures += [(0, 1)*32, (1, 0, 0, 1)*32]
        for bits in signatures:
            record = construct(bits)
            inputs = [record['prefix']+suffix for suffix in record['suffixes']]
            outputs = [sweep(inputs[0]), sweep(sweep(inputs[1]))]
            self.assertNotEqual(outputs[0][0], outputs[1][0])
            for i, source in enumerate(inputs):
                for j, target in enumerate(outputs):
                    self.assertEqual(relation_value(encode_catalan(source), encode_catalan(target)),
                                     int(i == j))

    def test_saved_state_bound_and_nonsection_targets(self):
        saved = json.loads((Path(__file__).with_name('results')/'short-event-relation.json').read_text())
        self.assertEqual(saved['relation_states'], STATE_COUNT)
        self.assertEqual(STATE_COUNT, 56)
        self.assertEqual(count_preimages(encode_catalan((4, 0, 0, 0)))[0], 0)
        for invalid in ('', '01', '11', '1x'):
            with self.assertRaises(ValueError):
                count_preimages(invalid)


if __name__ == '__main__':
    unittest.main()
