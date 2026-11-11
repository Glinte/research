from collections import Counter
from itertools import product
import unittest

from binary_sweep_transducer import cascade_feed, feed
from unary_dyadic import STATES, UnaryLimit, bounds, monoid, profile, trace, verify_monoid


class UnaryDyadicTests(unittest.TestCase):
    def test_complete_local_certificate(self):
        records = monoid()
        self.assertEqual(len(records), 63)
        self.assertTrue(verify_monoid(records))
        self.assertTrue(any(row['transient'] == 3 for row in records))
        self.assertTrue(any(row['period'] == 2 and row['transient'] == 1 for row in records))
        with self.assertRaises(ValueError):
            verify_monoid(records[:-1])
        changed = [dict(row) for row in records]
        changed[-1]['word'] += '0000'
        with self.assertRaises(ValueError):
            verify_monoid(changed)

    def test_all_small_configurations(self):
        for depth in range(5):
            for configuration in product(STATES, repeat=depth):
                for word in ('', '0', '1', '01', '10', '0011', '101100'):
                    limit = bounds(depth)['configurations']
                    result = trace(word, configuration, limit)
                    conditional = bounds(depth, result.period)
                    self.assertLessEqual(result.preperiod, conditional['preperiod'])
                    self.assertLessEqual(result.preperiod + result.period, limit)
                    current = configuration
                    for expected in result.emissions:
                        current, actual = cascade_feed(current, word)
                        self.assertEqual(actual, expected)
                    self.assertEqual(current, result.loop_configuration)

    def test_worst_bound_is_joint_maximum(self):
        for depth in range(101):
            worst = max(bounds(depth, 1 << k)['configurations'] for k in range(depth + 1))
            self.assertEqual(bounds(depth)['configurations'], worst)
        # This bound is a loop-discovery ceiling, not a claim of attainability.
        self.assertEqual(bounds(1)['configurations'], 4)
        self.assertEqual(bounds(2)['configurations'], 9)

    def test_ordinary_unary_controls(self):
        for depth, period in ((0, 1), (1, 2), (2, 4), (6, 8), (16, 16), (475, 32)):
            result = trace('10', ('N',) * depth, 100)
            self.assertEqual(result.period, period)
            self.assertLessEqual(result.preperiod, bounds(depth, period)['preperiod'])

    def test_caps_and_invalid_inputs(self):
        work = Counter()
        with self.assertRaises(UnaryLimit):
            trace('10', ('N',) * 4, 1, work)
        self.assertEqual(work['stored_configurations'], 2)
        for depth, period in ((-1, None), (True, None), (3, 3), (3, 16), (2, True)):
            with self.assertRaises(ValueError):
                bounds(depth, period)
        with self.assertRaises(ValueError):
            profile((0, 1, 2, 4))
        with self.assertRaises(ValueError):
            trace('2', ('N',), 10)

    def test_one_layer_map_does_not_determine_next_layer(self):
        a, b = '10101100', '11001010'  # Width-four Catalan blocks 1120 and 2011.
        self.assertEqual(tuple(feed(s, a)[0] for s in STATES),
                         tuple(feed(s, b)[0] for s in STATES))
        x, y = trace(a, ('N', 'N'), 10), trace(b, ('N', 'N'), 10)
        self.assertEqual((x.preperiod, x.period), (0, 2))
        self.assertEqual((y.preperiod, y.period), (2, 2))


if __name__ == '__main__':
    unittest.main()
