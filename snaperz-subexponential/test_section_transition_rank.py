from itertools import combinations
from random import Random
import unittest

from arithmetic_return_family import exchange
from bit_layout_rank import decode_pair, order_cut, route_for_cut, tree_cut
from cubic_boolean_invariants import second_color
from physical_power_rank import is_catalan
from section_transition_rank import (
    configuration, encoded_witness, exchange_embedding, natural_cut, parameters_for_width, verify,
)
from snaperz import states, sweep
from template_synthesis import prefix_color
from test_bit_layout_rank import balanced_tree


class SectionTransitionRankTests(unittest.TestCase):
    def test_exchange_embeds_arbitrary_small_powers(self):
        for n in range(1, 8):
            for state in states(n):
                for power in range(7):
                    result = exchange_embedding(state, power)
                    self.assertEqual(exchange(result['input']), result['output'])
                    self.assertTrue(is_catalan(result['input']) and is_catalan(result['output']))

    def check_cut(self, config, cut):
        route = route_for_cut(config, cut)
        e = len(route['sites'])
        records = []
        for ones in combinations(range(e), e//2):
            signature = tuple(int(i in ones) for i in range(e))
            record = encoded_witness(config, cut, signature)
            verify(record)
            records.append(record)
        images = {record['input']: record['output'] for record in records}
        self.assertEqual(len(images), len(records))
        self.assertEqual(len(set(images.values())), len(records))
        for i, row in enumerate(records):
            for j, column in enumerate(records):
                mixed = tuple(row['word'][v] if v in cut else column['word'][v]
                              for v in range(config['variable_count']))
                x, y = decode_pair(mixed, config['width'])
                expected_x = row['input'] if row['input_side'] else column['input']
                expected_y = column['output'] if row['input_side'] else row['output']
                self.assertEqual((x, y), (expected_x, expected_y))
                self.assertTrue(is_catalan(x) and is_catalan(y))
                self.assertEqual(images[x] == y, i == j)
                if config['q'] == config['d'] == 0:
                    for state in (x, y):
                        self.assertEqual(prefix_color(state[:3]), 0)
                        self.assertEqual(second_color(state), 0)

    def test_all_small_balanced_marker_cuts_even_when_other_bits_are_split(self):
        m = 3
        for d, q in ((0, 0), (2, 3)):
            config = configuration(m, d, q)
            marks = set(config['marked_variables'])
            for mask in range(1 << (2*m)):
                if not 2*m <= 3*mask.bit_count() <= 4*m:
                    continue
                cut = {i for i in range(config['variable_count']) if i % 11 == 0 and i not in marks}
                cut.update(v for j, v in enumerate(config['marked_variables']) if mask >> j & 1)
                self.check_cut(config, cut)

    def test_natural_column_order_has_the_full_constant_weight_minor(self):
        for d, q in ((0, 0), (1, 2)):
            config = configuration(5, d, q, padding=3)
            cut = natural_cut(config)
            self.assertEqual(len(route_for_cut(config, cut)['sites']), 5)
            self.check_cut(config, cut)

    def test_positive_buffer_preserves_data_under_mixed_post_sweeps(self):
        rng = Random(90071)
        for steps in range(1, 8):
            for _ in range(20):
                start, end = 3, 40
                data_start, data_end = start+2*steps, start+2*steps+4
                common = [rng.randrange(6) for _ in range(48)]
                common[start:end+1] = [2]*(end-start+1)
                left, right = list(common), list(common)
                left[data_start:data_end] = [2, 3, 2, 3]
                right[data_start:data_end] = [3, 2, 3, 2]
                originals = tuple(left), tuple(right)
                current = originals
                for t in range(1, steps+1):
                    tail_only = rng.randrange(2)
                    current = tuple((x[0],)+sweep(x[1:]) if tail_only else sweep(x) for x in current)
                    for x, original in zip(current, originals):
                        self.assertEqual(x[start+2*t:end+1], original[start+2*t:end+1])
                    self.assertEqual(current[0][:data_start], current[1][:data_start])
                    self.assertEqual(current[0][data_end:], current[1][data_end:])

    def test_actual_section_map_with_supplied_common_clock(self):
        config = configuration(3, 31, 435)
        self.check_cut(config, natural_cut(config))

    def test_complete_bit_orders_and_tree_cuts(self):
        rng = Random(44113)
        config = configuration(9, 2, 3)
        order = list(range(config['variable_count']))
        rng.shuffle(order)
        for cut in (order_cut(order, config),
                    tree_cut(balanced_tree(order), config['marked_variables'], len(order))):
            route = route_for_cut(config, cut)
            self.assertGreater(9*len(route['sites']), config['corridor'])
            record = encoded_witness(config, cut)
            verify(record)

    def test_width_parameters_and_invalid_inputs(self):
        for d, q in ((0, 0), (31, 435)):
            for n in (36+10*(d+q)+22, 10000, 10001):
                self.assertEqual(parameters_for_width(n, d, q)['width'], n)
        with self.assertRaises(ValueError):
            parameters_for_width(16, 31, 435)
        with self.assertRaises(ValueError):
            configuration(2, d=-1)
        with self.assertRaises(ValueError):
            exchange_embedding((0, 2), 1)


if __name__ == '__main__':
    unittest.main()
