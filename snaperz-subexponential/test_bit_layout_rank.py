"""Literal checks of binary splices that do not preserve whole-cell groups."""

from itertools import combinations
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from bit_layout_rank import (configuration, decode_pair, encode_pair, encoded_witness,
                             order_cut, route_for_cut, tree_cut)
from first_deletion_obstruction import literal_event
from physical_power_rank import is_catalan
from snaperz import states, sweep


def balanced_tree(order):
    level, children, next_id = list(order), [], len(order)
    while len(level) > 1:
        following = []
        for j in range(0, len(level)-1, 2):
            children.append((level[j], level[j+1]))
            following.append(next_id)
            next_id += 1
        if len(level) % 2:
            following.append(level[-1])
        level = following
    return children


class BitLayoutTests(unittest.TestCase):
    def test_binary_roundtrips(self):
        for n in range(1, 9):
            for x in states(n):
                y = sweep(x)
                self.assertEqual(decode_pair(encode_pair(x, y), n), (x, y))

    def test_all_small_marker_cuts_with_unrelated_bits_split(self):
        m = 3
        for kind in ('inverse', 'forward', 'event'):
            config = configuration(m, kind=kind)
            marked = set(config['marked_variables'])
            for mask in range(1 << (2*m)):
                if not 2*m <= 3*mask.bit_count() <= 4*m:
                    continue
                cut = {i for i in range(config['variable_count']) if i % 7 == 0 and i not in marked}
                cut.update(i for j, i in enumerate(config['marked_variables']) if mask >> j & 1)
                route = route_for_cut(config, cut)
                e = len(route['sites'])
                records = []
                for ones in combinations(range(e), e//2):
                    bits = tuple(int(i in ones) for i in range(e))
                    records.append(encoded_witness(config, cut, bits))
                for i, row in enumerate(records):
                    for j, column in enumerate(records):
                        word = tuple(row['word'][v] if v in cut else column['word'][v]
                                     for v in range(config['variable_count']))
                        x, y = decode_pair(word, config['width'])
                        self.assertTrue(is_catalan(x) and is_catalan(y))
                        if kind == 'event':
                            delay, actual = literal_event(x, config['power'])
                            self.assertEqual(delay, config['power'])
                        else:
                            actual = x
                            for _ in range(config['power']):
                                actual = inverse_sweep(actual) if kind == 'inverse' else sweep(actual)
                        self.assertEqual(actual == y, i == j)

    def test_whole_bit_orders_and_actual_binary_tree_cuts(self):
        rng = Random(719)
        for kind in ('inverse', 'forward', 'event'):
            config = configuration(9, kind=kind)
            order = list(range(config['variable_count']))
            for reverse in (False, True):
                chosen = list(reversed(order)) if reverse else order
                self.assertEqual(len(order_cut(chosen, config) & set(config['marked_variables'])), 9)
            rng.shuffle(order)
            for cut in (order_cut(order, config),
                        tree_cut(balanced_tree(order), config['marked_variables'], len(order))):
                route = route_for_cut(config, cut)
                self.assertGreater(9*len(route['sites']), 9)
                record = encoded_witness(config, cut)
                self.assertEqual(decode_pair(record['word'], config['width']),
                                 (record['input'], record['output']))

    def test_balanced_subtree_with_many_unmarked_leaves_and_comb_shape(self):
        for count in (10, 37, 100):
            marks = {0, 1, 2, count-3, count-2, count-1}
            children, current = [], 0
            for leaf in range(1, count):
                children.append((current, leaf))
                current = count+len(children)-1
            cut = tree_cut(children, marks, count)
            self.assertTrue(len(marks) <= 3*len(cut & marks) <= 2*len(marks))

    def test_validation(self):
        config = configuration(3)
        for order in ([], [0]*config['variable_count']):
            with self.assertRaises(ValueError):
                order_cut(order, config)
        with self.assertRaises(ValueError):
            decode_pair((0, 1), 3)
        with self.assertRaises(ValueError):
            encode_pair((4, 0, 0), (3, 0, 0))
        with self.assertRaises(ValueError):
            tree_cut(((0, 0),), {0, 1}, 2)
        with self.assertRaises(ValueError):
            configuration(3, kind='unknown')
        with self.assertRaises(ValueError):
            route_for_cut(config, {-1})


if __name__ == '__main__':
    unittest.main()
