from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from hierarchical_mass_filters import (
    Node, TreeProjectionLimit, features, interval_tree, tree_closure, tree_projection, validate_tree,
)
from snaperz import states


def tables_for(words, tree, boundary):
    tables = [set() for _ in tree]
    for word in words:
        for table, row in zip(tables, features(word, tree, boundary)):
            table.add(row)
    return tables


def brute_projection(width, tree, boundary, tables):
    accepted = [x for x in states(width)
                if all(row in table for row, table in zip(features(x, tree, boundary), tables))]
    return len(accepted), sum(x[-1] == 1 for x in accepted), tables_for(
        [inverse_sweep(x) for x in accepted], tree, boundary)


class HierarchicalMassFilterTests(unittest.TestCase):
    def test_projection_matches_complete_catalan_enumeration(self):
        rng = Random(823004)
        for width in range(1, 8):
            domain = list(states(width))
            for shape in ('balanced', 'left', 'right'):
                tree = interval_tree(width, shape)
                for boundary in (0, 1, 2):
                    for _ in range(3):
                        seeds = rng.sample(domain, min(len(domain), rng.randrange(1, 12)))
                        tables = tables_for(seeds, tree, boundary)
                        expected = brute_projection(width, tree, boundary, tables)
                        actual = tree_projection(tree, boundary, tables)
                        self.assertEqual((actual['states'], actual['terminal_states'],
                                          actual['image_tables']), expected)

    def test_late_rejection_removes_all_subtree_image_features(self):
        tree = interval_tree(7)
        tables = tables_for(states(7), tree, 1)
        tables[-1] = set()
        result = tree_projection(tree, 1, tables)
        self.assertEqual(result['states'], 0)
        self.assertTrue(all(not table for table in result['image_tables']))

    def test_closure_matches_literal_least_invariant_domain(self):
        for width in range(1, 7):
            for shape in ('balanced', 'left', 'right'):
                tree = interval_tree(width, shape)
                for boundary in (0, 1, 2):
                    tables = tables_for([(width,)+(0,)*(width-1)], tree, boundary)
                    while True:
                        expected = brute_projection(width, tree, boundary, tables)
                        added = sum(len(new-old) for old, new in zip(tables, expected[2]))
                        if not added:
                            break
                        for old, new in zip(tables, expected[2]):
                            old.update(new)
                    actual = tree_closure(width, boundary, shape)
                    self.assertEqual(actual['status'], 'complete')
                    self.assertEqual(actual['tables'], tables)
                    self.assertEqual((actual['states'], actual['terminal_states']), expected[:2])

    def test_full_boundary_retains_the_exact_orbit(self):
        for width in range(1, 9):
            result = tree_closure(width, width)
            root = (width,)+(0,)*(width-1)
            orbit, state = [], root
            while not orbit or state != root:
                orbit.append(state)
                state = inverse_sweep(state)
            self.assertEqual(result['states'], len(orbit))
            self.assertEqual(result['terminal_states'], sum(x[-1] == 1 for x in orbit))

    def test_caps_and_threshold_are_explicit(self):
        tree = interval_tree(6)
        tables = tables_for(states(6), tree, 0)
        with self.assertRaises(TreeProjectionLimit):
            tree_projection(tree, 0, tables, work_cap=1)
        self.assertEqual(tree_closure(8, work_cap=1)['status'], 'incomplete')
        self.assertEqual(tree_closure(8, round_cap=1)['status'], 'incomplete')
        result = tree_closure(8, stop_above=30)
        self.assertEqual(result['status'], 'domain_threshold')
        self.assertGreater(result['states'], 30)

    def test_invalid_trees_and_features(self):
        with self.assertRaises(ValueError):
            validate_tree((Node(0, 1), Node(1, 2), Node(0, 2, 0, 0)))
        with self.assertRaises(ValueError):
            interval_tree(3, 'unknown')
        with self.assertRaises(ValueError):
            tree_closure(3, -1)
        tree = interval_tree(2)
        with self.assertRaises(ValueError):
            tree_projection(tree, 1, [{(2,)}, {(0,)}, {(2, 0, (), ())}])


if __name__ == '__main__':
    unittest.main()
