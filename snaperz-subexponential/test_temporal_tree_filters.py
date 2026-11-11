from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from hierarchical_mass_filters import interval_tree, tree_projection
from temporal_tree_filters import (
    TemporalTreeLimit, cone_history, history_features, temporal_closure, temporal_projection,
)
from snaperz import states


def summary(word, keep):
    mass = 0
    deficit = 0
    for j, value in enumerate(word, 1):
        mass += value
        deficit = max(deficit, j-mass)
    return mass, deficit, tuple(word[:keep]), tuple(word[-keep:])


def tables_for(words, tree, boundary, horizon):
    tables = [set() for _ in tree]
    for word in words:
        for table, row in zip(tables, history_features(word, tree, boundary, horizon)):
            table.add(row)
    return tables


def brute(width, tree, boundary, horizon, tables):
    accepted = [x for x in states(width) if all(row in table for row, table in
                zip(history_features(x, tree, boundary, horizon), tables))]
    return (len(accepted), sum(x[-1] == 1 for x in accepted),
            tables_for([inverse_sweep(x) for x in accepted], tree, boundary, horizon))


class TemporalTreeTests(unittest.TestCase):
    def test_cut_cones_match_literal_histories(self):
        for n in range(1, 7):
            for shape in ('balanced', 'left', 'right'):
                tree = interval_tree(n, shape)
                for x in states(n):
                    for b, h in ((0, 1), (1, 2), (2, 3)):
                        expected = history_features(x, tree, b, h)
                        for index, node in enumerate(tree):
                            if node.length == 1:
                                left, right = summary(x[node.lo:node.hi], b+h), None
                            else:
                                mid = tree[node.left].hi
                                left = summary(x[node.lo:mid], b+h)
                                right = summary(x[mid:node.hi], b+h)
                            actual = cone_history(tree, index, b, h, left, right,
                                                  x[max(0, node.lo-h):node.lo],
                                                  x[node.hi:node.hi+h])
                            self.assertEqual(actual, expected[index])

    def test_arbitrary_supplied_tables_against_full_domain(self):
        rng = Random(441201)
        for n in range(1, 6):
            domain = list(states(n))
            for shape in ('balanced', 'left', 'right'):
                tree = interval_tree(n, shape)
                for b, h in ((0, 0), (0, 1), (0, 2), (1, 1)):
                    for _ in range(2):
                        seeds = rng.sample(domain, min(len(domain), rng.randrange(1, 8)))
                        tables = tables_for(seeds, tree, b, h)
                        result = temporal_projection(tree, b, h, tables)
                        self.assertEqual((result['states'], result['terminal_states'],
                                          result['image_tables']), brute(n, tree, b, h, tables))

    def test_full_domain_has_no_context_multiplicity(self):
        n, b, h = 6, 0, 2
        for shape in ('balanced', 'left', 'right'):
            tree = interval_tree(n, shape)
            tables = tables_for(states(n), tree, b, h)
            result = temporal_projection(tree, b, h, tables)
            self.assertEqual(result['states'], 132)
            self.assertEqual(result['terminal_states'], 42)
            self.assertEqual(result['image_tables'], tables)
            # These guesses combine individually realizable ancestor
            # strips. Rejecting their excess mass loses no full state.
            self.assertGreater(result['mass_context_rejections'], 0)

    def test_zero_horizon_matches_static_projection(self):
        n, b = 7, 1
        tree = interval_tree(n)
        tables = tables_for(list(states(n))[::19], tree, b, 0)
        old = tree_projection(tree, b, [{word[0] for word in table} for table in tables])
        new = temporal_projection(tree, b, 0, tables)
        self.assertEqual((new['states'], new['terminal_states']),
                         (old['states'], old['terminal_states']))
        self.assertEqual([{word[0] for word in table} for table in new['image_tables']],
                         old['image_tables'])

    def test_closure_is_the_literal_least_invariant_domain(self):
        for n in range(1, 6):
            tree = interval_tree(n)
            for b, h in ((0, 1), (0, 2), (1, 1)):
                tables = tables_for([(n,)+(0,)*(n-1)], tree, b, h)
                while True:
                    expected = brute(n, tree, b, h, tables)
                    added = sum(len(new-old) for old, new in zip(tables, expected[2]))
                    if not added:
                        break
                    for old, new in zip(tables, expected[2]):
                        old.update(new)
                result = temporal_closure(n, b, h)
                self.assertEqual(result['status'], 'complete')
                self.assertEqual(result['tables'], tables)
                self.assertEqual((result['states'], result['terminal_states']), expected[:2])

    def test_rejected_root_removes_all_image_tags(self):
        tree = interval_tree(5)
        tables = tables_for(states(5), tree, 0, 1)
        tables[-1] = set()
        result = temporal_projection(tree, 0, 1, tables)
        self.assertEqual(result['states'], 0)
        self.assertTrue(all(not table for table in result['image_tables']))

    def test_caps_thresholds_and_invalid_history(self):
        tree = interval_tree(5)
        tables = tables_for(states(5), tree, 0, 1)
        with self.assertRaises(TemporalTreeLimit):
            temporal_projection(tree, 0, 1, tables, work_cap=1)
        self.assertEqual(temporal_closure(5, 0, 1, work_cap=1)['status'], 'incomplete')
        self.assertEqual(temporal_closure(5, 0, 1, round_cap=1)['status'], 'incomplete')
        result = temporal_closure(6, 0, 1, stop_above=14)
        self.assertEqual(result['status'], 'domain_threshold')
        with self.assertRaises(ValueError):
            temporal_projection(tree, 0, 0, tables)
        with self.assertRaises(ValueError):
            temporal_closure(4, 0, -1)


if __name__ == '__main__':
    unittest.main()
