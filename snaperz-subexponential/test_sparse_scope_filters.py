import random
import unittest

from arithmetic_return_family import inverse_sweep
from snaperz import catalan_number, states, sweep
from sparse_scope_filters import (
    ScopeLimit, prepare_layout, scope_closure, scope_features,
    scope_projection, standard_layout,
)


def tables_for(words, scopes, include_prefix_mass=False):
    tables = [set() for _ in scopes]
    for word in words:
        for table, row in zip(tables, scope_features(word, scopes, include_prefix_mass)):
            table.add(row)
    return tables


def brute(layout, tables):
    accepted = [x for x in states(layout.width) if all(row in table for row, table in
                zip(scope_features(x, layout.scopes, layout.include_prefix_mass), tables))]
    return (len(accepted), sum(x[-1] for x in accepted),
            tables_for(map(inverse_sweep, accepted), layout.scopes, layout.include_prefix_mass))


class SparseScopeTests(unittest.TestCase):
    def test_independent_scope_tables_and_unrealizable_rows(self):
        rng = random.Random(238401)
        for with_mass in (False, True):
            layout = standard_layout(7, 'fan', with_mass)
            full = tables_for(states(7), layout.scopes, with_mass)
            for _ in range(8):
                tables = [set(rng.sample(sorted(table), rng.randint(1, len(table)))) for table in full]
                for scope, table in zip(layout.scopes, tables):
                    table.add(tuple((7,7) if with_mass else 7 for _ in scope))
                actual = scope_projection(layout, tables)
                self.assertEqual((actual['states'], actual['terminal_states'], actual['image_tables']),
                                 brute(layout, tables))

    def test_nontrivial_branched_separator_join_matches_literal_domain(self):
        rng = random.Random(928002)
        domain = list(states(10))
        for with_mass in (False, True):
            layout = standard_layout(10, 'balanced', with_mass)
            self.assertTrue(any(len(children) > 1 for children in layout.children))
            tables = tables_for(rng.sample(domain, 23), layout.scopes, with_mass)
            actual = scope_projection(layout, tables)
            self.assertEqual((actual['states'], actual['terminal_states'], actual['image_tables']),
                             brute(layout, tables))

    def test_prefix_mass_features_have_exact_counts_and_local_inverse_updates(self):
        rng = random.Random(92881)
        for n in range(1, 8):
            domain = list(states(n))
            for shape in ('path', 'fan', 'mirror', 'balanced'):
                layout = standard_layout(n, shape, include_prefix_mass=True)
                for sample in (domain, rng.sample(domain, min(17, len(domain)))):
                    tables = tables_for(sample, layout.scopes, True)
                    result = scope_projection(layout, tables)
                    self.assertEqual((result['states'], result['terminal_states'],
                                      result['image_tables']), brute(layout, tables))
        layout = standard_layout(6, 'mirror', include_prefix_mass=True)
        result = scope_closure(layout)
        self.assertEqual(result['status'], 'complete')
        expected = brute(layout, result['tables'])
        self.assertEqual((result['states'], result['terminal_states']), expected[:2])
        self.assertEqual(result['tables'], expected[2])

    def test_supplied_tables_match_literal_counts_and_inverse_projection(self):
        rng = random.Random(729501)
        for n in range(1, 8):
            domain = list(states(n))
            for shape in ('path', 'fan', 'mirror', 'balanced'):
                layout = standard_layout(n, shape)
                for _ in range(3):
                    sample = rng.sample(domain, rng.randrange(len(domain)+1))
                    tables = tables_for(sample, layout.scopes)
                    result = scope_projection(layout, tables)
                    self.assertEqual((result['states'], result['terminal_states'],
                                      result['image_tables']), brute(layout, tables))

    def test_full_domain_has_one_prefix_mass_assignment_per_state(self):
        for n in range(1, 9):
            for shape in ('path', 'fan', 'mirror', 'balanced'):
                layout = standard_layout(n, shape)
                tables = tables_for(states(n), layout.scopes)
                result = scope_projection(layout, tables)
                self.assertEqual(result['states'], catalan_number(n))
                self.assertEqual(result['terminal_states'], catalan_number(n-1))
                self.assertEqual(result['image_tables'], tables)

    def test_unobserved_cells_and_empty_scope_family(self):
        for scopes in ((), ((1,4),), ((0,), (2,5))):
            layout = prepare_layout(6, scopes, (tuple(range(6)),), ())
            tables = tables_for(list(states(6))[::11], layout.scopes)
            result = scope_projection(layout, tables)
            self.assertEqual((result['states'], result['terminal_states'],
                              result['image_tables']), brute(layout, tables))

    def test_closure_is_literal_least_invariant_represented_domain(self):
        for n in range(1, 7):
            for shape in ('path', 'fan', 'mirror', 'balanced'):
                layout = standard_layout(n, shape)
                tables = tables_for([(n,)+(0,)*(n-1)], layout.scopes)
                while True:
                    count, terminal, image = brute(layout, tables)
                    if all(new <= old for old, new in zip(tables, image)):
                        break
                    for table, projected in zip(tables, image):
                        table.update(projected)
                result = scope_closure(layout)
                self.assertEqual(result['status'], 'complete')
                self.assertEqual((result['states'], result['terminal_states']), (count, terminal))
                self.assertEqual(result['tables'], tables)

    def test_full_scope_is_exact_but_requires_literal_table_growth(self):
        n = 6
        scope = tuple(range(n))
        layout = prepare_layout(n, (scope,), (scope,), ())
        result = scope_closure(layout)
        root = x = (n,)+(0,)*(n-1)
        orbit = set()
        while x not in orbit:
            orbit.add(x)
            x = sweep(x)
        self.assertEqual(result['tables'][0], orbit)
        self.assertEqual(len(result['rounds']), len(orbit))

    def test_neighbor_expansion_covers_every_inverse_scope(self):
        for n in range(1, 31):
            for shape in ('path', 'fan', 'mirror', 'balanced'):
                layout = standard_layout(n, shape)
                self.assertLessEqual(max(map(len, layout.bags)), 3*max(map(len, layout.base_bags)))
                for scope, owner in zip(layout.scopes, layout.image_owner):
                    needed = {j for i in scope for j in (i-1, i, i+1) if 0 <= j < n}
                    self.assertLessEqual(needed, set(layout.bags[owner]))

    def test_completion_thresholds_and_caps_do_not_assert_canonical_exactness(self):
        layout = standard_layout(7, 'path')
        result = scope_closure(layout)
        self.assertGreater(result['states'], 28)
        self.assertEqual(result['canonical_exactness'], 'requires_representation_on_supplied_scopes')
        self.assertEqual(scope_closure(layout, stop_above=28)['status'], 'domain_threshold')
        self.assertEqual(scope_closure(layout, round_cap=1)['status'], 'incomplete')
        self.assertEqual(scope_closure(layout, work_cap=1)['status'], 'incomplete')
        tables = tables_for([(7,0,0,0,0,0,0)], layout.scopes)
        with self.assertRaises(ScopeLimit):
            scope_projection(layout, tables, work_cap=1)

    def test_invalid_decompositions_and_tables_are_rejected(self):
        invalid = [
            (3, ((0,2),), ((0,1),(1,2)), ((0,1),)),
            (3, (), ((0,1),(1,2),(0,2)), ((0,1),(1,2))),
            (3, (), ((0,),(1,),(2,)), ((0,1),(1,2))),
            (2, (), ((0,1),(0,1)), ((0,0),)),
        ]
        for args in invalid:
            with self.assertRaises(ValueError):
                prepare_layout(*args)
        layout = standard_layout(3)
        with self.assertRaises(ValueError):
            scope_projection(layout, [{(-1,0,0)}])
        with self.assertRaises(ValueError):
            scope_closure(layout, work_cap=0)


if __name__ == '__main__':
    unittest.main()
