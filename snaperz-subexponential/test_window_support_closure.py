import random
import unittest

from snaperz import states, sweep
from window_support_closure import (
    ProjectionLimit, invariant_closure, root_tables, sweep_projection,
)


def literal_domain(width, window, tables):
    return [x for x in states(width)
            if all(x[i:i+window] in table for i, table in enumerate(tables))]


def literal_closure(width, window):
    tables = root_tables(width, window)
    rounds = []
    while True:
        domain = literal_domain(width, window, tables)
        new = [set(table) for table in tables]
        for x in domain:
            y = sweep(x)
            for i, table in enumerate(new):
                table.add(y[i:i+window])
        rounds.append((len(domain), sum(x[-1] for x in domain)))
        if new == tables:
            return domain, tables, rounds
        tables = new


class WindowSupportTests(unittest.TestCase):
    def test_projection_matches_literal_images_including_dead_prefixes(self):
        rng = random.Random(3017)
        for n in range(1, 8):
            xs = list(states(n))
            for w in range(1, min(n, 4)+1):
                for _ in range(8):
                    sample = rng.sample(xs, rng.randrange(0, len(xs)+1))
                    tables = [{x[i:i+w] for x in sample} for i in range(n-w+1)]
                    domain = literal_domain(n, w, tables)
                    expected = [{sweep(x)[i:i+w] for x in domain} for i in range(n-w+1)]
                    result = sweep_projection(n, w, tables)
                    self.assertEqual(result['states'], len(domain))
                    self.assertEqual(result['terminal_states'], sum(x[-1] for x in domain))
                    self.assertEqual(result['image_tables'], expected)

    def test_fixed_points_and_every_round_match_independent_enumeration(self):
        for n in range(1, 8):
            for w in range(1, min(n, 4)+1):
                domain, tables, rounds = literal_closure(n, w)
                result = invariant_closure(n, w)
                self.assertEqual(result['status'], 'complete')
                self.assertEqual(result['tables'], tables)
                self.assertEqual([(r['input_states'], r['input_terminal_states'])
                                  for r in result['rounds']], rounds)
                self.assertEqual({sweep(x) for x in domain}, set(domain))

    def test_full_window_is_an_exact_but_unaccelerated_control(self):
        for n in range(1, 8):
            result = invariant_closure(n, n)
            root = (n,)+(0,)*(n-1)
            orbit, x = set(), root
            while x not in orbit:
                orbit.add(x)
                x = sweep(x)
            self.assertEqual(result['tables'][0], orbit)
            self.assertEqual(result['states'], len(orbit))
            self.assertEqual(len(result['rounds']), len(orbit))

    def test_completion_does_not_claim_one_cycle(self):
        result = invariant_closure(7, 1)
        self.assertGreater(result['states'], 28)
        self.assertEqual(result['canonical_exactness'], 'requires_window_representability_promise')

    def test_caps_never_claim_a_closed_domain(self):
        self.assertEqual(invariant_closure(8, 2, round_cap=1)['status'], 'incomplete')
        self.assertEqual(invariant_closure(8, 2, edge_cap=5)['status'], 'incomplete')
        with self.assertRaises(ProjectionLimit):
            sweep_projection(8, 2, root_tables(8, 2), edge_cap=5)

    def test_threshold_can_disprove_a_size_bound_before_closure(self):
        result = invariant_closure(8, 1, stop_above=30)
        self.assertEqual(result['status'], 'domain_threshold')
        self.assertGreater(result['states'], 30)
        self.assertFalse(result['domain_is_closed'])
        self.assertLess(len(result['rounds']), len(invariant_closure(8, 1)['rounds']))


if __name__ == '__main__':
    unittest.main()
