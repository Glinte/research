import random
import unittest

from snaperz import states, sweep
from temporal_window_filters import temporal_closure, temporal_projection
from window_support_closure import ProjectionLimit, invariant_closure, sweep_projection


def literal_projection(n, w, h, tables):
    accepted, future = [], [set() for _ in tables]
    for x in states(n):
        y = x
        for _ in range(h+1):
            if any(y[i:i+w] not in table for i, table in enumerate(tables)):
                break
            y = sweep(y)
        else:
            accepted.append(x)
            for i, table in enumerate(future):
                table.add(y[i:i+w])
    return accepted, future


class TemporalFilterTests(unittest.TestCase):
    def test_every_projection_matches_literal_chained_filters(self):
        rng = random.Random(5311)
        for n in range(1, 8):
            xs = list(states(n))
            for w in range(1, min(n, 4)+1):
                for h in (0, 1, 2, 4):
                    for _ in range(4):
                        sample = rng.sample(xs, rng.randrange(len(xs)+1))
                        tables = [{x[i:i+w] for x in sample} for i in range(n-w+1)]
                        accepted, future = literal_projection(n, w, h, tables)
                        result = temporal_projection(n, w, h, tables)
                        self.assertEqual(result['states'], len(accepted))
                        self.assertEqual(result['terminal_states'], sum(x[-1] for x in accepted))
                        self.assertEqual(result['future_tables'], future)

    def test_zero_horizon_reproduces_the_previous_constructor(self):
        for n in range(1, 9):
            for w in range(1, min(n, 4)+1):
                old = invariant_closure(n, w)
                new = temporal_closure(n, w, 0)
                self.assertEqual(new['tables'], old['tables'])
                self.assertEqual(new['states'], old['states'])
                self.assertEqual(new['terminal_states'], old['terminal_states'])

    def test_completed_domains_are_invariant_and_keep_the_root(self):
        for n in range(2, 9):
            for w, h in ((1, 2), (2, 1), (3, 2)):
                if w > n:
                    continue
                result = temporal_closure(n, w, h)
                domain, _ = literal_projection(n, w, h, result['tables'])
                self.assertIn((n,)+(0,)*(n-1), domain)
                self.assertEqual({sweep(x) for x in domain}, set(domain))
                self.assertEqual(len(domain), result['states'])

    def test_more_checks_can_strictly_improve_a_noninvariant_filter(self):
        n, w = 8, 2
        x, orbit = (n,)+(0,)*(n-1), []
        while not orbit or x != orbit[0]:
            orbit.append(x)
            x = sweep(x)
        tables = [{x[i:i+w] for x in orbit} for i in range(n-w+1)]
        sizes = [temporal_projection(n, w, h, tables)['states'] for h in range(5)]
        self.assertEqual(sizes, sorted(sizes, reverse=True))
        self.assertLess(sizes[-1], sizes[0])
        self.assertGreaterEqual(sizes[-1], len(orbit))

    def test_limits_and_late_rejection_do_not_create_false_certificates(self):
        self.assertEqual(temporal_closure(8, 2, 2, edge_cap=5)['status'], 'incomplete')
        self.assertEqual(temporal_closure(8, 2, 2, round_cap=1)['status'], 'incomplete')
        with self.assertRaises(ValueError):
            temporal_closure(8, 2, -1)


if __name__ == '__main__':
    unittest.main()
