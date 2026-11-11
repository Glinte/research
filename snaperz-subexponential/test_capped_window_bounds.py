from collections import Counter
from copy import deepcopy
import unittest

from capped_window_audit import verify_color_graph
from capped_window_bounds import (color_dag, first_cap_exit, window_bound,
                                  window_certificate)
from scalar_counter import _advance
from snaperz import states


class CappedWindowTests(unittest.TestCase):
    def test_both_local_rank_certificates_and_corruption_detection(self):
        for joint, expected in ((False, (944, 981, 15)), (True, (15, 16, 5))):
            record = color_dag(joint=joint)
            verified = verify_color_graph(record, Counter())
            self.assertEqual(tuple(verified[k] for k in ('vertices', 'edges', 'bound')), expected)
            bad = deepcopy(record)
            bad['rank'] = (1,)*len(record['vertices'])
            with self.assertRaises(AssertionError):
                verify_color_graph(bad, Counter())
            bad = deepcopy(record)
            index = next(i for i, row in enumerate(bad['rows']) if row)
            rows = list(bad['rows'])
            rows[index] = ()
            bad['rows'] = tuple(rows)
            with self.assertRaises(AssertionError):
                verify_color_graph(bad, Counter())

    def test_comparison_is_monotone_for_unbounded_payload(self):
        record = window_certificate()
        self.assertEqual([window_bound(b) for b in range(1, 17)],
                         [1,3,5,11,13,25,27,29,31,127,129,229,231,462,464,466])
        for row in record['affine']:
            self.assertTrue(all(k >= 0 for k, _ in row))
            for payload in (1, 2, 17, 10**100):
                self.assertTrue(all(k*payload+b >= k+b for k, b in row))

    def test_short_exit_endpoints_clocks_and_observations(self):
        for width in range(1, 5):
            for tail in states(width):
                root = (1,)*16+tail
                for cap in (1, 3, 4, 8, 16):
                    state, elapsed, visits = list(root), 0, 0
                    while max(state) <= cap:
                        self.assertLess(elapsed, window_bound(cap))
                        visits += state[-1]
                        _advance(state)
                        elapsed += 1
                    work = {}
                    got = first_cap_exit(root, cap, work)
                    self.assertEqual(got['endpoint'], tuple(state))
                    self.assertEqual((got['elapsed'], got['terminal_visits'], got['terminal_parity']),
                                     (elapsed, visits, visits % 2))
                    self.assertEqual(work.get('literal_sweeps', 0), elapsed)

    def test_high_initial_state_empty_interval_and_foreign_scope(self):
        root = (17,)+(0,)*16
        got = first_cap_exit(root, 16)
        self.assertEqual(got['elapsed'], 0)
        self.assertEqual(got['endpoint'], root)
        # A bounded-three shield is Catalan but outside I_16.
        from bounded_three import shield_block
        with self.assertRaises(ValueError):
            first_cap_exit(shield_block(20), 3)
        # Even an erodible capped cycle can be outside the suspension.
        foreign = (1,1,2,0,2,0,3,2,0,0,2,0,0,3,0,0,1,1,1,1)
        with self.assertRaises(ValueError):
            first_cap_exit(foreign, 4)

    def test_invalid_inputs(self):
        for cap in (0, 17, True, 2.5):
            with self.assertRaises(ValueError):
                window_bound(cap)
        for state in ((1,)*16, (0, 2)+(1,)*15, (True,)+(1,)*16):
            with self.assertRaises(ValueError):
                first_cap_exit(state, 3)


if __name__ == '__main__':
    unittest.main()
