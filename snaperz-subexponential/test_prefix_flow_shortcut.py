import copy
import unittest

from arithmetic_return_family import inverse_sweep
from canonical_period_bounds import elementary_lower, prefix_bounds
from eroding_prefix import ErasureClassifier
from prefix_flow_shortcut import (build_shortcut, root, shortcut_parameters,
                                 small_root_period, verify_shortcut)
from snaperz import reference_count, sweep


class PrefixFlowTests(unittest.TestCase):
    def test_inverse_root_prefix_is_independent_of_larger_width(self):
        for k in range(1, 20):
            u = root(k)
            for _ in range(k):
                u = inverse_sweep(u)
            for n in (k+1, k+2, 2*k+5):
                x = root(n)
                for _ in range(k):
                    x = inverse_sweep(x)
                self.assertEqual(x, u+(n-k,)+(0,)*(n-k-1))

    def test_certificates_against_literal_small_periods(self):
        for n in range(2, 11):
            actual = reference_count(n)['period']
            for k in range(1, n):
                cert = build_shortcut(n, k)
                verify_shortcut(cert)
                self.assertGreaterEqual(actual, cert['true_period_lower_bound'])
                if cert['certified_shorter_by_elementary_bound']:
                    self.assertLess(cert['abstract_walk_length'], actual)
                if k == n-1:
                    self.assertEqual(cert['abstract_walk_length'], actual)
                    self.assertEqual(cert['full_state_seams'], [])

    def test_complete_prefix_graph_obeys_the_constructed_upper_bound(self):
        for n in range(3, 14):
            for k in range(1, min(n, 6)):
                params = shortcut_parameters(n, k, small_root_period(k+1))
                result = prefix_bounds(n, k)
                self.assertEqual(result['status'], 'closed')
                self.assertLessEqual(result['abstract_shortest_return'],
                                     params['abstract_walk_length'])
                if k <= 2:
                    self.assertEqual(result['abstract_shortest_return'], n+(2 if k == 2 else 0))

    def test_large_width_failure_needs_no_large_width_period(self):
        for k in (1, 2, 3, 4, 8, 12, 16):
            period = small_root_period(k+1)
            n = max(k+2, period-k+2)
            cert = build_shortcut(n, k)
            self.assertTrue(cert['certified_shorter_by_elementary_bound'])
            self.assertEqual(cert['abstract_walk_length'], 2*n-3
                             if n == period-k+2 else n+period-k-1)
            self.assertGreater(verify_shortcut(cert)['full_state_seams'], 0)

    def test_two_hidden_cells_already_allow_a_shortcut(self):
        # The full period at width 13 is 129, but the 11-cell prefix
        # graph admits a return of length p_12+1=35.
        cert = build_shortcut(13, 11)
        verify_shortcut(cert)
        self.assertEqual(cert['abstract_walk_length'], 35)
        self.assertEqual(reference_count(13)['period'], 129)
        self.assertLess(prefix_bounds(13, 11)['abstract_shortest_return'], 129)

    def test_all_small_edge_witnesses_are_independently_erodible(self):
        classifier = ErasureClassifier()
        for n in range(3, 11):
            for k in range(1, n-1):
                cert = build_shortcut(n, k)
                for row in cert['edges']:
                    self.assertEqual(classifier.classify(row['before'])[0], 0)
                    self.assertEqual(classifier.classify(row['after'])[0], 0)

    def test_stronger_elementary_bound_and_corrupted_edge(self):
        for n in range(1, 31):
            self.assertLessEqual(elementary_lower(n), reference_count(n)['period'])
        self.assertEqual(elementary_lower(1000), 1998)
        cert = build_shortcut(8, 2)
        damaged = copy.deepcopy(cert)
        damaged['edges'][3]['after'] = root(8)
        with self.assertRaises(ValueError):
            verify_shortcut(damaged)
        with self.assertRaises(TimeoutError):
            small_root_period(16, 10)
        with self.assertRaises(ValueError):
            shortcut_parameters(5, 5, 13)


if __name__ == '__main__':
    unittest.main()
