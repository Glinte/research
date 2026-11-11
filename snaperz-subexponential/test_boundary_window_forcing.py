import unittest

from boundary_window_forcing import (autonomous_congruence, boundary_forcing_pair,
                                     membership_obstruction)
from canonical_membership import suspension_size
from sixteen_section import is_catalan
from snaperz import catalan_number, states, sweep
from suffix_factor_obstruction import suffixes
from template_synthesis import prefix_color


class BoundaryWindowTests(unittest.TestCase):
    def test_forcing_identity_and_surplus_closure(self):
        for prefix in [(), (1,), (2,), (1, 1), (3, 0), (2, 2, 0), (4, 0, 0)]:
            surplus = sum(prefix)-len(prefix)
            original = max(3, surplus+2)
            for ignored in (0, 1, 3):
                for r in range(1, 5):
                    for tail in suffixes(r):
                        if sum(tail) == r:
                            continue
                        pair = boundary_forcing_pair(prefix, tail, original+ignored, original)
                        a, b = pair['first'], pair['second']
                        self.assertTrue(is_catalan(a) and is_catalan(b))
                        aa, bb = sweep(a), sweep(b)
                        k = len(prefix)
                        self.assertEqual(aa[:k], bb[:k])
                        self.assertEqual(aa[-r:], bb[-r:])
                        self.assertEqual(aa[-r:], sweep(pair['raised_tail']))
                        self.assertLessEqual(sum(aa[:k])-k, original-2)

    def test_finite_factor_saturation(self):
        for n in range(5, 9):
            domain = list(states(n))
            index = {x: i for i, x in enumerate(domain)}
            successor = [index[sweep(x)] for x in domain]
            for k in range(1, n-3):
                labels, work = autonomous_congruence(domain, successor, k, n-k-3)
                by_prefix = {}
                for i, state in enumerate(domain):
                    prefix = state[:k]
                    if sum(prefix)-k <= 1:
                        if prefix in by_prefix:
                            self.assertEqual(by_prefix[prefix], labels[i])
                        by_prefix[prefix] = labels[i]
                self.assertLessEqual(work['successful_unions'], len(domain)-1)

    def test_all_width_cardinality_certificates(self):
        thresholds = [6, 9, 9, 9, 13, 17, 17, 17, 17, 18, 23]
        for k, threshold in enumerate(thresholds, 1):
            certificate = membership_obstruction(k)
            self.assertEqual(certificate['all_widths_from'], threshold)
            for n in (threshold, threshold+1, 100, 1000):
                self.assertGreater(catalan_number(n-k), suspension_size(n, certificate['removed']))
        self.assertIsNone(membership_obstruction(12))

    def test_factor_algorithm_preserves_lossless_and_known_color_controls(self):
        domain = list(states(7))
        index = {x: i for i, x in enumerate(domain)}
        successor = [index[sweep(x)] for x in domain]
        _, full = autonomous_congruence(domain, successor, 7, 0)
        self.assertEqual(full['factor_states'], len(domain))
        _, empty = autonomous_congruence(domain, successor, 0, 0)
        self.assertEqual(empty['factor_states'], 1)
        labels, colors = autonomous_congruence(domain, successor, 3, 0)
        self.assertEqual(colors['factor_states'], 2)
        observed = {}
        for state, label in zip(domain, labels):
            color = prefix_color(state[:3])
            if color in observed:
                self.assertEqual(observed[color], label)
            observed[color] = label
        self.assertNotEqual(observed[0], observed[1])

    def test_bad_pair_inputs_are_rejected(self):
        for prefix, tail, hidden in [((1,), (0,), 2), ((4,), (0,), 3),
                                     ((1,), (1,), 3), ((0,), (0,), 3)]:
            with self.assertRaises(ValueError):
                boundary_forcing_pair(prefix, tail, hidden)


if __name__ == '__main__':
    unittest.main()
