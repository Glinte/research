import unittest

from pair_marginal_obstruction import initial_history
from sixteen_section import is_catalan
from snaperz import sweep
from cubic_boolean_invariants import root_patterns
from sparse_pair_obstruction import augmented, certificate, pair_phase


class SparsePairObstructionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cert = certificate()

    def test_base_certificate_covers_all_pairs_including_repeated_residues(self):
        cert = self.cert
        self.assertEqual(len(cert['pair_matches']), 136)
        labels = augmented(cert['seed'])
        for a, b, t in cert['pair_matches']:
            positive = augmented(cert['canonical_history'][t])
            self.assertEqual((labels[a], labels[b]), (positive[a], positive[b]))

    def test_literal_large_canonical_prefix_is_the_synchronous_block_lift(self):
        cert = self.cert
        for q in (1, 2, 3, 7):
            actual = initial_history(16*q, cert['canonical_history_horizon'])
            self.assertEqual(actual, [tuple(x)*q for x in cert['canonical_history']])

    def test_every_augmented_pair_at_multiple_widths_has_a_positive_phase(self):
        cert = self.cert
        phases = {(a,b): t for a,b,t in cert['pair_matches']}
        for q in (2, 3, 7, 17):
            width = 16*q
            target = augmented(tuple(cert['seed'])*q)
            positives = [augmented(tuple(x)*q) for x in cert['canonical_history']]
            for first in range(width):
                for second in range(first, width):
                    phase = phases[tuple(sorted((first % 16, second % 16)))]
                    self.assertEqual((target[first], target[second]),
                                     (positives[phase][first], positives[phase][second]))
            self.assertEqual(pair_phase(cert, width, 1, width-2), phases[1,14])

    def test_lifted_cycle_is_foreign_and_never_erases(self):
        cert = self.cert
        for q in (1, 2, 5, 17):
            width = 16*q
            state = tuple(cert['seed'])*q
            for t in range(cert['quiet_period']):
                self.assertTrue(is_catalan(state))
                self.assertTrue(root_patterns(state))
                self.assertLess(state[0], width)
                self.assertEqual(state[-1], 0)
                expected = cert['quiet_cycle'][(cert['seed_phase']+t) % cert['quiet_period']]
                self.assertEqual(state, tuple(expected)*q)
                state = sweep(state)
            self.assertEqual(state, tuple(cert['seed'])*q)


if __name__ == '__main__':
    unittest.main()
