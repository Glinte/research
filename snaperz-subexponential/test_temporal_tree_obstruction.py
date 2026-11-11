from itertools import product
import unittest

from hierarchical_filter_obstruction import block_tree
from hierarchical_mass_filters import features, interval_tree
from pair_marginal_obstruction import initial_history
from temporal_tree_filters import history_features
from temporal_tree_obstruction import certificates


class TemporalTreeObstructionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cert = certificates()

    def test_every_base_node_matches_one_complete_canonical_history(self):
        quiet, history = self.cert['quiet_cycle'], initial_history(16, 178)
        tree = interval_tree(16)
        for row in self.cert['cases']:
            b, h = row['boundary'], row['horizon']
            actual = history_features(quiet[row['seed_phase']], tree, b, h)
            for i, phase in enumerate(row['node_match_phases']):
                self.assertGreaterEqual(phase, h)
                self.assertLessEqual(phase, 178)
                self.assertEqual(actual[i], history_features(history[phase], tree, b, h)[i])
            group = row['common_boundary_history_phases']
            signatures = {tuple((quiet[(j-t)%34][:b], quiet[(j-t)%34][-b:] if b else ())
                                for t in range(h+1)) for j in group}
            self.assertEqual(len(signatures), 1)

    def test_lifted_seed_and_independent_boundary_history_products(self):
        quiet, history = self.cert['quiet_cycle'], initial_history(16, 178)
        for blocks in (2, 3):
            tree = block_tree(blocks)
            for row in self.cert['cases']:
                b, h = row['boundary'], row['horizon']
                seed_features = history_features(quiet[row['seed_phase']]*blocks, tree, b, h)
                canonical_features = [features(x*blocks, tree, b) for x in history]
                for i, node in enumerate(tree):
                    # A complete prefix table is small enough for this audit.
                    allowed = {tuple(canonical_features[s-t][i] for t in range(h+1))
                               for s in range(h, 179)}
                    self.assertIn(seed_features[i], allowed)
                uniform = [set(words) for words in zip(*(
                    history_features(x*blocks, tree, b, h) for x in quiet))]
                group = row['common_boundary_history_phases']
                selected = list(dict.fromkeys((group[0], group[-1])))
                for phases in product(selected, repeat=blocks):
                    state = sum((quiet[j] for j in phases), ())
                    self.assertTrue(all(word in table for word, table in
                                        zip(history_features(state, tree, b, h), uniform)))

    def test_exponential_thirteen_step_case(self):
        row = next(r for r in self.cert['cases'] if (r['boundary'], r['horizon']) == (1, 13))
        self.assertEqual(row['common_boundary_history_phases'], [8, 22])
        self.assertEqual(row['independent_choices_per_block'], 2)


if __name__ == '__main__':
    unittest.main()
