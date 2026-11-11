from itertools import product
from random import Random
import unittest

from hierarchical_filter_obstruction import block_tree, certificate, lifted_mass_match
from hierarchical_mass_filters import features
from pair_marginal_obstruction import initial_history
from snaperz import sweep


class HierarchicalObstructionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cert = certificate()

    def test_all_prefix_triple_certificates(self):
        cert = self.cert
        self.assertEqual(len(cert['prefix_triple_match_phases']), 4096)
        history = initial_history(16, 178)
        source = cert['quiet_cycle'][cert['mass_seed_phase']]
        for index, (a, b, c) in enumerate(product(range(16), repeat=3)):
            target = history[cert['prefix_triple_match_phases'][index]]
            self.assertEqual((sum(source[:b])-sum(source[:a]), sum(source[:c])-sum(source[:a])),
                             (sum(target[:b])-sum(target[:a]), sum(target[:c])-sum(target[:a])))

    def test_lifted_mass_queries_and_literal_initial_history(self):
        rng = Random(812117)
        for blocks in (1, 2, 3, 7, 16):
            state = (1,)*(16*blocks)
            small = initial_history(16, 178)
            for t in range(179):
                self.assertEqual(state, small[t]*blocks)
                if t < 178:
                    state = sweep(state)
            for _ in range(100):
                a, b, c = sorted(rng.randrange(16*blocks+1) for _ in range(3))
                lifted_mass_match(self.cert, blocks, a, b, c)

    def test_hierarchical_seed_and_invariant_product_family(self):
        quiet = self.cert['quiet_cycle']
        history = initial_history(16, 178)
        for blocks in (1, 2, 3, 8):
            tree = block_tree(blocks)
            for row in self.cert['hierarchical_certificates']:
                b = row['boundary']
                allowed = [set(rows) for rows in zip(*(features(x*blocks, tree, b) for x in history))]
                seed = quiet[row['seed_phase']]*blocks
                self.assertTrue(all(v in table for v, table in zip(features(seed, tree, b), allowed)))
                # Invariance forces every uniform quiet phase, then tree
                # recombination admits every selected independent phase word.
                forced = [set(rows) for rows in zip(*(features(x*blocks, tree, b) for x in quiet))]
                group = row['common_boundary_phases']
                choices = product(group, repeat=blocks) if blocks <= 2 else [
                    tuple(group[i % len(group)] for i in range(blocks)),
                    tuple(group[-1-i % len(group)] for i in range(blocks))]
                for phases in choices:
                    state = sum((quiet[t] for t in phases), ())
                    self.assertTrue(all(v in table for v, table in zip(features(state, tree, b), forced)))
                    for t in range(34):
                        self.assertEqual(state[-1], 0)
                        state = sweep(state)
                    self.assertEqual(state, sum((quiet[t] for t in phases), ()))
        self.assertEqual([r['independent_choices_per_block'] for r in self.cert['hierarchical_certificates']],
                         [34, 8, 4, 4, 2, 2])


if __name__ == '__main__':
    unittest.main()
