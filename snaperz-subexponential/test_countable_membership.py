import random
import unittest

from countable_membership import (Box, count_box, count_tree, invariant_tree, predict,
                                  root_color_tree)
from snaperz import catalan_number, states, sweep


def random_tree(rng, depth):
    features = [['width', 0]]+[[kind, k] for kind in ('left', 'right') for k in range(8)]
    features += [[kind, k] for kind in ('prefix', 'suffix') for k in range(1, 9)]
    nodes = []

    def branch(remaining):
        index = len(nodes)
        nodes.append({})
        if not remaining:
            nodes[index] = {'label': rng.randrange(2)}
        else:
            feature, threshold = rng.randrange(len(features)), rng.randrange(-1, 7)
            left, right = branch(remaining-1), branch(remaining-1)
            nodes[index] = dict(feature=feature, threshold=threshold, left=left, right=right)
        return index

    branch(depth)
    return dict(features=features, nodes=nodes)


class CountableMembershipTests(unittest.TestCase):
    def test_full_domain_and_terminal_section(self):
        for n in range(1, 31):
            result = count_box(Box.catalan(n))
            self.assertEqual(result['states'], catalan_number(n))
            self.assertEqual(result['terminal_one_states'], catalan_number(n-1))

    def test_counts_and_invariance_against_complete_domains(self):
        rng = random.Random(20261107)
        trees = [random_tree(rng, 4) for _ in range(30)]
        for n in range(1, 8):
            domain = list(states(n))
            for tree in trees:
                accepted = [x for x in domain if predict(tree, x)]
                result = count_tree(tree, n)
                self.assertEqual(result['states'], len(accepted))
                self.assertEqual(result['terminal_one_states'], sum(x[-1] for x in accepted))
                escaped = sum(not predict(tree, sweep(x)) for x in accepted)
                certificate = invariant_tree(tree, n)
                self.assertEqual(certificate['escaping_states'], escaped)
                self.assertEqual(certificate['status'], 'not_invariant' if escaped else 'invariant')

    def test_budget_is_not_a_certificate(self):
        tree = {'features': [], 'nodes': [{'label': 1}]}
        self.assertEqual(invariant_tree(tree, 6, transition_limit=1)['status'], 'undecided')

    def test_known_invariant_positive_control(self):
        tree = root_color_tree()
        for n in range(3, 31):
            self.assertEqual(count_tree(tree, n)['states'], catalan_number(n-1)+3*catalan_number(n-2))
        for n in range(3, 13):
            self.assertEqual(invariant_tree(tree, n)['status'], 'invariant')


if __name__ == '__main__':
    unittest.main()
