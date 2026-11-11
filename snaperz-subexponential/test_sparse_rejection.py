from itertools import combinations, product
import random
import unittest

from sparse_rejection import matching_masks, minimum_rejection


def labels(state, augmented):
    mass, result = 0, []
    for value in state:
        mass += value
        result.append((value, mass) if augmented else value)
    return result


class SparseRejectionTests(unittest.TestCase):
    def test_minimum_matches_exhaustive_scopes_and_positive_words(self):
        rng = random.Random(49903)
        for n in range(1, 7):
            universe = list(product(range(2), repeat=n))
            for _ in range(10):
                positives = rng.sample(universe, rng.randint(1, len(universe)))
                target = rng.choice(universe)
                for augmented in (False, True):
                    encoded = matching_masks(positives, target, augmented)
                    result = minimum_rejection(encoded)
                    if target in positives:
                        self.assertEqual(result['status'], 'positive')
                        self.assertEqual(positives[result['matching_phase']], target)
                        continue
                    ys = list(map(lambda x: labels(x, augmented), positives))
                    z = labels(target, augmented)
                    expected = next(k for k in range(1, n+1)
                                    if any(all(any(y[i] != z[i] for i in scope) for y in ys)
                                           for scope in combinations(range(n), k)))
                    self.assertEqual(result['minimum_arity'], expected)
                    self.assertTrue(all(any(y[i] != z[i] for i in result['scope']) for y in ys))
                    self.assertEqual(len(result['completed_cover_certificates']), expected-1)

    def test_caps_do_not_claim_a_minimum(self):
        encoded = matching_masks([(1,0,0),(0,1,0),(0,0,1)], (0,0,0))
        self.assertEqual(minimum_rejection(encoded)['minimum_arity'], 3)
        capped = minimum_rejection(encoded, scope_cap=3)
        self.assertEqual(capped['status'], 'scope_cap')
        self.assertEqual(capped['minimum_arity_lower_bound'], 2)
        limited = minimum_rejection(encoded, max_arity=2)
        self.assertEqual(limited['status'], 'no_rejection_through_arity')
        self.assertEqual(limited['minimum_arity_lower_bound'], 3)
        with self.assertRaises(ValueError):
            minimum_rejection(encoded, scope_cap=0)
        with self.assertRaises(ValueError):
            matching_masks([], (1,))


if __name__ == '__main__':
    unittest.main()
