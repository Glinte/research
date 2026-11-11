import random
import unittest

from snaperz import states, sweep
from window_hull_span import Hull, HullLimit, minimum_span
from window_hull_span_audit import streaming_erasure
from eroding_prefix import ErasureClassifier


class WindowHullTests(unittest.TestCase):
    def test_counts_and_witnesses_match_full_catalan_enumeration(self):
        rng = random.Random(38291)
        for n in range(1, 8):
            domain = list(states(n))
            for _ in range(4):
                positives = rng.sample(domain, rng.randint(1, len(domain)))
                for w in range(1, n+1):
                    tables = [{x[i:i+w] for x in positives} for i in range(n-w+1)]
                    accepted = {x for x in domain if all(x[i:i+w] in table
                                for i, table in enumerate(tables))}
                    result = Hull(positives, w).count()
                    self.assertEqual(result['states'], len(accepted))
                    self.assertEqual(result['terminal_states'], sum(x[-1] for x in accepted))
                    foreign = accepted-set(positives)
                    witness = Hull(positives, w).foreign_word()
                    if foreign:
                        self.assertIn(witness, foreign)
                    else:
                        self.assertIsNone(witness)

    def test_minimum_and_large_false_positive(self):
        n = 13
        root = x = (n,)+(0,)*(n-1)
        orbit = []
        while not orbit or x != root:
            orbit.append(x)
            x = sweep(x)
        result = minimum_span(orbit)
        self.assertEqual(result['minimum_span'], 11)
        self.assertEqual(result['profiles'][10]['states'], 130)
        self.assertEqual(result['witness'], (8,1,0,0,0,0,0,0,0,2,0,1,1))

    def test_tuple_storage_beyond_byte_width(self):
        positive = (256,)+(0,)*255
        result = Hull([positive], 256).count()
        self.assertEqual((result['states'], result['terminal_states']), (1, 0))

    def test_constant_space_erasure_matches_full_graph_classifier(self):
        classifier = ErasureClassifier()
        for n in range(1, 8):
            for x in states(n):
                result = streaming_erasure(x, 2000)
                self.assertEqual((result['core'], result['time_to_empty']), classifier.classify(x))
        self.assertEqual(streaming_erasure((3,0,0), 1)['status'], 'cap')

    def test_caps_and_invalid_inputs_do_not_claim_exactness(self):
        with self.assertRaises(HullLimit):
            minimum_span([(3,0,0), (1,1,1)], work_cap=1)
        for positives in ([], [(0,2)], [(2,0), (2,0)], [(True,)], [(3,0)], [(1,), (2,0)]):
            with self.assertRaises(ValueError):
                Hull(positives, 1)
        with self.assertRaises(ValueError):
            Hull([(1,)], 0)


if __name__ == '__main__':
    unittest.main()
