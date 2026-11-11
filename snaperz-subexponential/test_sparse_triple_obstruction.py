import unittest
from itertools import combinations_with_replacement

from canonical_membership import normalize_to_section
from cubic_boolean_invariants import root_patterns
from snaperz import states, sweep
from sparse_pair_obstruction import augmented
from sparse_triple_obstruction import SEED, certificate, triple_hull, triple_phase


class SparseTripleObstructionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cert = certificate()

    def test_all_base_triples_match(self):
        cert = self.cert
        self.assertEqual(len(cert['triple_matches']),816)
        self.assertEqual(cert['maximum_matching_phase'],432)
        target = augmented(SEED)
        history = list(map(augmented,cert['canonical_history']))
        for a,b,c,t in cert['triple_matches']:
            for i in (a,b,c):
                self.assertEqual(target[i],history[t][i])

    def test_literal_repetition_lifts_every_triple(self):
        cert = self.cert
        lookup = {(a,b,c):t for a,b,c,t in cert['triple_matches']}
        for q in (1,2,3,7):
            n = 16*q
            state = (1,)*n
            histories = []
            for t,base in enumerate(cert['canonical_history']):
                self.assertEqual(state,tuple(base)*q)
                histories.append(augmented(state))
                if t<cert['canonical_history_horizon']:
                    state = sweep(state)
            target = augmented(SEED*q)
            for scope in combinations_with_replacement(range(n),3):
                phase = lookup[tuple(sorted(i%16 for i in scope))]
                self.assertTrue(all(target[i]==histories[phase][i] for i in scope))
        self.assertGreaterEqual(triple_phase(cert,32,(1,17)),0)
        with self.assertRaises(ValueError):
            triple_phase(cert,31,(0,1,2))

    def test_repeated_quiet_cycles_never_reach_the_root(self):
        for q in (1,2,3,7,17):
            state = SEED*q
            for base in self.cert['quiet_cycle']:
                self.assertEqual(state,tuple(base)*q)
                self.assertEqual(state[-1],0)
                self.assertLessEqual(state[0],12)
                self.assertTrue(root_patterns(state))
                state = sweep(state)
            self.assertEqual(state,SEED*q)
            if q>1:
                self.assertEqual(normalize_to_section(state)['status'],'outside_suspension')

    def test_search_is_exact_on_small_supplied_relations_and_capped_honestly(self):
        for n in range(1,5):
            words = list(states(n))
            for positives in (words,words[::2]):
                result = triple_hull(positives)
                expected = []
                labels = list(map(augmented,positives))
                for x in words:
                    z = augmented(x)
                    if all(any(all(y[i]==z[i] for i in scope) for y in labels)
                           for scope in combinations_with_replacement(range(n),3)):
                        expected.append(x)
                self.assertEqual(result['status'],'complete')
                self.assertEqual(set(result['states']),set(expected))
        capped = triple_hull(self.cert['canonical_history'],node_cap=1)
        self.assertEqual(capped['status'],'incomplete')

    def test_discovery_finds_the_seed_without_a_full_catalan_scan(self):
        result = triple_hull(self.cert['canonical_history'])
        self.assertEqual(result['status'],'complete')
        self.assertEqual(len(result['states']),440)
        self.assertEqual(result['work']['nodes'],3214)
        self.assertIn(SEED,result['states'])


if __name__=='__main__':
    unittest.main()
