import unittest

from arithmetic_return_family import inverse_sweep
from physical_power_rank import is_catalan
from snaperz import states, sweep
from suffix_factor_obstruction import (forcing_pair, recursive_pair, suffix_components,
                                       suffix_valid, suffixes)


class SuffixFactorTests(unittest.TestCase):
    def test_tail_domain_and_permutation(self):
        for k in range(8):
            words = list(suffixes(k))
            self.assertEqual(len(words), len(set(words)))
            self.assertTrue(all(suffix_valid(z) for z in words))
            self.assertEqual({sweep(z) for z in words}, set(words))
            self.assertTrue(all(inverse_sweep(sweep(z)) == z for z in words))

    def test_pair_constraints_and_catalan_completions(self):
        for k in range(1, 9):
            for z in suffixes(k):
                if sum(z) >= k:
                    continue
                x, y = forcing_pair(z)
                self.assertTrue(is_catalan(x) and is_catalan(y))
                self.assertEqual(sweep(x)[2:], sweep(y)[2:])
                self.assertEqual(x[2:], z)
                self.assertEqual(y[2:], (z[0]+1,)+z[1:])
                u, v = recursive_pair(z)
                self.assertTrue(suffix_valid(u) and suffix_valid(v))
                self.assertEqual(sweep(u)[1:], sweep(v)[1:])

    def test_known_small_suffix_graph_and_lossless_control(self):
        seen, orbits = set(), []
        for x in states(6):
            if x in seen:
                continue
            y, orbit = x, []
            while y not in seen:
                seen.add(y); orbit.append(y); y = sweep(y)
            self.assertEqual(y, x)
            orbits.append(orbit)
        self.assertTrue(suffix_components(orbits, 4)['constant_autonomous_factor_certified'])
        lossless = suffix_components(orbits, 5)
        self.assertEqual(lossless['suffix_values'], len(seen))
        self.assertEqual(lossless['components'], len(orbits))

    def test_full_domain_proof_does_not_preserve_erodibility(self):
        from eroding_prefix import ErasureClassifier
        classifier = ErasureClassifier()
        # An explicit domain control: both completions in the proof are
        # Catalan, but one is shielded and the other erodible.
        for k in range(1, 6):
            for z in suffixes(k):
                if sum(z) >= k:
                    continue
                x, y = forcing_pair(z)
                if (classifier.classify(x)[0] == 0) != (classifier.classify(y)[0] == 0):
                    self.assertTrue(is_catalan(x) and is_catalan(y))
                    return
        self.fail('expected a witness that prevents an erodible-only inference')

    def test_invalid_inputs(self):
        for z in ((), (1,), (0, 2), (-1, 0)):
            with self.assertRaises(ValueError):
                forcing_pair(z)
        self.assertFalse(suffix_valid((0, 2)))


if __name__ == '__main__':
    unittest.main()
