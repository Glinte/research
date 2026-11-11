from fractions import Fraction
from itertools import product
from math import log
import unittest

from arithmetic_return_family import inverse_sweep
from bulk_entropy import (cyclic_word_count, cylinder_probability, encode_ring,
                          law_at_density, local_identity_certificate, renewal_law)
from bulk_stationary import flux, inverse_window


def allowed(bits, cyclic=False):
    n = len(bits)
    return all(not (bits[i] and bits[(i + distance) % n])
               for i in range(n) for distance in (1, 2)
               if cyclic or i + distance < n)


class BulkEntropyTests(unittest.TestCase):
    def test_local_identity_at_all_affine_cones(self):
        rows = local_identity_certificate()
        self.assertEqual(len(rows), sum(allowed(h) for h in product((0, 1), repeat=4)))
        for row in rows:
            for level in (2, 3, 7, 10 ** 100):
                x = tuple(a * level + b for a, b in row['input_affine'])
                self.assertEqual(x[1] + flux(x[0], x[1]) - flux(x[1], x[2]), x[2])

    def test_all_small_rings_and_independent_gate_reference(self):
        for n in range(1, 13):
            count = 0
            for h in product((0, 1), repeat=n):
                if not allowed(h, cyclic=True):
                    with self.assertRaises(ValueError):
                        encode_ring(h)
                    continue
                count += 1
                for level in (2, 3, 5):
                    x = encode_ring(h, level)
                    expected = x[1:] + x[:1]
                    self.assertEqual(inverse_sweep(x * 3)[n:2*n], expected)
                    self.assertEqual(inverse_window(lambda i: x[i % n], 0, n-1), expected)
                    self.assertEqual(tuple(int(a == 0) for a in x), h)
                    self.assertEqual(sum(x), level*n-(level+1)*sum(h))
            self.assertEqual(cyclic_word_count(n), count)
        counts = [cyclic_word_count(n) for n in range(1, 101)]
        self.assertEqual(counts[:3], [1, 1, 4])
        for n in range(4, 101):
            self.assertEqual(counts[n-1], counts[n-2]+counts[n-4])

    def test_stationary_chain_cylinders_and_entropy_rate(self):
        for alpha in (Fraction(1, 7), Fraction(1, 2), Fraction(4, 5)):
            law = renewal_law(alpha)
            pi, matrix = law['stationary'], law['transition']
            self.assertEqual(tuple(sum(pi[i]*matrix[i][j] for i in range(3))
                                   for j in range(3)), pi)
            self.assertEqual(cylinder_probability((1,), alpha), law['hole_density'])
            entropies = []
            for n in range(9):
                probabilities = []
                for word in product((0, 1), repeat=n):
                    probability = cylinder_probability(word, alpha)
                    self.assertEqual(probability > 0, allowed(word))
                    self.assertEqual(probability, sum(cylinder_probability(word+(b,), alpha)
                                                      for b in (0, 1)))
                    self.assertEqual(probability, sum(cylinder_probability((b,)+word, alpha)
                                                      for b in (0, 1)))
                    probabilities.append(probability)
                self.assertEqual(sum(probabilities), 1)
                entropies.append(-sum(float(p)*log(float(p)) for p in probabilities if p))
            a = float(alpha)
            rate = (-a*log(a)-(1-a)*log(1-a))*float(law['entropy_weight'])
            self.assertGreater(rate, 0)
            for n in range(3, len(entropies)):
                self.assertAlmostEqual(entropies[n]-entropies[n-1], rate, places=12)

    def test_density_parameters_and_zero_current_positive_entropy(self):
        densities = [Fraction(n, d) for d in range(1, 16) for n in range(d+1, 5*d+1)]
        densities += [1+Fraction(1, 10**100), Fraction(10**100),
                      Fraction(10**100+1, 3)]
        for density in densities:
            law = law_at_density(density)
            self.assertEqual(law['mean_occupancy'], density)
            self.assertTrue(0 < law['alpha'] < 1)
            self.assertEqual(law['mean_flux'], law['level']-1-density)
        for level in (2, 3):
            law = renewal_law(Fraction(1, 2), level)
            self.assertEqual(law['entropy_weight'], Fraction(1, 2))
            mean = current = Fraction(0)
            for h in product((0, 1), repeat=3):
                probability = cylinder_probability(h, law['alpha'])
                if not probability:
                    continue
                a = level*(1-h[1])-h[0]
                b = level*(1-h[2])-h[1]
                mean += probability*a
                current += probability*flux(a, b)
            self.assertEqual(mean, law['mean_occupancy'])
            self.assertEqual(current, law['mean_flux'])
        self.assertEqual(renewal_law(Fraction(1, 2), 3)['mean_flux'], 0)
        self.assertEqual(renewal_law(Fraction(1, 2), 3)['mean_occupancy'], 2)

    def test_invalid_inputs(self):
        for bad in (0, 1, -1, True):
            with self.assertRaises(ValueError):
                renewal_law(bad)
            with self.assertRaises(ValueError):
                law_at_density(bad)
        for bad in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                cyclic_word_count(bad)
        for bad in ((), (2,), (True,), (1, 0), (1, 0, 1, 0)):
            with self.assertRaises(ValueError):
                encode_ring(bad)
        with self.assertRaises(ValueError):
            encode_ring((0,), level=1)
        with self.assertRaises(ValueError):
            cylinder_probability((1, 2), Fraction(1, 2))


if __name__ == '__main__':
    unittest.main()
