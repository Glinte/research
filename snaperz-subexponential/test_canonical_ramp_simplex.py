from fractions import Fraction
from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from canonical_ramp_simplex import RampSimplex, foreign_chord_state
from local_score_obstruction import sector
from snaperz import states, sweep
from template_synthesis import prefix_color


def reconstruct(vertices, weights):
    return tuple(sum(w * v[i] for w, v in zip(weights, vertices))
                 for i in range(len(vertices[0])))


def is_catalan(x):
    total = 0
    for i, a in enumerate(x, 1):
        total += a
        if a < 0 or total < i:
            return False
    return total == len(x)


class CanonicalRampSimplexTests(unittest.TestCase):
    def test_actual_ramp_and_rejected_lecture_hall_proposal(self):
        for n in range(1, 65):
            model = RampSimplex(n)
            for j, x in enumerate(model.vertices):
                self.assertEqual(x[j], n - j)
                self.assertEqual(sum(x[:j]), j)
                self.assertFalse(any(x[j + 1:]))
                self.assertTrue(is_catalan(x))
                if j:
                    self.assertEqual(sweep(x), model.vertices[j - 1])
            self.assertEqual(model.constructor_work['inverse_gates'], model.dimension * (n - 1))
        # I does not leave the earlier singleton pairs alone.
        self.assertEqual(inverse_sweep(inverse_sweep((4, 0, 0, 0))), (2, 0, 2, 0))
        self.assertNotEqual(inverse_sweep(inverse_sweep((4, 0, 0, 0))), (1, 1, 2, 0))

    def test_binary_family_reconstruction_injection_and_decoding(self):
        for n in range(1, 25):
            model, seen = RampSimplex(n), set()
            for bits in product((0, 1), repeat=model.dimension):
                result = model.point(bits)
                x, weights = result['state'], result['weights']
                self.assertEqual(reconstruct(model.vertices, weights), x)
                self.assertEqual(model.affine_weights(x), weights)
                self.assertEqual(model.decode(x), bits)
                self.assertTrue(is_catalan(x))
                self.assertGreater(weights[0], 0)
                self.assertGreaterEqual(min(weights), 0)
                self.assertEqual(sum(weights), 1)
                seen.add(x)
            self.assertEqual(len(seen), model.count)

    def test_native_family_and_foreign_half(self):
        for n in range(2, 42, 2):
            model, seen = RampSimplex(n, native=True), set()
            for bits in product((0, 1), repeat=model.dimension):
                result = model.point(bits)
                x = result['state']
                self.assertEqual(reconstruct(model.vertices, result['weights']), x)
                self.assertEqual(model.decode(x), bits)
                self.assertEqual(sector(x), 1)
                self.assertTrue(is_catalan(x))
                if bits and bits[0]:
                    self.assertEqual(prefix_color(x[:3]), 1)
                seen.add(x)
            self.assertEqual(len(seen), model.count)

    def test_complete_small_domains_and_foreign_chord(self):
        for n in range(4, 12):
            model = RampSimplex(n)
            root, orbit = model.vertices[0], set()
            x = root
            while x not in orbit:
                orbit.add(x)
                x = sweep(x)
            self.assertEqual(x, root)
            self.assertTrue(set(model.vertices) <= orbit)
            witness = foreign_chord_state(n)
            self.assertEqual(reconstruct(model.vertices[:2], witness['weights']), witness['state'])
            self.assertNotIn(witness['state'], orbit)
            for x in states(n):
                if any(x[model.dimension + 1:]):
                    continue
                weights = model.affine_weights(x)
                self.assertEqual(reconstruct(model.vertices, weights), x)
                if prefix_color(x[:3]) == 1:
                    self.assertNotIn(x, orbit)

    def test_large_rational_certificates(self):
        for native, n in ((False, 99), (False, 300), (True, 300)):
            model = RampSimplex(n, native=native)
            bits = tuple(int(i % 3 != 0) for i in range(model.dimension))
            result = model.point(bits)
            self.assertEqual(model.decode(result['state']), bits)
            self.assertEqual(reconstruct(model.vertices, result['weights']), result['state'])
            denominator_bound = 1
            for i in range(1, model.dimension + 1):
                denominator_bound *= n - i
            for w in result['weights']:
                self.assertEqual(denominator_bound % w.denominator, 0)

    def test_validation_and_membership_scope(self):
        for n in (0, True, -1):
            with self.assertRaises(ValueError):
                RampSimplex(n)
        with self.assertRaises(ValueError):
            RampSimplex(5, native=True)
        with self.assertRaises(ValueError):
            RampSimplex(4, native=1)
        with self.assertRaises(ValueError):
            RampSimplex(12).point((0, 1, True, 1))
        with self.assertRaises(ValueError):
            RampSimplex(4).affine_weights((1, 1, 1, 1))
        with self.assertRaises(ValueError):
            RampSimplex(4).decode((2, 2, 0, 0))
        with self.assertRaises(ValueError):
            foreign_chord_state(3)
        # A positive certificate can be foreign, and a canonical state can
        # lie outside this small hull. It is only a forced subset of a filter.
        self.assertEqual(RampSimplex(4).affine_weights((2, 2, 0, 0)),
                         (Fraction(1, 3), Fraction(2, 3)))


if __name__ == '__main__':
    unittest.main()
