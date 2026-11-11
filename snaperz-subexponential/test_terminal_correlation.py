from collections import Counter
from fractions import Fraction
from itertools import product
import unittest

from snaperz import catalan_number, states, sweep
from terminal_boltzmann import evaluate
from terminal_correlation import (correlation_polynomials, divisors, gram_floor,
                                  ramanujan, root_ramp_certificate, spectral_profile)


def positive_definite(matrix):
    """Exact symmetric elimination, independent of the spectral constructor."""
    a = [list(map(Fraction, row)) for row in matrix]
    for k in range(len(a)):
        if a[k][k] <= 0:
            return False
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j] -= a[i][k] * a[k][j] / a[k][k]
    return True


class TerminalCorrelationTests(unittest.TestCase):
    def test_every_short_binary_spectrum(self):
        for p in range(1, 9):
            for word in product((0, 1), repeat=p):
                profile = spectral_profile(word)
                counts = tuple(sum(word[i] * word[(i + t) % p] for i in range(p)) for t in range(p))
                self.assertEqual(profile['correlation_counts'], counts)
                primitive = next(d for d in divisors(p) if all(word[i] == word[i % d] for i in range(p)))
                self.assertEqual(profile['terminal_period'], primitive)
                self.assertEqual(sum(profile['order_masses'].values()), Fraction(sum(word), p))

    def test_cancellation_and_repeated_word_controls(self):
        for word in ((0,), (1,), (0, 1), (0, 0, 1), (0, 1, 1, 0, 1)):
            first, repeated = spectral_profile(word), spectral_profile(word * 3)
            self.assertEqual(first['order_masses'], repeated['order_masses'])
            self.assertEqual(first['spectral_rank'], repeated['spectral_rank'])
        self.assertEqual(spectral_profile((1,) * 12)['order_masses'], {1: Fraction(1)})
        self.assertEqual(spectral_profile((0,) * 12)['order_masses'], {})
        delta = spectral_profile((1,) + (0,) * 11)
        self.assertEqual(delta['spectral_rank'], 12)
        self.assertEqual(delta['order_masses'][12], Fraction(4, 144))

    def test_ramanujan_orthogonality(self):
        for n in range(1, 40):
            for t in range(2 * n):
                self.assertEqual(sum(ramanujan(d, t) for d in divisors(n)), n if t % n == 0 else 0)

    def test_window_polynomials_against_all_physical_states(self):
        polynomials, work = correlation_polynomials(6)
        self.assertGreater(work['frontier_gates'], 0)
        for n in range(8):
            observed = [0] * len(polynomials)
            for source in states(n):
                x, initial = source, source[-1] if source else 0
                for t in range(len(polynomials)):
                    observed[t] += initial * (x[-1] if x else 0)
                    x = sweep(x)
            expected = [sum(a * catalan_number(n - j) for j, a in enumerate(p) if j <= n)
                        for p in polynomials]
            self.assertEqual(observed, expected)
        self.assertEqual(polynomials[:2], ((0, 1), (0, 1, -1)))

    def test_ramp_minors_without_period_construction(self):
        for n in range(1, 33):
            work = Counter()
            certificate = root_ramp_certificate(n, work)
            x, expected = (n,) + (0,) * (n - 1), []
            for _ in range(2 * n - 1):
                expected.append(x[-1])
                x = sweep(x)
            self.assertEqual(certificate['bits'], tuple(expected))
            inverse = certificate['inverse_coefficients']
            for k in range(n):
                self.assertEqual(sum(expected[n - 1 + j] * inverse[k - j] for j in range(k + 1)), int(k == 0))
            self.assertEqual(work['ramp_sweeps'], 2 * n - 2)
            self.assertEqual(work['ramp_gates'], 2 * (n - 1) ** 2)

    def test_positive_gram_and_explicit_floor(self):
        polynomials, _ = correlation_polynomials(7)
        for r in (Fraction(1, 5), Fraction(1, 3), Fraction(1, 2)):
            values = [evaluate(p, r * (1 - r)) for p in polynomials]
            for n in range(1, len(values) + 1):
                floor = gram_floor(n, r)
                matrix = [[values[abs(i - j)] - (floor if i == j else 0)
                           for j in range(n)] for i in range(n)]
                self.assertTrue(positive_definite(matrix))
        self.assertEqual(gram_floor(5, Fraction(1, 2)), Fraction(1, 8 * 16 ** 4))

    def test_caps_and_invalid_inputs(self):
        for word in ((), (2,), (-1,), (True,), '01'):
            with self.assertRaises(ValueError):
                spectral_profile(word)
        for kwargs in ({'max_period': 1}, {'max_pairs': 1}):
            with self.assertRaises(ValueError):
                spectral_profile((1, 1), **kwargs)
        for n in (0, -1, True):
            with self.assertRaises(ValueError):
                root_ramp_certificate(n)
        for r in (0, Fraction(2, 3), 0.5, True):
            with self.assertRaises(ValueError):
                gram_floor(2, r)


if __name__ == '__main__':
    unittest.main()
