from collections import Counter
from fractions import Fraction
from itertools import product
import random
import unittest

from scalar_counter import _advance
from snaperz import catalan_number, states
from terminal_window_counts import (WindowLimit, boundary_transition, compile_windows,
                                    prefix_count, sample_window, suffix_history)


class TerminalWindowTests(unittest.TestCase):
    def test_all_forward_histories(self):
        for k in range(1, 7):
            table = compile_windows(k)
            words = [''.join(w) for w in product('01', repeat=k)]
            for n in range(1, 9):
                direct = Counter()
                for state in states(n):
                    x, bits = list(state), []
                    for j in range(k):
                        bits.append(str(x[-1]))
                        if j + 1 < k:
                            _advance(x)
                    direct[''.join(bits)] += 1
                self.assertEqual({w: table.count(w, n) for w in words},
                                 {w: direct[w] for w in words})
            self.assertEqual(sum(table.density(w) for w in words), 1)
            self.assertLessEqual(set(table.small_counts), set(table.coefficients))
            for n in (k + 1, k + 2, 20):
                self.assertEqual({w for w in words if table.count(w, n)}, set(table.coefficients))

    def test_ballot_prefixes(self):
        for n in range(1, 9):
            for k in range(1, n + 1):
                suffixes = Counter(s[-k:] for s in states(n))
                for suffix, count in suffixes.items():
                    self.assertEqual(count, prefix_count(n - k, k - sum(suffix)))

    def test_normal_form(self):
        table = compile_windows(6)
        for bits in product('01', repeat=6):
            word = ''.join(bits)
            p, q = table.normal_form(word)
            for n in range(1, 25):
                count = p.get(n, 0) + sum(v * catalan_number(n - e)
                                         for e, v in q.items() if e <= n)
                self.assertEqual(count, table.count(word, n))
            self.assertEqual(sum((v * Fraction(1, 4) ** e for e, v in q.items()), Fraction()),
                             table.density(word))

    def test_forbidden_gaps_and_sharp_odd_gap(self):
        for gap in (3, 5, 7):
            self.assertTrue(compile_windows(gap + 1).forbidden('1' + '0' * (gap - 1) + '1'))
        table = compile_windows(10)
        word = '1000000001'
        self.assertEqual([table.count(word, n) for n in range(1, 6)], [0, 0, 0, 0, 1])
        self.assertFalse(table.forbidden(word))

    def test_stationarity_and_non_markov(self):
        pair, triple = compile_windows(2), compile_windows(3)
        self.assertEqual(pair.density('11'), Fraction(3, 16))
        self.assertEqual(triple.density('111'), Fraction(11, 64))
        self.assertNotEqual(triple.density('111') / pair.density('11'),
                            pair.density('11') / Fraction(1, 4))
        self.assertEqual(compile_windows(4).density('1001'), 0)
        self.assertGreater(triple.density('100') * triple.density('001') / pair.density('00'), 0)
        for n in (3, 8, 50):
            for bits in product('01', repeat=2):
                word = ''.join(bits)
                self.assertEqual(sum(triple.count(word + a, n) for a in '01'), pair.count(word, n))
                self.assertEqual(sum(triple.count(a + word, n) for a in '01'), pair.count(word, n))

    def test_exact_random_walk_law(self):
        for h in range(100):
            self.assertEqual(sum(boundary_transition(h, a) for a in range(h + 2)), 1)
            self.assertEqual(boundary_transition(h, h + 2), 0)
        for k in range(1, 7):
            observed = Counter()
            for state in states(k + 1):
                suffix, height, probability = state[1:], 0, Fraction(1)
                for a in reversed(suffix):
                    probability *= boundary_transition(height, a)
                    height += 1 - a
                self.assertEqual(probability, Fraction(height + 2, 2 ** (2 * k + 1 - height)))
                observed[suffix_history(suffix)] += probability
            table = compile_windows(k)
            self.assertEqual(dict(observed), {w: table.density(w) for w in table.coefficients})
        # Exercise integer rejection and its work accounting; correctness of
        # the law above uses exact fractions, not statistical goodness of fit.
        rng, work = random.Random(179), Counter()
        language = compile_windows(8).coefficients
        for _ in range(100):
            self.assertIn(sample_window(8, rng, work), language)
        self.assertEqual(work['cone_gates'], 100 * 8 * 7 // 2)
        self.assertGreaterEqual(work['random_draws'], 800)
        self.assertGreaterEqual(work['random_bits'], 800)

    def test_validation_and_caps(self):
        for k in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                compile_windows(k)
        with self.assertRaises(WindowLimit):
            compile_windows(10, max_states=10)
        with self.assertRaises(WindowLimit):
            compile_windows(10, max_gates=10)
        table = compile_windows(2)
        with self.assertRaises(ValueError):
            table.count('10', 0)
        with self.assertRaises(ValueError):
            table.density('111')


if __name__ == '__main__':
    unittest.main()
