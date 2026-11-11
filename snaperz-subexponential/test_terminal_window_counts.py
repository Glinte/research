from collections import Counter
from fractions import Fraction
from itertools import product
import unittest

from scalar_counter import _advance
from snaperz import catalan_number, states
from terminal_window_counts import WindowLimit, compile_windows, prefix_count, suffix_history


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
        for n in (3, 8, 50):
            for bits in product('01', repeat=2):
                word = ''.join(bits)
                self.assertEqual(sum(triple.count(word + a, n) for a in '01'), pair.count(word, n))
                self.assertEqual(sum(triple.count(a + word, n) for a in '01'), pair.count(word, n))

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
