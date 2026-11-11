import unittest

from scalar_counter import _advance
from snaperz import states
from terminal_boltzmann import compile_polynomials
from terminal_three_barrier import sharp_witnesses
from terminal_three_erasure import diagonal_endpoint
from terminal_three_windows import (ThreeWindow, WindowQueryLimit, aggregate_polynomial,
                                    construct_interval, count_formula, evaluate_count, run_count)
from terminal_window_counts import suffix_history


class ThreeWindowTests(unittest.TestCase):
    def test_all_short_polynomials(self):
        for k in range(1, 10):
            table = compile_polynomials(k)
            for ones in (1, 2):
                for c in range(3):
                    window = ThreeWindow(k, c, ones)
                    self.assertEqual({i: v for i, v in enumerate(table.polynomial(window.word())) if v},
                                     window.polynomial())
                    for n in range(12):
                        self.assertEqual(window.count(n), table.count(window.word(), n))
                    self.assertEqual(window.critical().fraction(), table.probability(window.word()))
            for both in (False, True):
                words = {ThreeWindow(k, c, ones).word()
                         for ones in ((1, 2) if both else (2,)) for c in range(3)}
                for n in range(12):
                    self.assertEqual(sum(table.count(w, n) for w in words),
                                     evaluate_count(count_formula(aggregate_polynomial(k, both), n)))

    def test_unique_suffixes_and_frontier_counts(self):
        for k in range(1, 30):
            for c in range(3):
                w = ThreeWindow(k, c)
                result = compile_polynomials(k, target=w.word())
                self.assertEqual(result.coefficients, {w.word(): {w.deficit: 1}})
                self.assertEqual(sum(w.suffix().materialize()), k - w.deficit)
                self.assertEqual(w.balanced_tail().width, k - w.deficit)
                self.assertEqual(suffix_history(w.suffix().materialize()), w.word())

    def test_bijection_and_interval_readout(self):
        for k in range(1, 10):
            for c in range(3):
                window = ThreeWindow(k, c)
                for m in range(5):
                    for prefix in states(m):
                        if window.deficit and prefix and prefix[-1]:
                            continue
                        result = construct_interval(window, prefix)
                        x, bits = list(result['source']), []
                        for j in range(k):
                            bits.append(x[-1] if x else 0)
                            if j + 1 < k:
                                _advance(x)
                        self.assertEqual(''.join(map(str, bits)), window.word())
                        self.assertEqual(tuple(x), result['endpoint'])
                        self.assertEqual(sum(bits[1:]), result['terminal_visits'])

    def test_unique_sharp_witness(self):
        for n, witness in enumerate(sharp_witnesses(80), 1):
            window = ThreeWindow(n + 1, n % 3)
            result = construct_interval(window, ())
            self.assertEqual(result['source'], witness)
            self.assertEqual(window.count(n), 1)
            for c in range(3):
                self.assertEqual(ThreeWindow(n + 1, c).count(n), int(c == n % 3))

    def test_symbolic_large_window(self):
        n = 10 ** 100 + 17
        window = ThreeWindow(n + 1, n % 3)
        self.assertEqual(window.count(n), 1)
        self.assertEqual(window.critical().numerator, 3)
        self.assertEqual(window.critical().quarters, n + 1)
        self.assertEqual(window.balanced_tail().width, n)
        for i in list(range(8)) + list(range(n - 8, n)):
            self.assertEqual(window.balanced_tail().at(i), diagonal_endpoint(n).at(i))
        with self.assertRaises(WindowQueryLimit):
            window.word()
        with self.assertRaises(WindowQueryLimit):
            window.critical().fraction()
        with self.assertRaises(WindowQueryLimit):
            ThreeWindow(3, 0).count(n)

    def test_longest_run_counts(self):
        for n in range(1, 8):
            for both in (False, True):
                observed = {}
                for source in states(n):
                    x, bits = list(source), []
                    for _ in range(n + 3):
                        bits.append(x[-1])
                        _advance(x)
                    longest = max(next((i for i, b in enumerate(bits)
                                        if b != ThreeWindow(len(bits), c, weight).bit(i)), len(bits))
                                  for weight in ((1, 2) if both else (2,)) for c in range(3))
                    observed[longest] = observed.get(longest, 0) + 1
                self.assertEqual({k: run_count(n, k, both) for k in range(1, n + 3)},
                                 {k: observed.get(k, 0) for k in range(1, n + 3)})

    def test_validation(self):
        for args in ((0, 0), (1, 3), (True, 0), (1, 0, 3)):
            with self.assertRaises(ValueError):
                ThreeWindow(*args)
        with self.assertRaises(ValueError):
            construct_interval(ThreeWindow(3, 2), (1,))
        with self.assertRaises(ValueError):
            construct_interval(ThreeWindow(2, 0), (0, 2))
        with self.assertRaises(WindowQueryLimit):
            construct_interval(ThreeWindow(100, 0), (), max_width=10)


if __name__ == '__main__':
    unittest.main()
