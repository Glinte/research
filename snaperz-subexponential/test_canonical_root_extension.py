import itertools
import unittest

from canonical_root_extension import (
    RunSummary, WordFactory, cumulative_parity, extend_canonical,
    extension_multiplier)
from snaperz import sweep


def literal_summary(bits):
    word = ''.join(map(str, bits))
    runs = [len(x) for x in word.split('0') if x]
    return RunSummary(
        len(word), word.count('1'), len(runs), sum(x & 1 for x in runs),
        runs[0] if runs else 0, runs[-1] if runs else 0,
        len(word)-len(word.lstrip('1')), len(word)-len(word.rstrip('1')),
        len(word)-len(word.lstrip('0')), len(word)-len(word.rstrip('0')),
        max(runs, default=0))


def canonical_word(n):
    root = (n,)+(0,)*(n-1)
    x, word = root, []
    while True:
        word.append(x[-1])
        x = sweep(x)
        if x == root:
            return tuple(word)


class CanonicalRootExtensionTests(unittest.TestCase):
    def test_summary_and_composition(self):
        for length in range(9):
            for bits in itertools.product((0, 1), repeat=length):
                expected = literal_summary(bits)
                for cut in range(length+1):
                    self.assertEqual(literal_summary(bits[:cut]).then(
                        literal_summary(bits[cut:])), expected)
                f = WordFactory()
                word = f.from_bits(bits)
                self.assertEqual(word.summary, expected)
                self.assertEqual(word.materialize(length), bits)
                for i, bit in enumerate(bits):
                    self.assertEqual(word.bit_at(i), bit)

    def test_parity_transducer(self):
        for length in range(11):
            for bits in itertools.product((0, 1), repeat=length):
                f = WordFactory()
                word = f.from_bits(bits)
                expected, bit = [], 0
                for value in bits:
                    bit ^= value
                    expected.append(bit)
                actual = cumulative_parity(word, f)
                self.assertEqual(actual.materialize(length), tuple(expected))
                self.assertEqual(actual.summary, literal_summary(expected))

    def test_run_criterion(self):
        f = WordFactory()
        for lengths in itertools.product(range(1, 5), repeat=4):
            word = f.from_runs([(0, 3)]+sum(([(1, x), (0, 2)]
                                           for x in lengths), []))
            expected = 1 if (lengths[0] % 2 == lengths[-1] % 2 == 1
                            and all(x % 2 == 0 for x in lengths[1:-1])) else None
            self.assertEqual(extension_multiplier(word.summary), expected)

    def test_actual_canonical_extensions(self):
        words = {n: canonical_word(n) for n in range(2, 25)}
        successful = []
        for n in range(2, 24):
            f = WordFactory()
            result = extend_canonical(n, f.from_bits(words[n]), f)
            if result is not None:
                successful.append(n)
                self.assertEqual(result.word.materialize(len(words[n+1])), words[n+1])
                self.assertEqual(result.period, len(words[n+1]))
                self.assertEqual(result.terminal_visits, sum(words[n+1]))
        self.assertEqual(successful, [2, 3, 4, 5, 8, 9, 16, 17])

    def test_two_visit_construction(self):
        for n, p in ((8, 30), (16, 466)):
            f = WordFactory()
            word = f.from_runs([(0, n-1), (1, 1), (0, p-2*n+1),
                                (1, 1), (0, n-2)])
            a = extend_canonical(n, word, f)
            b = extend_canonical(n+1, a.word, f)
            self.assertEqual((a.period, b.period), (p+1, p+2))
            self.assertEqual((a.terminal_visits, b.terminal_visits),
                             (p-2*n+2, (p-2*n+2)//2))
            self.assertEqual((a.pulses, b.pulses), (p-n+1, p-n+1))
            self.assertIsNone(extend_canonical(n+2, b.word, f))

    def test_large_abstract_word(self):
        # Arithmetic/transducer control, not an asserted width-16 orbit.
        work, p, n = {}, 10**100+466, 16
        f = WordFactory(work)
        word = f.from_runs([(0, n-1), (1, 1), (0, p-2*n+1),
                            (1, 1), (0, n-2)])
        a = extend_canonical(n, word, f)
        b = extend_canonical(n+1, a.word, f)
        self.assertEqual((a.period, a.terminal_visits), (p+1, p-30))
        self.assertEqual((b.period, b.terminal_visits), (p+2, (p-30)//2))
        for i in (0, 15, 16, 17, p-15, p-14, p):
            self.assertEqual(a.word.bit_at(i), int(16 <= i < p-14))
        self.assertLess(work['word_nodes_created'], 10000)
        self.assertLess(b.word.dag_size(), 5000)
        with self.assertRaises(ValueError):
            b.word.materialize(1000)

    def test_validation_and_rejection(self):
        f = WordFactory()
        for width in (0, 1, -1, True, 2.0):
            with self.assertRaises(ValueError):
                extend_canonical(width, f.from_bits((0, 1)))
        with self.assertRaises(ValueError):
            extend_canonical(3, f.from_bits((0, 1, 0)))
        with self.assertRaises(ValueError):
            f.from_bits((0, 2))
        with self.assertRaises(ValueError):
            f.repeat(f.bits[1], -1)
        self.assertIsNone(extend_canonical(6, f.from_bits(canonical_word(6))))


if __name__ == '__main__':
    unittest.main()
