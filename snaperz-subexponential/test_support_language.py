"""Exact block and growth certificates for the support pair language."""

from random import Random
import unittest

from support_language import (BLOCK, automaton, counts, decode, encode, mark_bits,
                              rank, read_marks, strip, unrank)
from test_support_repeat import lap, records


class LanguageTests(unittest.TestCase):
    def test_growth(self):
        self.assertEqual(len(tuple(strip())), 5040)
        self.assertEqual(len(automaton()), 3167)
        self.assertEqual(counts(BLOCK)[0], 8731346473892)
        for size in range(BLOCK, 2*BLOCK):
            self.assertLess(counts(size)[0], 1 << size)
        self.assertGreater(counts(BLOCK-1)[0], 1 << (BLOCK-1))
        self.assertTrue(all(1000*b < 1927*a for a, b in zip(counts(58), counts(59))))

    def test_block_extremes(self):
        rng = Random(31)
        for size in (0, 1, 6, BLOCK, 2*BLOCK-1):
            maximum = counts(size)[0]
            for code in [0, maximum-1] + [rng.randrange(maximum) for _ in range(100)]:
                self.assertEqual(rank(unrank(code, size)), code)
            with self.assertRaises(ValueError):
                unrank(maximum, size)
        with self.assertRaises(ValueError):
            rank([0, 2])  # A zero center cannot change the right site.

    def test_tail_lengths(self):
        for size in range(3*BLOCK+1):
            pairs = unrank(counts(size)[0] - 1, size)
            bits = encode(pairs)
            self.assertEqual(len(bits), size*2 if size < BLOCK else size)
            self.assertEqual(decode(bits, size), pairs)

    def test_sweeps(self):
        for n in range(1, 26):
            rows = [x+(0,) for x in lap(n)]
            for i in range(n):
                pairs = tuple((x[i] > 0) + 2*(x[i+1] > 0) for x in rows)
                bits = encode(pairs)
                self.assertEqual(len(bits), len(rows)*(1+(len(rows) < BLOCK)))
                self.assertEqual(decode(bits, len(rows)), pairs)
                if i:
                    marks = [record[1:3] for record in records(rows, i)]
                    tape = mark_bits(marks)
                    self.assertLessEqual(len(tape), len(rows))
                    self.assertEqual(list(read_marks(tape)), marks)
