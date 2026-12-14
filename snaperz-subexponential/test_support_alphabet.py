"""Check the scalar and binary reductions independently of the counter."""

from itertools import product
import unittest

from snaperz import sweep
from support_alphabet import (Z, E0, E1, O0, O1, binary, four, from_binary,
                              from_four, from_tokens, pack, three, tokens, unpack)
from support_mirror import codes


class AlphabetTests(unittest.TestCase):
    def test_packed(self):
        for n in range(1, 30):
            root = (n,) + (0,)*(n-1)
            rows = [root]
            while (x := sweep(rows[-1])) != root:
                rows.append(x)
            rows = rows[:1] + rows[:0:-1]
            expected = list(zip(*map(codes, rows)))
            for i, piles in enumerate(zip(*rows)):
                self.assertEqual(from_four(four(piles)), expected[i])
                if n % 2 == 0:
                    letters = three(piles, i)
                    self.assertLessEqual(max(letters), 2)
                    events = tuple(tokens(letters, i))
                    self.assertEqual(from_tokens(events, i), expected[i])
                    bits = binary(piles, i)
                    self.assertEqual(len(bits), len(piles))
                    self.assertLessEqual(max(bits), 1)
                    self.assertEqual(from_binary(bits, i), expected[i])

    def test_substitution(self):
        for word in product((Z, E0, E1, O0, O1), repeat=7):
            if word[-1] == O1 or any((x in (E0, E1) and y == Z)
                                     or (x == O1 and y not in (O0, O1))
                                     for x, y in zip(word, word[1:])):
                continue
            encoded = tuple(pack(word))
            self.assertEqual(len(encoded), len(word))
            self.assertNotIn(O1, encoded)
            self.assertEqual(tuple(unpack(encoded)), word)
        with self.assertRaises(ValueError):
            tuple(pack([Z, O1]))
