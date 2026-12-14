import io
from itertools import product
import unittest

from cyclic_fuss import parents, saturated
from mass_kernel_seams import block, blocks, dictionaries, fixed_blocks, read_blocks


class SeamsTest(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(fixed_blocks("000111"), (25, ()))
        self.assertEqual(fixed_blocks("100110111011001000"),
                         (216, ("011", "001000100110111")))
        self.assertEqual(block("011").at(216), "110")
        self.assertEqual(block("011").period, 3)
        self.assertEqual(block("00").leak, 4)
        self.assertEqual(block("0101").active, 3)
        self.assertEqual(block("0101").events, {2: "1010", 7: "1110"})

    def test_orbit_records(self):
        stream = io.StringIO("2\n00 2 4 0 3 10\n01 1 3 0 2 10\n")
        self.assertEqual(list(read_blocks(stream)), list(blocks(2)))
        with self.assertRaises(ValueError):
            list(read_blocks(io.StringIO("3\n00 2 4 0 3 10\n")))

    def test_circular_lifts(self):
        info, words = dictionaries(blocks(7))
        for n in range(2, 8):
            for y in product((0, 1), repeat=n):
                if not min(y) < max(y):
                    continue
                g, pieces = fixed_blocks("".join(map(str, y)))
                if not pieces:
                    continue
                self.assertEqual(sum(map(len, pieces)), n)
                if any(info[w].leak for w in pieces):
                    self.assertLessEqual(set(pieces), words[g])
                x = tuple(map(int, "".join(pieces)))
                for t in range(2, g+1):
                    x, = parents(x, 2)
                    self.assertEqual(saturated(x, 2),
                                     all(info[w].at(t) for w in pieces))
                self.assertEqual("".join(info[w].at(g) for w in pieces),
                                 "".join("01"[not b] for b in x))

    def test_dictionary_products(self):
        info, words = dictionaries(blocks(8))
        for g, names in words.items():
            for u, v in product(names, repeat=2):
                if "1" not in u+v:
                    continue
                t = next(i for i in range(2, g+1) if info[u].at(i) and info[v].at(i))
                h, pieces = fixed_blocks(u+v)
                self.assertEqual(h, t)
                if t == g:
                    self.assertEqual(pieces, (u, v))
