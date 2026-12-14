import io
from itertools import product
import unittest

from cyclic_fuss import back_section, lifts, parents, ramps, saturated
from fuss_sweep import sweep
from mass_kernel_seams import (
    block, blocks, certificate, dictionaries, fixed_blocks, Link, openings,
    read_blocks,
)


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

    def test_links(self):
        forks, pairs, after = certificate(*dictionaries(blocks(10)))
        self.assertEqual(forks, [
            Link(7, 7, 4, ("0100", "0101"), ("0101", "0111")),
            Link(7, 7, 4, ("0101", "0111"), ("0100", "0101")),
        ])
        self.assertEqual(pairs, [
            Link(3, 54, 1, ("00", "011"), ("0011011", "011")),
            Link(7, 21, 4, ("00010011", "0101", "0111"),
                 ("000101", "001011", "0111")),
        ])
        self.assertEqual(after, [])

    def test_openings(self):
        info, _ = dictionaries(blocks(10))
        times = set()
        for w, b in info.items():
            if not b.period:
                continue
            x = tuple(2*j-int(a) for j, a in enumerate(w))
            remaining = {j for j in range(1, len(w)) if w[j-1:j+1] == "01"}
            for t in range(1, b.period+1):
                x = sweep(x, 2)
                hit = {j for j in remaining if x[j] < 2*j}
                if hit:
                    times.add(t)
                    remaining -= hit
            self.assertFalse(remaining)
        self.assertEqual(times, {2, 4, 6, 9})
        self.assertEqual(openings(info), times)

    def test_adjacent_witnesses(self):
        for g, h, w, v in (
            (3, 54, "0000011"*2+"011"*6, "0011011"*2+"011"*6),
            (7, 21, "000100110101"+"0111"*5, "000101001011"+"0111"*5),
            (469, 21, "0001001000101"*4+"0111"*3, "0001010111011"*4+"0111"*3),
        ):
            for y, t in ((w, g), (v, h)):
                self.assertNotEqual(y[:len(y)//2], y[len(y)//2:])
                duration, pieces = fixed_blocks(y)
                self.assertEqual(duration, t)
                self.assertLessEqual(max(map(len, pieces)), 18)
            code, _ = back_section(tuple(map(int, w)), 2)
            self.assertIn(tuple(map(int, v)), lifts(ramps(code, 2), 2))
