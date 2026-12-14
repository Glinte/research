"""Finite witnesses for rank-block-rigidity.md."""

from itertools import product
from unittest import TestCase

from rank_block_rigidity import binary_rank, certified_edges, certify, masks


def variants(row):
    """All binary length-preserving changes at edit cost at most two."""
    words = {row}
    for i in range(len(row)):
        for j in range(len(row)):
            x = bytearray(row)
            x[i] ^= 1
            x[j] ^= 1
            words.add(bytes(x))
            x = row[:i] + row[i + 1:]
            for bit in (0, 1):
                words.add(x[:j] + bytes([bit]) + x[j:])
    for i in range(len(row)):
        x = bytearray(row)
        x[i] ^= 1
        words.add(bytes(x))
    return words


class BlockRigidity(TestCase):
    def test_insertion_and_deletion(self):
        # Five chunks, each containing the ten shifted unit vectors.
        rows = [bytes(int(i % 10 == j) for i in range(54)) for j in (4, 9)]
        self.assertTrue(certify(rows, 2))
        left, right = map(variants, rows)
        # Two nonzero binary rows are dependent precisely when equal.
        self.assertNotIn(bytes(54), left | right)
        self.assertTrue(left.isdisjoint(right))
        self.assertFalse(certify([rows[0], rows[0]], 2))

    def test_all_origins(self):
        # On a small word directly verify all grids, with no edits.
        for bits in product(range(2), repeat=12):
            word = bytes(bits)
            if certified_edges({1: word}, [4], 1, 0):
                for origin in range(4):
                    self.assertGreaterEqual(binary_rank(
                        word[t:t+4] for t in range(origin, len(word)-3, 4)
                    ), 1)

    def test_packed(self):
        hist = masks(31)
        self.assertEqual(len(hist[1]), 115318)
        self.assertEqual(certified_edges(hist, [2048, 4096, 8192], 8, 2),
                         [9, 10, 11, 12, 13])
        self.assertEqual(certified_edges(hist, [4096, 8192], 6, 2),
                         list(range(1, 15)))
