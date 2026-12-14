"""Exhaust the two possible initial Q choices and all valid final waits."""

import unittest
from itertools import product

from rank_wait_positive import check, read_record


class WaitCodeTests(unittest.TestCase):
    def test_prefixes(self):
        for size in range(1, 6):
            for gaps in product((1, 2, 5), repeat=size):
                interiors = product((False, True), repeat=max(size-2, 0))
                for bits in interiors:
                    known = bits+(True,) if size > 1 else ()
                    used = set()
                    for first in ((False, True) if size > 1 else (True,)):
                        cuts = (first,)+known
                        for w in range(1, gaps[-1]):
                            # Form physical distances by contracting all selected
                            # episodes to one tick and measuring successive ends.
                            time = last = 0
                            piece = []
                            for j, (gap, cut) in enumerate(zip(gaps, cuts, strict=True)):
                                time += gap+1-(w if j == size-1 else 0)
                                if cut:
                                    piece.append(time-last)
                                    last = time
                            word = tuple(piece)
                            self.assertFalse(any(word[:len(p)] == p or p[:len(word)] == word
                                                 for p in used))
                            used.add(word)
                            stream = iter((*piece, 11))
                            self.assertEqual(read_record(gaps, known, stream), (cuts, w))
                            self.assertEqual(list(stream), [11])

    def test_packed(self):
        for n in range(2, 26):
            check(n)
        self.assertEqual(check(25)[1:3], (3646, 212))

    def test_invalid_last_wait(self):
        for bad in (1, 5):
            with self.assertRaises(ValueError):
                read_record((4,), (), iter([bad]))
