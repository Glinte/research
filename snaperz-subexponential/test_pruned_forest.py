import unittest
from collections import Counter

from pruned_forest import census, decode, encode, packed, peaks
from wall_schedule import Schedule


def physical_pieces(n):
    """Split the pull forest at every edge with decreasing through mass."""
    trees, roots = Schedule().forest(n)
    detached = Counter()

    def visit(i):
        _, mass, children = trees[i]
        pieces = []
        for j in children:
            word = visit(j)
            if trees[j].mass == mass:
                pieces.append(word)
            else:
                detached[trees[j].mass, trees[j].cut, word] += 1
        return "U"+"".join(pieces)+"D"

    return "".join(visit(i) for i in roots), detached


class PrunedForestTest(unittest.TestCase):
    def test_positions_and_physical_forest(self):
        for n in range(2, 36, 2):
            with self.subTest(n=n):
                paths = packed(n)
                top, insertions = encode(paths)
                self.assertEqual(decode(n, top, insertions), paths)
                detached = Counter((m, paths[m][s], word)
                                   for (m, s), word in insertions.items())
                self.assertEqual((top, detached), physical_pieces(n))

    def test_plateau_can_be_tied_or_far(self):
        paths = packed(16)
        _, insertions = encode(paths)
        choices = Counter(insertions.get((12, s), "") for s, e in peaks(paths[13])
                          if paths[13][s] == 10 and e-s == 2
                          and list(paths[14][s:e+1]) == [10, 10, 9])
        self.assertEqual(choices, {"": 8, "UD": 8})
        self.assertEqual(census(paths, 16, 0).disagreements, 8)
        self.assertEqual(census(paths, 16, 16).disagreements, 0)

    def test_three_distinct_nonempty_excursions(self):
        paths = packed(34)
        _, insertions = encode(paths)
        expected = {1904: "UUUUUUUUDDDDDDDD", 4268: "UUUDDUDUUUUDDDDD",
                    4294: "UUUUUDDDDUDUUDDD"}
        for s, word in expected.items():
            self.assertEqual(paths[28][s], 24)
            self.assertEqual(insertions[28, s], word)
            self.assertEqual(list(paths[30][s:s+17]), [26, 25]*8+[24])
        self.assertEqual(census(paths, 34, 34).disagreements, 6)

    def test_invalid_insertions(self):
        paths = packed(4)
        top, data = encode(paths)
        key, = data
        with self.assertRaises(ValueError):
            decode(4, top, {key: "UUDD"})
        with self.assertRaises(ValueError):
            decode(4, top, {(2, 0): "UD"})
