"""Check repeated prefixes, strip phases, and synchronized offsets."""

from collections import defaultdict
from itertools import combinations
from math import lcm
import unittest

from rank_cover import step
from rank_gap_products import Copy, align, census, copies, period, replay
from rank_gap_tapes import Piece, scanned
from rank_release_images import Lap


def explicit(layout, rows):
    """Visit all paths, testing the whole right interval by direct sweeps."""
    pairs = {}
    for z, base in layout.start.items():
        seen = defaultdict(list)
        right = len(z.row)
        stack = [(z, 0)]
        while stack:
            v, offset = stack.pop()
            for x in layout.children[v]:
                stack.append((x, offset))
                left = len(x.row)
                start = base+offset
                initial = current = rows[start][left:right]
                for i in range(layout.span[x]):
                    assert current == rows[start+i][left:right]
                    current = step(current)
                    if current == initial:
                        seen[x].append(Copy(offset, i+1))
                        break
                offset += layout.span[x]
        for x, paths in seen.items():
            if len(paths) < 2:
                continue
            left = len(x.row)
            first = rows[base+paths[0].offset][:left]
            assert all(rows[base+c.offset][:left] == first for c in paths)
            assert len({rows[base+c.offset][left:right] for c in paths}) == len(paths)
            pairs[x, z] = tuple(sorted(paths))
    return pairs


class ProductTests(unittest.TestCase):
    def test_strip_clocks(self):
        parts = (Piece(0, (0, 0)), Piece(3, (0, 0, 0)))
        self.assertEqual(period(parts, 10), 10)
        self.assertEqual(period(parts, 9), 0)
        self.assertEqual(period(parts, 4), 0)
        self.assertEqual(period(parts, 20), 10)

    def test_all_paths(self):
        for n in [*range(2, 20), 25, 28, 29]:
            layout, pieces = scanned(n)
            want = explicit(layout, Lap(n).rows)
            self.assertEqual(dict(copies(layout, pieces)), want)
            for minimum in (2, 3):
                filtered = {key: tuple(p for p in paths
                                       if minimum*p.period <= layout.span[key[0]])
                            for key, paths in want.items()}
                self.assertEqual(dict(copies(layout, pieces, minimum)),
                                 {k: v for k, v in filtered.items() if len(v) > 1})
        self.assertTrue(want)
        with self.assertRaises(ValueError):
            list(copies(layout, pieces, 0))

    def test_align(self):
        # The lower offsets must align on BOTH upper strips.
        lower = [Copy(0, 3), Copy(78, 4), Copy(90, 2), Copy(150, 5)]
        upper = [Copy(0, 2), Copy(180, 5), Copy(450, 6)]
        for a in range(2, len(lower)+1):
            for b in range(2, len(upper)+1):
                for cap in range(1, 62):
                    got = align(lower[:a], upper[:b], cap)
                    ok = [(x, y, lcm(*(c.period for c in x+y)))
                          for x in combinations(lower[:a], 2)
                          for y in combinations(upper[:b], 2)
                          if all((x[1].offset-x[0].offset) % c.period == 0 for c in y)]
                    options = [v for v in ok if v[-1] <= cap]
                    if options:
                        self.assertIn(got, options)
                    else:
                        self.assertIsNone(got)

    def test_census(self):
        self.assertEqual(census(*scanned(31)), (57, 2, 17, 5, 0))

    def test_packed_square(self):
        starts = (670336, 764776, 1491652, 1586092)
        self.assertTrue(replay(58, (34, 44, 58), starts, 511, 24))
        self.assertFalse(replay(58, (34, 44, 58), starts, 511, 23))
        self.assertFalse(replay(58, (34, 44, 58), starts[:3]+(1586093,), 511, 24))
