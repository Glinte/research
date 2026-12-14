"""Cross-check all leaf intervals, right components and endpoint charges."""

import unittest
from collections import defaultdict

from rank_cover import contacts
from rank_gap_band_tests import witnesses
from rank_gap_tapes import indexed, scanned, statistics
from rank_release_images import Lap, links


def endpoints(rows):
    masks = list(map(contacts, rows))
    width = len(rows[0])
    for a in range(width):
        for b in range(a+2, width+1):
            for t in links(masks, a, b, 1):
                if t > 0:
                    row = rows[t-1][a:b]
                    yield tuple(x-row[0] for x in row)


class TapeTests(unittest.TestCase):
    def test_indexed(self):
        for n in range(2, 22):
            lap = Lap(n)
            layout, pieces = indexed(n)
            self.assertEqual(layout.period, len(lap.rows))
            self.assertEqual(layout.expand(pieces), tuple(lap.rows[1:]+lap.rows[:1]))
            other, blocks = scanned(n)
            self.assertEqual(other.span, layout.span)
            self.assertEqual(blocks, pieces)
            self.assertLessEqual(len(layout.times()), 2*len(layout.span))

    def test_every_occurrence(self):
        repeated = split = 0
        for n in range(2, 23):
            layout, pieces = scanned(n)
            lap = Lap(n)
            rows = lap.rows[1:]+lap.rows[:1]
            stack = [(layout.sinks, 0)]
            while stack:
                group, start = stack.pop()
                for v in group:
                    length = layout.span[v]
                    if v.cut > 1:
                        offset = v.cut
                        for item in pieces[v]:
                            width = len(item.row)
                            offset += width
                            # The next component may use the zero padding
                            # beyond this component's actual support.
                            limit = rows[start][offset] if offset < n else n
                            cycle = tuple(item.rows(length))
                            self.assertLessEqual(len(cycle), item.bound(length))
                            repeated += len(cycle) < length
                            for h in range(length):
                                at = rows[start+h]
                                block = cycle[h % len(cycle)]
                                if offset < n:
                                    self.assertEqual(at[offset], limit)
                                self.assertLess(item.site+block[-1], limit)
                                for j in range(width):
                                    absolute = item.site+j
                                    self.assertEqual(block.count(j),
                                                     at.count(absolute) if absolute < limit else 0)
                        split += len(pieces[v]) > 1
                        stack.append((layout.children[v], start))
                    start += length
        self.assertGreater(min(split, repeated), 0)

    def test_endpoint_charges(self):
        # Partition every witness into a leaf, a component or a time seam.
        for n in range(2, 18):
            layout, pieces = scanned(n)
            local = set()
            for v, group in pieces.items():
                for piece in group:
                    cycle = tuple(piece.rows(layout.span[v]))
                    rows = [cycle[i % len(cycle)] for i in range(layout.span[v])]
                    local.update(endpoints(rows))
            lap = Lap(n)
            seams = defaultdict(set)
            whole = set()
            for start, stop, a, b, y in witnesses(lap):
                whole.add(y)
                group, tick = layout.sinks, 0
                while True:
                    for v in group:
                        end = tick+layout.span[v]
                        if end > start:
                            break
                        tick = end
                    if end < stop:
                        # Identical vertex words give the same possible
                        # answers at the same seam inside one child list.
                        seams[group, v].add(y)
                        break
                    if v.cut == 1:
                        self.assertEqual(stop-start, 1)
                        self.assertEqual(y, tuple(x-v.row[a] for x in v.row[a:b]))
                        break
                    if a >= v.cut:
                        self.assertIn(y, local)
                        break
                    self.assertLessEqual(b, v.cut)
                    group = layout.children[v]
            self.assertTrue(local <= whole)
            self.assertTrue(all(len(x) <= (n-1)**2 for x in seams.values()))
            self.assertLessEqual(len(whole-local), 2*n*n*len(layout.span))

    def test_measured(self):
        layout, pieces = scanned(25)
        self.assertEqual(statistics(layout, pieces),
                         (3753, 239, 151, 428, 120, 9, 428, 947))
