"""Check marked contact ranges, isolated inverse lifts, and the selected forest."""

from collections import defaultdict
import unittest

from rank_gap_forest import Forest, Link, normalize, unpack, witnesses
from rank_release_images import Lap
from test_rank_merge import endpoints


def literal(n):
    lap = Lap(n)
    history = defaultdict(list)
    active = {}
    last = [0]*(n+1)
    for t, row in enumerate(lap.rows[1:]+[lap.rows[0]], 1):
        for c, s, a, b, v in witnesses(row, last, t):
            group = []
            for u, i, j in list(active):
                if c in (i, j):
                    for child in active.pop((u, i, j)):
                        group.append(Link(t-u, i-a, child))
            if a or b < n:
                active.setdefault((t, a, b), []).append(v)
            history[v].append((t-s, sorted(group)))
    assert not active
    return lap, history


class ForestTests(unittest.TestCase):
    def test_isolated_children(self):
        duplicates = 0
        for n in range(2, 22):
            lap, history = literal(n)
            forest = Forest(n)
            self.assertEqual(set(history), set(forest.span))
            self.assertEqual(forest.period, len(lap.rows))
            for v, occurrences in history.items():
                length, children = unpack(v)
                self.assertEqual(occurrences, [(length, sorted(children))]*len(occurrences))
                self.assertEqual(length, forest.span[v])
                self.assertTrue(set(forest.children[v]) <= set(children))
                duplicates += len(children)-len({x.event for x in children})
            placed = set()
            for t, a, v in forest.placements():
                self.assertNotIn(v, placed)
                placed.add(v)
                self.assertEqual(v.row, normalize(lap.rows[t % forest.period][a:a+len(v.row)]))
                self.assertTrue(lap.masks[t-1] >> (a+v.cut) & 1)
            self.assertEqual(placed, set(history))
        self.assertGreater(duplicates, 0)

    def test_endpoint_count(self):
        for n in range(2, 20):
            forest = Forest(n)
            rows = set().union(*endpoints(n)[1].values())
            self.assertTrue({v.row for v in forest.span} <= rows)
            self.assertLessEqual(len(forest.span), (n-1)*len(rows))
            self.assertLessEqual(len(rows), (n-1)*len(forest.span))
