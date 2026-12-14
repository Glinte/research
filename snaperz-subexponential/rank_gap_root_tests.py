"""Verify exact root graph path counts and intrinsic child lists."""

from collections import Counter, defaultdict
from functools import lru_cache
import unittest

from rank_gap_root import Event, graph, local_children, paths, statistics
from rank_gap_word import marks, widest
from rank_release_images import Lap


def direct(lap):
    """Build the complete unpruned event forest by following next contacts."""
    rows = lap.rows[1:] + lap.rows[:1]
    events = list(marks(rows))
    children = {}
    forests = []
    depth = Counter()
    parents = defaultdict(list)
    for t, candidates in enumerate(events):
        for a, (_, row) in candidates.items():
            b = len(row)
            node = Event(a, row)
            if b < lap.n:
                u = next(j for j in range(t+1, len(rows)) if lap.masks[j] >> b & 1)
                parents[u, b].append(node)
            if a == 1:
                d, tick = 0, t
                while b < lap.n:
                    tick = next(j for j in range(tick+1, len(rows)) if lap.masks[j] >> b & 1)
                    b = len(events[tick][b][1])
                    d += 1
                depth[d] += 1
            seen = tuple(parents[t, a])
            assert children.setdefault(node, seen) == seen
            if len(node.row) == lap.n:
                forests.append(node)
    return children, forests, depth, len(set(map(widest, events)))


class RootTests(unittest.TestCase):
    def test_graph(self):
        for n in range(2, 22):
            lap = Lap(n)
            all_nodes, sinks, depths, alphabet = direct(lap)
            self.assertEqual(len(set(sinks)), len(sinks))
            self.assertLessEqual(len(all_nodes), (n-1)**2 * alphabet)
            families = defaultdict(list)
            for parent, kids in all_nodes.items():
                self.assertEqual(len(set(kids)), len(kids))
                self.assertEqual(tuple(local_children(parent)), kids)
                current = set(kids)
                for other in families[parent.cut]:
                    self.assertTrue(current.isdisjoint(other) or
                                    current <= other or other <= current)
                families[parent.cut].append(current)
            children, hits = graph(n)

            @lru_cache(maxsize=None)
            def keep(node):
                return node.cut == 1 or any(keep(x) for x in all_nodes[node])

            wanted = {v: tuple(x for x in kids if keep(x))
                      for v, kids in all_nodes.items() if keep(v)}
            self.assertEqual(children, wanted)
            self.assertEqual(paths(children, n), hits)
            result, hist = statistics(children, n)
            self.assertEqual(hist, depths)
            self.assertEqual(result[1], len(lap.rows))
            self.assertLessEqual(result[1], result[-1])

    def test_cap(self):
        with self.assertRaises(RuntimeError):
            graph(19, 100)
