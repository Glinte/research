"""Verify the reduction to interior marks and paired edge strips."""

import unittest
from math import comb

from rank_cover import contacts, step
from rank_gap_edge import cycles, groups, packing, project, split
from rank_gap_forest import Forest, normalize
from rank_release_images import Lap


def rebuild(left, middle, right):
    q = left[-1]+2 if left else 0
    x = left+tuple(q+i for i in middle)
    return step(x+tuple(x[-1]+2+i for i in right))


class EdgeTests(unittest.TestCase):
    def test_isolated_cycles(self):
        f = Forest(19)
        members, = (g for label, g in groups(f, 4) if label == (0, 16, 4, 3, 2))
        table, = split(f, members, 4)[1].values()
        self.assertEqual(sorted((p, len(g)) for p, g in cycles(table)),
                         [(30, 2), (42, 1), (44, 1), (56, 2), (106, 1)])

    def test_projection(self):
        cases = set()
        for n in range(4, 21):
            lap = Lap(n)
            f = Forest(n)
            for v, (t, a, site) in f.first.items():
                span = f.span[v]
                w = len(v.row)
                if w < 4:
                    continue
                d = (w-2)//2
                late, piece = project(v, span, d)
                if late:
                    for i in late:
                        self.assertTrue(all(not lap.masks[s] >> (a+i) & 1
                                            for s in range(t-span, t-1)))
                    continue
                l, k = len(piece.left), w-len(piece.right)
                cases.add((bool(l), k < w))
                self.assertEqual(piece.rows, tuple(normalize(row[a+l:a+k])
                                                   for row in lap.rows[t-span+1:t]))
                self.assertEqual(rebuild(piece.left, piece.rows[-1], piece.right), v.row)
                for side in (piece.left, piece.right):
                    self.assertTrue(all(x <= i for i, x in enumerate(side)))
                union = 0
                for row in piece.rows:
                    union |= contacts(row)
                self.assertEqual(union, (1 << (k-l))-2)
                if l:
                    self.assertLessEqual(span, comb(2*l, l)//(l+1))
        self.assertEqual(cases, {(False, True), (True, False), (True, True)})

    def test_groups(self):
        for n in range(4, 21):
            for prefix in (True, False):
                f = Forest(n, prefix=prefix)
                parent = {e.event: p for p, links in f.children.items() for e in links}
                for d in (1, 2, 4):
                    for label, members in groups(f, d):
                        moved, tables = split(f, members, d)
                        rows = {v.row for group in moved.values() for v in group}
                        self.assertEqual(len(rows)+sum(map(len, tables.values())),
                                         len(members)-1)
                        for group in moved.values():
                            self.assertTrue(all(parent[v] == parent[members[0]] for v in group))
                        for (left, right), table in tables.items():
                            kept = tuple(packing(table))
                            self.assertEqual(len({h[-1] for h in table.values()}), len(table))
                            if left:
                                l = len(left)
                                bound = 2*comb(2*l, l)//(l+1)-3
                                self.assertLessEqual(len(table), bound*len(kept))
                            else:
                                self.assertEqual(len(table), len(kept))
                                thresholds = set()
                                for v, history in table.items():
                                    k = len(v.row)-len(right)
                                    z = v.row[k-1]
                                    thresholds.add(z)
                                    self.assertTrue(all(row[-1] < z for row in history))
                                    self.assertEqual(len(set(history)), len(history))
                                    self.assertEqual(step(history[-1]), v.row[:k])
                                self.assertEqual(len(thresholds), 1)
