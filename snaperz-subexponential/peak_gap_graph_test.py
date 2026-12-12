"""Check the all-rank reflection graph against ordinary sweeps."""

import unittest

from arithmetic_return_family import inverse_sweep
from peak_gap_graph import Graph, backward, column, crossing, decode, forward, reflect
from peak_gap_passage import lift
from peak_gap_release import gap, last
from snaperz import reference_count, states, sweep


class TestGraph(unittest.TestCase):
    def test_columns(self):
        for m in range(1, 9):
            columns = set()
            for x in states(m):
                if gap(x) == 1:
                    continue
                h, y = forward(x)
                self.assertEqual(backward(y), (x, h-last(x)))
                self.assertEqual(crossing(crossing(x)), x)
                for r in range(last(x), h+1):
                    z = column(x, r)
                    self.assertEqual(decode(z), x)
                    self.assertNotIn(z, columns)
                    columns.add(z)
            self.assertEqual(columns, {z for z in states(m+1) if gap(z) == 0})

    def test_all_arcs(self):
        graph = Graph()
        for m in range(1, 10):
            for y in states(m):
                if gap(y) == 1:
                    continue
                initial = inverse_sweep(y)
                rows = [initial]
                v = y
                while last(v) < last(initial):
                    rows.append(v)
                    v = sweep(v)
                z = reflect(rows[-1])
                match = graph.arc(y)
                self.assertEqual(match.other, z)
                self.assertEqual(graph.arc(z).other, y)
                self.assertEqual(match.ticks, len(rows))
                self.assertEqual(match.center, rows[len(rows)//2] if y == z else None)

    def test_release_permutation(self):
        graph = Graph()
        for m in range(1, 9):
            for x in states(m):
                if gap(x) == 1:
                    continue
                arc = graph.motion(x)
                z = arc.other
                self.assertEqual(graph.motion(z).other, x)
                t = 2*forward(x)[0]-last(x)-last(z)+arc.ticks+1
                y = lift(x)
                for _ in range(t):
                    y = sweep(y)
                self.assertEqual(y, lift(crossing(z)))

    def test_laps(self):
        graph = Graph()
        for n in range(1, 31):
            known = reference_count(n)
            root = x = (n,) + (0,)*(n-1)
            visits = 0
            for i in range(known["period"]):
                if i == known["period"]//2:
                    known["center"] = x
                visits += x[-1]
                x = sweep(x)
            self.assertEqual(root, x)
            known["visits"] = visits
            self.assertEqual(graph.count(n), known)


if __name__ == "__main__":
    unittest.main()
