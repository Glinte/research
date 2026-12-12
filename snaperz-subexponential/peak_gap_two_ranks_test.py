"""Audit the elimination on every small Catalan row, including silent ones."""

import unittest

from arithmetic_return_family import inverse_sweep
from mass_prefix import project
from peak_gap_graph import Graph, Walk, crossing, forward, motion_center, pile, reflect
from peak_gap_passage import lift
from peak_gap_release import gap, last
from peak_gap_two_ranks import TwoRanks
from snaperz import reference_count, states, sweep


def literal_link(graph, u):
    v = pile(reflect(u), last(u))
    weight = visits = 0
    while True:
        arc = graph.motion(v)
        z = arc.other
        h = forward(v)[0]
        factor = 1 if v == z else 2
        weight += factor*(1+arc.ticks+2*h-last(v)-last(z))
        if h == len(v)-1:
            visits += factor*arc.ticks
        if v == z:
            return Walk(u, weight, visits, motion_center(arc.center, h, arc.ticks))
        if gap(z) == 0:
            return Walk(reflect(project(z, len(u))), weight, visits, None)
        v = crossing(z)
        if v == z:
            return Walk(u, weight, visits, inverse_sweep(lift(z)))


class TestTwoRanks(unittest.TestCase):
    def test_links(self):
        slow, fast = Graph(), TwoRanks()
        for m in range(1, 9):
            for u in states(m):
                got = fast.link(u)
                self.assertEqual(got, literal_link(slow, u))
                self.assertEqual(fast.link(got.other), Walk(u, got.weight, got.visits, got.center))
        self.assertGreater(fast.bypassed, 0)

    def test_endpoints(self):
        graph = TwoRanks()
        for m in range(1, 9):
            rows = set()
            for x in states(m):
                if gap(x) == 1:
                    continue
                h = forward(x)[0]
                arch = graph.motion(x)
                for r in range(last(x), h+arch.ticks%2):
                    v = graph.end(x, r)
                    self.assertNotIn(v.row, rows)
                    rows.add(v.row)
                    if r < h:
                        self.assertEqual(last(v.row), r+1)
                    else:
                        self.assertEqual(gap(v.row), gap(arch.other))
            for u in states(m):
                self.assertEqual(u in rows, gap(u) == 1 or graph.motion(crossing(u)).ticks % 2 == 1)

    def test_packed(self):
        for n in range(1, 31):
            table = TwoRanks()
            answer = table.count(n)
            expected = reference_count(n)
            x = (n,) + (0,)*(n-1)
            visits = 0
            for i in range(expected["period"]):
                if i == expected["period"]//2:
                    expected["center"] = x
                visits += x[-1]
                x = sweep(x)
            expected["visits"] = visits
            self.assertEqual(answer, expected)
            self.assertEqual(bool(table.levels), n % 2 == 1 and n > 1)


if __name__ == "__main__":
    unittest.main()
