"""Compare complete signed chains, all restricted walks, and packed counts."""

import unittest

from arithmetic_return_family import inverse_sweep
from peak_gap_graph import Graph, Walk, crossing, forward, motion_center
from peak_gap_passage import lift
from peak_gap_ports import PortGraph, incoming, port
from peak_gap_release import gap, last
from snaperz import states


def literal_chain(graph, v, motion, steps):
    weight = hits = 0
    start, direction = v, motion
    for _ in range(steps):
        if motion:
            h, _ = forward(v)
            edge = graph.motion(v)
            z = edge.other
            times = 1 if v == z else 2
            weight += times * (1+edge.ticks+2*h-last(v)-last(z))
            hits += times * edge.ticks * (h == len(v)-1)
            if v == z:
                center = motion_center(edge.center, h, edge.ticks)
                return start, direction, Walk(start, weight, hits, center)
        else:
            z = crossing(v)
            if v == z:
                center = inverse_sweep(lift(v))
                return start, direction, Walk(start, weight, hits, center)
        v, motion = z, not motion
    return v, motion, Walk(v, weight, hits, None)


class TestPorts(unittest.TestCase):
    def test_all_chains(self):
        slow, fast = Graph(), PortGraph()
        for m in range(1, 9):
            for x in states(m):
                if gap(x) == 1 or gap(forward(x)[1]) != 0:
                    continue
                edge = slow.motion(x)
                for i in range(2):
                    v = port(x, i)
                    self.assertEqual(incoming(v, i == 0), x)
                    self.assertEqual(fast.skip(v, i == 0, None),
                                     literal_chain(slow, v, i == 0, edge.ticks-1))

    def test_all_walls(self):
        slow, fast = Graph(), PortGraph()
        for m in range(1, 9):
            for x in states(m):
                if gap(x) == 1:
                    continue
                for r in range(last(x), forward(x)[0]+1):
                    self.assertEqual(fast.walk(x, r), slow.walk(x, r))

    def test_counts(self):
        slow, fast = Graph(), PortGraph()
        for n in range(1, 31):
            self.assertEqual(fast.count(n), slow.count(n))
        self.assertGreater(fast.chains, 100)


if __name__ == "__main__":
    unittest.main()
