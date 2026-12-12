import unittest

from gap_clock import Weights, lap_clock
from gap_search import Profile, _constraints, _distinct, count, graph_audit, search
from snaperz import reference_count


def inspect(clock):
    """Check all numerical components and pruning rules against full-lap clocks."""
    w, p = clock.weights, None
    for i, t in enumerate(clock.layers):
        last = i+1 == len(clock.layers)
        graph, killed = _constraints(w, p, last, len(t.X)-1)
        vals = [edge for pair in zip(t.X, t.Y) for col in pair for edge in col]
        assert all(not vals[j][0] for j in killed)
        dom = set()
        for owner, sites, root, required, entries in graph:
            s, f = vals[sites[0]]
            assert all(vals[j][0] == s for j in sites)
            assert not required or s
            dom.add((owner, bool(s)))
            if s:
                assert any(f == h and all(vals[j][1] == d for j, d in row)
                           for h, row in entries)
        assert len(dom) == len({k for k, _ in dom})
        if last:
            return
        size = len(clock.layers[i+1].X[0])
        assert _distinct(w, t.X, size)
        assert _distinct(w, t.Y, size)
        pairs = set()
        for x, y in list(zip(t.X, t.Y))[2:]:
            for (s, f), (r, g) in zip(x, y):
                assert bool(s) == bool(r)
                if s:
                    pairs.add((s, r, w.sub(f, g)))
        assert len({x for x, _, _ in pairs}) == len({y for _, y, _ in pairs}) == len(pairs)
        p = Profile(size, (t.X[0], t.Y[0]), (t.X[1], t.Y[1]), tuple(sorted(pairs)))


class GapSearchTests(unittest.TestCase):
    def test_control(self):
        for n in range(2, 17):
            for w in (Weights(2), Weights(12, 5), Weights(8, 3, binary=True)):
                inspect(lap_clock(n, w))

    def test_count(self):
        for n in range(1, 5):
            self.assertEqual(count(n, 3), reference_count(n))
        self.assertIsNone(count(4, 2))

    def test_limits(self):
        for w in (Weights(2), Weights(8, 3, binary=True)):
            self.assertIsNone(search(4, w, 3, limits=(1, 1, 3)))
            a, clock = search(4, w, 3, limits=(1, 2, 3))
            self.assertEqual(a, clock.verify())
            self.assertEqual(a, lap_clock(4, w).verify())

    def test_all_lengths(self):
        start, period, audit = graph_audit(3, 2)
        self.assertEqual((start, period), (5, 4))
        self.assertEqual([x for x, _ in audit], [1, 1, 39, 188, 18, 10, 10, 10, 10])
        self.assertEqual([x for _, x in audit], [(0,), (1,), (0,)]+[()]*6)
        for n in range(2, 21):
            a = search(n, Weights(2), 3)
            self.assertEqual(a is not None, n <= 4)
