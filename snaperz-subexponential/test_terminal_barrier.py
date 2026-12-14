import unittest

from prime_slices import unpack
from snaperz import states, sweep
from terminal_atoms import factor, size
from terminal_barrier import BarrierTable, Support, cuts, observed, right
from terminal_component import packed
from terminal_passage import one
from terminal_table import row
from terminal_turns import Link
from test_terminal_atoms import vertices
from test_terminal_turns import parked


def follow(v, k):
    arc = observed(v)
    for _ in range(k-1):
        arc = arc.then(observed(arc.end))
    return arc


class BarrierTest(unittest.TestCase):
    def test_atom_from_peak(self):
        for n in range(2, 11):
            for v in vertices(n):
                link = v.turn.read()
                if not isinstance(link, Link):
                    continue
                x = row(v)
                clipped = n-int(v.lower)
                path = []
                for t in range(one(v).ticks+1):
                    z, inside = unpack(x[:clipped])
                    path.append((t, z, inside[0]))
                    x = sweep(x)
                t, z, head = max(path, key=lambda a: len(a[1]))
                k = len(v.turn.code)-1-len(link.y)
                self.assertEqual((t, z, head), (k+link.i, link.terminal, link.j+link.s))

    def test_strict_example(self):
        v = next(v for v in vertices(6) if row(v) == (3, 0, 2, 0, 1, 0))
        self.assertIsNone(one(v).reduce()[2])
        p = observed(v)
        small, x, r = p.reduce()
        self.assertEqual((row(small.start), x, r), ((3, 0, 2, 0, 0), (), (1,)))
        self.assertEqual(p, small.lift(x, r))
        self.assertEqual(observed(small.start), small)
        self.assertEqual(small.lift(x, (3, 0, 0)),
                         observed(right(small.start, 4, (3, 0, 0))))
        x = (8,)+(0,)*7
        large = small.lift(x, r)
        self.assertEqual(large, observed(large.start))
        self.assertEqual(large.reduce(), (small, x, r))

    def test_all_short_runs(self):
        gains = 0
        for n in range(2, 10):
            for v in vertices(n):
                old = one(v)
                p = observed(v)
                for k in range(1, 5):
                    for margin in (0, n//2):
                        small, x, r = p.reduce(margin)
                        self.assertEqual(size(small.start)+len(x)+sum(r or ()), n)
                        self.assertEqual(p, small.lift(x, r))
                        if x or r:
                            self.assertEqual(small, follow(small.start, k))
                            a, b = p.start, small.start
                            for _ in range(k):
                                self.assertEqual(factor(a).atom, factor(b).atom)
                                a, b = one(a).end, one(b).end
                        if not margin:
                            self.assertEqual(small.reduce(), (small, (), None))
                            prev, left, _ = old.reduce()
                            self.assertEqual(left, x)
                            self.assertLessEqual(size(small.start), size(prev.start))
                            gains += int(size(small.start) < size(prev.start))
                    p = p.then(observed(p.end))
                    old = old.then(one(old.end))
        self.assertGreater(gains, 0)

    def test_every_cut(self):
        total = 0
        for n in range(2, 10):
            for v in vertices(n):
                for k in (1, 3):
                    p = follow(v, k)
                    for q, h, r in cuts(v, n):
                        if not p.silent(q):
                            continue
                        total += 1
                        small = follow(right(v, q, (0,)*h), k)
                        self.assertEqual(small.lift((), r), p)
                        if n > 8:
                            continue
                        for z in parked(h+2):
                            if sum(z) == 2:
                                self.assertEqual(small.lift((), z),
                                                 follow(right(v, q, z), k))
        self.assertGreater(total, 100)

    def test_power_masks(self):
        table = BarrierTable(1)
        for n in range(1, 8):
            for i, x in enumerate(states(n)):
                ticks = 51+i%31
                expected = 0
                y = x
                for _ in range(ticks):
                    y = sweep(y)
                    for j, a in enumerate(y):
                        if a:
                            expected |= 1 << j
                observed = Support()
                self.assertEqual(y, table._power(x, ticks, False, i**2, observed))
                self.assertEqual(observed.mask, expected)
        self.assertGreater(table.work["right"], 0)

    def test_packed(self):
        table = BarrierTable(1)
        for n in range(1, 26):
            expected = packed(n)
            got = table.packed(n)
            for k, v in vars(got).items():
                self.assertEqual(v, expected[k])
        result = table.packed(28)
        self.assertEqual((result.period, result.visits), (7520, 78))
        self.assertGreater(table.work["both"], 0)
