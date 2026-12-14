import unittest

from snaperz import states, sweep
from terminal_atoms import factor, size
from terminal_passage import one
from terminal_profile import cut, decode, encode, head, parse
from terminal_section import marker
from terminal_table import row
from terminal_word import front
from test_terminal_atoms import vertices


def pair(v):
    return front(v), front(v.cross(v.turn.read()))


class ProfileTest(unittest.TestCase):
    def test_equal_periodic_cuts_with_different_atoms(self):
        x = (1, 1, 2, 0, 1, 2, 1, 1, 2, 1, 0, 0, 2, 0)
        y = (3, 0, 0, 3, 0, 0, 2, 1, 2, 1, 0, 0, 2, 0)
        origin = x, y
        sizes = tuple(size(factor(marker(v).mirror()).atom) for v in origin)
        self.assertEqual(sizes, (14, 8))
        visited = [set(), set()]
        for _ in range(53):
            self.assertEqual(cut(x), cut(y))
            visited[0].add(x)
            visited[1].add(y)
            x, y = sweep(x), sweep(y)
        self.assertEqual((x, y), origin)
        self.assertEqual(len(visited[0] | visited[1]), 106)
        for v, duration in zip(origin, (77, 74)):
            u = v[:-2]
            hits = []
            for t in range(1, 54):
                u = sweep(u)
                if u[-1]:
                    hits.append(t)
            self.assertEqual((u, hits), (v[:-2], [2, 3]))
            for _ in range(duration):
                self.assertTrue(v)
                v = sweep(v)
                if v[-1]:
                    v = v[:-1]
            self.assertFalse(v)

    def test_intervals(self):
        for n in range(2, 11):
            for v in vertices(n):
                x = row(v)
                p = one(v)
                trace = [cut(x)]
                for _ in range(p.ticks):
                    x = sweep(x)
                    trace.append(cut(x))
                a, b = pair(v)
                self.assertEqual(encode(a, b, len(v.turn.z)), trace)
                self.assertEqual(head(trace), a.head)
                self.assertEqual(decode(n, trace, p.end.turn.a), (a, b))

    def test_cyclic_parse(self):
        for n in range(2, 11):
            pool = set(states(n))
            while pool:
                x = start = pool.pop()
                trace, expected = [], {}
                while True:
                    m = marker(x)
                    if m is not None:
                        expected[len(trace)] = pair(m.mirror())
                    trace.append(cut(x))
                    x = sweep(x)
                    if x == start:
                        break
                    pool.remove(x)
                self.assertEqual(parse(n, trace), expected)
