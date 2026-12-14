import unittest

from snaperz import states, sweep
from terminal_passage import one
from terminal_profile import cut, decode, encode, head, parse
from terminal_section import marker
from terminal_table import row
from terminal_word import front
from test_terminal_atoms import vertices


def pair(v):
    return front(v), front(v.cross(v.turn.read()))


class ProfileTest(unittest.TestCase):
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
