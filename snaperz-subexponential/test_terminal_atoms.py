from collections import Counter
import unittest

from snaperz import states, sweep
from terminal_atoms import Factors, cover, factor, missed, size
from terminal_component import Vertex, component
from terminal_lifts import advance, step
from terminal_turns import Link, enter
from test_terminal_turns import all_turns, parked


def vertices(n):
    for lower in (False, True):
        for w in all_turns(n-2-int(lower)):
            yield Vertex(lower, w)


def silent(x, h):
    for _ in range(h):
        x = sweep(x)
        if x and x[-1]:
            return False
    return True


def right_choices(y, mass):
    if y is None:
        if not mass:
            yield None
        return
    for z in parked(len(y)+mass):
        if sum(z) == mass:
            yield z


class AtomsTest(unittest.TestCase):
    def test_deadlines(self):
        for m in range(8):
            for x in states(m):
                for h in range(1, 13):
                    d = h+m
                    q = max(i for i in range(m+1)
                            if sum(x[:i]) == i and silent(x[:i], d-i))
                    self.assertEqual(missed(x, d), q)

    def test_canonical(self):
        for n in range(2, 10):
            for v in vertices(n):
                s = step(v, True)
                a = factor(v)
                self.assertEqual(a.expand(), v)
                self.assertEqual(a.flip(), factor(s.end))
                self.assertEqual(a.flip().expand(), s.end)
                p = step(a.atom, True)
                self.assertEqual(s.weight, p.weight)
                self.assertEqual(s.left, p.left + len(a.left))
                self.assertEqual(factor(a.atom).atom, a.atom)
                self.assertEqual(size(a.atom)+len(a.left)+sum(a.right or ()), n)
                self.assertTrue(silent(a.left, p.left))

    def test_all_extensions(self):
        atoms = []
        for n in range(2, 10):
            domain = set(vertices(n))
            atoms.extend(factor(v) for v in domain if factor(v).atom == v)
            for a in atoms:
                room = n-size(a.atom)
                h = step(a.atom, True).left
                for m in range(room+1):
                    for x in states(m):
                        if not silent(x, h):
                            continue
                        for y in right_choices(a.right, room-m):
                            b = Factors(a.atom, x, y)
                            self.assertEqual(factor(b.expand()), b)
                            domain.remove(b.expand())
            self.assertFalse(domain)

    def test_upper_encoding(self):
        for n in range(2, 10):
            for v in vertices(n):
                w = v.turn
                label = w.read()
                if isinstance(label, Link):
                    sigma = len(w.code)-1-len(label.y)+label.i
                    p = label.terminal
                else:
                    sigma = len(w.code)+1
                    p = label
                x = advance(p, -sigma)
                h = step(v, True).left
                self.assertEqual(missed(x, h), len(factor(v).left))

    def test_lower_constructions(self):
        for m in range(8):
            for u in states(m):
                if not cover(u, 1):
                    continue
                p = u+(1,)
                if not sweep(p)[-1]:
                    p += (1,)
                j = m+3-len(p)
                link = Link(p, 1, j, (0,)*(j-1), 0)
                for lower in (False, True):
                    for w in (enter(u), link.turn()):
                        v = Vertex(lower, w)
                        self.assertEqual(factor(v).atom, v)
                self.assertEqual(size(Vertex(False, link.turn())), m+5)

    def test_packed(self):
        for n, total, count, full in [(16, 44, 30, 20), (21, 699, 15, 8),
                                      (24, 64, 7, 4), (28, 1152, 43, 10)]:
            c = Counter(factor(v).atom for v, _ in component(n))
            self.assertEqual((sum(c.values()), len(c), sum(size(v)==n for v in c)),
                             (total, count, full))
