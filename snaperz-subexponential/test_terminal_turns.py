from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from peak_gap_portal import terminal_return
from prime_slices import unpack
from reverse_erasure import dual
from snaperz import reference_count, states, sweep
from terminal_release import birth
from terminal_turns import Edge, Link, Turn, enter, first, gap, packed, path, rho, second


def all_turns(d):
    for m in range(d+1):
        for z, c in product(states(d-m), states(m)):
            y = z
            for _ in range(1 + (c[0] if c else 0)):
                y = sweep(y)
                if y and y[-1]:
                    break
            else:
                yield Turn(z, c)


def parked(n):
    if not n:
        yield ()
    else:
        for x in parked(n-1):
            for a in range(n+1-sum(x)):
                yield (a,) + x


def all_links(d):
    for length in range(1, d):
        for w in states(length-1):
            t = w + (1,)
            z = sweep(t)
            s = 0
            while not z[-1]:
                z = sweep(z)
                s += 1
            for y in parked(d-length-1):
                h = 2+len(y)-sum(y)-s
                for i in range(1, h):
                    yield Link(t, i, h-i, y, s)


def literal(x):
    """Report the pre-release turns and elapsed times in the physical gap."""
    turns = []
    ascending = False
    t = m = 0
    while True:
        y = inverse_sweep(x)
        k = len(unpack(y)[1])
        if k > m:
            ascending = True
        if k < m and ascending:
            turns.append((t, x))
            ascending = False
        t += 1
        if y[-1]:
            return (y, t), turns
        x, m = y, k


def runs(n):
    """Count occupied terminal phases on the packed lap."""
    x = (1,)*n
    visits = 0
    while True:
        visits += x[-1]
        x = sweep(x)
        if x == (1,)*n:
            return visits


class TurnsTest(unittest.TestCase):
    def test_partition(self):
        for d in range(9):
            outer = set(states(d))
            inner = set(all_links(d))
            for w in all_turns(d):
                self.assertEqual(w.reflect().reflect(), w)
                label = w.read()
                if isinstance(label, Link):
                    inner.remove(label)
                    self.assertEqual(label.flip().flip(), label)
                    self.assertEqual(label.turn(), w)
                    self.assertEqual(label.flip().turn().read(), label.flip())
                    self.assertGreater(w.base - label.discount, 0)
                else:
                    outer.remove(label)
                    self.assertEqual(enter(label), w)
            self.assertFalse(outer)
            self.assertFalse(inner)
        for word in parked(7):
            self.assertEqual(rho(rho(word)), word)

    def test_turn_times(self):
        for d in range(9):
            for u in states(d):
                endpoint, expected = literal(u + (1, 1))
                self.assertEqual(gap(u + (1, 1)), endpoint)
                total = 1
                got = []
                for other, label, cost in path(u):
                    orig = other.reflect()
                    got.append((total+len(orig.code), orig.state))
                    if isinstance(label, Link):
                        k = len(orig.code)-1-len(label.y)
                        self.assertEqual(cost, 2*k+sum(other.code[1:k+1]))
                    total += cost
                self.assertEqual(got, expected)
                self.assertEqual(total-1, endpoint[1])
                self.assertEqual(total-1 == birth(u).lower_bound, len(got) == 1)
                reverse_turns = [x for x, _, _ in path(label)]
                self.assertEqual(reverse_turns, [w.reflect() for w, _, _ in path(u)][::-1])

    def test_edges(self):
        for d in range(1, 10):
            for u in states(d):
                v, t = terminal_return(u, 1)
                e = first(u)
                self.assertEqual((e.target, e.ticks), (dual(v), t))
                self.assertEqual(first(e.target), Edge(u, t, e.turns))
                v, t = terminal_return(dual(u), 2)
                e = second(u)
                self.assertEqual((e.target, e.ticks), (v, t))
                self.assertEqual(second(e.target), Edge(u, t, e.turns))

    def test_packed(self):
        for n in range(2, 25):
            p = packed(n)
            r = reference_count(n)
            self.assertEqual((p.period, p.epsilon, p.pulses(n), p.visits),
                             (r["period"], r["epsilon"], r["pulses"], runs(n)))

    def test_invalid_queries(self):
        for f, args in ((Turn((1,), ()).reflect, ()),
                        (Link((1,), 1, 1, (), 1).flip, ()),
                        (gap, ((2, 0),)), (packed, (1,))):
            with self.assertRaises(ValueError):
                f(*args)
