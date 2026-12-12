import itertools
import unittest

import snaperz
from pulse_lift_clock import erasure
from pulse_lift_extension import sweep
from pulse_lift_packets import (
    ascending_inverse, contact_coordinates, first_passage, layers, pop, record, reflect,
)
from pulse_lift_reverse import distance, retract


def positions(x):
    return tuple(i for i, a in enumerate(x) for _ in range(a))


def occupancy(w):
    return tuple(w.count(j) for j in range(len(w)))


def decreasing(x):
    return occupancy(sweep(positions(x), (1,)*(len(x)-1)))


class PacketTests(unittest.TestCase):
    def test_composition(self):
        for x in itertools.product(range(4), repeat=5):
            for i in range(1, len(x)):
                u, c = pop(x[:i])
                v, d = pop(((c,) if c else ())+x[i:])
                self.assertEqual((u+v, d), pop(x))

    def test_balanced(self):
        for n in range(1, 9):
            for x in snaperz.states(n):
                y = contact_coordinates(x)
                self.assertEqual(contact_coordinates(ascending_inverse(x)), snaperz.sweep(y))
                events, core = record(x)
                self.assertTrue(all(c == 1 for t, c in events))
                row = erasure(y)
                self.assertEqual((tuple(t for t, c in events), core), (row.times, row.core))

    def test_layers(self):
        for n in range(1, 9):
            k = (1,)*(n-1)
            for x in snaperz.states(n):
                w = positions(x)
                d = distance(w, k)
                q = layers(x)
                if d is None:
                    self.assertIsNone(q)
                    continue
                self.assertTrue(all(a >= 0 for a in q))
                self.assertEqual(sum(q), d)
                for i in range(w[-1]+1):
                    self.assertEqual(sum(q[:i]), distance(tuple(min(j, i) for j in w), k))
                u = sweep(w, k)
                total = int(u[-1] == 0)+sum(q[u[-1]:])
                self.assertEqual(total, 1+d-distance(u, k))

    def test_drop_clock(self):
        for m in range(2, 9):
            k = (1,)*(m-1)
            for x in snaperz.states(m):
                w = positions(x)
                p = w[-1]
                if not p:
                    continue
                events, core = record(x[:p])
                delay = x[p]-1
                expected = []
                for t, c in events:
                    expected.append(t+delay)
                    delay += c
                seen = set()
                observed = []
                while w not in seen:
                    seen.add(w)
                    y = retract(w, k)
                    if y[-1] < w[-1]:
                        observed.append(len(seen))
                    w = y
                self.assertEqual((observed, w[-1]), (expected, core))

    def test_ramp(self):
        prev = 1
        for n in range(2, 20):
            q = layers((1,)*n)
            self.assertEqual(q[0], n-1)
            if n > 2:
                t = erasure((1,)*(n-1)).times[-1]
                self.assertEqual(q[-1], t-prev)
                prev = t

    def test_first_passage(self):
        for n in range(2, 8):
            for x in snaperz.states(n):
                for b in range(1, n):
                    y = reflect(x, b)
                    self.assertEqual(reflect(y, b), x)
                    self.assertEqual(reflect(decreasing(x), b), ascending_inverse(y))
                    self.assertEqual(any(x[b:]), any(y[b:]))
                    if any(x[b:]):
                        continue
                    v = x
                    t = 0
                    while True:
                        v = decreasing(v)
                        t += 1
                        if any(v[b:]) or v == x:
                            break
                    expected = None if v == x else (t, v)
                    self.assertEqual(first_passage(x, b), expected)


if __name__ == '__main__':
    unittest.main()
