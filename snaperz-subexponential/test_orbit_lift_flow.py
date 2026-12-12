from collections import defaultdict
from itertools import product
import unittest

from fuss_sweep import inverse, words
from orbit_lift_flow import assemble, boxes, flow, isolated, packets, physical, predecessors
from ring_dynamics import ring_inverse
from test_bulk_stationary import compositions


def all_boxes(d, mass):
    for x in compositions(mass, 2*d):
        yield tuple(zip(x[::2], x[1::2]))


class PairFlow(unittest.TestCase):
    def test_ring_and_predecessors(self):
        for d in range(1, 5):
            for m in range(d+2):
                parents = defaultdict(set)
                for z in all_boxes(d, m):
                    x = physical(z)
                    self.assertEqual(boxes(x), z)
                    y = ring_inverse(x)
                    self.assertEqual(physical(flow(z)), y[1:]+y[:1])
                    parents[flow(z)].add(z)
                for z in all_boxes(d, m):
                    self.assertEqual(set(predecessors(z)), parents[z])
                    if m <= d:
                        degree = 1
                        if all(a+b == 1 for a, b in z):
                            degree += (-1)**sum(b for a, b in z)
                        self.assertEqual(len(parents[z]), degree)

    def test_isolated_bursts(self):
        for m in range(1, 8):
            for w in words(m, 2):
                self.assertEqual(isolated(w), tuple(a+2 for a in inverse(w, 2)))

    def test_subcritical_decomposition(self):
        for d in range(1, 6):
            for m in range(d):
                for z in all_boxes(d, m):
                    holes, data = packets(z)
                    self.assertEqual(len(holes), 2*(d-m))
                    self.assertEqual(sum(map(len, data.values())), m)
                    self.assertEqual(assemble(d, holes, data), z)
                    y = flow(flow(z))
                    y = y[-1:]+y[:-1]
                    image = {a: inverse(w, 2) for a, w in data.items()}
                    self.assertEqual(packets(y), (holes, image))

    def test_twisted_repetition(self):
        for m in (1, 2, 4, 6, 12):
            d = m+1
            w = (0,)*m
            z = boxes((2*m-1, 1)+(0,)*(2*m))
            for _ in range(5):
                self.assertEqual(packets(z), ((2*m, 2*m+1), {0: w}))
                stream = []
                for t in range(2*d):
                    stream.extend([t]*z[0][0])
                    z = flow(z)
                self.assertEqual(tuple(stream), w)
                for _ in range(d):
                    w = inverse(w, 2)

    def test_critical_returns(self):
        for d in range(1, 7):
            counts = defaultdict(int)
            for e in product(range(2), repeat=d):
                z = tuple((1-a, a) for a in e)
                total = [0]*d
                for t in range(1, 1000):
                    for i, (a, _) in enumerate(z):
                        total[i] += a
                    z = flow(z)
                    if all(a+b == 1 for a, b in z):
                        break
                self.assertLess(t, 1000)
                if len(set(e)) > 1:
                    self.assertEqual(total, [t//2]*d)
                    self.assertEqual(t % 2, 0)
                counts[tuple(b for _, b in z)] += 1
            self.assertEqual(len(counts), 2**(d-1))
            self.assertEqual(set(counts.values()), {2})

    def test_guards(self):
        with self.assertRaises(ValueError):
            assemble(2, (0,), {1: (0,)})
        with self.assertRaises(ValueError):
            assemble(3, (0, 5), {1: (0,), 3: (0,)})
        with self.assertRaises(ValueError):
            packets(((0, 1),))
        with self.assertRaises(ValueError):
            boxes((0, 1))
