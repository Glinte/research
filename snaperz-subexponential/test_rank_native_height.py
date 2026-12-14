"""Cross-check the native height graph on literal periodic-boundary trajectories."""

from itertools import accumulate
from unittest import TestCase

from height_two_certificate import cyclic_accepts
from rank_native_height import DEPTH, SIZE, certificate, construct
from ring_dynamics import ring_inverse


def native_pairs(k, mass):
    if k == 0:
        if mass == 0:
            yield ()
        return
    for pair_mass in range(0, mass+1, 2):
        for suffix in native_pairs(k-1, mass-pair_mass):
            yield (0, pair_mass) + suffix
            for a in range(1, pair_mass, 2):
                yield (a, pair_mass-a) + suffix


def lift(x, start):
    h = tuple(accumulate((a-1 for a in x[:-1]), initial=start))
    assert h[-1] + x[-1] - 1 == start
    return h


def survives(x):
    h = lift(x, 0)
    base = -min(h)
    for _ in range(DEPTH+1):
        if not all(a in range(SIZE) for a in lift(x, base)):
            return False
        base += (x[-1] > 0) - x[-1] * (x[0] == 0)
        x = ring_inverse(x)
    return True


class NativeHeight(TestCase):
    def test_components(self):
        cycles, branches, bound = certificate()
        self.assertEqual(cycles, {(10, 0, 10): 4, (6, 1, 6): 2,
                                  (6, 2, 6): 2, (6, 3, 6): 1})
        self.assertEqual(branches, [(26, 41, 638028), (27, 42, 660212)])
        self.assertEqual(bound, 1576)

    def test_rings(self):
        graph, _ = construct()
        accepted = 0
        for n in range(2, 13, 2):
            for x in native_pairs(n//2, n):
                h = lift(x, 0)
                if max(h)-min(h) >= SIZE:
                    continue
                labels = [a - min(h) + SIZE * ((i+1) % 2) for i, a in enumerate(h)]
                answer = cyclic_accepts(graph, labels)
                self.assertEqual(answer, survives(x), x)
                if answer:
                    accepted += 1
                    for _ in range(3):
                        x = ring_inverse(x)
                    start = x
                    for _ in range(60):
                        x = ring_inverse(x)
                    self.assertEqual(x, start)
        self.assertGreater(accepted, 10)
