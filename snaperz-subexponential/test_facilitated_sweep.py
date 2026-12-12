from itertools import permutations, product
import unittest

from controlled_peak import positions
from facilitated_sweep import (dyck, fredkin_sweep, gaps, idle_count, layers,
                               offsets, scheduled, toggle, turn)
from snaperz import reference_count, states, sweep


def occupancy(word):
    return tuple(map(len, word.split("0")))


def binary(x):
    return "0".join("1"*a for a in x)


def ordinary_lap(x):
    lap = [x]
    y = sweep(x)
    while y != x:
        lap.append(y)
        y = sweep(y)
    return lap


class FacilitatedTests(unittest.TestCase):
    def test_all_binary_words(self):
        for size in range(13):
            for seq in product("01", repeat=size):
                w = "".join(seq)
                self.assertEqual(fredkin_sweep(w), binary(sweep(occupancy(w))))

    def test_particle_toggles(self):
        for n in range(1, 10):
            for x in states(n):
                z = gaps(x)
                self.assertEqual(scheduled(z, range(n-1)), gaps(sweep(x)))
                w = list(z)
                for i in range(n-1):
                    moved = toggle(w, i)
                    self.assertEqual(toggle(w, i), moved)
                    self.assertEqual(tuple(w), z)

    def test_rotation_tape(self):
        for n in range(1, 8):
            seen = set()
            for x in states(n):
                w = dyck(x) + "0"
                for _ in range(2*n+1):
                    self.assertNotIn(w, seen)
                    seen.add(w)
                    w = turn(w)
                self.assertEqual(w, dyck(sweep(x)) + "0")

    def test_every_order(self):
        for n in range(1, 8):
            ordinary = [positions(x) for x in ordinary_lap((n,)+(0,)*(n-1))]
            for order in permutations(range(n-1)):
                d = offsets(n, order)
                z = (0,)*(n-1)+(n,)
                for t in range(len(ordinary)):
                    p = tuple(ordinary[(t+a) % len(ordinary)][j]
                              for j, a in enumerate(d)) + (n,)
                    self.assertEqual(z, tuple(b-a for a, b in zip(p, p[1:])))
                    if t:
                        self.assertNotEqual(z[-1], n)
                    z = scheduled(z, order)
                self.assertEqual(z[-1], n)

    def test_layers(self):
        for n in range(1, 33):
            a, b = layers(n)
            self.assertEqual(sorted([*a, *b]), list(range(n-1)))
            self.assertEqual(idle_count(n), reference_count(n))

    def test_domain(self):
        for n in [True, -1, 0, 3.5]:
            with self.assertRaises(ValueError):
                idle_count(n)
        with self.assertRaises(ValueError):
            offsets(4, [1, 1, 0])
