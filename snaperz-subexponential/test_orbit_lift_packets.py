from itertools import product
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from controlled_peak import positions
from defect_front import front
from facilitated_sweep import layers, scheduled
from orbit_lift_endpoints import local_deadlines, positions as gap_positions
from orbit_lift_packets import (
    concatenate, packet, prefix_certificate, reflected_sample, wave_source,
)
from reflection_bridge import contact_reflection_diagonal as reflection
from resume_layers import retime
from snaperz import sweep


class ReflectionPackets(unittest.TestCase):
    def test_prefix_certificate(self):
        self.assertEqual(prefix_certificate(), (62, 8))

    def test_front(self):
        rng = Random(419)
        period = ("021002", "011011", "002021", "002021", "011011", "021002")
        for size, copies in ((0, 1), (6, 2), (7, 9), (24, 21)):
            bits = [rng.randrange(2) for _ in range(size)]
            z = wave_source(bits, copies)
            p = 4*(2+size)
            bound = 6*copies+3
            times = local_deadlines(z, bound)
            self.assertEqual(max(times), bound)
            self.assertEqual(times[-1], bound)
            u, v = layers(len(z))
            for t in range(bound+1):
                loc = gap_positions(z)
                for j in range(6*copies):
                    if t <= j+2:
                        expected = period[t % 6]
                    elif t == j+3:
                        expected = "100100"
                    elif t == j+4:
                        expected = "200200"
                    else:
                        continue
                    i = 2*(p+j)
                    self.assertEqual(i-loc[i], int(expected[j % 6]))
                z = scheduled(scheduled(z, u), v)

    def verify_word(self, x):
        self.assertIsNone(front(x))
        self.assertEqual(x[0] % 2, 0)
        self.assertEqual(reflection(x), x)
        unseen = set(range(len(x)))
        for _ in range(len(x)):
            for i, site in enumerate(positions(x)):
                if site == i:
                    unseen.discard(i)
            x = sweep(x)
        self.assertFalse(unseen)

    def test_all_first_packets(self):
        words = set()
        for bits in product(range(2), repeat=4):
            z = wave_source(bits, 2)
            y = reflected_sample(z, 0)
            self.assertEqual(retime(y), z)
            self.assertEqual(reflection(y), y)
            x = packet(24, bits)
            for _ in range(12):
                y = inverse_sweep(y)
            self.assertEqual(x, y)
            for t in range(28):
                self.assertEqual(y[-1], int(t == 27))
                y = sweep(y)
            w = concatenate(24, [bits])
            self.assertEqual(w, x+(24,)+(0,)*23)
            self.verify_word(w)
            words.add(w)
        self.assertEqual(len(words), 16)

    def test_multiple_packets(self):
        rng = Random(235)
        for b in (24, 48):
            choices = [[rng.randrange(2) for _ in range(a//4-2)] for a in (b, 4*b)]
            x = concatenate(b, choices)
            self.assertEqual(len(x), 16*b)
            self.verify_word(x)

    def test_guards(self):
        with self.assertRaises(ValueError):
            wave_source([2], 2)
        with self.assertRaises(ValueError):
            wave_source([], 0)
        with self.assertRaises(ValueError):
            packet(24, ())
        with self.assertRaises(ValueError):
            concatenate(23, [])
        with self.assertRaises(ValueError):
            reflected_sample((0, 1, 0, 3), 1)
