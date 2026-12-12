import unittest

from controlled_peak import positions
from defect_front import front
from facilitated_sweep import layers, scheduled
from paired_layers import lift, masks, paired_count, step
from resume_layers import retime
from snaperz import reference_count, states, sweep


def words(m, j=0, low=0):
    if j == m:
        yield 0
    else:
        for i in range(low, 3*j+1):
            for tail in words(m, j+1, i+1):
                yield (1 << i) | tail


def after_v(x):
    particles = []
    n = len(x)
    for i in range(n-2, -1, -2):
        particles[0:0] = positions(x)[i:i+2]
        x = sweep(x)
    particles.append(n)
    return tuple(b-a for a, b in zip(particles, particles[1:]))


class PairedTests(unittest.TestCase):
    def test_round(self):
        for m in range(1, 9):
            u, v = layers(2*m)
            for phase, mask in enumerate(masks(m)):
                self.assertEqual(mask, sum(1 << i for i in range(phase, 3*m-1, 2)))
                for word in words(m):
                    z = lift(word, phase)
                    mid = scheduled(z, u)
                    end = scheduled(mid, v)
                    nxt = step(word, mask)
                    self.assertNotEqual(mid, z)
                    self.assertEqual(mid == end, word == nxt)
                    self.assertEqual(lift(nxt, 1-phase), end)
                    self.assertEqual(step(nxt, mask), word)
                    self.assertEqual(z[-1] == 1, bool(
                        phase == m % 2 and word >> (3*m-3) & 1))

    def test_entire_sectors(self):
        for m in range(1, 6):
            by_phase = [set(), set()]
            u, v = layers(2*m)
            for x in states(2*m):
                if front(x) is None:
                    z = retime(x)
                    self.assertEqual(scheduled(z, v), after_v(x))
                    self.assertEqual(retime(sweep(x)), scheduled(scheduled(z, u), v))
                    by_phase[(m-1+x[0]) % 2].add(z)
            for phase in range(2):
                self.assertEqual(by_phase[phase], {lift(w, phase) for w in words(m)})

    def test_clocks(self):
        for n in range(2, 41, 2):
            self.assertEqual(paired_count(n), reference_count(n))

    def test_domain(self):
        for n in [True, -2, 0, 3, 3.5]:
            with self.assertRaises(ValueError):
                paired_count(n)
