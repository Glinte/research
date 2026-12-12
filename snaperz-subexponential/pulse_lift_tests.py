"""Run python -m unittest pulse_lift_tests."""

import unittest
from random import Random

import fuss_sweep as fuss
import pulse_lift as lift
import snaperz
from controlled_peak import occupancies, positions


def examples():
    for k in range(1, 5):
        for m in range(1, (5 if k <= 2 else 4)):
            for x in fuss.words(m, k):
                yield k, x
    rng = Random(2708)
    for k in range(1, 7):
        for m in (5, 6):
            x = [0]
            for j in range(1, m):
                x.append(rng.randint(x[-1], k*j))
            yield k, tuple(x)


class TestLifts(unittest.TestCase):
    def test_permutation_and_rotation(self):
        for k, x in examples():
            for s in range(1, k+2):
                h = lift.History(x, k, s, -1, 1)
                y = h.row(1)
                self.assertEqual(lift.power(y, k, s, -1), x)
                self.assertEqual(lift.power(h.row(-1), k, s, 1), x)
                z = lift.dual(x, k, s)
                self.assertEqual(lift.dual(z, k, k+2-s), x)
                self.assertEqual(lift.dual(y, k, s), lift.power(z, k, k+2-s, -1))
                if not x[-1]:
                    self.assertEqual(z, x)

    def test_ordinary(self):
        for m in range(1, 7):
            for x in snaperz.states(m):
                w = positions(x)
                y = lift.power(w, 1, 1, 1)
                self.assertEqual(occupancies(y), snaperz.sweep(x))

    def test_position_and_pulse(self):
        for k, x in examples():
            y = fuss.sweep(x, k)
            z = lift.diagonal(x, k)
            self.assertEqual(lift.diagonal(y, k), lift.power(z, k, k, 1))
            for _ in range(len(x)-1):
                x = fuss.sweep(x, k)
            self.assertEqual(fuss.pulses(x, k),
                             tuple(j+a for j, a in enumerate(lift.dual(z, k, k))))

    def test_controlled_pairs(self):
        for k, x in examples():
            if k % 2:
                continue
            m = len(x)
            b = lift.paired(x, k)
            z = lift.layer(b, m, k, m-1)
            self.assertEqual(lift.layer(z, m, k, m-1), b)
            y = lift.power(x, k, 1+k//2, 1)
            self.assertEqual(lift.layer(z, m, k, m), lift.paired(y, k))
            if not x[-1]:
                self.assertEqual(b, (1 << m)-1)

    def test_parameters(self):
        for x, k, s in (((0,), 2, 4), ((0, 3), 2, 2), ((1,), 1, 2)):
            with self.assertRaises(ValueError):
                lift.power(x, k, s, 1)
