from itertools import accumulate, product
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from critical_shift import DRIVE, certificate, decode, encode, power, ring_period, shift, visits
from queue_cycles import step
from ring_dynamics import ring_inverse


class CriticalShiftTests(unittest.TestCase):
    def test_local_and_phase(self):
        self.assertTrue(certificate())
        rng = Random(21)
        for q in (1, 2, 5, 11):
            bits = tuple(rng.randrange(2) for _ in range(11*q))
            for phase in range(57):
                x = shift(encode(bits), phase)
                self.assertEqual(decode(x), (phase, bits))
                self.assertEqual(ring_inverse(x), power(bits, 1, phase))
        for x in ((), (1,), (1,)*57):
            with self.assertRaises(ValueError):
                decode(x)

    def test_queue(self):
        for bits in product((0, 1), repeat=11):
            x = y = encode(bits)
            h = tuple(accumulate((a-1 for a in x), initial=0))
            self.assertEqual((min(h), h[-1]), (0, 0))
            self.assertIn(max(h), (3, 4))
            for a in DRIVE:
                b, y = step(y, a)
                self.assertEqual(a, b)
            self.assertEqual(y, x)
            self.assertEqual(decode(x), (0, bits))

    def test_clocks(self):
        rng = Random(19)
        for d in (1, 2, 3, 4, 7, 11, 22):
            bits = ((1,)+(0,)*(d-1))*(11 if d % 11 else 1)
            p = ring_period(bits)
            self.assertEqual(p, 19*d)
            phase = rng.randrange(57)
            x = y = shift(encode(bits), phase)
            for t in range(1, p+1):
                y = ring_inverse(y)
                self.assertEqual(x == y, t == p)
                self.assertEqual(y, power(bits, t, phase))
                if t == 11:
                    self.assertEqual(y, shift(x, -3))
            self.assertEqual(power(bits, 2**1000, phase),
                             power(bits, (2**1000) % p, phase))
            self.assertEqual(power(bits, -1, phase), power(bits, p-1, phase))

    def test_readout(self):
        rng = Random(4)
        bits = tuple(rng.randrange(2) for _ in range(33))
        p = ring_period(bits)
        x = shift(encode(bits), 15)
        history = []
        for t in range(p):
            history.append(x)
            x = ring_inverse(x)
        for t in (0, 1, 21, 357, p, 2**1000):
            q, r = divmod(t, p)
            for i in range(0, len(x), 11):
                for a in range(6):
                    v = q*sum(y[i] == a for y in history)+sum(y[i] == a for y in history[:r])
                    self.assertEqual(visits(bits, t, i, a, 15), v)

    def test_finite_ordinary_cone(self):
        rng = Random(11)
        bits = tuple(rng.randrange(2) for _ in range(55))
        x = encode(bits)
        for t in range(1, 120):
            x = inverse_sweep(x)
            self.assertEqual(x[t:-t], power(bits, t)[t:-t])
