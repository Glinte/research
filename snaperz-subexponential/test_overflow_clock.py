import unittest
from itertools import product

from arithmetic_return_family import inverse_sweep
from overflow_clock import certificate, dual, forward, reflection, reverse
from snaperz import states, sweep
from tail_clock import append_inverse


class OverflowClockTests(unittest.TestCase):
    def test_reflection(self):
        for n in range(1, 6):
            for x in product(range(4), repeat=n):
                k = reflection(x)
                self.assertEqual(reflection(k), x)
                self.assertEqual(sweep(k), reflection(inverse_sweep(x)))
                self.assertEqual(bool(k[-1]), bool(x[-1]))
                self.assertEqual(sweep(k)[-1] > 1, x[-1] > 1)
                z = append_inverse(x)
                self.assertEqual(reflection(z),
                                 k[:-1]+(k[-1]+1, 0) if x[-1] else k+(1,))
                if k[-1] <= 1:
                    self.assertEqual(dual(z), dual(x)+(1,))

    def test_two_eroders(self):
        for n in range(1, 6):
            for x in product(range(4), repeat=n):
                if sum(x) <= n or reflection(x)[-1] > 1:
                    continue
                a = reverse(x, 100)
                b = forward(dual(x), 102)
                self.assertEqual(a.finished, b.finished)
                if a.finished:
                    self.assertEqual((a.steps+1, a.drops+1), (b.steps, b.drops))
                    self.assertEqual(b.state, sweep(dual(a.state))[:-1])
                z = append_inverse(x)
                c = reverse(z, 180)
                if c.finished:
                    self.assertGreaterEqual(c.weight, a.weight+1)

    def test_extra_suffix(self):
        for x in [(1, 2), (3, 0), (3, 1, 0), (3, 0, 0, 1, 1)]:
            if sum(x) <= len(x):
                continue
            b = forward(x, 100)
            self.assertTrue(b.finished)
            self.assertGreater(b.steps, 0)
            for k in range(7):
                for v in states(k):
                    c = forward(x+v, b.weight+k)
                    self.assertGreaterEqual(c.weight, b.weight+k)

    def test_terminal_bound(self):
        for n in range(2, 9):
            for z in states(n):
                if z[-1]:
                    continue
                u = z
                t = 0
                while not u[-1] and t < 120:
                    u = inverse_sweep(u)
                    t += 1
                if not u[-1]:
                    continue
                mass = 0
                for d in range(1, n):
                    mass += z[-d]
                    if mass == d:
                        break
                    c = reverse(z[:-d], t)
                    self.assertTrue(c.finished)
                    self.assertLessEqual(c.weight+mass+d, t)

    def test_family(self):
        cases = [
            ((3, 0, 0), 27, 332),
            ((2, 0, 3, 0, 0), 32, 200),
            ((2, 1, 0), 28, 435),
        ]
        for u, l, offset in cases:
            c = certificate(u, l, 500)
            self.assertEqual(c.offset, offset)
            for k in range(l, l+12):
                z = u+(1,)*k
                for _ in range(c.lower(k)-1):
                    z = inverse_sweep(z)
                    self.assertFalse(z[-1])
                self.assertGreaterEqual(certificate(u, k, 500).offset, offset)
            self.assertEqual(c.lower(2**200), 3*2**200+offset)
            self.assertLessEqual(certificate(u, l, 80).offset, offset)

    def test_validation(self):
        with self.assertRaises(ValueError):
            reverse((1, 1), 2)
        with self.assertRaises(ValueError):
            certificate((2, 0), 500, 60)
        with self.assertRaises(ValueError):
            certificate((3, 0, 0), 6, 60)
