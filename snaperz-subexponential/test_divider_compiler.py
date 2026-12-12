import unittest
from itertools import product
from random import Random

from divider_compiler import commutators, generators, packet_drive
from divider_group import (
    compose,
    decode,
    dimension,
    drive,
    identity,
    inverse,
    moments,
    power,
    step,
)
from frontier_divider import _block, _row, ages


def sample(rng, n, q):
    return tuple(rng.randrange(q) for _ in range(dimension(n, q)))


def evaluate(g):
    q = len(g[1])
    n = len(moments(g))
    result = identity(n, q)
    a, b = step(n, 1, q), step(n, 0, q)
    sigma = compose(a, inverse(b))
    for t, s in generators(g):
        assert 0 <= t < n
        h = power(b, t)
        result = compose(result, compose(compose(h, power(sigma, s)), inverse(h)))
    return result


class CompilerTests(unittest.TestCase):
    def test_width(self):
        rng = Random(21)
        for q, n in [(2, 5), (3, 5), (4, 5), (5, 4), (6, 3)]:
            for _ in range(10):
                g = decode(n, (0,)*n+sample(rng, n, q)[n:], q)
                e = identity(n, q)
                pairs = commutators(g)
                self.assertLessEqual(len(pairs), n-1 if q == 3 else 2)
                h = e
                for a, b in pairs:
                    self.assertIsNotNone(moments(a))
                    self.assertIsNotNone(moments(b))
                    h = compose(h, compose(compose(a, b), inverse(compose(b, a))))
                self.assertEqual(h, g)

    def test_compiler(self):
        rng = Random(1984)
        for q, n in [(2, 6), (3, 4), (4, 4), (5, 3), (6, 3)]:
            for _ in range(3):
                g = decode(n, sample(rng, n, q), q)
                self.assertEqual(evaluate(g), g)
        self.assertEqual(generators(()), [])
        with self.assertRaises(ValueError):
            generators(step(2, 0))

    def test_packets(self):
        rng = Random(44)
        for n in range(4):
            trees = [decode(n, sample(rng, n, 4)) for _ in range(4)]
            length = max(len(packet_drive(g)) for g in trees)
            for g in trees:
                word = packet_drive(g, length)
                self.assertTrue(all(len(run) % 3 == 0 for run in word.split(b'\x01')))
                self.assertEqual(drive(n, word), g)

    def test_block_age(self):
        rng = Random(87)
        n = 3
        g = decode(n, sample(rng, n, 4))
        bits = packet_drive(g)
        for start in product(range(4), repeat=n):
            z = start
            age = list(ages(z))
            for active in reversed(bits):
                new = []
                for i, a in enumerate(z):
                    self.assertFalse(active and age[i])
                    _, end = _block(_row(a, age[i]), active)
                    age[i] = 0 if active else (age[i]+1) % 3
                    a = (a+active) % 4
                    self.assertEqual(end, tuple(map(int, _row(a, age[i]))))
                    new.append(a)
                    active = (a == 3)
                z = tuple(new)
            self.assertEqual(tuple(age), ages(z))
            # The physical pass in inverse time reverses the compiled word.
            y = tuple(3-a for a in z)
            for b in bits:
                y = tuple((a+(b if i == 0 else y[i-1] == 0)) % 4 for i, a in enumerate(y))
            self.assertEqual(tuple(3-a for a in y), start)


if __name__ == "__main__":
    unittest.main()
