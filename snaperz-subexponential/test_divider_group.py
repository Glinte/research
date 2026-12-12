import unittest
from itertools import product
from math import comb
from random import Random

from divider_group import (
    apply,
    compose,
    decode,
    dimension,
    drive,
    encode,
    identity,
    inverse,
    moments,
    power,
    pulse_moments,
    step,
    time_modulus,
)
from frontier_divider import retreat


class DividerGroupTests(unittest.TestCase):
    def test_physical(self):
        for n in range(6):
            for y in product(range(4), repeat=n):
                z = tuple(3-a for a in y)
                self.assertEqual(apply(step(n), y), tuple(3-a for a in retreat(z)))

    def test_composition(self):
        for q in range(2, 6):
            for n in range(4):
                x, y = step(n, 1, q), step(n, 0, q)
                e = identity(n, q)
                self.assertEqual(compose(inverse(x), x), e)
                self.assertEqual(power(y, q**max(0, n-1)), e)
                h = compose(power(y, -3), x)
                for z in product(range(q), repeat=n):
                    self.assertEqual(apply(h, z), apply(power(y, -3), apply(x, z)))

    def test_abelian(self):
        rng = Random(82)
        for q, n in [(2, 7), (3, 4), (4, 5), (5, 3), (6, 2)]:
            for _ in range(12):
                bits = [rng.randrange(2) for _ in range(rng.randrange(80))]
                sums = pulse_moments(n, bits, q)
                self.assertEqual(sums, tuple(
                    sum(b*comb(t, j) for t, b in enumerate(reversed(bits))) % q
                    for j in range(n)))
                h = drive(n, bits, q)
                self.assertEqual(moments(h), sums)
                self.assertEqual(decode(n, encode(h), q), h)
                self.assertEqual(moments(power(h, -2)), tuple(-2*a % q for a in sums))

    def test_mixed_codes(self):
        rng = Random(43)
        for q, n in [(2, 6), (3, 5), (4, 4), (6, 4)]:
            for _ in range(20):
                code = tuple(rng.randrange(q) for _ in range(dimension(n, q)))
                tree = decode(n, code, q)
                self.assertEqual(encode(tree), code)
                self.assertEqual(moments(tree), code[:n])
        self.assertEqual([dimension(n) for n in range(7)], [0, 1, 4, 15, 58, 229, 912])

    def test_generated_group(self):
        for q, n in [(2, 4), (3, 2), (4, 2), (3, 3)]:
            a, b = step(n, 1, q), step(n, 0, q)
            words = {identity(n, q)}
            pending = list(words)
            while pending:
                g = pending.pop()
                for x in (a, b):
                    h = compose(g, x)
                    if h not in words:
                        words.add(h)
                        pending.append(h)
            size = q**dimension(n, q)
            self.assertEqual(len(words), size*time_modulus(n, q))
            self.assertEqual(sum(moments(g) is not None for g in words), size)

    def test_time_modulus(self):
        for n in range(25):
            for q in (2, 3, 4, 6, 9, 10, 12, 14, 15, 25):
                k = time_modulus(n, q)
                for s in [k]+[k//p for p in range(2, q+1) if k % p == 0]:
                    self.assertEqual(all(comb(s, i) % q == 0 for i in range(1, n)), s == k)
        for q in range(2, 7):
            for n in range(5):
                k = time_modulus(n, q)
                b = step(n, 0, q)
                self.assertEqual(moments(power(b, k)), (0,)*n)
                for t in range(1, k):
                    self.assertIsNone(moments(power(b, t)))


if __name__ == "__main__":
    unittest.main()
