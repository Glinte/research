"""Independent finite checks of the native collision shift and its readout."""

from itertools import product
from random import Random
from unittest import TestCase

from native_window import encode, root
from rank_native_collision import MASK, address, certificate, letter, phases, pile
from ring_dynamics import ring_inverse
from snaperz import sweep


def message(bits):
    return {-i-1: value for i, value in enumerate(bits)}


class NativeCollision(TestCase):
    def test_tables(self):
        self.assertEqual(certificate(), 768)
        self.assertEqual(len(phases(23)), 216)
        self.assertEqual(len(phases(24)), 224)

    def test_spatial(self):
        for bits in product(range(2), repeat=7):
            b = message(bits)
            b[0] = 1
            self.assertEqual(tuple(pile(b, i, 0) for i in range(48)), encode(bits))

    def test_ring(self):
        rng = Random(34)
        bits = [rng.randrange(2) for _ in range(21)]
        data = {i: bits[(-i-1) % len(bits)] for i in range(-50, 50)}
        x = encode(bits)
        symbols = []
        for t in range(504):
            self.assertEqual(tuple(pile(data, i, t) for i in range(len(x))), x)
            symbols.append("".join(str(int(bool(u and v))) for u, v in zip(x[-1:]+x[:-1], x, strict=True)))
            x = ring_inverse(x)
        self.assertEqual(x, encode(bits))
        dictionary = phases(23)
        for j in range(len(x)):
            word = "".join(s[j] for s in symbols)
            for t in range(len(word)-22):
                r, _, k = address(j, t)
                self.assertEqual(dictionary[word[t:t+23]], {(r, k)})

    def test_finite_readout(self):
        for block in ((1, 0, 0, 1, 0, 1, 1), (0, 1, 1, 0, 1, 0, 0)):
            bits = (0,)*56 + block + (0,)*63
            row = root(18) + encode(bits)
            samples = [[] for _ in range(48)]
            for t in range(336):
                for i, v in enumerate(samples):
                    j = 18+48*9+i
                    v.append(str(int(bool(row[j-1] and row[j]))))
                x = list(row)
                for i in range(len(x)-2, -1, -1):
                    if x[i]:
                        if x[i+1]:
                            x[i] += 1
                            x[i+1] -= 1
                        else:
                            x[i], x[i+1] = 1, x[i]-1
                self.assertEqual(sweep(x), row)
                row = tuple(x)
            for i, v in enumerate(samples):
                q, r = divmod(i, 4)
                start = 14*q+r
                expected = "".join(MASK[r][b] for b in reversed(block))
                self.assertEqual("".join(v[start:start+168]), expected)
                data = message(bits)
                self.assertEqual(v, [str(letter(MASK, data, 48*9+i, t)) for t in range(336)])
