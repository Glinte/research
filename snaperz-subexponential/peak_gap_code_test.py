"""Finite controls for marker codes and both directions of ordinary time."""

from itertools import product
from math import comb
import unittest

from arithmetic_return_family import inverse_sweep
from mass_prefix import partial_sweep, root_closure
from peak_gap_code import back, decode, descend, encode, row, step
from peak_gap_graph import reflect
from peak_gap_release import last
from snaperz import states, sweep


class TestCode(unittest.TestCase):
    def test_binary(self):
        for t in range(11):
            counts = [0]*(t+1)
            for bits in product((0, 1), repeat=t):
                u = decode(bits)
                self.assertEqual(len(u), sum(bits))
                self.assertLessEqual(sum(u), t)
                code = encode(u)
                self.assertEqual(bits, (0,)*(t-len(code))+code)
                self.assertEqual(descend(u), (decode(bits[:-1]), bits[-1] if bits else 0))
                counts[len(u)] += 1
                parts = [t+1-len(code)]
                for bit in code:
                    if bit:
                        parts.append(1)
                    else:
                        parts[-1] += 1
                expected = tuple(parts)+(0,)*(t+1-len(parts))
                self.assertEqual(reflect(row(code, t+1)), expected)
            self.assertEqual(counts, [comb(t, i) for i in range(t+1)])

    def test_inverse(self):
        for n in range(1, 10):
            basin = set(root_closure(n)["states"])
            for x in states(n):
                bits = encode(x[:last(x)])
                self.assertEqual(bits is not None, x in basin)
                if bits is None:
                    continue
                self.assertEqual(row(bits, n), x)
                self.assertEqual(row(bits[:-1], n), partial_sweep(x))
                f = step(bits, n)
                g = back(bits, n)
                self.assertEqual(row(f, n), sweep(x))
                self.assertEqual(row(g, n), inverse_sweep(x))
                self.assertEqual(step(g, n), bits)
                self.assertEqual(back(f, n), bits)


if __name__ == "__main__":
    unittest.main()
