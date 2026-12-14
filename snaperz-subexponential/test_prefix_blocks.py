"""Check the common wall certificate against full ordinary sweeps."""

from math import comb
import unittest

from arithmetic_return_family import inverse_sweep
from prefix_blocks import BLOCK, FIRST, HORIZON, BlockStacks, Certificate, labels, verify
from prefix_descent import ballot
from snaperz import sweep


class Recorded(BlockStacks):
    def __init__(self):
        super().__init__()
        self.phases = {}
        self.edges = []

    def _birth(self, x):
        result = super()._birth(x)
        if len(x) == 1:
            self.phases[x[0]] = result
        return result

    def _outside(self, mass, x):
        y, d = super()._outside(mass, x)
        if len(x) == 1:
            i, j = (x[0], y[0]) if x[0].sign == 1 else (y[0], x[0])
            self.edges.append((mass, i, j, d))
        return y, d


class TestBlocks(unittest.TestCase):
    def test_full_base_sweeps(self):
        w = Recorded()
        self.assertEqual(verify(w), Certificate(7892, 8, 15, 3))
        self.assertTrue(w.edges)
        # Reconstruct each base row without the synthetic suffix step.
        rows = [(1,)*FIRST]
        for _ in range(HORIZON):
            y = sweep(rows[-1])
            rows.append(y[:-1] if y[-1] else y)

        def state(phase, mass):
            y = rows[phase.tick]+phase.suffix
            self.assertEqual(len(y), FIRST)
            return y+(FIRST+mass-sum(y),)

        for phase, (b, g) in w.phases.items():
            x = state(phase, b)
            self.assertEqual(x[-1], 1)
            self.assertFalse(sweep(x)[-1])
            for _ in range(g):
                x = inverse_sweep(x)
                self.assertEqual(x[-1], 1)
            self.assertFalse(inverse_sweep(x)[-1])

        for mass, i, j, d in w.edges:
            self.assertEqual((i.sign, j.sign), (1, -1))
            x = state(i, mass)
            for _ in range(d-1):
                x = sweep(x)
                self.assertFalse(x[-1])
            b, g = w.birth((j,))
            for _ in range(mass-b+g+1):
                x = sweep(x)
                self.assertTrue(x[-1])
            self.assertEqual(x, state(j, mass))
            self.assertFalse(sweep(x)[-1])

    def test_invalid_certificates(self):
        with self.assertRaises(ValueError):
            verify(descent="D")
        with self.assertRaises(ValueError):
            verify(back="")

    def test_all_residues(self):
        for h in range(FIRST+1, FIRST+3*BLOCK+1):
            k = h-FIRST
            d = 2*k+3*((-h) % BLOCK)
            self.assertEqual(labels(h, d), comb(3*k+3, k+1)//(2*k+3))
            self.assertEqual(labels(h, d+9), ballot(2*k+11, k))
        self.assertEqual(labels(640, 64), labels(192, 64))
        self.assertEqual(labels(640, 63), 1)
