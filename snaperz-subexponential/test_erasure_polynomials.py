from collections import Counter
from math import comb
import unittest

from erasure_polynomials import diagonal, levels, records, terminal_polynomials
from local_score_obstruction import sector
from mass_kernel_carrier import language, transfer
from queue_cycles import drive
from snaperz import catalan_number, states, sweep
from terminal_atom_growth import diagonal as earlier_diagonal
from terminal_boltzmann import compile_polynomials


def counts(table, width, paired):
    def total(n):
        return comb(3*n, n)//(2*n+1) if paired else catalan_number(n)

    return Counter({w: sum(c*total(width-i) for i, c in enumerate(q[:width+1]))
                    for w, q in table.items()})


class ErasurePolynomialTest(unittest.TestCase):
    def test_records(self):
        for paired, limit in [(False, 9), (True, 5)]:
            for h in range(9):
                data = records(h, paired)
                self.assertEqual({w[::-1] for w in data}, language(h, paired))
                closed = terminal_polynomials(h, paired)
                stride = 1+int(paired)
                for n in range(limit+1):
                    erased, ordinary = Counter(), Counter()
                    for x in states(stride*n):
                        if paired and n and sector(x) != 1:
                            continue
                        w = drive(x, (0,)*(stride*h))
                        if paired:
                            self.assertEqual(w[::2], w[1::2])
                        erased[w[::stride]] += 1
                        obs = []
                        for _ in range(h):
                            x = sweep(x)
                            obs.append(x[-1] if x else 0)
                            if paired:
                                x = sweep(x)
                        ordinary[tuple(obs)] += 1
                    self.assertEqual(erased, counts(data, n, paired))
                    self.assertEqual(ordinary, counts(closed, n, paired))

    def test_independent_cone(self):
        for h in range(1, 10):
            actual = terminal_polynomials(h)
            expected = compile_polynomials(h).polynomials
            self.assertEqual(set(actual), {tuple(map(int, w)) for w in expected})
            for word, q in expected.items():
                self.assertEqual(actual[tuple(map(int, word))], q+(0,)*(h+1-len(q)))

    def test_truncate(self):
        for paired in (False, True):
            for h, layer in enumerate(levels(12, 12, paired)):
                expected = {w: q[:13-h] for w, q in records(h, paired).items()}
                self.assertEqual(layer, {w: q for w, q in expected.items() if any(q)})

    def test_diagonal(self):
        for n, u in [(0, 1), (12, 1), (12, 3), (18, 2), (9, 8)]:
            self.assertEqual(diagonal(n, u), earlier_diagonal(n, u))

    def test_weighted_bound(self):
        for paired in (False, True):
            self.assertLess(transfer(14700, 10000, paired=paired), (147**2)**128)

    def test_invalid(self):
        for n, u in [(-1, 1), (1, 0), (False, 5)]:
            with self.assertRaises(ValueError):
                diagonal(n, u)
        with self.assertRaises(ValueError):
            records(-1)
        with self.assertRaises(ValueError):
            list(levels(4, 3))
