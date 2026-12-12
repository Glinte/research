"""Run with python -m unittest peak_gap_contraction_test."""

from itertools import product
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from snaperz import states
from two_cut import right_step


def periodic(row, length):
    return row[length:] == row[:-length]


class ContractionTest(TestCase):
    def test_expanded_outputs(self):
        for k in range(1, 5):
            for p in range(1, 6):
                for block in product((0, 1), repeat=p):
                    for y in states(k+1):
                        z = y
                        past = []
                        for _ in range(k):
                            past.append(z[-1])
                            z = inverse_sweep(z)
                        out = []
                        z = y
                        while True:
                            for bit in block:
                                z = right_step(z, bit)
                                if z is None:
                                    break
                                out.append(z[-1])
                            if z is None or z == y:
                                break
                        if z is None:
                            continue
                        text = past[::-1]+out*2
                        self.assertTrue(periodic(text, len(out)))

    def test_gluing(self):
        for b in range(1, 5):
            size = 2*b+4
            for w in product((0, 1), repeat=size):
                clear = all(any(periodic(w[i:i+2*b], p) for p in range(1, b+1))
                            for i in range(size-2*b+1))
                if clear:
                    self.assertTrue(any(periodic(w, p) for p in range(1, b+1)))
