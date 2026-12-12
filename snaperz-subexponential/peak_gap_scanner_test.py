"""Run with python -m unittest peak_gap_scanner_test."""

from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import retiming_word_fast
from frontier_rotation import encode
from snaperz import states, sweep
from two_cut import right_step


def reverse(y):
    return retiming_word_fast(sweep(y))


def window(y):
    bits = []
    for _ in range(len(y)-1):
        bits.append(y[-1])
        y = inverse_sweep(y)
    return bits


class ScannerTest(TestCase):
    def test_contacts(self):
        for n in range(3, 10):
            seen = set()
            for x in states(n):
                if x in seen:
                    continue
                rows = []
                while x not in seen:
                    rows.append(x)
                    seen.add(x)
                    x = sweep(x)
                slots = [encode(y[1:]).index(0) for y in rows if y[0] == 1]
                j = slots[0]
                if j >= 2:
                    self.assertEqual(set(slots), {j})
                    self.assertTrue(all(sum(y[:i]) > i for y in rows
                                        for i in range(2, j+2)))
                else:
                    self.assertTrue(any(y[:2] == (1, 1) for y in rows))
                    self.assertTrue(all(a+b == 1 for a, b in
                                        zip(slots, slots[1:]+slots[:1])))

    def test_inverse(self):
        for k in range(1, 8):
            for x in states(k+1):
                for bit in (0, 1):
                    y = right_step(x, bit)
                    if y is None:
                        continue
                    self.assertEqual(right_step(reverse(y), bit), reverse(x))
                    self.assertEqual(window(y)[1:], window(x)[:-1])
