"""Verify inverse transfers and the finite paired stream calculation."""

from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from prefix_carrier import (
    BURST, QUIET, SCHEDULES, SHIELDED, SHORT, burst_chain, outputs, queue_record,
    repeating_transfer, right_code, right_decode, shielded_transfer, transfer, transitions,
)
from reverse_erasure import dual
from sixteen_section import is_catalan
from snaperz import sweep


class CarrierTest(unittest.TestCase):
    def test_schedule(self):
        for k in range(10):
            for initial in product(range(2), repeat=k):
                bits = initial+(1,)
                z = right_decode(bits)
                self.assertEqual(len(z), sum(bits))
                self.assertEqual(sum(z), len(bits)-sum(bits))
                self.assertEqual(right_code(z), bits)
        self.assertEqual(right_code(()), ())
        with self.assertRaises(ValueError):
            right_decode((1, 0))

    def test_transitions(self):
        table = transitions()
        self.assertEqual(len(table), 6)
        for start, words in SCHEDULES.items():
            for word in words:
                self.assertEqual(table[start, word], {QUIET, BURST})
                self.assertEqual((len(word), word.count("1")), (16, 8))
                for n in range(1, 17):
                    self.assertLessEqual(2*word[:n].count("1"), n)
        for b in (8, 16, 24):
            self.assertEqual(queue_record((1,)*b), BURST if b % 16 else QUIET)

    def test_transfer(self):
        for b in (8, 16, 32):
            suffixes = set()
            endpoints = set()
            for word in product(range(3), repeat=3):
                x, z, y, schedule = transfer(b, word)
                self.assertEqual(len(z), 16*len(word))
                self.assertEqual(right_code(z), schedule)
                self.assertTrue(is_catalan(z))
                self.assertTrue(is_catalan(y))
                self.assertIn(queue_record(dual(y)), (QUIET, BURST))
                for a in (1, 2, 10**25):
                    row = x+(a,)+z
                    for _ in range(2*len(z)):
                        row = inverse_sweep(row)
                    self.assertEqual(row, y+(a,))
                suffixes.add(z)
                endpoints.add(y)
            self.assertEqual(len(suffixes), 27)
            self.assertEqual(len(endpoints), 27)

    def test_isolated_blocks(self):
        self.assertEqual(outputs(BURST, SHORT), {QUIET})
        self.assertTrue(outputs(QUIET, SHORT))
        for w in SHIELDED:
            self.assertEqual(outputs(QUIET, w), {QUIET, BURST})
        for w, p in ((SHORT, 8), (SHIELDED[0], 144), (SHIELDED[1], 108),
                     (SCHEDULES[BURST][2], 144)):
            bits = tuple(int(c) for c in w for _ in range(2))
            self.assertEqual(bits.count(0), bits.count(1))
            for j in range(len(bits)):
                self.assertFalse(right_decode(bits[j:])[-1])
                self.assertGreaterEqual(bits[:j].count(0), bits[:j].count(1))
            z = x = right_decode(bits)
            for j in range(1, p+1):
                x = sweep(x)
                self.assertFalse(x[-1])
                self.assertEqual(x == z, j == p)

    def test_shielded_transfer(self):
        for b in (8, 16):
            suffixes = set()
            for word in product(range(2), repeat=4):
                x, z, y, schedule = shielded_transfer(b, word)
                self.assertEqual(len(z), 24*len(word))
                self.assertEqual(right_code(z), schedule)
                tail = (0, 4, 2, 0, 0, 1)
                row = x+(2,)+z+tail
                for _ in schedule:
                    self.assertFalse(row[-len(tail)-1])
                    row = inverse_sweep(row)
                    tail = inverse_sweep(tail)
                self.assertEqual(row, y+(2,)+tail)
                row = z
                for _ in range(432):
                    row = sweep(row)
                    self.assertFalse(row[-1])
                self.assertEqual(row, z)
                suffixes.add(z)
            self.assertEqual(len(suffixes), 16)

    def test_repeating_transfer(self):
        self.assertEqual(burst_chain(), [[32, 11, 3, 1], [8, 1], [2, 0]])
        x, z, y, schedule = repeating_transfer(8, (1, 0, 1))
        tail = shielded_transfer(16, (0, 1)).suffix
        row = x+(1,)+z+tail
        for _ in schedule:
            row = inverse_sweep(row)
        self.assertEqual(len(z), 432)
        self.assertEqual(row, y+(1,)+tail)
        self.assertIn(queue_record(dual(y)), (QUIET, BURST))
