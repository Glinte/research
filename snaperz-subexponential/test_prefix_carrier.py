"""Verify inverse transfers and the finite paired stream calculation."""

from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from prefix_carrier import (
    BURST, QUIET, SCHEDULES, queue_record, right_code, right_decode, transfer, transitions,
)
from reverse_erasure import dual
from sixteen_section import is_catalan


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
