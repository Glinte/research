import unittest
from itertools import product

from cut_time_divider_product import (FOUR, PASS, RESET, block, combine,
                                      combined_lap, short_spacers, spacers)
from divider_order import lap, pulses
from frontier_divider import retreat


class DividerProductTests(unittest.TestCase):
    def test_constant_drives(self):
        for b in (0, 1):
            self.assertEqual(block(PASS, b), (PASS, b << 63))
            self.assertEqual(block(RESET, b), (RESET, 1 << 63))
            self.assertEqual(block(FOUR, b), (FOUR, (3 << 62) | 3))

    def test_other_radices(self):
        for q in range(4, 14):
            relay, reset = spacers(q)
            last = 1 << (q**3-1)
            for b in (0, 1):
                self.assertEqual(block(relay, b, q), (relay, b*last))
                self.assertEqual(block(reset, b, q), (reset, last))

    def test_small(self):
        self.assertEqual(set(short_spacers()), {(PASS, False), (RESET, True)})
        for i in range(6):
            self.assertFalse(any(reset for _, reset in short_spacers(1 << i)))

    def test_combined(self):
        for data in product(range(4), repeat=4):
            words = (data[:1], data[1:3], data[3:])
            x = combine(words)
            self.assertEqual(len(x), 34)
            y = x
            for _ in range(64):
                y = retreat(y)
            self.assertEqual(y, combine(tuple(map(retreat, words))))

    def test_laps(self):
        for digits in (("0123",), ("003010", "2"), ("3", "23213", "101")):
            words = [tuple(map(int, d)) for d in digits]
            for close in (False, True):
                x = combine(words, phase=17, close=close)
                self.assertEqual(lap(x), combined_lap(words, close))
                if close:
                    p, w = list(pulses(x))[-1]
                    self.assertEqual(w, (15 << 45)*((1 << p)-1)//((1 << 64)-1))

    def test_invalid(self):
        for words in ((), ((),), ((1, 2), (4,))):
            with self.assertRaises(ValueError):
                combine(words)
