import unittest

from frontier_counter import pad
from frontier_six_register import MARKER, REGISTER, orbit, verify
from scanner_basin import support, supports


class BasinTests(unittest.TestCase):
    def test_instructions(self):
        self.assertTrue(verify())
        sets = supports()
        self.assertEqual(len(sets), 30)
        for key, sites in sets.items():
            end = 8 if key in ((0, 2, 1), (1, 1, 1)) else 7
            self.assertEqual(sites, set(range(end)))
        self.assertEqual(supports(zeros=True), {key: set(range(8)) for key in sets})

    def test_marker(self):
        self.assertEqual([len(orbit(pad(z))[0]) for z in REGISTER], [15, 15, 3, 7])
        for z in REGISTER:
            self.assertLessEqual(support(z, (MARKER,)), set(range(1, 7)))
