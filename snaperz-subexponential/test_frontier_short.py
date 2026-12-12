import unittest

from frontier_short import EIGHT, SEVEN


class ShortTests(unittest.TestCase):
    def test_constants(self):
        for t in (SEVEN, EIGHT):
            self.assertTrue(t.verify())
        for n in (1, 2, 13, 61):
            self.assertEqual(SEVEN.width(n), 296787539*n-535)
            self.assertEqual(EIGHT.width(n), 50500133*n-1113)
            self.assertEqual(SEVEN.count(n).period, 889269419*(n+1)*3**n)
            self.assertEqual(EIGHT.count(n).period, 151410311*(n+1)*3**n)

    def test_balance(self):
        for t in (SEVEN, EIGHT):
            for n in (1, 2, 13):
                length = mass = 0
                for unit, copies in t.code_parts(n):
                    self.assertGreater(copies, 0)
                    length += copies*len(unit)
                    mass += copies*sum(unit)
                    self.assertGreaterEqual(mass+1, length)
                self.assertEqual((length+1, mass+2), (t.width(n), t.width(n)))
