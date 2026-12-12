from itertools import product
import unittest

from frontier_register import PORTS, scan, verify


class RegisterTests(unittest.TestCase):
    def test_sweep_certificate(self):
        self.assertTrue(verify())
        for port in PORTS:
            image = set()
            for a, b, x in product(range(2), repeat=3):
                u, v, y = scan(port, a, b, x)
                self.assertEqual(y, (a, b)[port.lane])
                self.assertEqual((u, v)[1-port.lane], (a, b)[1-port.lane])
                expected = x ^ (a & b) if port.nonlinear else x
                self.assertEqual((u, v)[port.lane], expected)
                image.add((u, v, y))
            self.assertEqual(len(image), 8)
