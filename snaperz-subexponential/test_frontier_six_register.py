from itertools import product
import unittest

from frontier_six_register import PORTS, PRICE, REGISTER, execute, verify


class SmallRegisterTests(unittest.TestCase):
    def test_sweep_certificate(self):
        self.assertTrue(verify())
        for port in PORTS:
            large = []
            for a, b, x in product(range(2), repeat=3):
                result, word, peak = execute(PRICE, REGISTER[a+2*b], port.word(x))
                u, v = (b, a) if port.lane else (a, b)
                y = x ^ (u & v & int(port.nonlinear))
                self.assertEqual(result, REGISTER[v+2*y if port.lane else y+2*v])
                self.assertEqual(word, port.word(u))
                if peak > 6:
                    large.append((u, v, x))
            self.assertEqual(large, [(0, 1, 1)] if port.nonlinear else [])
