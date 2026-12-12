import unittest

from frontier_six import clock, sites
from period_spectrum import counter, data, padding, spectrum
from snaperz import sweep


class SpectrumTests(unittest.TestCase):
    def test_all_clean_inputs(self):
        for b in range(1, 7):
            circuit = counter(b)
            self.assertEqual(len(circuit.gates), 26*b-8)
            for d in range(1, 2**b+1):
                for x in range(2**b):
                    u = data(b, d, x)
                    y = (x+1) % (2**b)
                    if d < 2**b and y in (0, d):
                        y ^= d
                    self.assertEqual(circuit.apply(u), data(b, d, y))

    def test_clock(self):
        for b in (*range(2, 14), 100):
            circuit = counter(b)
            v = [j for _, _, j in sites(circuit)]
            self.assertEqual(len(v), 13*(26*b-8))
            self.assertEqual(sum(max(0, i-j) for i, j in zip(v, v[1:])), 2868*b-1490)
            t = clock(circuit)
            self.assertEqual(t.length, 4956*b-2106)
            self.assertEqual(t.scans, 1833047280*b-771453392)
            self.assertEqual(t.mass, 140078*b-58817)
            self.assertEqual(spectrum(b),
                             (995344813118*b-418899251208,
                              (4956*b-2106)*(1627*t.scans+t.mass), 1 << b))
            self.assertEqual(t.period_factor % 3, 0)

    def test_padding(self):
        for n in range(4, 25):
            x = tuple(v for w, count in padding(n) for v in w*count)
            self.assertEqual(len(x), n)
            self.assertEqual(sum(x), n)
            self.assertTrue(all(sum(x[:j]) >= j for j in range(1, n)))
            y = x
            for _ in range(3):
                self.assertEqual(y[-1], 0)
                self.assertLessEqual(max(y), 6)
                y = sweep(y)
            self.assertEqual(y, x)
            self.assertNotEqual(sweep(y), x)

    def test_invalid_inputs(self):
        for b in (0, -1, 1.0, False):
            self.assertRaises(ValueError, counter, b)
            self.assertRaises(ValueError, data, b, 1)
        for d in (0, 9):
            self.assertRaises(ValueError, data, 3, d)
        self.assertRaises(ValueError, data, 3, 2, 8)
        self.assertRaises(ValueError, tuple, padding(3))
