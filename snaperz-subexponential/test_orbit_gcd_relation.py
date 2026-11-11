"""Arithmetic and literal controls for the nonrational orbit relation."""

from collections import Counter
import unittest

from orbit_gcd_audit import check_witness, cycle, literal
from orbit_gcd_relation import answer, block, horizontal_witness, membership, pair, parse_product, period


class OrbitGcdTests(unittest.TestCase):
    def test_block_dynamics_and_prime_contacts(self):
        work = Counter()
        for r in range(33):
            for phase in (0, 1):
                x = block(r, phase)
                height = 0
                for i, a in enumerate(x):
                    height += a - 1
                    self.assertGreaterEqual(height, int(i+1 < len(x)))
                self.assertEqual(height, 0)
            self.assertEqual(literal(block(r), work), block(r, 1))

    def test_complete_orbits_and_clocks(self):
        work = Counter()
        targets = [pair(r, s)[1] for r in range(4) for s in range(4)]
        for r in range(4):
            for s in range(4):
                x, y = pair(r, s)
                predicted = answer(r, s)
                orbit = cycle(x, predicted["primitive_period"], work)
                self.assertEqual(len(orbit), predicted["primitive_period"])
                self.assertEqual(predicted["first_hit"], orbit.get(y))
                for target in targets:
                    result = membership(x, target)
                    self.assertEqual(result["same_orbit"], target in orbit)
                    self.assertEqual(result["first_hit"], orbit.get(target))

    def test_parsing(self):
        for r, s in ((0, 0), (0, 20), (20, 0), (17, 23)):
            x, y = pair(r, s)
            self.assertEqual(parse_product(x, 0), (r, s))
            self.assertEqual(parse_product(y, 1), (r, s))
        for x in ((), (3, 2, 0), (1,)*10, (0,)*10, (-1,), (True,)):
            with self.assertRaises(ValueError):
                parse_product(x, 0)

    def test_uniform_period_counterexamples(self):
        for d in range(1, 1001):
            check_witness(d, 10**6)
        for d in (1, (1 << 1000)+17, 10**1000):
            check_witness(d, 1 << 10000)

    def test_huge_arithmetic_queries(self):
        for r, s in ((10**1000, 10**1000), (10**1000, 10**1000+1)):
            result = answer(r, s)
            self.assertEqual(result["same_orbit"], r != s)
            self.assertEqual(result["literal_sweeps"], 0)
            if r != s:
                self.assertEqual(result["first_hit"] % period(r), 0)
                self.assertEqual(result["first_hit"] % period(s), 1)

    def test_invalid_parameters(self):
        for value in (-1, 1.0, True):
            with self.assertRaises(ValueError):
                block(value)
            with self.assertRaises(ValueError):
                horizontal_witness(value)
        with self.assertRaises(ValueError):
            horizontal_witness(0)
        with self.assertRaises(ValueError):
            horizontal_witness(1, -1)
        with self.assertRaises(ValueError):
            block(1, 2)


if __name__ == "__main__":
    unittest.main()
