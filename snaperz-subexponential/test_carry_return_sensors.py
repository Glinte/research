"""Common information of two wire sets compared with explicit Catalan rows."""

from random import Random
import unittest

from carry_return_sensors import Relations, components, gate_bags, pairs, read, unroll, wire_count
from snaperz import states, sweep
from test_carry_return_colors import bits


class SensorTests(unittest.TestCase):
    def test_tables(self):
        rng = Random(540)
        for n in range(2, 7):
            universe = range(wire_count(n))
            rows = []
            for state in states(n):
                wires, after = unroll(bits(state))
                self.assertEqual(after, bits(sweep(state)))
                self.assertEqual(len(wires), len(universe))
                rows.append((wires, unroll(after)[0]))
            for _ in range(19):
                a, b = [tuple(rng.sample(universe, rng.randrange(1, 7))) for _ in range(2)]
                for delay in (False, True):
                    joint = {(read(row[0], a), read(row[delay], b)) for row in rows}
                    self.assertEqual(pairs(n, a, b, delay), joint)

    def test_disjoint_common_value(self):
        # The pending pair is determined by the first triple and occurs
        # as the leading pair of a disjoint second triple of wire numbers.
        a, b, *_ = gate_bags(5)
        self.assertTrue(set(a).isdisjoint(b))
        relation = pairs(5, a, b, False)
        left, right = components(relation)
        self.assertGreater(len(set(left.values())), 1)
        for x, y in relation:
            self.assertEqual(left[x], right[y])
            expected = (x >> 1) if not x & 1 else ((x >> 2) | (x & 2))
            self.assertEqual(y & 3, expected)

    def test_monotonicity(self):
        rng = Random(93)
        r = Relations(4, list(gate_bags(4))+[(0, 3, 5), (1,), (2, 4, 6), (0, 7)])
        truth = r.values
        for cap in (1, 2, 4, 8):
            full = r.solve(truth, truth, cap)
            for _ in range(9):
                observed = {i: {x for x in v if rng.getrandbits(1)}
                            for i, v in truth.items()}
                early = r.solve(truth, observed, cap)
                if full is not None:
                    self.assertIsNotNone(early)
                    self.assertTrue(early[0].issuperset(full[0]))
                subset = {i for i in truth if rng.random() < 0.9}
                small = r.solve(subset, observed, cap)
                if small is not None:
                    self.assertIsNotNone(early)
                    self.assertTrue(early[0].issuperset(small[0]))

    def test_gate_cover(self):
        for n in range(2, 7):
            r = Relations(n, gate_bags(n))
            live, edges = r.solve(r.values, r.values, 8)
            self.assertEqual(live, set(range(2*n-2)))
            self.assertTrue(edges)
            self.assertIsNone(r.solve(live-{0}, r.values, 8))


if __name__ == '__main__':
    unittest.main()
