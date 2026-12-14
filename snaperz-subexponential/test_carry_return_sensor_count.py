"""Automatic common information tests versus direct packed trajectories."""

import unittest

from carry_return_sensor_count import Sensors, candidates
from carry_return_sensors import gate_bags
from snaperz import reference_count
from test_carry_return_patterns import encode


class CounterTests(unittest.TestCase):
    def test_packed(self):
        for n in range(1, 7):
            table = Sensors(1)
            self.assertEqual(table.packed(n), reference_count(n))
            if n > 1:
                self.assertGreater(table.doublings, 0)
                self.assertTrue(table.live)
                self.assertLessEqual(len(table.relations.bags), table.budget+2*n)
        self.assertIn((0, 3), candidates(3, 110))

    def test_empirical_pruning(self):
        n = 6
        bags = list(gate_bags(n))+[(1, 3, 6, 7, 9)]
        table = Sensors(cap=4)
        self.assertEqual(table.packed(n, bags), reference_count(n))
        self.assertGreater(table.prunings, 0)
        self.assertNotIn(len(bags)-1, table.live)
        self.assertTrue(all(e.fits(table.observed, 4) for e in table.verify.edges))

    def test_true_counts_and_first_errors(self):
        n = 5
        table = Sensors(cap=4)
        table.packed(n, gate_bags(n))
        verify = table.verify
        w = table.words
        tape = (1,)*n+(0,)*n
        frames, path = [], [tape]
        for _ in range(23):
            frame, tape = table.frame(tape)
            frames.append(frame)
            path.append(tape)
        offers = encode(w, frames)
        self.assertEqual(verify.agree(frames[0], offers, 23), 23)
        self.assertLessEqual(max(len(row) for row, _ in verify.equations(offers, 23)), 8)
        for t in range(23):
            self.assertEqual(verify.before(offers, t), path[t])
            self.assertEqual(verify.after(offers, t), path[t+1])
        for i, (key, x) in enumerate(offers.items()):
            bad = i % 23
            changed = w.build(w.at(x, j) ^ (j == bad) for j in range(23))
            self.assertEqual(verify.agree(frames[0], {**offers, key: changed}, 23), bad)
        # One key per bag remains active but a whole earlier frame is spliced in.
        for t in range(1, 23):
            altered = frames.copy()
            altered[t] = frames[t-1]
            self.assertEqual(verify.agree(frames[0], encode(w, altered), 23), t)

    def test_certification_required(self):
        with self.assertRaises(ValueError):
            Sensors().packed(5, [(0, 1, 2)])
        with self.assertRaises(ValueError):
            Sensors(cap=2).packed(3)
        with self.assertRaises(ValueError):
            Sensors().packed(3, [(3, 3)])


if __name__ == '__main__':
    unittest.main()
