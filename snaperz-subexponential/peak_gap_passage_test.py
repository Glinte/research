"""Direct checks of the rank-recursive passage table."""

import unittest

from local_score_obstruction import sector
from peak_gap_passage import Table, lift
from peak_gap_release import last
from snaperz import reference_count, states, sweep


class TestPassage(unittest.TestCase):
    def test_partial_domain(self):
        table = Table()
        missing = 0
        inputs = [(x, 1) for n in range(1, 9) for x in states(n)]
        inputs += [(x, 2) for n in range(2, 11, 2) for x in states(n) if sector(x) is not None]
        for x, stride in inputs:
            y = start = lift(x, stride)
            q = last(y)
            steps = 0
            while True:
                y = sweep(y)
                steps += 1
                if last(y) > q or y == start:
                    break
            out = table.passage(x, stride)
            if y == start:
                missing += 1
                self.assertIsNone(out)
            else:
                t, z = out
                self.assertEqual((steps, y), (t, lift(z, stride)))
        self.assertGreater(missing, 10)
        self.assertGreater(table.reuse, 10)

    def test_arcs(self):
        table = Table()
        for n in range(1, 10):
            for x in states(n):
                y = sweep(x)
                if last(y) > last(x):
                    with self.assertRaises(ValueError):
                        table.arc(x)
                else:
                    t = 1
                    while last(y) < last(x):
                        y = sweep(y)
                        t += 1
                    self.assertEqual(table.arc(x), (t, y))

    def test_all_cuts(self):
        table = Table()
        self.assertEqual(table.count(1, None)["pulses"], 1)
        for n in range(2, 22):
            expected = reference_count(n)
            root = x = (n,) + (0,) * (n-1)
            visits = 0
            for _ in range(expected["period"]):
                visits += x[-1]
                x = sweep(x)
            self.assertEqual(x, root)
            for m in range(1, n):
                out = table.count(n, m)
                self.assertEqual({key: out[key] for key in expected}, expected)
                self.assertEqual(out["visits"], visits)

    def test_long_power(self):
        table = Table()
        x = (2, 0, 0, 0, 1, 1)
        q = 10**110
        y, visits = table.power(x, 2*q+1)
        self.assertEqual(y, sweep(x))
        self.assertEqual(visits, q+1)
        self.assertLess(len(table.powers), 800)


if __name__ == "__main__":
    unittest.main()
