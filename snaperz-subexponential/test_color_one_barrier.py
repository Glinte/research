import unittest

from color_one_barrier import barrier_cut, color_one
from scalar_counter import _advance
from snaperz import states


class ColorOneBarrierTests(unittest.TestCase):
    def test_complete_small_transition_domain(self):
        checked = 0
        for n in range(1, 10):
            for source in states(n):
                cut = barrier_cut(source)
                if cut is None:
                    continue
                checked += 1
                self.assertGreaterEqual(cut, 4)
                full, prefix = list(source), list(source[:cut])
                _advance(full)
                _advance(prefix)
                self.assertEqual(barrier_cut(tuple(full)), cut)
                self.assertEqual(full[:cut], prefix)
                self.assertEqual(prefix[-1], 0)
                self.assertEqual(color_one(tuple(prefix)), True)
                mass = 0
                for k, value in enumerate(prefix, 1):
                    mass += value
                    if mass == k:
                        self.assertIn(k, (1, cut))
        self.assertGreater(checked, 1000)

    def test_general_high_occupancy_examples_and_validation(self):
        for width in (4, 10, 1000):
            source = (width - 2, 2) + (0,) * (width - 2)
            self.assertEqual(barrier_cut(source), width)
            self.assertEqual(barrier_cut(source + (1,) * 10), width)
        self.assertIsNone(barrier_cut((6, 0, 0, 0, 0, 0)))
        self.assertIsNone(barrier_cut(()))
        with self.assertRaises(ValueError):
            barrier_cut((0, 4, 0, 0))


if __name__ == '__main__':
    unittest.main()
