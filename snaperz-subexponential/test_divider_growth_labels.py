import unittest

from divider_growth_clock import LONG_TAIL, long_count, long_lift
from divider_growth_labels import cycles, orbit, representative
from divider_order import lap
from frontier_divider import advance, retreat


class LabelsTests(unittest.TestCase):
    def test_sizes(self):
        self.assertEqual([cycles(k) for k in range(3)], [1, 3**11, 3**547])
        self.assertEqual(representative(1), long_lift((2,)))
        self.assertEqual(representative(2), long_lift(long_lift((2,))))
        for x in range(4):
            self.assertEqual(orbit((x,)), (0, 0))

    def test_first_lift(self):
        for i in (0, 1, 9, 500, 17714, cycles(1)-1):
            z = representative(1, i)
            self.assertEqual(orbit(z), (1, i))
            data = lap(z)
            self.assertEqual((len(z), data.slots, data.pulses), long_count(1))
            for t in range(300):
                if t in (0, 1, 9, 63, 180, 254, 255, 256, 299):
                    self.assertEqual(orbit(z), (1, i))
                z = retreat(z)

    def test_nested_lift(self):
        for i in (0, 1, cycles(2)//7, cycles(2)-1):
            z = representative(2, i)
            self.assertEqual(orbit(z), (2, i))
            for _ in range(257):
                z = advance(z)
            self.assertEqual(orbit(z), (2, i))

    def test_reject(self):
        self.assertIsNone(orbit(()))
        self.assertIsNone(orbit(LONG_TAIL))
        self.assertIsNone(orbit((2,)*36))
        z = representative(1)
        self.assertIsNone(orbit(z[:16]+(0,)*20))
        with self.assertRaises(ValueError):
            representative(1, cycles(1))
        with self.assertRaises(ValueError):
            orbit((4,))


if __name__ == "__main__":
    unittest.main()
