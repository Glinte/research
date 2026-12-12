from itertools import product
import unittest

from delay_cell_families import CAPACITY_RECEIVER
from frontier_receiver import minimal_delay, tight_receivers
from scalar_counter import _advance


def literal(c, q):
    """Try every staircase state at the negative input."""
    for tail in product(*(range(c-i+1) for i in range(1, c+1))):
        x = [c, *tail]
        for a in (-c,) + (1,)*c + (0,)*q:
            x[0] += a
            _advance(x)
            if x[-1]:
                break
        else:
            if x == [c, *tail]:
                yield tuple(x)


class FrontierReceiverTests(unittest.TestCase):
    def test_small_boxes(self):
        for c in range(1, 8):
            for q in (1, 3, 7):
                self.assertEqual(sorted(tight_receivers(c, q)), sorted(literal(c, q)))

    def test_finite_cases(self):
        for c in range(1, 14):
            rows = list(tight_receivers(c, 1))
            self.assertEqual(len(rows), int(c <= 9))
            if rows:
                self.assertEqual(minimal_delay(c).receiver[0], rows[0])
            else:
                self.assertIsNone(minimal_delay(c))
        self.assertEqual(minimal_delay(7).receiver[0], CAPACITY_RECEIVER)
        self.assertIsNone(minimal_delay(10**200))
        with self.assertRaises(ValueError):
            minimal_delay(0)

    def test_eleven_cycle(self):
        family = minimal_delay(9)
        self.assertEqual(family.receiver[0], (9, 0, 2, 0, 5, 0, 3, 0, 1, 0))
        for cells in range(41):
            x = list(family.state(cells))
            width = 12+cells
            self.assertEqual(len(x), width)
            self.assertEqual(sum(x), 9*width-77)
            for t in range(11):
                self.assertEqual(tuple(x), family.state(cells, t))
                self.assertEqual(x[-1], 0)
                self.assertEqual(x[0], 11-t)
                _advance(x)
            self.assertEqual(tuple(x), family.state(cells))
        self.assertEqual(family.mass(6), 85)
        self.assertEqual(family.mass(10**200), 9*10**200+31)
