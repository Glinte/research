from unittest import TestCase

from mass_kernel_debit import DebitWall
from mass_kernel_groups import census
from mass_kernel_lift import transition
from mass_kernel_units import Units


class GroupTest(TestCase):
    def test_arrivals_and_completion_bounds(self):
        for n in range(2, 31):
            measured = census(n)
            table = DebitWall()
            table.count(n)
            direct = [x for x, k in table.choice.items() if k is None and len(x) == n-2]
            self.assertEqual(len(direct), measured.direct)
            raw = Units(2)
            marginals = sum(transition(raw, n, x).debit > 0 for x in direct)
            self.assertEqual(marginals, measured.arrivals)
            self.assertLessEqual(measured.completions, measured.arrivals)
            self.assertLessEqual(measured.arrivals, measured.slots)
            self.assertLessEqual(measured.slots, n*measured.completions)
            self.assertLessEqual(table.outer, n*measured.direct)
