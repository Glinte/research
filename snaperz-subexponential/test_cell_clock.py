from itertools import product
import unittest

from cell_clock import witness
from cubic_boolean_invariants import second_color
from defect_front import front
from physical_power_rank import is_catalan
from template_synthesis import prefix_color


class CellClockTests(unittest.TestCase):
    def test_promise_cuts_and_every_visit(self):
        for r in range(1, 5):
            for native in (False, True):
                for delay in (2, 3):
                    padding = 2*r
                    left, right, cuts = {}, {}, set()
                    for a, b in product(product(range(2), repeat=r), repeat=2):
                        q = witness(a, b, native, delay, padding)
                        n = (46*r+92 if native else 14*r+40)+padding
                        self.assertEqual(len(q.x), n)
                        self.assertTrue(is_catalan(q.x))
                        self.assertEqual((prefix_color(q.x[:3]), second_color(q.x)), (0, 0))
                        if native:
                            self.assertIsNone(front(q.x))
                        l, u = q.x[:q.site+1], q.x[q.site+1:]
                        self.assertEqual(left.setdefault(a, l), l)
                        self.assertEqual(right.setdefault(b, u), u)
                        cuts.add((len(l), len(l)+sum(l)))
                        expected = [2*j for j in range(1, r+1) if a[j-1]*b[j-1]]
                        self.assertEqual(list(q.hits()), expected+[2*r+delay])
                    self.assertEqual(len(cuts), 1)
                    self.assertEqual(len(set(left.values())), 2**r)
                    self.assertEqual(len(set(right.values())), 2**r)

    def test_reject(self):
        for args in (((), ()), ((1,), (1, 0)), ((0,), (2,)),
                     ((1,), (1,), True, 2, 1), ((0,), (0,), False, 4)):
            with self.assertRaises(ValueError):
                witness(*args)
