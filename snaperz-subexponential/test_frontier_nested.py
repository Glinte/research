import unittest

from frontier_nested import Form, Orthant, nested_path
from frontier_affine import BranchFailure
from test_frontier_affine import ordinary_q


class NestedTests(unittest.TestCase):
    def test_domain(self):
        g = Orthant()
        self.assertIsNone(g.small(Form(1, 2, 0, 3), 2))
        self.assertEqual(g.small(Form(b=1), 2), 1)
        with self.assertRaises(BranchFailure):
            g.small(Form(k=1), 2)
        with self.assertRaises(BranchFailure):
            g.small(Form(1, 2, -1, 3), 2)

    def test_nested(self):
        for d in (0, 4):
            path = nested_path(d)
            self.assertEqual(path.evaluate(7), ordinary_q((1, 1, 91+d, 1, 3, 8, 1)))
            with self.assertRaises(ValueError):
                path.evaluate(2)
            t = 10**120
            z, (elapsed, visits, returns) = path.evaluate(t)
            self.assertEqual(z, (1, 12*t+7+d, 1, 2, 9, 1))
            self.assertEqual(elapsed // t**3, 216)
            self.assertEqual(visits // t**2, 90)
            self.assertEqual(returns // t**2, 144)
