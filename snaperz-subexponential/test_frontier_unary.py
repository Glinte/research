from itertools import product
import unittest

from frontier_box_jump import Observation
from frontier_carrier import tick
from frontier_unary import Unary, queue, scan, verify
from snaperz import sweep


class UnaryTests(unittest.TestCase):
    def test_scanner(self):
        self.assertEqual(verify(), (7, 4, 15, 13, 4, 13))
        for q in range(3, 7):
            for x in product(range(4), repeat=q):
                for c in (0, 1):
                    w, state = queue(c, x)
                    for _ in range(1+x[0]):
                        w, state = scan(w, state)
                    result = tick((c,) + x)
                    self.assertEqual((w, state), queue(result[0], result[1:]))

    def test_balanced(self):
        for boxes in ((0, 0, 0), (1, 0, 0), (3, 2, 0), (0, 1, 0, 2, 0)):
            x = Unary(boxes)
            z = root = x.state()
            self.assertEqual(len(root), x.width)
            self.assertEqual(sum(root), x.width)
            self.assertTrue(all(sum(root[:i]) >= i for i in range(len(root)+1)))
            p = h = 0
            while True:
                self.assertLessEqual(max(z), 7)
                self.assertEqual(z[-1], 0)
                z = sweep(z)
                p += 1
                h += int(z[0] == 1)
                if z == root:
                    break
            self.assertEqual((p, h), (x.count().period, x.count().section_returns))

    def test_access(self):
        x = Unary((2, 1, 0))
        result = x.count()
        for t in (0, 1, 115, 116, 117, 118, 345, 560):
            z, h = x.state(), 0
            for _ in range(t):
                z = sweep(z)
                h += int(z[0] == 1)
            multiple = 10**120
            self.assertEqual(x.at(t+multiple*result.period),
                             Observation(z, 0, h+multiple*result.section_returns))

    def test_validation(self):
        for x, j in (((0, 1), 0), ((0, 1, -1), 0), ((0, 0, 0), -1)):
            with self.assertRaises(ValueError):
                Unary(x, j)
