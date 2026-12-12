from random import Random
import unittest

from frontier_balanced import Balanced, PORTS, port, quadratic
from frontier_box_jump import Observation
from frontier_carrier import tick
from frontier_rotation import step
from snaperz import sweep


class BalancedTests(unittest.TestCase):
    def test_ports(self):
        for size in PORTS:
            self.assertEqual(port(size), PORTS[size])
        for a in range(1, 4):
            for b in range(1, 4):
                for q in range(2*(a+b)+1, 2*(a+b)+8):
                    x = Balanced(q, (a, b))
                    self.assertEqual(x.count().period, quadratic(q, a, b))

    def test_ordinary(self):
        for x in (Balanced(3, (1,)), Balanced(7, (2,)), Balanced(5, (1, 1)),
                  Balanced(8, (1, 1)), Balanced(8, (1, 2)), Balanced(10, (2, 2))):
            y = root = x.state()
            self.assertEqual(len(root), x.width)
            self.assertEqual(sum(root), x.width)
            self.assertTrue(all(sum(root[:i]) >= i for i in range(len(root)+1)))
            p = h = 0
            while True:
                self.assertEqual(y[-1], 0)
                self.assertLessEqual(max(y), x.cap)
                y = sweep(y)
                h += int(y[0] == 1)
                p += 1
                if y == root:
                    break
            self.assertEqual((p, h), (x.count().period, x.count().section_returns))

    def test_tick_lift(self):
        for q in range(5, 9):
            x = Balanced(q, (1, 1))
            z = (0,) + x.boxes()
            for _ in range(12):
                w = x.code(z)
                for _ in range(x.spacing+1):
                    w = step(w)
                z = tick(z)
                self.assertEqual(w, x.code(z))

    def test_binary_access(self):
        rng = Random(213)
        x = Balanced(8, (1, 2))
        m = 10**120
        result = x.count()
        for _ in range(6):
            t = rng.randrange(result.period)
            y = x.state()
            h = 0
            for _ in range(t):
                y = sweep(y)
                h += int(y[0] == 1)
            self.assertEqual(x.at(t+m*result.period),
                             Observation(y, 0, h+m*result.section_returns))

    def test_validation(self):
        for q, a in ((4, (1, 1)), (10, ()), (7, (-1, 1)), (5, (True,))):
            with self.assertRaises(ValueError):
                Balanced(q, a)
