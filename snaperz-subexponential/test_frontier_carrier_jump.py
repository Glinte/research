from random import Random
import unittest

from frontier_carrier import count, tick
from frontier_carrier_jump import by_box, seek


class CarrierJumpTests(unittest.TestCase):
    def test_prefix(self):
        rng = Random(213)
        for q in range(1, 13):
            for _ in range(70):
                y = root = (rng.randrange(2),)+tuple(rng.randrange(8) for _ in range(q))
                budget = rng.randrange(2000)
                data = [[0, 0, 0] for _ in range(q)]
                t = moved = idles = 0
                while 2*(t+1)+3*(moved+y[1]) <= budget:
                    data[t % q][1 if y[0] else 0 if y[1] else 2] += 1
                    moved += y[1]
                    idles += int(y[:2] == (0, 0))
                    y = tick(y)
                    t += 1
                u = seek(root[0], root[1:], budget, lambda t, h: 2*t+3*h)
                self.assertEqual((u.state, u.ticks, u.popped, u.idles), (y, t, moved, idles))
                self.assertEqual(by_box(root, u), tuple(map(tuple, data)))

    def test_period_transport(self):
        m = 10**120
        for x in ((1, m, m, m), (0, m, 2*m, 3*m, 1), (0, 0, m, 1, m, 1, 2*m, 1, 1)):
            lap = count(x[0], x[1:])
            u = seek(x[0], x[1:], lap.length*m+1)
            self.assertEqual(u.state, tick(x))
            self.assertEqual(u.idles, lap.idles*m+int(x[:2] == (0, 0)))
            units = (lap.length*sum(x)-lap.pickups)//(len(x)-1)
            self.assertEqual(u.popped, units*m+x[1])

    def test_errors(self):
        for args in ((0, (), 1), (2, (0,), 1), (1, (0,), -1)):
            with self.assertRaises(ValueError):
                seek(*args)
