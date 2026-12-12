import unittest

from snaperz import states
from test_wall_stacks import address
from wall_ports import Ports
from wall_stacks import Count, Stacks


class PortsTest(unittest.TestCase):
    def test_induced(self):
        p = Ports()
        s = Stacks()
        for mass in range(2, 11):
            for x in states(mass):
                k = max(i for i, a in enumerate(x) if a)
                if x[k] != 1 or not x[k-1]:
                    continue
                i, _ = address(x[:k+1])
                if i is None:
                    continue
                self.assertEqual(p.birth(i), s.birth(i))
                self.assertEqual(p.turn(i), s.turn(i))
                self.assertEqual(p.outside(mass, i), s.outside(mass, i))
                j, d = s.outside(mass+1, i + (0,))
                self.assertEqual(p.old(mass+1, i), (j[:-1], d-2))

    def test_interval(self):
        p = Ports()
        s = Stacks()
        for mass in range(3, 11):
            for x in states(mass-1):
                k = max(i for i, a in enumerate(x) if a)
                if x[k] != 1 or not x[k-1]:
                    continue
                i, _ = address(x[:k+1])
                if i is None:
                    continue
                b, g = s.birth(i)
                for t in range(mass-b+1):
                    u = 0 if not t else s.zeros(mass, i)-t
                    name = (i if not t else s.turn(i)) + (u,)
                    left = t == 0
                    elapsed = low = 0
                    while True:
                        if left:
                            if name[-1] >= g:
                                j = s.turn(name[:-1])
                                r = s.zeros(mass, j)-name[-1]
                                break
                            low += 1
                            elapsed += s.zeros(mass, name)
                            name = s.turn(name)
                        else:
                            if not name[-1]:
                                j, r = name[:-1], 0
                                break
                            name, d = s.outside(mass, name)
                            elapsed += d
                        left = not left
                    self.assertEqual(p.through(mass, i, t), (j, r, elapsed, low))

    def test_count(self):
        p = Ports()
        s = Stacks()
        for mass in range(1, 25):
            for w in range(1, mass+1):
                self.assertEqual(p.count(mass, w), s.count(mass, w))
        self.assertEqual(p.count(34), Count(8920, 3492, 3492))


if __name__ == "__main__":
    unittest.main()
