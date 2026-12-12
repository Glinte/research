import unittest

from snaperz import reference_count
from wall_even import Even
from wall_ports import Ports
from wall_stacks import Count


def twice(x):
    return tuple(2*v for v in x)


class EvenTest(unittest.TestCase):
    def test_all_even_digits(self):
        e, p = Even(), Ports()
        for m in range(1, 7):
            todo = [()]
            while todo:
                x = todo.pop()
                full = twice(x)
                y, c, span = e.label(x)
                self.assertEqual(p.turn(full), twice(y))
                self.assertEqual(p.birth(full), (2*c-(span > 0), 2*span-(span > 0)))
                z, d = e.outside(m, x)
                self.assertEqual(p.outside(2*m, full), (twice(z), 2*d))
                if (size := e.label(x).length(m)):
                    z, d = e.inside(m, x)
                    self.assertEqual(p.old(2*m, full), (twice(z), 2*d))
                    todo.extend(x+(v,) for v in range(size))

    def test_packed(self):
        e, p = Even(), Ports()
        for n in range(2, 37, 2):
            c = e.count(n)
            self.assertEqual(p.count(n), c)
            self.assertEqual(reference_count(n)["pulses"], c.pulses(n))
        self.assertEqual(e.count(42), Count(185444, 524, 524))

    def test_domain(self):
        for n in (-2, 0, 1, 3, 4.0):
            with self.assertRaises(ValueError):
                Even().count(n)


if __name__ == "__main__":
    unittest.main()
