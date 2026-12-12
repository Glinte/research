import unittest
from itertools import product

from binary_mass_retiming import retiming_word_fast as dual
from orbit_method_active import Active, Positive, contact_mark
from orbit_method_cut import Counter
from orbit_method_wall import (
    _pack, cross, internal, mass, pair, physical_tail, tail_digits,
)
from snaperz import sweep
from test_orbit_method_wall import run_end
from wall_cut import Cut
from wall_stacks import Stacks


class ActiveTest(unittest.TestCase):
    def test_arbitrary_tail(self):
        for size in range(5):
            for digits in product(range(3), repeat=size):
                h = 2 + size
                total = h + sum(digits)
                target = pair(digits)
                for k in range(1, h):
                    i, tau = digits[:k-1], digits[k-1:]
                    z = physical_tail(tau)
                    self.assertEqual(tail_digits(z), tau)
                    x = run_end(i, total-sum(z)) + z
                    transfer = cross(i, tau)
                    self.assertEqual(transfer.target, target)
                    visits = runs = 0
                    for t in range(1, transfer.duration+1):
                        old, x = x, sweep(x)
                        visits += x[-1] > 0
                        runs += old[-1] == 0 and x[-1] > 0
                        if t == mass(i):
                            self.assertEqual(x, (h, 0) + sweep(physical_tail(digits)))
                        if t < transfer.duration and min(x[:k+1]) and (k+1 == h or x[k+1] == 0):
                            if k+1 < h or x[k] == 1:
                                self.assertLessEqual(x[0], sum(digits))
                    self.assertEqual((visits, runs, x[-1]),
                                     (transfer.visits, transfer.runs, transfer.terminal))
                    j, tail = target[:k-1], target[k-1:]
                    self.assertEqual(x, (h-k,) + tuple(a+1 for a in j)
                                     + sweep((1,) + _pack(tail)))

    def test_internal(self):
        for size in range(5):
            for name in product(range(3), repeat=size):
                x = (1+name[0],) + physical_tail(name[1:]) if name else ()
                if x:
                    y = dual(x)
                    self.assertEqual(internal(name), (y[0]-1,) + tail_digits(y[1:]))

    def test_positive_matching(self):
        contacts = Counter(middle=True)
        walls = Stacks()
        for size in range(5):
            for i in product(range(4), repeat=size):
                m = contact_mark(i, contacts)
                self.assertEqual((m.birth, m.free), walls.birth(i))
                self.assertEqual(m.target, walls.turn(i))
                self.assertEqual(m.clock, mass(i)+mass(m.target)+1-m.birth+m.free)

    def test_first_root_return(self):
        for total in range(2, 15):
            active = Active(Positive(total))
            for width in range(2, total+1):
                expected = Stacks().count(total, width)
                for k in range(1, width):
                    result = active.count(total, width, k)
                    self.assertEqual((result.period, result.visits),
                                     (expected.period, expected.visits))
                    if width == total:
                        self.assertEqual(result.pulses(width), expected.pulses(width))

    def test_many_active_pulls(self):
        result = Active(Positive(25)).count(25, 25, 11)
        expected = Cut().count(25, 25, 11)
        self.assertEqual((result.period, result.visits), (expected.period, expected.visits))
        self.assertEqual((result.jumps, expected.pulls), (544, 792))

    def test_guards(self):
        with self.assertRaises(ValueError):
            Active().count(8, 8, 8)
        with self.assertRaises(ValueError):
            contact_mark((2, -1), Counter())


if __name__ == "__main__":
    unittest.main()
