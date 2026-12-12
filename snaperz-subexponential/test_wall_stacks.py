import unittest

from cut_reflection import reflection
from peak_gap_code import encode
from snaperz import states, sweep
from wall_stacks import Count, Stacks


def address(x):
    bits = encode(x[:-1])
    if bits is None:
        return None, None
    gaps = []
    for bit in bits:
        if bit:
            gaps.append(0)
        else:
            gaps[-1] += 1
    return tuple(gaps[:-1]), gaps[-1]


def direct(mass, width):
    root = x = (mass,) + (0,)*(width-1)
    ticks = visits = runs = 0
    while True:
        y = sweep(x)
        ticks += 1
        visits += y[-1] > 0
        runs += x[-1] == 0 < y[-1]
        if y == root:
            return Count(ticks, visits, runs)
        x = y


class StacksTest(unittest.TestCase):
    def test_all_entries(self):
        stacks = Stacks()
        seen = {}
        for mass in range(2, 11):
            for x in states(mass):
                k = max(i for i, a in enumerate(x) if a)
                if x[k] != 1 or not x[k-1]:
                    continue
                y = x[:k+1]
                i, zeros = address(y)
                if i is None:
                    continue
                self.assertEqual(stacks.birth(i), seen.setdefault(i, (mass, zeros)))
                self.assertEqual(stacks.zeros(mass, i), zeros)
                z = y
                for _ in range(zeros):
                    z = sweep(z)
                    self.assertGreater(z[-1], 0)
                self.assertFalse(sweep(z)[-1])
                rev = reflection(z + (0,)*(mass-k-1))[:k+1]
                self.assertEqual(address(rev), (stacks.turn(i), zeros))
                d = 0
                while True:
                    z = sweep(z)
                    d += 1
                    if z[-1]:
                        break
                j, w = stacks.outside(mass, i)
                self.assertEqual((stacks.turn(j), w), (address(z)[0], d))
                self.assertEqual(stacks.outside(mass, j), (i, d))

    def test_packed(self):
        self.assertEqual(Stacks().count(1).pulses(1), 1)
        stacks = Stacks()
        for mass in range(2, 24):
            for width in range(1, mass+1):
                self.assertEqual(stacks.count(mass, width), direct(mass, width))
        self.assertEqual(stacks.count(29), Count(11279, 7636, 173))
        self.assertEqual(stacks.count(28).pulses(28), 7493)

    def test_validation(self):
        for mass, width in ((2, 0), (3, 5), (0, None), (6.0, 3)):
            with self.assertRaises(ValueError):
                Stacks().count(mass, width)


if __name__ == "__main__":
    unittest.main()
