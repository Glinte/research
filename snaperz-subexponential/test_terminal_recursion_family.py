import unittest

from arithmetic_return_family import CANONICAL_FAMILIES, Family
from peak_gap_terminal import count as original
from snaperz import sweep
from terminal_recursion_family import LiftedReservoir, Reservoir, count
from terminal_recursion_local import Local
from terminal_recursion_translation import Suffixes


def literal(m, family):
    """Direct pull, tail wait, reinjection and free-sweep lap."""
    root = (m,)+(0,)*(m-1)
    x = root
    period = visits = 0
    while True:
        a = x[0]
        y = (0,)+x[1:]
        for _ in range(family.d):
            y = (0,)+sweep(y[1:])
            visits += bool(y[-1])
        for _ in range(a):
            y = sweep((y[0]+1,)+y[1:])
            visits += bool(y[-1])
        for _ in range(family.q):
            y = sweep(y)
            visits += bool(y[-1])
        period += a+family.constant
        x = y
        if x == root:
            return period, visits


def orbit_power(x, ticks):
    """Ordinary power and post-step visits, using the whole small orbit."""
    if not x:
        return x, 0
    y = x
    states = []
    counts = [0]
    while True:
        states.append(y)
        y = sweep(y)
        counts.append(counts[-1]+bool(y[-1]))
        if y == x:
            break
    copies, rem = divmod(ticks, len(states))
    return states[rem], copies*counts[-1]+counts[rem]


def direct_big(m, family):
    root = (m,)+(0,)*(m-1)
    x = root
    period = visits = 0
    while True:
        a = x[0]
        tail, count = orbit_power(x[1:], family.d)
        visits += count
        y = (0,)+tail
        for _ in range(a):
            y = sweep((y[0]+1,)+y[1:])
            visits += bool(y[-1])
        x, count = orbit_power(y, family.q)
        visits += count
        period += a+family.constant
        if x == root:
            return period, visits


class FamilyTests(unittest.TestCase):
    def test_arbitrary(self):
        suffixes = Suffixes(7)
        for d in range(9):
            for q in (*range(8), 17, 53):
                family = Family(d, q)
                oracle = Reservoir(family, suffixes)
                for m in range(1, 10):
                    self.assertEqual(oracle.packed(m), literal(m, family))

    def test_binary_parameters(self):
        suffixes = Suffixes(9)
        ordinary = Local(suffixes)
        for bits in (128, 1000):
            family = Family(2**bits+9, 3**bits+17)
            oracle = Reservoir(family, suffixes)
            lifted = LiftedReservoir(family, ordinary)
            for m in range(2, 10):
                expected = direct_big(m, family)
                self.assertEqual(oracle.packed(m), expected)
                self.assertEqual(lifted.packed(m), expected)

    def test_lifted(self):
        ordinary = Local(Suffixes(9))
        for d, q in ((0, 0), (0, 130), (130, 0), (31, 435), (71, 110)):
            family = Family(d, q)
            oracle = LiftedReservoir(family, ordinary)
            for m in range(1, 13):
                self.assertEqual(oracle.packed(m), direct_big(m, family))

    def test_kernels(self):
        suffixes = Suffixes(9)
        for r in CANONICAL_FAMILIES:
            for n in range(r+1, min(31, r+15)):
                c = original(n)
                self.assertEqual(count(n, r, suffixes), (c.period, c.visits))

    def test_validation(self):
        suffixes = Suffixes(3)
        with self.assertRaises(ValueError):
            Reservoir(None, suffixes)
        with self.assertRaises(ValueError):
            LiftedReservoir(Family(1, 1), suffixes)
        with self.assertRaises(ValueError):
            Reservoir(Family(1, 1), suffixes).packed(0)
        with self.assertRaises(ValueError):
            count(15)
        with self.assertRaises(ValueError):
            count(15, 5)


if __name__ == "__main__":
    unittest.main()
