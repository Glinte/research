import unittest
from random import Random

from colex_blocks import apply
from colex_carries import Carries
from colex_single import Single, alone, conjugate, count_cycles, visits
from colex_sweep import Jumps, increment, state
from snaperz import catalan_number, states


class SingleTests(unittest.TestCase):
    def test_intervals(self):
        for i in range(1, 10):
            g = Jumps(i+1)
            f = Single(i)
            self.assertEqual(len(f.cycles), count_cycles(i))
            for j in range(g.size):
                c, t = f.phase(j)
                self.assertEqual(f.at(t, c), j)
                u = (j+1) % g.size
                self.assertEqual(f.at(t+1, c), u+g.jump(i, u))
            self.assertEqual(sum(f.at(t) < catalan_number(i) for t in range(f.period)),
                             visits(i+1, i))

    def test_formula(self):
        rng = Random(2134)
        for i in (*range(1, 42), 63, 64, 65, 127, 128, 129):
            f = Single(i)
            self.assertEqual(len(f.cycles), count_cycles(i))
            self.assertEqual(f.period, alone(i+1, i))
            for _ in range(3):
                j = rng.randrange(f.size)
                c, t = f.phase(j)
                self.assertEqual(f.at(t, c), j)
        for n in range(2, 15):
            for i in range(1, n):
                self.assertEqual(Carries(n, [i]).count(), (alone(n, i), visits(n, i)))

    def test_ports(self):
        for i in (2, 4, 8, 16, 32):
            for k in range(2, i+2):
                f = Single(i, k)
                self.assertEqual(len(f.cycles), 1)
                self.assertEqual(f.at(catalan_number(k-1)), catalan_number(k-1))

    def test_change(self):
        for n, i in ((6, 4), (7, 4), (8, 4)):
            gates = list(range(n-1, i+1, -1))
            for x in states(n):
                y = conjugate(x, i)
                self.assertEqual(conjugate(y, i, inverse=True), x)
                self.assertEqual(y[-1], x[-1])
                self.assertEqual(conjugate(apply(increment(x), gates), i),
                                 apply(increment(y), [i, *gates]))
        rng = Random(520)
        for i in (8, 16, 32):
            n = 2*i+6
            for _ in range(12):
                x = state(n, rng.randrange(catalan_number(n)))
                gates = [rng.randrange(i+2, n) for _ in range(2*i)]
                y = conjugate(x, i)
                self.assertEqual(conjugate(y, i, inverse=True), x)
                self.assertEqual(y[-1], x[-1])
                self.assertEqual(conjugate(apply(increment(x), gates), i),
                                 apply(increment(y), [i, *gates]))
