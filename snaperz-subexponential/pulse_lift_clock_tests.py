import itertools
import unittest

import snaperz
from pulse_lift_basins import clamp, label
from pulse_lift_clock import drops, erasure, occupancies, positions, root_erasure
from pulse_lift_extension import sweep, words


def reference(x):
    seen = set()
    visits = []
    while x and x not in seen:
        seen.add(x)
        x = snaperz.sweep(x)
        if x[-1]:
            x = x[:-1]
            visits.append(len(seen))
    return tuple(visits), len(x)


class ClockTests(unittest.TestCase):
    def test_minimum(self):
        for k in itertools.product((1, 2), repeat=3):
            for x in words(k):
                reach = {x}
                minimum = x
                for _ in range(12):
                    reach = {f(y, k) for y in reach for f in (clamp, sweep)}
                    minimum = clamp(minimum, k)
                    self.assertIn(minimum, reach)
                    self.assertEqual(minimum, tuple(map(min, zip(*reach))))

    def test_maximal_append(self):
        for k in itertools.product((1, 2), repeat=4):
            bounds = [sum(k[:i]) for i in range(len(k)+1)]
            for w in words(k[:-1]):
                y = w+(bounds[-1],)
                events, final, _ = drops(y, k)
                self.assertEqual(final, (label(y, k) or (0, 0))[1])
                z = w
                t = 0
                expected = []
                seen = set()
                while z and z not in seen:
                    seen.add(z)
                    if z[-1] == bounds[len(z)-1]:
                        z = z[:-1]
                        if expected and expected[-1][0] == t+1:
                            expected.pop()
                        expected.append((t+1, bounds[len(z)]))
                    else:
                        z = sweep(z, k[:len(z)-1])
                        t += 1
                self.assertEqual(events, tuple(expected))

    def test_erasure(self):
        for n in range(1, 9):
            k = (1,)*(n-1)
            for x in snaperz.states(n):
                y = snaperz.sweep(x)
                w = positions(x)
                self.assertEqual(occupancies(w), x)
                self.assertEqual(positions(y), sweep(w, k))
                self.assertEqual(w[-1] == n-1, bool(y[-1]))
                if y[-1]:
                    self.assertEqual(positions(y[:-1]), w[:-1])
                expected = reference(x)
                for paired in (False, True):
                    result = erasure(x, paired)
                    self.assertEqual((result.times, result.core), expected)

    def test_roots(self):
        for n in range(1, 32):
            x = (n,)+(0,)*(n-1)
            w = tuple((j+1)//2 for j in range(n))
            self.assertEqual(positions(x), w)
            result = root_erasure(n)
            self.assertEqual((result.times, result.core), reference(x))
            clock = result.times[-1]-n+1
            self.assertEqual(result.sweeps, clock if n % 2 else (clock+1)//2)


if __name__ == '__main__':
    unittest.main()
