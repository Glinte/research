"""Direct controls for the active pull criterion and kernel exceptions."""

from itertools import product
import unittest

from peak_gap_active import Edge, active, certificate, closed, fixed_counts
from peak_gap_code import decode, encode
from peak_gap_release import last
from snaperz import states, sweep


class TestActive(unittest.TestCase):
    def test_kernel(self):
        for n in range(2, 10):
            for r in (1, 2, 3, 4, 8):
                if r >= n:
                    continue
                total = 0
                seen = set()
                for x0 in states(n):
                    if x0 in seen:
                        continue
                    lap = []
                    x = x0
                    section = False
                    while x not in seen:
                        seen.add(x)
                        lap.append(x)
                        section |= x[0] > r and not any(x[1:r+1])
                        x = sweep(x)
                    for x in lap:
                        b = last(x)
                        u = encode(x[:b])
                        t = encode(x)
                        if b < r:
                            total += section
                        elif u is not None:
                            self.assertEqual(section, u[:r] == (1,)*r)
                        if t is not None:
                            self.assertEqual(section, t[:r] == (1,)*r)
                self.assertEqual(total, 2*r-1)

    def test_action(self):
        for length in range(1, 9):
            for middle in product((0, 1), repeat=max(0, length-2)):
                c = (1,)+middle+(1,)*(length > 1)
                u = decode(c)
                top = length+len(u)+1
                rows = certificate(u)
                for a in (1, 2, 5, top+4):
                    edge = active(u, a)
                    w = u+(a,)
                    pushes = []
                    for t in range(1, edge.delay+1):
                        y = sweep(w)
                        if t > 1:
                            self.assertGreaterEqual(y[-1], w[-1])
                        if y[-1] > w[-1]:
                            pushes.append(t-1)
                        w = y
                    self.assertEqual(w, edge.prefix+(len(pushes),))
                    self.assertEqual(edge.pushes, tuple(pushes))
                    self.assertEqual(sweep(w)[-1], 0)
                    self.assertEqual(encode(u+(a,))[:length] == c, edge.prefix == u)
                    if rows is not None and a > top:
                        self.assertEqual(edge.prefix, rows[-1].prefix)

    def test_families(self):
        self.assertEqual(fixed_counts(10), [1, 1, 1, 2, 1, 3, 4, 7, 13, 17])
        x, y = decode((1,)*7), (1,)*7
        self.assertTrue(closed((x, y)))
        for u, v, d in ((x, y, 13), (y, x, 15)):
            for a in range(1, 30):
                self.assertEqual(active(u, a), Edge(v, d+a, tuple(range(d, d+a))))
        for j in (1, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17):
            self.assertEqual(closed((decode((1,)*j),)), j in (1, 2, 3, 4, 8, 16))


if __name__ == "__main__":
    unittest.main()
