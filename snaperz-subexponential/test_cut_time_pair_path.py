import unittest
from math import comb

from controlled_peak import positions
from cut_time_pair_path import Boundary, Table, crossing, count, motion, reflect
from frontier_retention import drain_code
from snaperz import height, sweep
from test_cut_time_releases import lap, native


class PairPathTests(unittest.TestCase):
    def test_involutions(self):
        table = Table()
        for n in range(4, 11, 2):
            seen = set()
            for x in native(n):
                if x in seen:
                    continue
                rows = lap(x)
                seen.update(rows)
                for m in range(2, n, 2):
                    r = [positions(y)[m-1] for y in rows]
                    phases = [Boundary.read(y, m) for y in rows]
                    for i, u in enumerate(phases):
                        aligned = (r[i] % 2 == rows[i][0] % 2)
                        self.assertEqual(bool(u), r[i] == r[i-1] == r[i-2] and aligned)
                        if u is None:
                            continue
                        self.assertEqual(u.row(), rows[i])
                        self.assertEqual(u.reversed().reversed(), u)
                        self.assertEqual(u.reversed().correction(), u.correction())
                        c = drain_code(u.right)
                        self.assertGreaterEqual(c[0], 2)
                        self.assertTrue(all(not a % 2 for a in c))
                        reflected = reflect(rows[i])
                        for _ in range(n-m):
                            reflected = sweep(reflected)
                        self.assertEqual(reflected, u.reversed().row())
                        a = motion(u, table)
                        b = crossing(a.other)
                        self.assertEqual(motion(a.other, table).other, u)
                        self.assertEqual(crossing(b.other).other, a.other)
                        t = next(j for j in range(1, len(rows)+1)
                                 if phases[(i+j) % len(rows)])
                        self.assertEqual(a.duration+b.duration, t)
                        self.assertEqual(a.visits+b.visits,
                                         sum(v[-1] for v in (rows*2)[i:i+t]))
                        self.assertEqual(b.other, phases[(i+t) % len(rows)])
                        for start, edge, opposite in (
                                (u, a, motion(a.other, table)),
                                (a.other, b, crossing(b.other))):
                            self.assertEqual(edge.duration, opposite.duration)
                            self.assertEqual(opposite.visits-edge.visits,
                                             start.correction()-edge.other.correction())

    def test_last_pair(self):
        table = Table()
        for n in range(4, 13, 2):
            m = n-2
            found = set()
            for x in native(n):
                u = Boundary.read(x, m)
                if u is not None:
                    self.assertEqual(u.excess, 0)
                    self.assertEqual(u.right, (1, 1) + (0,)*(len(u.right)-2))
                    self.assertNotIn(u.left, found)
                    found.add(u.left)
            self.assertEqual(len(found), comb(3*m//2, m//2)//(m+1))
            fixed = 0
            for y in found:
                v = Boundary(y, 0, (1, 1) + (0,)*(height(y)-1))
                fixed += motion(v, table).other == v
            self.assertEqual(fixed, sum(height(y)-min(map(height, lap(y)))
                                        for y in native(m) if reflect(y) == y))

    def test_packed(self):
        for n in range(4, 25, 2):
            rows = lap((n,) + (0,)*(n-1))
            for m in range(2, n, 2):
                out = count(n, m)
                self.assertEqual(out["period"], len(rows))
                self.assertEqual(out["visits"], sum(x[-1] for x in rows))
                self.assertEqual(out["epsilon"], rows[len(rows)//2][-1])
                self.assertEqual(2*out["edges"]-2,
                                 sum(Boundary.read(x, m) is not None for x in rows)*2)


if __name__ == "__main__":
    unittest.main()
