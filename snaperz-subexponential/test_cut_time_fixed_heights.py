import unittest
from collections import Counter

from controlled_peak import positions
from cut_time_fixed_heights import HeightTable
from cut_time_pair_path import Boundary, count, reflect
from cut_time_releases import _last
from local_score_obstruction import sector
from snaperz import states, sweep
from test_cut_time_releases import lap, native


def defective(x):
    r = _last(x)
    if x[r] % 2:
        return False
    test = x[:r] + (x[r]+1, 1) + x[r+2:]
    return sector(test) == r % 2


class HeightTests(unittest.TestCase):
    def test_exact_sets(self):
        table = HeightTable(12)
        for n in range(2, 13, 2):
            expected = {x for x in native(n) if reflect(x) == x}
            actual = {table.unrank(n, r, i)
                      for r, count in table.last(n).items() for i in range(count)}
            self.assertEqual(expected, actual)
            self.assertEqual(len(expected), sum(table.last(n).values()))
            if n <= 10:
                defects = {x for x in states(n) if defective(x) and reflect(x) == x}
                paths = {table.unrank(n, r, i, defect=True)
                         for r, count in table.defect[n].items() for i in range(count)}
                self.assertEqual(paths, defects)
                self.assertEqual(len(defects), sum(table.defect[n].values()))

    def test_all_cuts(self):
        table = HeightTable(12)
        for n in range(2, 13, 2):
            hist = {m: Counter() for m in range(2, n+1, 2)}
            fixed = {m: set() for m in hist}
            for x in native(n):
                p = positions(x)
                y = reflect(x)
                for m in range(n, 0, -2):
                    if y == x:
                        r = p[m-1]
                        hist[m][sector(x), r, sum(x[:r+1])-m] += 1
                    if m < n:
                        v = Boundary.read(x, m)
                        if v is not None and v.crossed() == v:
                            fixed[m].add(v)
                    y = sweep(sweep(y))
            for m, target in hist.items():
                self.assertEqual(target, table.histogram(n, m))
                if m < n:
                    c = table.crossings(n, m)
                    self.assertEqual(c, Counter((_last(v.left), v.excess) for v in fixed[m]))
                    actual = {table.crossing_at(n, m, r, e, i)
                              for (r, e), count in c.items() for i in range(count)}
                    self.assertEqual(actual, fixed[m])

    def test_large_tables(self):
        table = HeightTable(128)
        for n in range(2, 129, 2):
            for s in (0, 1):
                count = sum(v for r, v in table.last(n).items() if r % 2 != s)
                self.assertEqual(count, table.fixed.count(s, n//2, 1-n))
            for m in (2, n-2, n):
                if m <= 0:
                    continue
                self.assertEqual(sum(table.histogram(n, m).values()),
                                 sum(table.last(n).values()))
        for r, size in table.last(128).items():
            x = table.unrank(128, r, size//2)
            self.assertEqual(reflect(x), x)
            self.assertEqual(_last(x), r)

    def test_packed_far_endpoints(self):
        for n in range(4, 21, 2):
            rows = lap((n,) + (0,)*(n-1))
            defects = 0
            for m in range(2, n, 2):
                t = len(rows)//2 + (n-m)//2
                x = rows[t]
                r = positions(x)[m-1]
                at_crossing = r % 2 == sector(x)
                out = count(n, m)
                self.assertEqual(out["crossing"], at_crossing)
                if at_crossing:
                    self.assertEqual(out["end"].row(), sweep(x))
                    defects += 1
            self.assertGreaterEqual(6*defects, n//2-2)


if __name__ == "__main__":
    unittest.main()
