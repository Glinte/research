from collections import Counter
from fractions import Fraction
from itertools import product
from unittest import TestCase

from mass_kernel_launch import (
    census, covers, exceptions, join, launches, nodes, orbit, slack, split, tables,
)
from peak_gap_stopped import settle
from snaperz import states


class LaunchTest(TestCase):
    def test_isolated_orbits(self):
        for n, table in enumerate(tables(8), 1):
            for word in states(n):
                x = tuple(i for i, a in enumerate(word) for _ in range(a))
                self.assertEqual(x in table, settle(word).in_basin)
                rows = orbit(x)
                if x not in table:
                    self.assertFalse(dict(covers(rows)))
                    continue
                info = table[x]
                times = tuple(next(t for t, y in enumerate(rows)
                                   if y[i]-y[i-1] <= 1) for i in range(1, n))
                self.assertEqual(info.first, times)
                self.assertEqual(info.before, max(y[-1] for y in rows[:info.end or 1]))
                self.assertEqual(info.top, max(y[-1] for y in rows))
                for q, wait in launches(x, info):
                    self.assertEqual(wait, next(t for t, y in enumerate(rows) if y[-1] >= q-1))
                    self.assertGreaterEqual(wait, max(1, info.end))

    def test_launch_bijection(self):
        atlas = list(tables(10))
        for n, table in enumerate(atlas, 1):
            trivial = {tuple(sum(gaps[:i]) for i in range(n))
                       for gaps in product((0, 1), repeat=n-1)}
            self.assertTrue(all(not table[x].end for x in trivial))
            seen = set(trivial)
            for c in range(1, n):
                for x, left in atlas[c-1].items():
                    for q, wait in launches(x, left):
                        for z, right in atlas[n-c-1].items():
                            if right.end >= wait:
                                continue
                            y = join(x, q, z)
                            self.assertNotIn(y, seen)
                            seen.add(y)
                            info = table[y]
                            self.assertEqual((info.cut, info.end), (c, wait))
                            self.assertEqual(split(y, info), (x, q, z))
                            self.assertEqual(info.first, left.first+(wait,)+right.first)
                            self.assertEqual(slack(y, info),
                                             max(c-q, slack(x, left), slack(z, right)))
                            expected = list(nodes(x, left))+[(c, c-q, wait)]
                            expected.extend((i+c, d, t) for i, d, t in nodes(z, right))
                            self.assertEqual(list(nodes(y, info)), expected)
                            for cap, horizon in ((0, 0), (1, 2)):
                                self.assertEqual(exceptions(y, info, cap, horizon),
                                                 sum(d > cap and t > horizon
                                                     for _, d, t in expected))
                            if wait >= len(orbit(z)):
                                self.assertEqual(info.before, q+right.top)
            self.assertEqual(seen, table.keys())

    def test_weighted_append(self):
        for z in (Fraction(3, 2), 1, 2):
            previous = degree = 0
            for n, table in enumerate(tables(9), 1):
                current = sum(z**(n-1-x[-1]) for x in table)
                if n > 1:
                    self.assertEqual((z-1)*current, z*z*previous-degree)
                previous = current
                degree = sum(z**(n-1-info.top) for info in table.values())

    def test_launch_counts(self):
        actual = []
        for n, table in enumerate(tables(10), 1):
            launch, nested = census(table)
            counts = Counter(n-q for x, info in table.items() for q, _ in launches(x, info))
            self.assertEqual(launch, counts)
            actual.append((len(table), sum(launch.values()), nested[0], nested[0]+nested[1]))
        self.assertEqual(actual[-3:], [(1052, 934, 468, 795), (3265, 2855, 1147, 2188),
                                       (10264, 9162, 2795, 6080)])

    def test_slack_contraction(self):
        degrees = Counter()
        for r, table in enumerate(tables(10), 1):
            for d, count in Counter(r-1-v.top for v in table.values()).items():
                degrees[d] += Fraction(count, 4**r)
        z = Fraction(3, 2)
        for cap in range(9):
            eta = Fraction(1, 8*(cap+3)**2)
            low = [2**k*(k+3)*(2*cap+3-k) for k in range(cap+1)]
            factor = 2*sum(low)
            rho = eta/(4*factor)

            def weight(k):
                return low[k] if k <= cap else factor*z**k

            for d in range(2*cap+4):
                total = sum(v*sum(weight(k)*(1 if k <= cap else rho) for k in range(d+j))
                            for j, v in degrees.items())
                self.assertLessEqual(total, (1-eta/2)*weight(d))
