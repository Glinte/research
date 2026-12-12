"""Exhaustive all-rank checks of the general release identities."""

from collections import Counter
import unittest

from controlled_peak import positions
from peak_gap_release import Release, advance, branch_counts, gap, last, rho, sigma
from snaperz import states, sweep


class TestRelease(unittest.TestCase):
    def test_section(self):
        for n in range(2, 9):
            for x in states(n):
                y = sweep(x)
                p = positions(x)
                q = positions(y)
                for m in range(1, n):
                    section = Release.read(y, m)
                    self.assertEqual(section is not None, p[m-1] == p[m] and q[m-1] != q[m])
                    if section:
                        self.assertEqual(section.row(), y)

    def test_arbitrary_returns(self):
        free = 0
        for n in range(2, 9):
            for m in range(1, n):
                counts = {}
                deposits = set()
                for x in states(n):
                    start = Release.read(x, m)
                    if not start:
                        continue
                    out = advance(start)
                    dep = out.deposit
                    self.assertNotIn(dep, deposits)
                    deposits.add(dep)
                    self.assertGreater(dep.shared, 0)
                    self.assertNotEqual(gap(dep.left), 0)
                    if dep.right[0]:
                        self.assertEqual(gap(dep.left), 1)
                    counts.setdefault(start.left, Counter())[out.advances, bool(out.arc), dep.shared] += 1
                    free += "F" in out.joined
                    hits = 0
                    for t in range(1, out.ticks+1):
                        hits += x[-1]
                        x = sweep(x)
                        if t == out.advances + out.arc:
                            self.assertEqual(dep.row(), x)
                        self.assertEqual(Release.read(x, m), out.end if t == out.ticks else None)
                    self.assertEqual(hits, out.visits)
                for y, amounts in counts.items():
                    self.assertEqual(amounts, branch_counts(y, n-m))
        self.assertGreater(free, 0)

    def test_two_bijections(self):
        for m in range(1, 10):
            left = {x for x in states(m) if gap(x) != 1}
            right = {x for x in states(m) if gap(x) != 0}
            self.assertEqual(len(left), len(right))
            self.assertEqual({rho(x)[2] for x in left}, right)
            self.assertEqual({sigma(x)[1] for x in right}, left)
            for x in left:
                d, ell, s = rho(x)
                a, y = sigma(s)
                step = advance(Release(x, (1,) + (0,)*(m-1-last(x))))
                self.assertEqual(step.ticks, d+ell+a+1)
                self.assertEqual(step.visits, ell if last(s) == m-1 else 0)
                self.assertEqual(step.end.left, y)


if __name__ == "__main__":
    unittest.main()
