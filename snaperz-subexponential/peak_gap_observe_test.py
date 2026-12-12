"""Run with python -m unittest peak_gap_observe_test."""

from unittest import TestCase

from peak_gap_kernel import EXPONENTS
from peak_gap_observe import ObservedCounter, Wall, observe_step, observed_wall
from peak_gap_portal import portal
from peak_gap_portal_test import orbit
from peak_gap_twentyone import has_portal, verify_large_branch


def direct(k, m):
    rows = list(orbit(k, m))
    z = portal(k, m)
    t = rows.index(z) if z in rows else None
    p = len(rows)
    return Wall(p, sum(x[-1] == m-k+1 for x in rows), sum(x[-1] == 1 for x in rows),
                max(x[-1] for x in rows if not any(x[1:-1])),
                None if t is None else (t-m+1) % p, t)


class ObserveTest(TestCase):
    def test_walls(self):
        for k in (*range(2, 15), 17, 18, 19, 20):
            for m in range(k, k+32):
                self.assertEqual(observed_wall(k, m), direct(k, m))
        self.assertEqual(observed_wall(12, 23), Wall(2808, 22, 463, 12, 1398, 1420))

    def test_compressed(self):
        for k, mass in [(8, 5000), (8, 10000), (16, 100009)]:
            f = ObservedCounter(2*k-1, EXPONENTS[k])
            m = mass-k
            p, r, h, top, one = f.totals(m)
            self.assertGreater(f.skipped_core, 0)
            x = root = (m, 0, 0, 0)
            elapsed = returns = mark = t = u = 0
            while True:
                returns += 1
                elapsed += x[0]+f.n
                if x[1] == x[2] == 0:
                    mark += x[-1]
                x, a, b = observe_step(x, f.d, f.q)
                t += a
                u += b
                if x == root:
                    break
            self.assertEqual((p, r, h, top, one), (elapsed, returns, mark, t, u))

    def test_width_twentyone(self):
        verify_large_branch()
        for m in range(21, 41):
            self.assertEqual(observed_wall(21, m), direct(21, m))
        for m in range(21, 451):
            if has_portal(m):
                h = 432//(m-8)
                self.assertEqual(observed_wall(21, m),
                                 Wall(m+920, 12*h+38, 2*h+1, m-20, 470, m+469))

    def test_huge(self):
        r = observed_wall(12, 10**18+7)
        self.assertEqual(r.period, 393822393822393824293436293436293134)
        self.assertEqual(r.terminal_max, 2)
        self.assertEqual(r.terminal_one, 1602316602316602269)
        self.assertIsNone(r.portal_from_o)
        # k=18 has a portal at b=434 and none at b=435.
        self.assertIsNotNone(observed_wall(18, 17+434).portal_from_o)
        self.assertIsNone(observed_wall(18, 17+435).portal_from_o)
