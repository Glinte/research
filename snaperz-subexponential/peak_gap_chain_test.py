"""Check the rank chain, reverse ages, controlled sampling and shortcut phase."""

from collections import Counter
import unittest

from controlled_peak import positions
from mass_prefix import project
from peak_gap_chain import chain, first_shortcut, propagate
from peak_gap_graph import reflect
from peak_gap_release import last
from peak_gap_stopped import clocks, descent, lap, settle
from prefix_ages import cutoff
from pulse_lift_signals import age, weights
from snaperz import states


class TestChain(unittest.TestCase):
    def test_lifts(self):
        for n in range(1, 9):
            seen = set()
            for u in states(n):
                if u in seen:
                    continue
                rows = lap(u)
                seen.update(rows)
                p = len(rows)
                table = descent(rows)
                image = set(range(p))
                for i, f in enumerate(chain(rows)):
                    if f is not None:
                        self.assertTrue(all(x <= y for x, y in zip(f, f[1:]+(f[0]+p,))))
                        sub = {t % p for t in f}
                        self.assertTrue(sub <= image)
                        image = sub
                    for t, x in enumerate(rows):
                        j = (positions(x)+(n,))[i]
                        self.assertEqual(None if f is None else f[t]-t, table[j][t])

    def test_reverse(self):
        for n in range(1, 9):
            seen = set()
            for u in states(n):
                if u in seen or not settle(u).in_basin:
                    continue
                rows = lap(u)
                seen.update(rows)
                previous = None
                for t, x in enumerate(rows + (u,)):
                    origins = []
                    for i, r in enumerate(positions(x)):
                        distance = settle(reflect(project(x, i+1))).transient
                        if r:
                            self.assertEqual(distance, i+age(x[:r]))
                        origins.append(t+i-distance)
                    if previous is not None:
                        propagate(previous, x, t)
                        self.assertEqual(previous[:-1], origins)
                    previous = origins + [None]

    def test_sampling_and_shortcuts(self):
        for n in range(2, 31):
            rows = lap((n,)+(0,)*(n-1))
            p = len(rows)
            st, er, marginal = clocks(rows)
            out = first_shortcut(n)
            j = next(i for i in range(1, p+1) if st[-i] < i)
            self.assertEqual((out.phase, out.distance), (j, st[-j]))
            self.assertEqual(out.saved, j-st[-j])
            self.assertGreaterEqual(out.phase, n+cutoff(n-1, p))
            old = [0]*(n+1)
            controlled = []
            for t in range(-p+1, 1):
                if last(rows[t-1]) <= last(rows[t]):
                    controlled.append(t+n-1-st[-t])
            parts = [b-a for a, b in zip(controlled, controlled[1:]+[controlled[0]+p]) if a != b]
            self.assertEqual(Counter(parts), Counter(weights(n)[2]))
            for t in range(p):
                x = rows[(t+n-1) % p]
                propagate(old, x, t)
                self.assertEqual(old[-2], t+n-1-st[(1-n-t) % p])
                self.assertEqual(old[-1], t+n-er[(-n-t) % p])
            if n >= 17:
                residuals = [x for x in marginal if x > 0]
                for early in (n, 2, 6, 14, 428):
                    residuals.remove(early)
                self.assertTrue(all(x >= 467 for x in residuals))


    def test_nonsection_images(self):
        for n in range(17, 31):
            rows = lap((n,)+(0,)*(n-1))
            p = len(rows)
            starts = {t: x[0] for t, x in enumerate(rows)
                      if x[0] >= 17 and not any(x[1:17])}
            for m, f in enumerate(chain(rows), 1):
                if m < 17:
                    continue
                image = {t % p for t in f}
                expected = set()
                for s, h in starts.items():
                    if h >= m:
                        self.assertIn(s, image)
                        expected.update(range(s+1, s+h-m+1))
                        expected.update(s+h+t for t in (0, 2, 8, 22))
                self.assertEqual(image-starts.keys(), expected)
                if m == 17:
                    self.assertEqual(len(image), p-462*len(starts))


if __name__ == "__main__":
    unittest.main()
