"""Cross-check peak keys and the two local periods of split indicators."""

from unittest import TestCase

from pruned_forest import positions
from rank_peak_bits import cuts, root
from rank_peak_census import outcomes
from rank_peak_context import ContextRun, PeakContext, census, mixed_runs
from snaperz import reference_count


def context(y, s, parameters):
    radius, lag, keep = parameters
    hits = [y[t] for t in range(s) if t < lag or y[t] != y[t-lag]]
    return tuple(y[max(0, s-radius):s]), tuple(hits[-keep:])


def moves(old, left, permit_free=True):
    """Allow any gates from farther right."""
    if old == left:
        return (old, old+1)
    if old == left+1:
        return (old-1,)
    return (old,) if permit_free and old > left else ()


class PeakContextTest(TestCase):
    def test_constant_tail(self):
        y = [0]*55+[1, 1, 2, 1, 1, 0, 0, 1]*10+[2]*108+[1, 1, 2]
        for params in ((4, 4, 8), (6, 3, 10), (4, 1, 1)):
            run = ContextRun(0, past=((), ()))
            s = 0
            for t, site in enumerate(y[1:], 1):
                if site != run.site:
                    s = t
                run = run.update(site, False, 6, params)
                self.assertEqual(run.past, context(y, s, params))

    def test_keys(self):
        for n in (15, 16, 17):
            paths = positions(n)
            c = PeakContext()
            c.params = (n, 3 if n % 2 else 4, 8)
            row = root(n)
            seen = {}
            for t in range(1, len(paths[n])):
                row, events = c.step(row)
                for key, bit in events.items():
                    if isinstance(key, tuple):
                        seen[t, key[0]] = key, bit
            for j in cuts(n):
                y = paths[j+2]
                for s, e, kind in outcomes(paths, j+1):
                    key = j, y[s], e-s-1, context(y, s, c.params)
                    self.assertEqual(seen.pop((e, j)), (key, int(kind == 'hidden')))
            self.assertFalse(seen)

    def test_count(self):
        for n in (1, 2, 3, 6, 13, 14, 15, 16):
            c = PeakContext()
            self.assertEqual(c.packed(n), reference_count(n))
            if n >= 4:
                self.assertEqual(len(c.histories)-n+1, census(positions(n))[1][0])
        for options in (dict(lag=0), dict(keep=0), dict(radius=2, lag=3)):
            with self.assertRaises(ValueError):
                PeakContext().packed(6, **options)

    def test_split_constancy(self):
        # Normalize the peak to height zero. Position 5 also represents
        # any higher follower, too far to approach in either short window.
        possible = set()
        for start in range(6):
            for z1 in moves(start, 0):
                for z2 in moves(z1, -1):
                    if z2 > -1:  # Y must move right on step 3
                        possible.update((start, z) for z in moves(z2, 0))
        self.assertEqual(possible, {(z, z) for z in (0, 2, 3, 4, 5)})
        possible.clear()
        for start in (0, 1):
            pairs = {(start, w) for w in range(start, 6)}
            for step, y in enumerate((0, -1, -1, 0), 1):
                following = set()
                for z, w in pairs:
                    if step == 4 and z <= -1:
                        continue
                    for a in moves(z, y, False):
                        if z == y and (a == z) != (w == z):
                            continue
                        following.update((a, b) for b in moves(w, a))
                pairs = following
            possible.update((start, z) for z, _ in pairs)
        self.assertEqual(possible, {(0, 0), (1, 1)})

    def test_partition(self):
        paths = positions(31)
        self.assertEqual(list(mixed_runs(paths, 124)), [(19, 18, 2, 872, 8, 3)])
        self.assertEqual(census(paths, 124), ((77250, 1, 20), (77331, 0, 0)))
