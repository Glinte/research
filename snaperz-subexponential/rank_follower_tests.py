"""Check both ways of reading a cut on packed laps and untied intervals."""

from unittest import TestCase

from pruned_forest import positions
from rank_follower import cut, follower, free_bits, restore, tagged
from rank_follower_census import anchors, census, edge
from rank_fringes import exceptions, plateaus


class FollowerTest(TestCase):
    def test_motion(self):
        for n in range(1, 21):
            paths = positions(n)
            for i in paths:
                y, s = cut(paths, i)
                _, j = tagged(paths, i)
                bits = free_bits(y, j, s)
                self.assertEqual(restore(y, j, bits, s[-1]), s)
                if n % 2 == 0 and i % 2 == 0:
                    self.assertFalse(any(bits))

    def test_windows(self):
        cases = set()
        for n in range(2, 20):
            paths = positions(n)
            pad = n+1
            for i in range(1, n):
                y, s = cut(paths, i)
                z, j = tagged(paths, i+1)
                for start in range(pad, len(y)):
                    for k in (1, 5, n):
                        a, b = start-pad, start+k
                        actual = follower(y[a:b], s[a:b], n)
                        expected = list(zip(z[start:b], j[start:b]))
                        if actual is None:
                            self.assertEqual(set(expected), {(z[start], False)})
                            cases.add("constant")
                        else:
                            self.assertEqual(actual, expected)
                            if all(s[a:start]):
                                cases.add("late")
                            else:
                                cases.add("early")
        self.assertEqual(cases, {"early", "late", "constant"})

    def test_distant_close(self):
        # The follower waits at 4 while Y stays far below, then Y
        # reaches 3 and pulls it left. The other positions are unknown.
        y = [0]*10+[1, 2, 3]
        s = [1]*12+[0]
        self.assertEqual(follower(y, s, 6), [(4, False)]*5+[(3, False)])
        self.assertIsNone(follower(y[:-1], s[:-1], 6))
        with self.assertRaises(ValueError):
            follower(y[:7], s[:7], 6)

    def test_predictors(self):
        radius = 3
        for n in range(3, 18):
            paths = positions(n)
            for i in range(1, n):
                y, s = cut(paths, i+1)
                _, j = tagged(paths, i+1)
                results = edge(paths, i, radius)
                for right, (mask, outputs) in enumerate(
                    ((s, paths[i]), (j, free_bits(y, j, s)))
                ):
                    if (right and i+1 == n) or (not right and i == 1):
                        continue
                    omitted = exceptions(outputs, y, mask, radius)
                    self.assertEqual(len(omitted), results[right].omitted)
                    pooled = set()
                    table = {}
                    for a, b in plateaus(y):
                        if right and j[a+1]:
                            continue
                        if b-a-1 > radius:
                            pooled.add(tuple(outputs[a+1:b]))
                        if a in omitted:
                            continue
                        for t in range(a+1, b):
                            for side, (u, v) in enumerate(((a, t), (t, b))):
                                key = side, tuple((y[r], mask[r]) if 0 <= r < len(y)
                                                  else None for r in range(u-radius, v+radius+1))
                                self.assertEqual(table.setdefault(key, outputs[t]), outputs[t])
                    self.assertEqual(sum(map(len, pooled)), results[right].symbols)

    def test_anchors(self):
        paths = positions(27)
        costs = [edge(paths, i, 27) for i in range(1, 27)]
        for total, largest, anchor in anchors(costs):
            choices = [c[0 if i < anchor else 1] for i, c in enumerate(costs, 1)]
            self.assertEqual(total, sum(c.omitted for c in choices))
            self.assertEqual(largest, max(c.symbols for c in choices))
        self.assertEqual(census(paths, 27), (5634, 4, 130, 0, 1135, 17))
