"""Check the component description and both clocks on complete small laps."""

from collections import defaultdict
import unittest

from mass_prefix import partial_sweep, project, root_closure, successors
from peak_gap_graph import reflect
from peak_gap_release import last
from peak_gap_stopped import clocks, lap, pulls, settle
from snaperz import states, sweep


def erasure(x):
    seen = set()
    while x and x not in seen:
        seen.add(x)
        x = sweep(x)
        if x[-1]:
            x = x[:-1]
    return None if x else len(seen)


def reachable(start, edges):
    seen = {start}
    pending = [start]
    while pending:
        for y in edges[pending.pop()]:
            if y not in seen:
                pending.append(y)
                seen.add(y)
    return seen


class TestStopped(unittest.TestCase):
    def test_components(self):
        for n in range(1, 10):
            forward = {x: successors(x) for x in states(n)}
            reverse = defaultdict(list)
            parts = defaultdict(set)
            for x, ys in forward.items():
                parts[settle(x).prefix].add(x)
                for y in ys:
                    reverse[y].append(x)
            self.assertEqual(parts[()], set(root_closure(n)["states"]))
            for part in parts.values():
                start = next(iter(part))
                self.assertEqual(part, reachable(start, forward))
                self.assertEqual(part, reachable(start, reverse))

    def test_descent(self):
        for n in range(1, 9):
            seen = set()
            for u in states(n):
                if u in seen:
                    continue
                orbit = lap(u)
                seen.update(orbit)
                stopped, erased, weights = clocks(orbit)
                support = {j for x in orbit for j, a in enumerate(x) if a}
                cut = max((i+1 for i in range(max(support)) if i not in support), default=0)
                for t, x in enumerate(orbit):
                    out = settle(x)
                    self.assertEqual(len(out.prefix), cut)
                    self.assertEqual(out.prefix, min(lap(x[:cut])))
                    self.assertEqual(out.period, len(lap(x[:cut])))
                    self.assertEqual(stopped[t], out.transient if not cut else None)
                    self.assertEqual(erased[t], erasure(x))
                    self.assertEqual(len(settle(reflect(x)).prefix), cut)
                    y, z = x, x
                    for i in range(out.transient+out.period):
                        b = last(z)
                        self.assertEqual(y[:b], z[:b])
                        step = int(b > 0 and pulls(y) >> (b-1) & 1)
                        y, z = sweep(y), partial_sweep(z)
                        self.assertEqual(last(z), b-step)
                        self.assertEqual(last(z) == cut, i+1 >= out.transient)
                    if out.in_basin:
                        for m in range(1, n+1):
                            self.assertTrue(settle(project(x, m)).in_basin)
                if cut:
                    self.assertIsNone(weights)
                    continue
                self.assertEqual(sum(weights), len(orbit))
                self.assertGreaterEqual(min(weights), 0)
                for i, w in enumerate(weights):
                    if w and n > 1:
                        self.assertEqual(last(orbit[i]), last(orbit[i-1])+1)
                if erased[0] is None:
                    continue
                for i, x in enumerate(orbit):
                    self.assertLessEqual(stopped[i], erased[i])
                    if not x[-1]:
                        continue
                    self.assertEqual(stopped[i], erasure(x[:-1]))
                    j = (i+1) % len(orbit)
                    part = weights[j]
                    while not orbit[j][-1]:
                        j = (j+1) % len(orbit)
                        part += weights[j]
                    self.assertEqual(part, erased[i]-stopped[i])

    def test_first_weights(self):
        for n in range(17, 26):
            orbit = lap((n,)+(0,)*(n-1))
            stopped, _, weights = clocks(orbit)
            self.assertEqual([(i, w) for i, w in enumerate(weights[:17]) if w],
                             [(1, n), (2, 2), (4, 6), (8, 14), (16, 428)])
            for t, h in enumerate(stopped):
                self.assertLessEqual(h, (-t) % len(orbit))


if __name__ == "__main__":
    unittest.main()
