from itertools import product
import unittest

from pruned_forest import positions
from rank_repeat import Section, dependencies, section
from snaperz import sweep
from test_rank_alignment_orbits import BLOCK


def example(ticks):
    row = BLOCK
    rows = []
    for _ in range(ticks+1):
        rows.append([i for i, x in enumerate(row) for _ in range(x)])
        row = sweep(row)
    return dict(enumerate(zip(*rows), 1))


def choices(paths, j, d, side):
    live = dependencies(paths, j, d, side)
    ranks = list(live)
    while len(ranks) > 1 and not live[ranks[-1]]:
        ranks.pop()
    for r in range(d):
        for steps in product(range(2), repeat=len(ranks)-1):
            t = r
            schedule = {}
            for i, s in zip(ranks, (0, *steps)):
                t -= side*s
                schedule[i] = t
            shift = min(schedule.values())//d*d
            times = {i: t-shift for i, t in schedule.items()}
            keep = [i for i in ranks if times[i] % d in live[i]]
            p = 1
            for i in keep:
                p *= len(set(paths[i][times[i] % d::d]))
            yield times, keep, p


def check_section(test, paths, j, d, side):
    y = paths[j]
    flags = [y[t] == y[t-1] and
             (paths[j-1][t] == y[t] if side < 0 else paths[j+1][t-1] > y[t])
             for t in range(1, len(y))]
    best = section(paths, j, d, side)
    costs = []
    for times, keep, p in choices(paths, j, d, side):
        span = max(times.values())-min(times.values())
        costs.append((len(keep), p, span))
        seen = {}
        for start in range(0, len(y)-max(times.values()), d):
            values = tuple(paths[i][t+start] for i, t in sorted(times.items()))
            test.assertEqual(values, tuple(sorted(values)))
            sample = tuple(paths[i][times[i]+start] for i in keep)
            if sample in seen:
                gap = start-seen[sample]
                test.assertEqual(flags[gap:], flags[:-gap])
            seen[sample] = start
    test.assertEqual(min((w, s) for w, _, s in costs), (best.width, best.span))
    test.assertEqual(min((p, s) for _, p, s in costs), (best.product, best.product_span))
    test.assertTrue(any(flags[q*d:] == flags[:-q*d]
                        for q in range(1, best.multiplier+1)))


class SectionTests(unittest.TestCase):
    def test_native_prefix(self):
        paths = example(18*32)
        self.assertEqual(section(paths, 23, 6, -1), Section(6, 3, 64, 3, 66))
        self.assertEqual(section(paths, 23, 6, 1), Section(10, 5, 1024, 5, 1026))
        # A horizontal section cannot reach either minimum.
        for side in (-1, 1):
            live = dependencies(paths, 23, 6, side)
            flat = min(sum(t in s for s in live.values()) for t in range(6))
            self.assertGreater(flat, section(paths, 23, 6, side).width)

    def test_all_sections(self):
        for n in range(3, 10):
            paths = positions(n)
            for j in range(2, n):
                y = paths[j]
                for d in range(1, 5):
                    a = 0
                    for t in range(d, len(y)+1):
                        if t < len(y) and y[t] == y[t-d]:
                            continue
                        if t-a > 2*d:
                            part = {i: path[a:t] for i, path in paths.items()}
                            for side in (-1, 1):
                                check_section(self, part, j, d, side)
                        a = t-d+1

    def test_local_reconstruction(self):
        x = example(79)
        for side in (-1, 1):
            check_section(self, x, 23, 6, side)

    def test_domain(self):
        p = example(18)
        for j, d, side in [(1, 6, 1), (23, 2, -1), (23, 0, 1), (23, 6, 0)]:
            with self.assertRaises(ValueError):
                section(p, j, d, side)
