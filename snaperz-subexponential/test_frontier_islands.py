import unittest

from frontier_islands import split
from snaperz import states, sweep


def direct(x):
    y = x
    period = visits = heads = peak = 0
    while True:
        peak = max(peak, max(y))
        period += 1
        visits += y[-1] == 1
        heads += y[0] == 1
        y = sweep(y)
        if y == x:
            return period, visits, heads, peak


class IslandTests(unittest.TestCase):
    def test_all_phases(self):
        totals = []
        for n in range(4, 10):
            hits = 0
            for x in states(n):
                plan = split(x)
                if plan is None:
                    continue
                hits += 1
                self.assertEqual(plan.state(), x)
                self.assertEqual(plan.assemble(sweep(plan.core), tuple(map(sweep, plan.groups))),
                                 sweep(x))
                p, t, h, top = direct(x)
                actual = plan.count()
                self.assertEqual((actual.period, actual.terminal_ones, actual.section_returns),
                                 (p, t, h))
                self.assertLessEqual(direct(plan.core)[0], plan.core_bound(cap_five=top <= 5))
            totals.append(hits)
        self.assertEqual(totals, [3, 13, 48, 171, 605, 2145])

    def test_large_jump(self):
        core = (1, 3, 1, 0, 0)
        x = core+(3, 0, 0)
        plan = split(x)
        self.assertEqual(plan.core, core)
        self.assertEqual(plan.groups, ((3, 0, 0),))
        p, t, _, _ = direct(x)
        steps = 10**65+91
        laps, rem = divmod(steps, p)
        y, total = x, laps*t
        for _ in range(rem):
            total += y[-1] == 1
            y = sweep(y)
        self.assertEqual(plan.jump(steps), (y, total))

    def test_bad_inputs(self):
        self.assertIsNone(split((5, 0, 0, 0, 0)))
        self.assertIsNone(split((1, 1, 1)))
        for x in ((1, 2), (0, 2), (4, -1, 0)):
            with self.assertRaises(ValueError):
                split(x)
