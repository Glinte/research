"""Cross-check ties, powered suffixes and first hits against literal sweeps."""

import unittest

from pulse_lift_dual import count as literal, jumps
from pulse_lift_extension import sweep, words
from pulse_lift_ties import Ties, count
from pruned_forest import positions
from rank_merge import Run
from snaperz import reference_count


def direct(x, k, steps, target=None):
    run = Run(0, x)
    while run.ticks < steps and (target is None or x[-1] < target):
        y = sweep(x, (k,)*(len(x)-1))
        run = run.then(Run(1, y, y[-1], 1 << x[-1]))
        x = y
    return run


class TieTests(unittest.TestCase):
    def test_strict_exteriors(self):
        for k, m in ((1, 13), (2, 10), (3, 7)):
            tab = Ties(k)
            period, _ = tab.packed(m)
            root = x = (0,)*m
            seen = {root}
            last_tie = [0]*(m+1)
            last_stay = [0]*m
            for t in range(1, period+1):
                y = sweep(x, (k,)*(m-1))
                for i in range(1, m):
                    if y[i] == y[i-1]:
                        last_tie[i] = t
                    elif y[i] == x[i]:
                        last_stay[i] = t
                    else:
                        self.assertEqual(y[i], x[i]+1)
                        self.assertLessEqual(last_stay[i], last_tie[i])
                for i in range(m-1):
                    for j in range(i+2, m+1):
                        if max(last_tie[i], last_tie[j]) < min(last_tie[i+1:j]):
                            seen.add(tuple(v-y[i] for v in y[i:j]))
                x = y
            self.assertLessEqual(tab.frames.keys(), seen)
            for key, frames in tab.frames.items():
                self.assertLessEqual(len(frames)-1, (k+1)*(len(key)-1))

    def test_diagonal_and_ties(self):
        for n in range(2, 21):
            paths = positions(n)
            p = len(paths[n])-1
            x = (0,)*n
            for t in range(p):
                for i in range(1, n):
                    z = x[i]
                    s = (t-z) % p
                    self.assertLessEqual(paths[i+1][s], z)
                    self.assertGreaterEqual(paths[i+1][s+1], z)
                    self.assertEqual(x[i-1] == z,
                                     paths[i+1][s] == paths[i][s+1] == z)
                x = sweep(x, (1,)*(n-1))

    def test_arbitrary_rows(self):
        for k, m in ((1, 6), (2, 5), (3, 4), (5, 3)):
            c = Ties(k)
            for x in words((k,)*(m-1)):
                for goal in (x[-1], x[-1]+1, k*(m-1), None):
                    self.assertEqual(c.query(x, 19, goal), direct(x, k, 19, goal))
                for t in (0, 3, 11):
                    self.assertEqual(c.query(x, t), direct(x, k, t))

    def test_huge_wait(self):
        for k in (1, 2, 3):
            x = (0,)*7
            t = (1 << 120)+23
            c = Ties(k)
            p, _ = c.packed(len(x))
            # Remove an even number of laps, retaining the whole output maximum.
            r = 2*p + t % (2*p)
            expected = direct(x, k, r)._replace(ticks=t)
            self.assertEqual(c.query(x, t, k*len(x)), expected)
            self.assertEqual(c.query(x, t, 3), direct(x, k, p, 3))

    def test_descending_queries(self):
        for n in range(2, 33, 2):
            c = Ties(2)
            x = (0,)*(n//2)
            for step in jumps(n):
                y = c.jump(x)
                self.assertEqual(y.endpoint, step.endpoint)
                self.assertEqual(y.steps, step.steps)
                target = n-2
                self.assertEqual(y.input_parity,
                                 (step.terminals+(x[-1] == target)
                                  -(y.endpoint[-1] == target)) % 2)
                x = y.endpoint
            self.assertEqual(count(n), literal(n))
            self.assertEqual(Ties(2).packed(n//2),
                             (literal(n)['period']//2, literal(n)['epsilon']))

    def test_unit_threshold(self):
        for m in range(2, 23):
            answer = reference_count(m)
            self.assertEqual(Ties(1).packed(m), (answer['period'], answer['epsilon']))

    def test_input(self):
        for invalid in (False, 0, -3, 1.5):
            with self.assertRaises(ValueError):
                Ties(invalid)
        with self.assertRaises(ValueError):
            count(3)
        with self.assertRaises(ValueError):
            count(4, Ties(1))
