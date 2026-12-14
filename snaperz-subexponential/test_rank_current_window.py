"""Finite checks for retiming drops and trapping a marker on a mass rise."""

from itertools import accumulate
from unittest import TestCase

from crossing_duality import retiming_word
from defect_front import front
from snaperz import states, sweep


def advance(step, row, ticks):
    for _ in range(ticks):
        row = step[row]
    return row


def window(x, ticks):
    rows = [x]
    for _ in range(ticks):
        rows.append(sweep(rows[-1]))
    heights = [tuple(accumulate((a - 1 for a in row), initial=0)) for row in rows]
    return rows, heights


class CurrentTest(TestCase):
    def test_crossing_and_drops(self):
        phases = set()
        for n in range(2, 10):
            # Invert the table of ordinary sweeps independently of the
            # inverse gate implementation used by the particle diagonal.
            forward = {x: sweep(x) for x in states(n)}
            backward = {y: x for x, y in forward.items()}
            dual = {x: retiming_word(x) for x in forward}
            mass = {x: tuple(accumulate(x, initial=0)) for x in forward}
            for x, dx in dual.items():
                self.assertIn(dx, forward)
                if front(x) is None:
                    self.assertIsNone(front(dx))
                    self.assertNotEqual(dx[0] % 2, x[0] % 2)
                    phases.add(x[0] % 2)
                for k in range(1, n):
                    p = mass[dx][k]
                    before = advance(backward, x, p - 1)
                    self.assertGreaterEqual(mass[before][k], p)
                    self.assertLessEqual(mass[backward[before]][k], p)

            for t in range(1, 11):
                seen = [set() for _ in range(n)]
                for x in forward:
                    end = advance(forward, x, t)
                    for k in range(1, n):
                        c = mass[end][k]
                        drop = mass[x][k] - c
                        if drop <= 0:
                            continue
                        self.assertLessEqual(drop, t)
                        y = advance(backward, dual[end], c)
                        last = advance(forward, y, t - drop + 1)
                        self.assertLessEqual(mass[y][k], c)
                        self.assertGreaterEqual(mass[last][k], c + drop)
                        self.assertNotIn((y, c), seen[k])
                        seen[k].add((y, c))
        self.assertEqual(phases, {0, 1})

    def check_marker(self, rows, k, d, b):
        """Replay the stopped prefix up to pull d, comparing the closed rows."""
        n = len(rows[0])
        suffix = rows[0][k:]
        prefix = rows[0][:k]
        pushes = 0
        for row in rows[1:]:
            prefix = sweep(prefix)
            if prefix[-1] == 1:
                prefix = prefix[:-1]
            elif prefix[-1] > 1:
                prefix = prefix[:-1] + (prefix[-1] - 1,)
                pushes += 1
            self.assertEqual(prefix, row[: len(prefix)])
            self.assertGreater(row[len(prefix)], 0)
            if len(prefix) == k - d:
                self.assertLessEqual(pushes, b)
                self.assertEqual(len(prefix + suffix), n - d)
                self.assertEqual(sum(prefix + suffix), n - d - pushes)
                return pushes
        self.fail("marker missed its last required pull")

    def check_rise(self, rows, heights, k, start, t):
        self.assertGreater(rows[start][k], 0)
        u = heights[t][k] - heights[start][k]
        # Check every strip width d with its smallest possible b.
        b = 0
        for d in range(1, k + 1):
            b = max(b, max(abs(h[k - d] - h[k]) for h in heights[start : t + 1]))
            if b >= u:
                break
            self.assertLess(d, k)  # Otherwise the strip includes H_0 = 0.
            pushes = self.check_marker(rows[start : t + 1], k, d, b)
            yield u, d, b, pushes

    def test_rises(self):
        trapped = set()
        for n in range(2, 10):
            for x in states(n):
                rows, heights = window(x, 10)
                for k in range(1, n):
                    low = heights[0][k]
                    starts = [0]
                    for t in range(1, 11):
                        level = heights[t][k]
                        if level < low:
                            low = level
                            starts = [t]
                        elif level == low:
                            starts.append(t)
                        else:
                            # Test each tied minimum, even when t is not a peak.
                            for start in starts:
                                trapped.update(
                                    self.check_rise(rows, heights, k, start, t)
                                )
        self.assertIn((3, 3, 2, 0), trapped)

    def test_pushed_and_paired_markers(self):
        # The short exhaustive windows do not include these cases.
        for x, k, t, phase, pushes in (
            ((1, 1, 3, 0, 1, 3, 1, 0, 1, 0, 0), 5, 10, None, 1),
            ((5, 1, 0, 0, 0, 0, 1, 1, 3, 1, 0, 0), 8, 10, 0, 0),
            ((4, 1, 1, 0, 0, 0, 2, 0, 2, 1, 1, 0), 8, 9, 1, 0),
        ):
            self.assertEqual(1 - x[0] % 2 if front(x) is None else None, phase)
            rows, heights = window(x, t)
            self.assertEqual(min(h[k] for h in heights), heights[0][k])
            self.assertEqual(max(h[k] for h in heights), heights[t][k])
            self.assertIn(
                (4, 4, 3, pushes), list(self.check_rise(rows, heights, k, 0, t))
            )

        # The required number of pulls can exceed the rise.
        rows, heights = window((3, 0, 0, 2, 1, 0, 2, 1, 1, 0), 10)
        self.assertEqual(min(h[6] for h in heights), heights[0][6])
        self.assertIn((3, 4, 2, 0), list(self.check_rise(rows, heights, 6, 0, 10)))
