"""Finite-window isolation checks for rank-transfer-windows.md."""

from itertools import product
from unittest import TestCase

from local_history import inverse
from snaperz import states, sweep


def closed_inverse(row):
    """Undo internal gates only. The last pile may exceed one."""
    x = list(row)
    for i in range(len(x)-2, -1, -1):
        if not x[i]:
            continue
        if x[i+1]:
            x[i] += 1
            x[i+1] -= 1
        else:
            x[i+1], x[i] = x[i]-1, 1
    return tuple(x)


def vacant(rows, start):
    """First site after start empty throughout the supplied interval."""
    return next((j for j in range(start+1, len(rows[0]))
                 if all(not x[j] for x in rows)), len(rows[0]))


class WindowTests(TestCase):
    def test_isolated_transitions(self):
        for n in range(1, 9):
            for x in states(n):
                y = inverse(x)
                self.assertEqual(y, closed_inverse(x))
                for i in range(n):
                    if not x[i] or i and (x[i-1] or y[i-1]):
                        continue
                    for e in range(i+1, n+1):
                        if e < n and (x[e] or y[e]):
                            continue
                        self.assertEqual(closed_inverse(x[i:e]), y[i:e])
                        self.assertEqual(sweep(y[i:e]), x[i:e])

    def test_last_pile(self):
        # The last observed row can need a closed sweep with no mass cap.
        for n in range(1, 5):
            for x in product(range(5), repeat=n):
                self.assertEqual(sweep(closed_inverse(x)), x)

    def test_temporary_hole(self):
        start, length, i = 74089, 435, 16
        x = (31,) + (0,)*30
        for _ in range(start-1):
            x = closed_inverse(x)
        self.assertTrue(x[i-1])
        rows = []
        for _ in range(length):
            x = closed_inverse(x)
            self.assertEqual(x[i-1], 0)
            self.assertGreater(x[i], 0)
            rows.append(x)
        self.assertGreater(closed_inverse(x)[i-1], 0)
        e = vacant(rows, i)
        self.assertEqual(e, 28)
        self.assertEqual(rows[0][i:], (1, 4, 0, 1, 0, 2, 2, 1, 1, 1, 1, 1, 0, 0, 0))
        self.assertEqual(sum(rows[0][i:e]), 15)

        # Both endpoints determine all states up to the temporary hole.
        v = rows[0][i:e]
        for x in rows:
            self.assertEqual(v, x[i:e])
            v = closed_inverse(v)
        v = rows[-1][i:e]
        for x in reversed(rows):
            self.assertEqual(v, x[i:e])
            v = sweep(v)

        # The hole would fill if the suffix kept running autonomously.
        v = rows[0][i:]
        for _ in range(1038):
            self.assertEqual(v[e-i], 0)
            v = inverse(v)
        self.assertGreater(v[e-i], 0)
