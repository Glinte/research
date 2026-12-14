"""Checks for rank-transfer-prefix.md on the literal Catalan dynamics."""

from unittest import TestCase

from local_history import inverse
from rank_transfer_windows_tests import closed_inverse
from snaperz import states, sweep


def source(x, i):
    return not x[i-1] and bool(x[i])


class PrefixTests(TestCase):
    def test_autonomous_ends(self):
        for n in range(2, 10):
            for x in states(n):
                y = inverse(x)
                z = sweep(x)
                for i in range(1, n):
                    if not source(x, i):
                        continue
                    forward = closed_inverse(x[:i])
                    backward = sweep(x[:i])
                    self.assertEqual(y[:i], forward)
                    self.assertEqual(source(y, i), not forward[-1])
                    self.assertEqual(source(z, i), not backward[-1])
                    if not backward[-1]:
                        self.assertEqual(z[:i], backward)

    def test_skipping(self):
        # A common empty column is followed by fixed zeros and then
        # a common positive column, or by zeros all the way to the end.
        for n in range(2, 9):
            for x in states(n):
                rows = [x]
                for _ in range(4):
                    rows.append(inverse(rows[-1]))
                for i in range(1, n):
                    if any(row[i] for row in rows):
                        continue
                    first = [next((j for j in range(i+1, n) if row[j]), n)
                             for row in rows]
                    self.assertEqual(len(set(first)), 1)
