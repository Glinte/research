"""Exercise the finite interval and coding arguments in rank-native-excess-scale.md."""

from itertools import accumulate, pairwise
from random import Random
from unittest import TestCase

from ring_dynamics import ring_inverse

K = 64
END = 27 + K


def histories(x):
    origin = 0
    for _ in range(END+1):
        yield tuple(accumulate((u-1 for u in x), initial=origin))[:-1]
        origin += (x[-1] > 0) - x[-1] * (x[0] == 0)
        x = ring_inverse(x)


def records(h):
    m = h[0]
    for i, a in enumerate(h):
        if a < m:
            m = a
            yield i


def partition(rows, end):
    """Emit the regular-height and locally constant parts of the prefix."""
    left = END + 27
    level = min(rows[0][:END])
    while left < end:
        k, v = max(((i, t) for t, h in enumerate(rows)
                    for i in range(left, end) if h[i] > level+4),
                   default=(left-1, 0))
        if k+1 < end:
            yield k+1, end, None
        end = k+1
        left += 27
        for t in reversed(range(v)):
            start = left
            while left < end and rows[t][left] == level:
                left += 1
            if left > start:
                yield start, left, t
        level += 1


def periodic_row(digits):
    return tuple(1+int(b)-int(a) for a, b in zip(digits, digits[1:]+digits[:1], strict=True))


class Excess(TestCase):
    def test_prefix(self):
        for x in ((1,)*600, (0, 2)*300, periodic_row("0111010321")*60):
            rows = list(histories(x))
            cuts = list(records(rows[0]))
            self.assertFalse(any(j >= END for j in cuts))
            parts = list(partition(rows[:28], len(x)))
            checked = 0
            for a, b, t in parts:
                if t is None:
                    values = {z for h in rows[:28] for z in h[a:b]}
                    self.assertLessEqual(max(values) - min(values), 4)
                else:
                    self.assertEqual(len(set(rows[t][a:b])), 1)
                for j in range(a+END, b-END):
                    bits = [rows[v+1][j] > rows[v][j] for v in range(27, END)]
                    self.assertEqual(bits[60:], bits[:-60])
                    checked += 1
            self.assertGreater(checked, 200)

    def test_record_code(self):
        rng = Random(21)
        tiles = ((0, 0, 1, 1, 0, 2, 0, 2, 1, 1), (0, 0, 0, 2, 0, 2))
        x = tuple(u for _ in range(80) for u in rng.choice(tiles))
        rows = list(histories(x))
        for h in rows[:28]:
            self.assertTrue(all(v-m <= 4 for v, m in zip(h, accumulate(h, min), strict=True)))
        cuts = [i for i in records(rows[0]) if i >= END]
        self.assertGreater(len(cuts), 60)
        for a, b in pairwise(cuts):
            self.assertEqual(sum(x[a:b]), b-a-1)
            values = {z for h in rows[:28] for z in h[a:b]}
            self.assertLessEqual(max(values) - min(values), 4)
            # Update by zero boundary currents using only these sites.
            y = x[a:b]
            for t in range(END):
                f = [0, *(u*(v == 0) - (u > 0) for u, v in pairwise(y)), 0]
                self.assertEqual([z < 0 for z in f],
                                 [rows[t+1][j] > rows[t][j] for j in range(a, b+1)])
                y = tuple(u+f[i]-f[i+1] for i, u in enumerate(y))

    def test_dyadic_charge(self):
        for d in (*range(1, 1024), *(2**i + k for i in range(10, 52) for k in (-1, 0, 1))):
            self.assertLessEqual(sum(2*d/k if d <= k else min(1, 36*k/d)
                                     for k in (2**m for m in range(6, 70))), 12)
