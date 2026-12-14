import unittest
from itertools import accumulate

from arithmetic_return_family import inverse_sweep
from depth_layers import capped_inverse
from height_excursions import bounded, pulse, step, threshold
from reflection_bridge import contact_reflection_diagonal
from reflection_packets import peak
from sixteen_section import certify_prefix_identity
from snaperz import reference_count, states, sweep


def lap(root):
    x = root
    while True:
        yield x
        x = sweep(x)
        if x == root:
            return


def heights(x):
    return tuple(m - i for i, m in enumerate(accumulate(x[:-1]), 1))


def levels(x):
    """Thresholds at which a new position joins an old surviving run."""
    h = (0,) + heights(x) + (0,)
    return {h[i] for i in range(1, len(x) - 1)
            if h[i - 1] <= h[i] < h[i + 1] <= h[i + 2]}


class ExcursionTests(unittest.TestCase):
    def test_pulse(self):
        for q in range(1, 60):
            y = (1,) * q
            for age in range(2 * q + 1):
                self.assertEqual(y, pulse(q, age))
                new = capped_inverse(y, q + 1)
                # Retain this component only, suppressing births in its wake.
                y = tuple(b if a else 0 for a, b in zip(y, new))
        with self.assertRaises(ValueError):
            pulse(0, 0)
        with self.assertRaises(ValueError):
            pulse(2, -1)

    def test_attachment_spectrum(self):
        for n in range(1, 11):
            seen = set()
            for x in states(n):
                if x in seen:
                    continue
                rows = list(lap(x))
                seen.update(rows)
                if not all(any(y[i] for y in rows) for i in range(n)):
                    continue
                j = threshold(rows)
                before_run = before_drop = -1
                joins = set()
                for y in rows:
                    joins.update(levels(y))
                    for i, height in enumerate(heights(y), 1):
                        if y[i] and not y[i - 1]:
                            before_run = max(before_run, height)
                        if y[i] >= 2 and y[i - 1] and not y[i + 1]:
                            before_drop = max(before_drop, height)
                self.assertEqual((before_run, before_drop), (j, j))
                self.assertEqual(joins, set(range(j)))

    def test_deadlines(self):
        for n in range(1, 18):
            rows = list(lap((1,) * n))
            rows = [rows[0]] + rows[:0:-1]
            j = threshold(rows)
            for h in range(n):
                z = (0,) * (n - 1)
                for t, y in enumerate(rows):
                    self.assertEqual(tuple(k > h for k in heights(y)),
                                     tuple(k < 0 for k in z))
                    for i, k in enumerate(heights(y)):
                        if k <= h:
                            self.assertEqual(z[i], k)
                        else:
                            r = 1
                            while heights(rows[(t + r) % len(rows)])[i] > h:
                                r += 1
                            # A later attachment can postpone an expected fall.
                            self.assertGreaterEqual(r, -z[i])
                            if h >= j:
                                self.assertEqual(r, -z[i])
                    z = step(z, h)
                    if z is None:
                        self.assertIn(h, levels(y))
                        break
                self.assertEqual(z is None, h < j)

    def test_counts(self):
        for n in range(1, 27):
            j = threshold(lap((1,) * n))
            self.assertEqual(bounded(n, max(0, j)), reference_count(n))
            if j > 0:
                self.assertIsNone(bounded(n, j - 1))
        with self.assertRaises(ValueError):
            bounded(0, 0)
        with self.assertRaises(ValueError):
            bounded(1, -1)

    def test_section(self):
        prefix = (1,) * 16
        autonomous = list(lap(prefix))
        self.assertEqual(threshold(autonomous[:436]), 4)
        for row in certify_prefix_identity()["affine_trace"]:
            # At c=1 every part that can be >=2 already is. No positive
            # part after the variable entry exceeds one at any c.
            i, = [j for j, (a, _) in enumerate(row) if a]
            self.assertTrue(all(b <= 1 for _, b in row[i + 1:]))
            self.assertLessEqual(threshold([tuple(a + b for a, b in row)]), 4)
        for n in range(23, 80):
            x = (n - 1,) + (0,) * 16 + (1,) + (0,) * (n - 18)
            self.assertEqual(contact_reflection_diagonal(x), inverse_sweep(x))
            y = x
            for _ in range(16):
                y = sweep(y)
            self.assertEqual(y, (n - 17,) + (1,) * 15 + (2,) + (0,) * (n - 17))
            self.assertEqual(threshold([y]), n - 18)
            y = x
            for _ in range(n):
                y = inverse_sweep(y)
            self.assertEqual(y[-1], 1)
            pair = peak(n, 1, section=16)
            self.assertEqual(heights(pair)[16], n - 19)

    def test_clock(self):
        for n in range(1, 10):
            done = set()
            for x in states(n):
                if x in done:
                    continue
                rows = list(lap(x))
                done.update(rows)
                visits = [0] * n
                terms = [0] * n
                pairs = isolated = weight = 0
                for y in rows:
                    v = (0,) + heights(y) + (0,)
                    for i, a in enumerate(y):
                        left = i > 0 and y[i - 1] > 0
                        right = i < n - 1 and y[i + 1] > 0
                        isolated += a > 0 and not left and not right
                        pairs += a > 0 and right
                        if left and a >= 2 and right:
                            weight += a - 1
                            terms[v[i]] += a - 1
                        if i and left and a:
                            terms[v[i]] += 2
                        for k in range(v[i], v[i + 1]):
                            visits[k] += 1
                        if a >= 2 and not right:
                            terms[v[i + 1] - 1] -= 1
                self.assertEqual(visits, terms)
                self.assertEqual(n * len(rows), 3 * pairs + isolated + weight)
