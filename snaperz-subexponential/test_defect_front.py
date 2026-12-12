import unittest
from collections import Counter

from defect_front import Front, front
from sixteen_section import certify_prefix_identity
from snaperz import states, sweep


def good(a, b):
    return (a == 0 and b % 2 == 0) or (a % 2 == b % 2 == 1)


def native(x):
    if not x or len(x) % 2:
        return False
    if not x[0] % 2:
        if x[-1]:
            return False
        x = x[1:-1]
    return all(good(a, b) for a, b in zip(x[::2], x[1::2]))


def clip(x, m):
    out = []
    left = m
    for v in x[:m]:
        out.append(min(v, left))
        left -= out[-1]
    return tuple(out)


class FrontTest(unittest.TestCase):
    def test_domain_and_small_cases(self):
        with self.assertRaises(ValueError):
            front(())
        self.assertEqual(front((1,)), Front(0, 0, 0, 0))
        self.assertIsNone(front((2, 0)))
        self.assertEqual(front((1, 1, 1)), Front(2, 2, 1, -1))
        self.assertEqual(front((1, 2, 0)), Front(0, 0, -1, 0))

    def test_complete_domain(self):
        for n in range(1, 11):
            for x in states(n):
                y = sweep(x)
                a, b = front(x), front(y)
                self.assertEqual(a is None, native(x))
                self.assertEqual(a is None, b is None)
                if a is None:
                    continue
                self.assertEqual(a.outgoing, b.incoming)
                self.assertEqual(b.site, a.site + a.outgoing)
                self.assertEqual(a.mass, sum(x[:a.site]))
                self.assertEqual(a.mass % 2, 0)
                if a.outgoing < 0:
                    delta = -sweep(x[:a.site])[-1]
                else:
                    delta = max(0, x[a.site] - 1)
                self.assertEqual(a.mass + delta, b.mass)
                if a.mass:
                    u = clip(x, a.mass)
                    self.assertTrue(native(u))
                    self.assertEqual(clip(y, a.mass), sweep(u))

    def test_universal_prefix(self):
        trace = certify_prefix_identity()['affine_trace']
        # Only zero/nonzero and parity matter for recognizing the site.
        for c in (1, 2):
            for j, row in enumerate(trace):
                x = tuple(k*c+b for k, b in row) + (0,) * c
                f = front(x)
                if c == 2:
                    self.assertIsNone(f)
                elif j == 30:
                    self.assertGreaterEqual(f.site, 15)
                elif j < 15:
                    k = 14-j
                    self.assertEqual((f.site, f.mass), (k, k + k % 2))
                else:
                    k = j-15
                    self.assertEqual((f.site, f.mass), (k, 16 if k else 0))

    def test_odd_laps(self):
        for n in range(17, 32, 2):
            x = (n,) + (0,) * (n-1)
            count = Counter()
            resets = holds = markers = 0
            while True:
                f = front(x)
                count[f.site] += 1
                resets += x[0] >= 17 and x[0] % 2 and x[1:17] == (0,)*16
                holds += f.outgoing == 0
                markers += f.incoming == 0 and front(sweep(x)).mass == n-1
                x = sweep(x)
                if x[0] == n:
                    break
            self.assertEqual(markers, 1)
            self.assertEqual(holds, resets)
            self.assertEqual([count[k] for k in range(15)], [2*resets]*15)
            self.assertEqual(sum(count.values()) % 2, holds % 2)
