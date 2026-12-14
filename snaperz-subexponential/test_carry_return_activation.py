"""Compare the activation stack against all isolated intervals in both coordinates."""

import unittest
from random import Random

from carry_return_activation import endpoints, measure
from snaperz import sweep


def brute(n, cap=None):
    x = (n,) + (0,) * (n - 1)
    sites, ranks = set(), set()
    last, seen = [0] * (n + 2), [0] * (n + 1)
    t = 0
    while cap is None or t < cap:
        x = sweep(x)
        t += 1
        p = tuple(i for i, v in enumerate(x) for _ in range(v))
        previous = last[:]
        old = seen[:]
        for j, v in enumerate(x):
            if v:
                last[j + 1] = t
        for j in range(1, n):
            if p[j] - p[j - 1] <= 1:
                seen[j] = t
        for a in range(n):
            for b in range(a + 1, n + 1):
                if min(last[a + 1:b + 1]) > max(last[a], last[b + 1], min(previous[a + 1:b + 1])):
                    if sum(x[a:b]) >= 2:
                        sites.add(x[a:b])
                if b - a >= 2 and min(seen[a + 1:b]) > max(seen[a], seen[b], min(old[a + 1:b])):
                    ranks.add(tuple(y - p[a] for y in p[a:b]))
        if x[0] == n:
            break
    return sites, ranks, t


class ActivationTest(unittest.TestCase):
    def test_examples(self):
        for n in range(1, 21):
            for cap in (None, n + 1):
                sites, core, t = measure(n, cap)
                rows = {tuple(i for i, v in enumerate(y) for _ in range(v)) for y in core}
                self.assertEqual((sites, rows, t), brute(n, cap))
                self.assertEqual(len(core), len(rows))
                self.assertLessEqual(len(sites), 2 * n * len(core))

    def test_stack(self):
        rng = Random(53)
        for _ in range(800):
            n = rng.randrange(1, 20)
            old = [rng.randrange(6) for _ in range(n)]
            row = tuple(rng.randrange(4) if rng.getrandbits(1) else 0 for _ in range(n))
            last = old[:]
            got = set(endpoints(last, row, 6))
            self.assertEqual(last, [6 if v else t for v, t in zip(row, old)])
            expected = set()
            for a in range(n):
                for b in range(a + 1, n + 1):
                    exterior = max(last[a - 1] if a else 0, last[b] if b < n else 0)
                    level = min(last[a:b])
                    if level > max(exterior, min(old[a:b])) and sum(row[a:b]) >= 2:
                        expected.add((a, b, level == 6 or min(old[a:b-1], default=6) < level))
            self.assertEqual(got, expected)


if __name__ == "__main__":
    unittest.main()
