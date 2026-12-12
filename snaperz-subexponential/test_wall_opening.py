import unittest
from collections import Counter

from snaperz import sweep
from wall_opening import HEADS, Opening, histogram, opening


def observed(n):
    """Read the actual gates, starting at the packed root before expansion."""
    x = [n]+[0]*(n-1)
    first, entry, pushes, answer = {}, {}, Counter(), {}
    for tick in range(n+909):
        t = tick-(n-1)
        for h in range(1, n):
            if x[h-1] == 1:
                if x[h] and h not in answer:
                    if h in first:
                        answer[h] = Opening(*first[h], entry[h], pushes[h], t)
                    else:
                        first[h] = t, x[h]
                x[h-1], x[h] = 1+x[h], 0
            elif x[h-1] > 1:
                if h in first and h not in answer:
                    entry.setdefault(h, t+1)
                    pushes[h] += 1
                x[h-1] -= 1
                x[h] += 1
        if len(answer) == n-1:
            return answer
    raise AssertionError("a second pull exceeded the proposed horizon")


class OpeningTest(unittest.TestCase):
    def test_arrivals(self):
        for g, heads in HEADS.items():
            for b, a in enumerate(heads, 1):
                x = (1,)*b
                for _ in range(g):
                    x = sweep(x)
                    if b == len(heads):
                        self.assertEqual(x[-1], 0)
                self.assertEqual(x[0], a)

    def test_all_cuts(self):
        for n in range(1, 146):
            direct = observed(n)
            self.assertEqual(direct, {h: opening(n, h) for h in range(1, n)}, n)
            self.assertEqual(histogram(n), Counter(direct.values()), n)
        self.assertEqual(opening(28, 16), Opening(435, 8, 467, 8, 909))
        self.assertEqual(opening(44, 32), Opening(435, 8, 451, 8, 473))
        self.assertEqual(opening(512, 120), Opening(15, 2, 31, 2, 47))

    def test_binary(self):
        n = 2**4000
        self.assertEqual(opening(n, n-1), Opening(0, 1, 436, 1, 436))
        self.assertEqual(opening(n, n-4), Opening(5, 2, 13, 2, 15))
        self.assertEqual(opening(n, n-32), Opening(435, 2, 451, 2, 467))
        self.assertEqual(opening(n, 16), Opening(435, 2, 467, 2, 903))
        self.assertEqual(histogram(n).total(), n-1)
        self.assertEqual(histogram(n+32)-histogram(n),
                         Counter(opening(n, h) for h in range(17, 49)))

    def test_invalid(self):
        for n, h in [(0, 1), (2, 0), (3, 3), (3, True), (3.0, 1)]:
            with self.assertRaises(ValueError):
                opening(n, h)
        for n in [0, -1, 2.0, True]:
            with self.assertRaises(ValueError):
                histogram(n)
