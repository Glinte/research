"""Check frozen heights across arbitrary intervening motions."""

from math import inf
from unittest import TestCase

from pruned_forest import positions
from rank_follower_reset import descents


class BridgeTest(TestCase):
    def test_packed(self):
        cases = set()
        for n in range(2, 21):
            p = positions(n)
            for i, y in p.items():
                valleys = list(descents(y))
                for j, left in enumerate(valleys):
                    a, b = left.end, left.count
                    r = p[i+b][left.bottom-1] if i+b <= n else inf
                    m = y[a]
                    last = a
                    for right in valleys[j+1:]:
                        d, c = right.bottom-1, right.count
                        if d <= a:
                            continue
                        m = max(m, max(y[last:d+1]))
                        last = d
                        s = p[i+c][d] if i+c <= n else inf
                        if b < c:
                            self.assertLessEqual(r, m+b)
                        elif b > c:
                            self.assertLessEqual(s, m+c)
                        elif max(r, s) > m+b:
                            self.assertEqual(r, s)
                        cases.add(((b > c)-(b < c), r > m+b, s > m+c))
        self.assertEqual(cases, {(-1, False, False), (-1, False, True),
                                 (0, False, False), (0, True, True),
                                 (1, False, False), (1, True, False)})
