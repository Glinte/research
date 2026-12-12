import unittest

from peak_gap_terminal import Thresholds, count as original, lift, reverse, slack
from terminal_recursion_path import Edge, chain, count, internal, path
from test_terminal_recursion import vertices


def expand(v, s, c, table):
    """Follow alternating reversals and internal edges to the next lift."""
    x = lift(v, s)
    t = visits = 0
    while True:
        x = reverse(x, s)
        c = 3-c
        if slack(x) == s and x[-1]:
            return Edge(x[:-1], c, t, visits, t)
        x, cost = table.hit(reverse(x, s), s, c)
        if cost != 1:
            raise AssertionError("an off-lift edge was not immediate")
        t += cost
        visits += c == 1


class PathTests(unittest.TestCase):
    def test_involutions(self):
        table = Thresholds(None)
        for total in range(7):
            for j in range(total+1):
                s = total-j
                for v in vertices(j, s):
                    for c in (1, 2):
                        expected = expand(v, s, c, table)
                        self.assertEqual(chain(v, s, c, table), expected)
                        y, t = table.hit(reverse(lift(v, s), s), s, c)
                        self.assertEqual(internal(v, s, c, table),
                                         Edge(y[:-1], c, t, t*(c == 1), 1))
                        for method in (chain, internal):
                            e = method(v, s, c, table)
                            self.assertEqual(method(e.vertex, s, e.color, table),
                                             Edge(v, c, e.duration, e.visits, e.expanded))

    def test_count(self):
        table = Thresholds(None)
        for n in range(2, 33):
            self.assertEqual(count(n, table), original(n, table))
            if n > 2 and n % 2 == 0:
                self.assertTrue(all(e.color == 2 for e in path(n, table)))

    def test_validation(self):
        for n in (-1, 1, 2.5):
            with self.assertRaises(ValueError):
                count(n)
        with self.assertRaises(ValueError):
            next(path(2))


if __name__ == "__main__":
    unittest.main()
