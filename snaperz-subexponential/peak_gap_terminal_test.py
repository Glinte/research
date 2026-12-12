"""Controls for the two threshold recursion and terminal-run path."""

import unittest

from peak_gap_code import encode
from peak_gap_terminal import Thresholds, count, literal, reverse
from snaperz import states, sweep


def vertices(j, s):
    """All valid prefixes of fixed length and bounded excess."""
    for x in states(j+s+1):
        if any(x[j+1:]) or not x[j]:
            continue
        if encode(x[:j]) is not None:
            yield x[:j]


class TestTerminal(unittest.TestCase):
    def test_return(self):
        table = Thresholds(None)
        for j in range(8):
            for s in range(min(4, 8-j)):
                vv = set(vertices(j, s))
                self.assertEqual({reverse(u, s) for u in vv}, vv)
                for u in vv:
                    self.assertEqual(reverse(reverse(u, s), s), u)
                    for h in (1, 2, 3):
                        w, t = literal(u, s, h)
                        self.assertIn(w, vv)
                        self.assertEqual(literal(reverse(w, s), s, h),
                                         (reverse(u, s), t))
                        if h <= 2:
                            self.assertEqual(table.hit(u, s, h), (w, t))
                            x, d = table.edge(u, s, h)
                            self.assertEqual(table.edge(x, s, h), (u, d))

    def test_packed(self):
        for n in range(2, 31):
            root = (n,)+(0,)*(n-1)
            x = root
            period = visits = runs = 0
            while True:
                period += 1
                visits += x[-1]
                y = sweep(x)
                runs += x[-1] > y[-1]
                x = y
                if x == root:
                    break
            c = count(n)
            self.assertEqual((c.period, c.visits, c.runs), (period, visits, runs))
            self.assertEqual(c.end_color, 2-runs % 2)
            self.assertEqual(visits % 2, (c.end_color == 1)*c.end_weight % 2)


if __name__ == "__main__":
    unittest.main()
