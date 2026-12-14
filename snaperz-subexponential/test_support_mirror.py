import unittest

from crossing_duality import retiming_word
from local_history import inverse
from snaperz import states, sweep


def bits(x):
    return tuple(int(t > 0) for t in x) + (0, 0)


class EdgeTests(unittest.TestCase):
    def test_reflected_pairs(self):
        for n in range(1, 8):
            for x in states(n):
                # Direct columns of D X at times 1-n through 1.
                reflected = {0: retiming_word(x)}
                reflected[1] = sweep(reflected[0])
                for a in range(-1, -n, -1):
                    reflected[a] = inverse(reflected[a+1])
                rows = {a: bits(y) for a, y in reflected.items()}
                s = bits(x)
                for i in range(-1, n):
                    def pair(a):
                        return rows[a][i], rows[a][i+1]

                    start = 1 - sum(x[:i+1])
                    stop = 2 - sum(inverse(x)[:i+1])
                    if not s[i]:
                        expected = [(0, s[i+1])]
                        if s[i+1]:
                            self.assertEqual(rows[start][i+2], s[i+2])
                    else:
                        interval = [(1, 0)] + [(1, 1)] * (x[i]-1)
                        self.assertEqual([pair(a) for a in range(start, start+x[i])],
                                         interval)
                        expected = [] if s[i+1] else interval
                    self.assertEqual([pair(a) for a in range(start, stop)], expected)

    def test_mirror_run_rule(self):
        for n in range(1, 9):
            for x in states(n):
                s, v = bits(x), bits(sweep(x))
                for i in range(n):
                    if v[i-1] and v[i]:
                        self.assertTrue(s[i-1])
                        self.assertEqual(v[i+1], s[i])
