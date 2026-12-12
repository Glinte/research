import unittest

from frontier_retention import triangle
from frontier_rotation import encode
from peak_gap_stopped import descent, lap
from snaperz import states, sweep


class ClockTests(unittest.TestCase):
    def test_retiming_and_falls(self):
        counts = []
        for n in range(4, 11):
            unseen = set(states(n))
            seen = 0
            while unseen:
                rows = lap(next(iter(unseen)))
                unseen.difference_update(rows)
                s = next(t for t, x in enumerate(rows) if x[0] == 1)
                i = encode(rows[s][1:]).index(0)
                if i < 2:
                    continue
                p = len(rows)
                seen += p
                times = descent(rows)
                for t, x in enumerate(rows):
                    if x[0] == 1:
                        w = encode(x[1:])
                        self.assertEqual(w.index(0), i)
                        # The complete tuple to the right of the positive
                        # prefix is retimed together by i ordinary sweeps.
                        v = (0,) + triangle(w[i:])
                        trace = [v]
                        for _ in range(w[0]):
                            v = sweep((1+v[0],) + v[1:])
                            trace.append(v)
                        trace.append(sweep(v))
                        self.assertEqual(trace, [rows[(t+i+h) % p][i:] for h in range(w[0]+2)])
                    for j in range(1, i+1):
                        self.assertEqual(x[j] == 0, rows[(t-j) % p][0] == 1)
                        if x[j]:
                            visits = sum(a > 0 for a in x[:j])
                            elapsed = 0
                            while visits:
                                visits -= rows[(t+elapsed) % p][0] == 1
                                elapsed += 1
                            self.assertEqual(times[j][t], elapsed)
            counts.append(seen)
        self.assertEqual(counts, [3, 13, 48, 171, 605, 2145, 7644])
