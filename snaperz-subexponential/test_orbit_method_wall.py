import unittest

from binary_mass_retiming import retiming_word_fast
from orbit_method_adjoint import Adjoint, contact_reflection
from orbit_method_mass import complete, passage, reflected
from orbit_method_wall import cross, induced, mass, pair
from peak_gap_code import decode
from snaperz import sweep
from test_orbit_method_mass import compositions
from wall_stacks import Stacks


def address(q):
    return tuple(a-1 for a in q[1:])


def run_end(i, m):
    bits = (1,) + tuple(b for a in i for b in (0,)*a + (1,))
    prefix = decode(bits)
    return prefix + (m-sum(prefix),)


class WallTest(unittest.TestCase):
    def test_matched_addresses(self):
        stacks = Stacks()
        for m in range(1, 11):
            for q in compositions(m):
                i, p = address(q), passage(q)
                self.assertEqual(stacks.turn(i), address(p.partner))
                b, g = stacks.birth(i)
                self.assertEqual(b-g, 1 + m + sum(p.partner) - p.marker_time)
                self.assertEqual(pair(i), address(reflected(q)))
                self.assertEqual(pair(pair(i)), i)

    def test_crossings(self):
        for m in range(1, 10):
            for q in compositions(m):
                i, k = address(q), len(q)
                crossing = cross(i)
                self.assertEqual(crossing.target, pair(i))
                self.assertEqual(crossing.duration, m+k)
                self.assertEqual(mass(crossing.target), m)
                for total in (m+1, 2*m+1-k, 2*m+4):
                    y = run_end(i, total)
                    visits = runs = 0
                    for t in range(1, crossing.duration+1):
                        old, y = y, sweep(y)
                        visits += y[-1] > 0
                        runs += old[-1] == 0 and y[-1] > 0
                        if t == m:
                            self.assertEqual(y, retiming_word_fast(complete(q, total)))
                        if t < crossing.duration and y[-1] == 1 and min(y) > 0:
                            self.assertGreaterEqual(m + 1 + sum(y[1:-1]), total+k)
                    self.assertEqual(y, (total-m,) + reflected(q)[1:] + (1,))
                    self.assertEqual((visits, runs), (crossing.visits, crossing.runs))
                    if 2*m < total+k:
                        self.assertEqual(induced(total, i), crossing)

    def test_high_head(self):
        c = Adjoint()
        for m in range(1, 10):
            for q in compositions(m):
                k = len(q)
                total = m + 3
                y = retiming_word_fast(complete(q, total))
                trace = []
                step = c.jump(y, trace)
                d = max((i+1 for i, a in enumerate(q) if a > 1), default=1)
                self.assertEqual(step.ticks, m-1-(k-d))
                self.assertEqual([r.absorbed for r in trace], [a-1 for a in q[:d]] if d>1 else [])
                self.assertTrue(all(r.wait == 1 for r in trace[:-1]))
                v = (total-sum(q[1:d]),) + q[1:d]
                self.assertEqual(step.state, contact_reflection(v, c.work) + (0,)*(k+1-d))

    def test_huge_address(self):
        i = (0, 3, 10**400, 0, 1, 9)
        p = cross(i)
        self.assertEqual(p.target, pair(i))
        self.assertEqual(pair(p.target), i)
        self.assertEqual(p.duration, mass(i)+len(i)+1)
        self.assertLessEqual(p.gates, (len(i)+1)**3)

    def test_guards(self):
        with self.assertRaises(ValueError):
            induced(6, (2,))
        with self.assertRaises(ValueError):
            pair((-1,))


if __name__ == "__main__":
    unittest.main()
