"""Run with python -m unittest peak_gap_reflect_test."""

from unittest import TestCase

from crossing_duality import retiming_word
from facilitated_sweep import gaps
from peak_gap_reflect import first_gap, reflected_gap, shared_particle
from snaperz import states, sweep


class ReflectionTest(TestCase):
    def test_reflection(self):
        for n in range(1, 9):
            for x in states(n):
                y = x
                for i in range(1, n+1):
                    r = shared_particle(x, i)
                    self.assertEqual(r, retiming_word(y))
                    self.assertEqual(first_gap(gaps(x)[:-1], i),
                                     reflected_gap(gaps(r)[:-1], i))
                    y = sweep(y)

    def test_phase(self):
        for n in range(2, 20):
            root = (n,) + (0,) * (n-1)
            rows = [root]
            while True:
                x = sweep(rows[-1])
                if x == root:
                    break
                rows.append(x)
            zs = [gaps(x)[:-1] for x in rows]
            for t, z in enumerate(zs):
                for i in range(1, n+1):
                    self.assertEqual(first_gap(z, i),
                                     reflected_gap(zs[(n-i-t) % len(rows)], i))
                x = rows[t]
                y = rows[(n-1-t) % len(rows)]
                if x != root:
                    h = next(i for i, a in enumerate(y) if a != 1)
                    self.assertEqual(first_gap(z, 1)[1], h + 1)
