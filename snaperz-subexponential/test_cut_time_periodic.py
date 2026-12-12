import unittest
from collections import Counter

from cut_time_anchor import Trace
from cut_time_periodic import Loop, cycle_census
from mass_prefix import project
from snaperz import states, sweep
from two_cut import contacts


def cycles(width):
    visited = set()
    for x in states(width):
        if x in visited:
            continue
        orbit = []
        while x not in visited:
            visited.add(x)
            orbit.append(x)
            x = sweep(x)
        yield tuple(orbit)


def representative(rows):
    for d in range(1, len(rows)+1):
        block = rows[:d]
        if len(rows) % d == 0 and block*(len(rows)//d) == rows:
            return min(block[i:] + block[:i] for i in range(d))


class PeriodicTests(unittest.TestCase):
    def test_all_projected_loops(self):
        for n in range(2, 9):
            counts = {}
            for orbit in cycles(n):
                seen = 0
                for x in orbit:
                    seen |= contacts(x)
                erased = seen == (1 << (n+1))-1
                key = len(orbit), sum(x[-1] for x in orbit), erased
                for m in range(1, n):
                    rows = representative(tuple(project(y, m) for y in orbit))
                    counts.setdefault(rows, Counter())[key] += 1
            for rows, row in counts.items():
                loop = Loop.from_rows(rows)
                self.assertEqual(cycle_census(loop, n-loop.mass), row)

    def test_controlled_loop(self):
        rows = [(1, 1, 2, 0, 2, 0), (2, 0, 1, 3, 0, 0), (1, 2, 0, 3, 0, 0),
                (3, 0, 0, 2, 1, 0), (2, 1, 0, 1, 1, 1)]
        loop = Loop.from_rows(rows)
        self.assertEqual("".join("FDUJ"[i] for i in loop.driver), "UUJDD")
        self.assertTrue(loop.coverage)
        self.assertFalse(cycle_census(loop, 1))
        self.assertEqual(cycle_census(loop, 2), Counter({(5, 0, False): 1}))
        self.assertEqual(cycle_census(loop, 4),
                         Counter({(5, 5, False): 1, (10, 5, False): 1}))

    def test_domain(self):
        with self.assertRaises(ValueError):
            Loop.from_rows(())
        with self.assertRaises(ValueError):
            Loop.from_rows(((1,), (1, 1)))
        with self.assertRaises(ValueError):
            cycle_census(Loop(2, 0, Trace.letter(1), False), 2)
