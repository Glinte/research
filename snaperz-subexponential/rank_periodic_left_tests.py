"""Cross-check the moving wall and the symbolic certificate."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from arithmetic_return_family import inverse_sweep
from defect_front import front
from snaperz import states, sweep
from test_rank_alignment_orbits import BLOCK, ERODIBLE


def positions(row):
    return [i for i, count in enumerate(row) for _ in range(count)]


def cells(pos, width):
    out = [0]*width
    for i in pos:
        out[i] += 1
    return tuple(out)


class PeriodicLeftTests(unittest.TestCase):
    def test_inverse_wall(self):
        for n in range(2, 9):
            for x in states(n):
                old = positions(x)
                new = positions(sweep(x))
                for j in range(1, n):
                    width = old[j]+1
                    self.assertEqual(inverse_sweep(cells(new[:j], width)),
                                     cells(old[:j], width))

    def test_native_reversal(self):
        for x, p, j, count in [(BLOCK, 18, 23, 16), (ERODIBLE, 6064, 23, 8)]:
            hist = []
            for _ in range(p):
                hist.append(positions(x))
                x = sweep(x)
            n = len(x)
            # Phase zero here is six ticks after the original start.
            path = [hist[(t+6) % p] for t in range(-3, 6*count+1)]
            rev = [[hist[(6+6*count-3+j-i-t) % p][i-1] for i in range(1, n+1)]
                   for t in range(-3, 6*count+1)]
            for a, b in zip(rev, rev[1:]):
                row = cells(a, n)
                self.assertIsNone(front(row))
                self.assertEqual(positions(sweep(row)), b)

            def marks(traj):
                h = traj[3][j-1]
                for i, pos in enumerate(traj):
                    self.assertEqual(pos[j-1], h-((i-3) % 6 >= 4))
                return [traj[4+6*i][j-2] == h for i in range(count)]

            self.assertEqual(marks(path), marks(rev)[::-1])

    @unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
    def test_symbolic(self):
        with tempfile.TemporaryDirectory() as temp:
            binary = Path(temp)/"left"
            source = Path(__file__).with_name("rank_periodic_left.cpp")
            subprocess.run(["g++", "-O3", "-std=c++17", source, "-o", binary],
                           check=True)
            out = subprocess.check_output([binary], text=True)
        counts = []
        for line in out.splitlines():
            h, k, unresolved, *pairs = line.split()
            self.assertEqual(int(h), len(counts)+1)
            self.assertEqual(int(unresolved), 0)
            periods = dict(tuple(map(int, x.split("="))) for x in pairs)
            counts.append((int(k), sum(periods.values()), max(periods, default=0)))
        self.assertEqual(counts, [
            (2, 0, 0), (2, 0, 0), (2, 0, 0), (3, 0, 0), (3, 0, 0),
            (3, 0, 0), (6, 0, 0), (7, 0, 0), (8, 1, 3), (9, 1, 3),
            (10, 1, 3), (11, 6, 6), (16, 9, 5), (16, 29, 18), (22, 52, 20),
            (36, 141, 14), (51, 374, 24), (150, 975, 24),
        ])


if __name__ == "__main__":
    unittest.main()
