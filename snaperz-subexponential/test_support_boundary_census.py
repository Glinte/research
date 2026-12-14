"""Cross-check the boundary scale scanner against literal trajectories."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from snaperz import sweep
from test_support_product_census import mixed
from test_support_repeat import lap, records


@unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
class BoundaryCensusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name)/'boundary-census'
        src = Path(__file__).with_name('support_product_census.cpp')
        subprocess.run(['g++', '-O3', '-std=c++17', src, '-o', cls.exe], check=True)

    def test_scales(self):
        for q in (1, 2):
            widths = range(2, 21)
            lines = subprocess.check_output(
                [self.exe, '--phase', str(q), '--boundary', '--sites', *map(str, widths)],
                text=True)
            data = [list(map(int, row.split())) for row in lines.splitlines()]
            for n in widths:
                rows = [x+(0,) for x in lap(n)]
                for i in range(1, n):
                    first, second = [], []
                    keys = []
                    left = right = 0
                    for j, (c, b, chi, u, _, _) in enumerate(records(rows, i)):
                        keys.append((c, j % q))
                        m = c[1]
                        first.append((b, chi) if m >= 4 else (0, 0))
                        if m in (2, 3):
                            second.append((0, 0))
                            left = left+1 if b < m else 0
                            right = right+1 if chi else 0
                        else:
                            second.append((left, int(m == 1 or right > 0)))
                            self.assertEqual(right, left*(1-u))
                            left = right = 0
                    scale = 1
                    while any(mixed(keys, *zip(*s), scale) for s in (first, second)):
                        scale += 1
                    self.assertEqual(data.pop(0)[:4], [n, len(rows), i, scale])
            self.assertFalse(data)

    def test_first_conflict(self):
        root = (35,)+(0,)*34
        rows, x = [], root
        while not rows or x != root:
            rows.append(x[22:25])
            x = sweep(x)
        rows[1:] = rows[:0:-1]
        marks = [r[:3] for j, r in enumerate(records(rows, 1), 1)
                 if 27163 <= j <= 27166]
        c, a, b = zip(*marks)
        self.assertEqual(c, ((1, 4),)*4)
        self.assertEqual((a, b), ((1, 3, 1, 1), (0, 0, 1, 1)))
        self.assertTrue(mixed(c, a, b, 1))
        self.assertEqual(subprocess.check_output([self.exe, '--boundary', '35'], text=True),
                         '35 201661 23 2 27164 27165 1\n')

    def test_phase(self):
        self.assertEqual(subprocess.check_output(
            [self.exe, '--phase', '2', '--boundary', '35'], text=True),
            '35 201661 0 1 0 0 0\n')
