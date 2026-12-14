"""Cross-check run records and piece counts against literal sweeps."""

from functools import cache
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from snaperz import sweep


def lap(n):
    x = (n,) + (0,)*(n-1)
    rows = [x]
    while (x := sweep(x)) != rows[0]:
        rows.append(x)
    return rows[:1] + rows[:0:-1]


def records(rows, i):
    zeros = m = b = r = 0
    for x in rows + rows[:1]:
        if not x[i]:
            if m:
                yield (zeros, m), b, int(r > 1)
                zeros = m = b = r = 0
            zeros += 1
        else:
            m += 1
            r += not x[i+1]
            b += bool(x[i-1])


def covers(letters, d, scale, pieces):
    @cache
    def cover(start, budget):
        if start == len(letters):
            return True
        if not budget:
            return False
        for end in range(len(letters), start, -1):
            if any(all(letters[i][j] == letters[i+q*d][j]
                       for i in range(start, end-q*d))
                   for q in range(1, scale+1) for j in (1, 2)):
                if cover(end, budget-1):
                    return True
        return False

    return cover(0, pieces)


def least(letters, pieces):
    size = len(letters)
    scale = 1
    for d in range(1, size//3+1):
        for start in range(size-3*d):
            end = start+d
            while end < size and letters[end][0] == letters[end-d][0]:
                end += 1
            while end-start > 3*scale*d and not covers(
                    letters[start+scale*d:end-scale*d], d, scale, pieces):
                scale += 1
    return scale


@unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
class SupportRepeatTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name)/'runs'
        src = Path(__file__).with_name('support_repeat.cpp')
        subprocess.run(['g++', '-O3', '-std=c++17', src, '-o', cls.exe], check=True)

    def scan(self, pieces, widths):
        rows = subprocess.check_output(
            [self.exe, str(pieces), *map(str, widths)], text=True).splitlines()
        self.assertEqual(len(rows), len(widths))
        return [tuple(map(int, row.split())) for row in rows]

    def test_scales(self):
        widths = range(1, 22)
        for pieces in (1, 2, 3):
            for n, result in zip(widths, self.scan(pieces, widths)):
                width, period, site, scale, a, end, d = result
                rows = lap(n)
                self.assertEqual((width, period), (n, len(rows)))
                expected = max((least(list(records(rows, i)), pieces)
                                for i in range(1, n-1)), default=1)
                self.assertEqual(expected, scale)
                if scale == 1:
                    self.assertEqual((site, a, end, d), (0, 0, 0, 0))
                else:
                    self.assertEqual(result, (15, 225, 13, 2, 34, 37, 1))

    def test_piece_boundaries(self):
        one, = self.scan(1, [39])
        two, = self.scan(2, [39])
        self.assertEqual(one, (39, 705972, 30, 6, 85114, 85136, 1))
        self.assertEqual(two, (39, 705972, 0, 1, 0, 0, 0))
        # The six central records at width 52 alternate often enough to
        # require five pieces when q=1, including the final singleton.
        letters = [((1, 5), b, int(b == 2)) for b in (2, 4, 2, 2, 4, 2)]
        self.assertFalse(covers(letters, 1, 1, 4))
        self.assertTrue(covers(letters, 1, 1, 5))
