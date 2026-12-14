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
    zeros = b = 0
    right = []
    for x in rows + rows[:1]:
        if not x[i]:
            if right:
                yield ((zeros, len(right)), b, int(right.count(0) > 1),
                       right[0], int(bool(x[i+1])), tuple(right))
                zeros = b = 0
                right.clear()
            zeros += 1
        else:
            right.append(int(bool(x[i+1])))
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


def consistent(window, d):
    pairs = [((b, m), ((m, u, w), b), ((b, w), (m, u)), ((b, u), (m, w)))
             for _, b, m, u, w, _ in window]
    return any(all(len(set(p[phase::d])) == len({x for x, _ in p[phase::d]})
                   for phase in range(d)) for p in zip(*pairs))


def decode_pieces(letters):
    clock = [c[0] for c in letters]
    size = len(clock)
    best = 1
    for d in range(1, size//3+1):
        for start in range(size-3*d):
            if start and clock[start-1] == clock[start+d-1]:
                continue
            end = start+d
            while end < size and clock[end] == clock[end-d]:
                end += 1
            if end-start <= 3*d or any(clock[start:end-h] == clock[start+h:end]
                                       for h in range(1, d)):
                continue
            cost = [0]
            mid = letters[start+d:end-d]
            for j in range(1, len(mid)+1):
                cost.append(1+min(cost[i] for i in range(j) if consistent(mid[i:j], d)))
            best = max(best, cost[-1])
    return best


class RunTests(unittest.TestCase):
    def test_backward_readout(self):
        for n in range(3, 25):
            rows = lap(n)
            for i in range(1, n-1):
                w = 0
                for (_, m), b, many, u, after, right in reversed(list(records(rows, i))):
                    self.assertEqual(after, w)
                    early = 0 in right[:-2]
                    self.assertEqual(many, early or (b < m and not w))
                    if m <= 3:
                        self.assertLessEqual(m-b, 1)
                    if m-b <= 1:
                        self.assertEqual((many, u), (b < m and not w, m > 1 and not many))
                    if m == 2 and many:
                        self.assertEqual(w, 0)
                    if n % 2 == 0:
                        self.assertEqual(m % 2, 1)
                        if m > b:
                            self.assertEqual(b % 2, 0)
                        self.assertTrue(all(right[m % 2::2]))
                        if m-b == 3:
                            self.assertEqual(many, not u or not w)
                    w = u
                self.assertEqual(w, 0)

    def test_three_outcomes(self):
        for n, i, times, k, m, overlap, h in (
                (29, 23, (10073, 2527, 8760), 1, 4, 1, 2),
                (36, 20, (34728, 34062, 22480), 7, 7, 2, 4)):
            rows = lap(n)
            seen = set()
            for t in times:
                self.assertTrue(rows[t-k-1][i])
                self.assertFalse(any(x[i] for x in rows[t-k:t]))
                self.assertEqual(rows[t][i], h)
                clock, b, many, u, w, _ = next(records(rows[t-k:t+m+1], i))
                self.assertEqual((clock, b, w), ((k, m), overlap, 1))
                seen.add((many, u))
            self.assertEqual(seen, {(1, 0), (1, 1), (0, 1)})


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

    def test_decode(self):
        widths = range(1, 22)
        for n, result in zip(widths, self.scan('--decode', widths)):
            rows = lap(n)
            expected = max((decode_pieces(list(records(rows, i)))
                            for i in range(1, n-1)), default=1)
            self.assertEqual((result[0], result[1], result[3]), (n, len(rows), expected))

        witness, = self.scan('--decode', [42])
        self.assertEqual(witness, (42, 185444, 19, 2, 10567, 10572, 1))
        _, _, site, _, start, end, d = witness
        x = (42,) + (0,)*41
        sample = []
        for _ in range(witness[1]):
            sample.append(x[site-1:site+2])
            x = sweep(x)
        letters = list(records(sample[:1]+sample[:0:-1], 1))[start-1:end]
        self.assertEqual({row[0] for row in letters}, {(1, 5)})
        self.assertEqual(decode_pieces(letters), 2)
