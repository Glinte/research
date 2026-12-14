"""Cross-check least separating scales against all shifts and literal sweeps."""

import itertools
from pathlib import Path
from random import Random
import shutil
import subprocess
import tempfile
import unittest

from pruned_forest import positions
from rank_peak_bits import cuts


def mixed(word, marks, scale):
    groups = list(range(len(word)))

    def find(i):
        while groups[i] != i:
            i = groups[i]
        return i

    for d in range(1, len(word)//(2*scale+1)+1):
        radius = scale*d
        for i in range(radius, len(word)-radius-d):
            if word[i-radius:i+radius+1] == word[i+d-radius:i+d+radius+1]:
                groups[find(i)] = find(i+d)
    a = {find(i) for i, c in enumerate(marks) if c == 'A'}
    return any(c == 'B' and find(i) in a for i, c in enumerate(marks))


def least(word, marks):
    scale = 1
    while mixed(word, marks, scale):
        scale += 1
    return scale


def repeats(flags, c, a, end, d):
    mid = flags[a+c*d:end-c*d] if end-a > 2*c*d else ''
    return any(all((x == mask) == (y == mask)
                   for x, y in zip(mid, mid[q*d:]))
               for mask in 'AB' for q in range(1, c+1))


def least_repeat(word, flags):
    c = 1
    for d in range(1, len(word)//3+1):
        for a in range(len(word)-3*d):
            end = a+d
            while end < len(word) and word[end] == word[end-d]:
                end += 1
            while not repeats(flags, c, a, end, d):
                c += 1
    return c


def cut(paths, rank):
    x, y, z = (paths[j] for j in range(rank-1, rank+2))
    seq = list(zip(y[:-2], y[1:-1]))
    flags = ''.join('.' if u != v else 'A' if x[t] == v else 'B' if z[t-1] > u else '.'
                    for t, (u, v) in enumerate(seq, 1))
    return seq, flags


@unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
class AlignmentCensusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name)/'alignment'
        src = Path(__file__).with_name('rank_alignment_census.cpp')
        subprocess.run(['g++', '-std=c++17', '-O3', src, '-o', cls.exe], check=True)

    def test_scales(self):
        rng = Random(6218)
        trials = []
        for n in range(2, 10):
            for word in itertools.product('ab', repeat=n):
                trials.append((''.join(word), ''.join(rng.choices('AB.', k=n))))
        for n in (25, 50, 90, 158):
            for period in (1, 2, 3, 5, 6, 9, 15, 21):
                pattern = rng.choices('abc', k=period)
                word = [pattern[i % period] for i in range(n)]
                for _ in range(4):
                    flags = ['.']*n
                    a, b = rng.sample(range(n), 2)
                    flags[a], flags[b] = 'A', 'B'
                    trials.append((''.join(word), ''.join(flags)))
                    word[rng.randrange(n)] = 'c'
        trials.append(('z'*100, '.'*49+'AB'+'.'*49))
        text = ''.join(f'{word} {flags}\n' for word, flags in trials)
        rows = subprocess.check_output([self.exe, '--words'], text=True, input=text).splitlines()
        self.assertEqual(len(rows), len(trials))
        for (word, flags), row in zip(trials, rows):
            scale, a, b, d = map(int, row.split())
            self.assertEqual(scale, least(word, flags), (word, flags))
            if scale > 1:
                self.assertEqual((flags[a-1], flags[b-1]), ('A', 'B'))
                self.assertGreater(d, 0)
        self.assertEqual(int(rows[-1].split()[0]), 50)

    def test_packed(self):
        widths = [*range(1, 22), 42]
        rows = subprocess.check_output([self.exe, *map(str, widths)], text=True).splitlines()
        self.assertEqual(len(rows), len(widths))
        for n, line in zip(widths, rows):
            width, period, rank, scale, a, b, d = map(int, line.split())
            paths = positions(n)
            self.assertEqual((width, period), (n, len(paths[n])-1))
            if n < 42:
                self.assertEqual(scale, max((least(*cut(paths, j+2)) for j in cuts(n)), default=1))
            else:
                self.assertEqual((rank, scale, d), (37, 2, 6))
                seq, flags = cut(paths, rank)
                self.assertEqual((flags[a-1], flags[b-1]), ('A', 'B'))
                self.assertEqual(b-a, d)
                self.assertEqual(seq[a-d-1:a+d], seq[b-d-1:b+d])

    def test_repeat_scale(self):
        rng = Random(276)
        cases = []
        for d in (1, 2, 4, 7, 11):
            for n in (4, 15, 41, 126):
                for j in range(10):
                    word = [chr(97+i % d) for i in range(n)]
                    for _ in range(j % 4):
                        word[rng.randrange(n)] = 'z'
                    flags = ''.join(rng.choices('AB.', k=n))
                    cases.append((''.join(word), flags))
        cases.extend([('x'*120, 'A.B'*40), ('x'*125, '.'*60+'AB'+'.'*63)])
        text = ''.join(f'{word} {flags}\n' for word, flags in cases)
        rows = subprocess.check_output([self.exe, '--repeats', '--words'],
                                       text=True, input=text).splitlines()
        self.assertEqual(len(rows), len(cases))
        for (word, flags), row in zip(cases, rows):
            c, a, end, d = map(int, row.split())
            self.assertEqual(c, least_repeat(word, flags), (word, flags))
            if c > 1:
                self.assertEqual(word[a-1:end-d], word[a-1+d:end])
                self.assertFalse(repeats(flags, c-1, a-1, end, d))
                self.assertTrue(repeats(flags, c, a-1, end, d))
        self.assertEqual(int(rows[-2].split()[0]), 3)

    def test_packed_repeat_witness(self):
        row = subprocess.check_output([self.exe, '--repeats', '42'], text=True)
        n, p, j, c, a, end, d = map(int, row.split())
        self.assertEqual((n, p, j, c, d), (42, 185444, 37, 2, 6))
        word, flags = cut(positions(n), j)
        self.assertEqual(word[a-1:end-d], word[a-1+d:end])
        self.assertFalse(repeats(flags, c-1, a-1, end, d))
        self.assertTrue(repeats(flags, c, a-1, end, d))
