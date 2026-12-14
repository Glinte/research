"""Check the suffix scan by literal private dictionaries on packed laps."""

import pathlib
import shutil
import subprocess
import tempfile
import unittest
from fractions import Fraction

from rank_cover import contacts
from rank_gap_escape import mirror
from rank_window_arcs import packed


def dictionary(word, k):
    return {word[s:s+k] for s in range(len(word)-k+1)
            if len(set(word[s:s+k])) > 1}


def component(rows, j):
    seen = 0
    for row in rows:
        seen |= contacts(row)
    ranges = set()
    for row in rows:
        if j in row:
            a = row.index(j)
            b = a+1
            while seen >> a & 1:
                a -= 1
            while seen >> b & 1:
                b += 1
            ranges.add((a, b))
    assert len(ranges) <= 1
    return next(iter(ranges), (-1, -1))


def splits(lo, hi):
    if hi-lo >= 4:
        mid = (lo+hi)//2
        yield lo, mid, hi
        yield from splits(lo, mid)
        yield from splits(mid, hi)


def literal(n):
    rows = list(packed(n))
    words = list(map(bytes, zip(*map(mirror, rows))))
    best = [Fraction(0)]*n
    for lo, mid, hi in splits(0, len(rows)):
        for j, word in enumerate(words):
            a, b = component(rows[lo:hi], j)
            c, d = component(rows[lo:mid], j)
            e, f = component(rows[mid:hi], j)
            if a < 0 or a != c or a != e:
                continue
            loss = b-min(d, f)
            for k in range(2, mid-lo+1):
                left = dictionary(word[lo:mid], k)
                right = dictionary(word[mid:hi], k)
                score = Fraction(min(len(left-right), len(right-left)), k)
                best[loss] = max(score, best[loss])
    return {c: h for c, h in enumerate(best) if not c or h > max(best[:c])}


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class NovelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        source = pathlib.Path(__file__).with_name("rank_gap_novel.cpp")
        cls.exe = pathlib.Path(tmp.name)/"novel"
        subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", cls.exe], check=True)

    def reports(self, *widths):
        lines = subprocess.check_output([self.exe, *map(str, widths)], text=True)
        for line in lines.splitlines()[1:]:
            yield tuple(map(int, line.split()))

    def test_exact_maxima(self):
        for n in range(2, 15):
            actual = {c: Fraction(min(l, r), k)
                      for _, _, c, l, r, k, *_ in self.reports(n)}
            self.assertEqual(actual, literal(n), n)

    def test_witnesses(self):
        losses = set()
        for n, p, c, l, r, k, j, start, size, a, b, d, f in self.reports(19, 26, 29):
            rows = list(packed(n))
            self.assertEqual(p, len(rows))
            lo, mid, hi = start-1, start-1+size//2, start-1+size
            self.assertIn((lo, mid, hi), splits(0, p))
            self.assertEqual((a, b), component(rows[lo:hi], j))
            self.assertEqual((a, d), component(rows[lo:mid], j))
            self.assertEqual((a, f), component(rows[mid:hi], j))
            self.assertEqual(c, b-min(d, f))
            left = dictionary(bytes(mirror(x)[j] for x in rows[lo:mid]), k)
            right = dictionary(bytes(mirror(x)[j] for x in rows[mid:hi]), k)
            self.assertEqual((l, r), (len(left-right), len(right-left)))
            losses.add(c)
        self.assertEqual(losses, {0, 1, 10})


if __name__ == "__main__":
    unittest.main()
