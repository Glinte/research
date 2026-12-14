"""Independently verify grid sampling, replay and charging at the first exit."""

from collections import defaultdict
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from rank_cover import contacts, step
from rank_gap_band_tests import witnesses
from rank_gap_word import previous
from rank_release_images import Lap
from rank_window_tests import relative, slices


def bands(n):
    while n > 1:
        yield n
        n //= 2


def record(lap, start, k, upper):
    """Output window (start,start+2k], possibly with several large components."""
    times = range(start+1, start+2*k+1)
    seen = 0
    for t in times:
        seen |= lap.masks[t-1]
    for a, b in slices(seen, lap.n):
        if not upper//2 < b-a <= upper:
            continue
        required = (1 << b)-(2 << a)
        for t in times:
            required &= ~lap.masks[t-1]
            if not required:
                yield a, b, t, relative(lap.rows[t % len(lap.rows)][a:b])
                break


def rectangles(lap, k, upper):
    """Enumerate rank ranges first, then all windows in each free episode."""
    peak = 0
    locations = set()
    blocks = {s: list(record(lap, s, k, upper))
              for s in range(0, len(lap.rows)-2*k+1, k)}
    for c in range(lap.n):
        for h in range(c+upper//2+1, min(c+upper, lap.n)+1):
            start = 0
            marks = set()
            for end, mask in enumerate(lap.masks, 1):
                if mask & (1 << c | 1 << h):
                    marks.clear()
                    start = end
                s = end-2*k
                if s < start or s not in blocks:
                    continue
                choices = [y for a, b, _, y in blocks[s] if c <= a and b <= h]
                assert len(choices) <= 1
                marks.update(choices)
                peak = max(peak, len(marks))
                if marks:
                    locations.add((len(marks), c, h, start+1, end))
    return peak, locations


def climb(lap, event, upper):
    """Identify the first parent wider than upper and the pre-exit range."""
    start, stop, a, b, _ = event
    seen = 0
    prior = None
    for t in range(start+1, len(lap.rows)+1):
        seen |= lap.masks[t-1]
        if t < stop:
            continue
        l = max(i for i in range(a+1) if not seen >> i & 1)
        h = next(i for i in range(b, lap.n+1) if not seen >> i & 1)
        if h-l > upper:
            z = relative(lap.rows[t % len(lap.rows)][l:h])
            return (z, a-l), (t-start-1, l, prior[0], prior[1], t)
        prior = l, h
    raise AssertionError("packed return failed to connect all ranks")


class MajorityTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("g++"), "needs g++")
    def test_scanner(self):
        source = Path(__file__).with_name("rank_window_measure.cpp")
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work)/"measure"
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
            for n in range(2, 19):
                lap = Lap(n)
                for k in (1, 2, 3, 7, 16, 31, 257):
                    output = subprocess.check_output([exe, str(n), "--majority", str(k)], text=True)
                    lines = output.splitlines()
                    self.assertEqual(list(map(int, lines[0].split()[1::2])),
                                     [len(lap.rows), k, max(0, len(lap.rows)//k-1)])
                    self.assertEqual(len(lines)-2, len(list(bands(n))))
                    for width, line in zip(bands(n), lines[2:]):
                        lo, hi, *peak = map(int, line.split())
                        count, locations = rectangles(lap, k, width)
                        self.assertEqual((lo, hi, peak[0]), (width//2+1, width, count))
                        if count:
                            self.assertIn(tuple(peak), locations)

    def test_replay(self):
        negative = positive = 0
        for n in range(2, 17):
            lap = Lap(n)
            p = len(lap.rows)
            seen = set()
            for event in witnesses(lap):
                s, t, a, b, y = event
                k = 1 << (t-s-1).bit_length()
                begin = s//k*k
                if begin+2*k > p:
                    continue
                z = next(w for w in bands(n) if w//2 < b-a <= w)
                # The matched component can grow into a larger band on
                # this window. Here we test every one staying in band.
                for i, j, at, x in record(lap, begin, k, z):
                    if i > a or j < b:
                        continue
                    self.assertLess(abs(t-at), 2*k)
                    for _ in range(abs(t-at)):
                        x = (step if t > at else previous)(x)
                    self.assertEqual(relative(x[a-i:b-i]), y)
                    self.assertEqual(contacts(x), (lap.masks[t-1] >> i) & ((1 << (j-i))-2))
                    negative += t < at
                    positive += t > at
                    seen.add(y)
            self.assertTrue(seen)
        self.assertGreater(min(negative, positive), 100)

    def test_longest_pre_exit(self):
        shorter = moved = 0
        for n in range(4, 17):
            lap = Lap(n)
            p = len(lap.rows)
            groups = defaultdict(list)
            events = list(witnesses(lap))
            for event in events:
                s, t, a, b, y = event
                upper = next(w for w in bands(n) if w//2 < b-a <= w)
                if upper < n:
                    tag, info = climb(lap, event, upper)
                    groups[upper, tag].append((info, event))
            for (upper, (z, offset)), items in groups.items():
                (length, l, left, right, u), _ = max(items)
                self.assertLessEqual(right-left, upper)
                for (d, lo, a0, b0, end), (s, t, a, b, y) in items:
                    self.assertGreaterEqual(a0-lo, left-l)
                    self.assertLessEqual(b0-lo, right-l)
                    self.assertEqual(a-lo, offset)
                    x = lap.rows[(u-(end-t)) % p][l+offset:l+offset+b-a]
                    self.assertEqual(relative(x), y)
                    shorter += d < length
                    moved += end != u
        self.assertGreater(min(shorter, moved), 10)
