"""Independently enumerate witness starts and replay the bands at promotion."""

from collections import defaultdict
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from rank_gap_word import previous
from rank_prefix_duration_tests import catalan
from rank_release_images import Lap, links
from rank_window_tests import relative


def witnesses(lap):
    """Output indices start at zero. Witnesses are half-open in time."""
    for a in range(lap.n):
        for b in range(a+2, lap.n+1):
            for start, stop in enumerate(links(lap.masks, a, b, 1)):
                if stop > 0:
                    yield start, stop, a, b, relative(lap.rows[stop % len(lap.rows)][a:b])


def rectangles(lap, events, d, length):
    groups = defaultdict(list)
    for start, stop, c, b, y in events:
        if stop-start >= length:
            groups[c].append((start, stop, b, y))
    best = [0]*((lap.n+d-1)//d)
    locations = {}
    for c, group in groups.items():
        for h in range(c+2, lap.n+1):
            j = (h-c-1)//d
            mask = 1 << c | 1 << h
            begin = 0
            active = set()
            due = defaultdict(list)
            for start, stop, b, y in group:
                if b <= h and len(y) > j*d:
                    due[stop].append((start, y))
            for t, m in enumerate(lap.masks, 1):
                if mask & m:
                    active.clear()
                    begin = t
                    continue
                for start, y in due[t]:
                    if start >= begin:
                        active.add(y)
                if active and len(active) >= best[j]:
                    best[j] = len(active)
                    locations[c, h, begin+1, t] = best[j]
    return best, locations


def extensions(lap, start):
    """First components of every suffix of ranks for the same start."""
    seen = 0
    for t in range(start, len(lap.masks)):
        seen |= lap.masks[t]
        yield seen


def climb(lap, event, d, length):
    start, stop, a, b, y = event
    band = (b-a-1)//d
    masks = extensions(lap, start)
    for _ in range(stop-start):
        seen = next(masks)
    while b-a < lap.n and (b-a-1)//d == band:
        sides = 1 << a | 1 << b
        while not seen & sides:
            seen = next(masks)
            stop += 1
        old_a, old_b = a, b
        while a and seen >> a & 1:
            a -= 1
        while b < lap.n and seen >> b & 1:
            b += 1
        if a < old_a and stop-start >= length:
            assert old_a-a >= d
        if (b-a-1)//d != band:
            row = relative(lap.rows[stop % len(lap.rows)][a:b])
            return row, old_a-a, old_b-old_a, stop, start
    return None


class BandTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("g++"), "needs g++")
    def test_scanner(self):
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work)/"bands"
            source = Path(__file__).with_name("rank_merge_measure.cpp")
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
            for n in range(2, 19):
                lap = Lap(n)
                events = list(witnesses(lap))
                full = len({v[-1] for v in events if len(v[-1]) == n})
                for d, length in ((1, 1), (2, 1), (4, 5), (5, 14), (8, 3), (n+1, 2)):
                    best, locations = rectangles(lap, events, d, length)
                    cmd = [exe, str(n), "--bands", str(d), str(length)]
                    lines = subprocess.check_output(cmd, text=True).splitlines()
                    self.assertEqual(int(lines[0].split()[-1]), full)
                    rows = [list(map(int, line.split())) for line in lines[2:]]
                    self.assertEqual([x[2] for x in rows], best)
                    for lo, hi, size, c, h, start, end in rows:
                        if size:
                            self.assertLessEqual(lo, h-c)
                            self.assertGreaterEqual(hi, h-c)
                            self.assertEqual(locations[c, h, start, end], size)

    def test_promotions(self):
        changes = left = repeats = 0
        for n in range(3, 18):
            lap = Lap(n)
            events = list(witnesses(lap))
            for d in (2, 3, 4, 6):
                length = catalan(d-1)
                best, _ = rectangles(lap, events, d, length)
                images = defaultdict(set)
                for event in events:
                    u, t, c, h, y = event
                    if t-u < length:
                        continue
                    parent = climb(lap, event, d, length)
                    if parent is None:
                        self.assertEqual(c, 0)
                        continue
                    row, offset, width, end, _ = parent
                    changes += 1
                    left += offset > 0
                    self.assertGreaterEqual(width, len(y))
                    key = row, offset, width
                    repeats += bool(images[key])
                    images[key].add(y)
                    x = row
                    for _ in range(end-t):
                        x = previous(x)
                    self.assertEqual(relative(x[offset:offset+len(y)]), y)
                for (_, _, width), rows in images.items():
                    self.assertLessEqual(len(rows), best[(width-1)//d])
        self.assertGreater(min(changes, left, repeats), 100)
