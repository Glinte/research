"""Compare single chains, all link origins and the streaming rise scan."""

import pathlib
import shutil
import subprocess
import tempfile
import unittest
from functools import lru_cache
from math import comb

from rank_release_images import Lap, depths, links


def chains(lap, i, j, b, order, rises, cap=None):
    """Follow explicit links from each left boundary in the supplied lap."""
    masks = lap.masks[:cap]
    images = links(masks, i, j, b, descending=order,
                   rise_masks=lap.rise_masks[:cap] if rises else None)
    starts = [0] + [t + 1 for t, m in enumerate(masks)
                    if m & (1 << i | 1 << j)]
    best = {}
    longest = 0
    for t in starts:
        path = [t]
        while images[path[-1]] != -1:
            path.append(images[path[-1]])
        d = len(path) - 1
        longest = max(longest, d)
        for k, s in enumerate(path[1:-1], 1):
            x = lap.rows[s]
            row = tuple(v - x[i] for v in x[i:j])
            best[row] = max(best.get(row, 0), min(k, d-k-1))
    return best, longest, images


def count(best, r):
    return sum(v >= r for v in best.values())


class ChainBounds(unittest.TestCase):
    def test_extraction_budget(self):
        for n in (10, 25, 100):
            for b in range(1, n//2 + 1):
                for q in (3, 5, 33):
                    @lru_cache(None)
                    def budget(e, f):
                        left = sum(budget(max(0, e-j), f) for j in range(b, e+b))
                        right = sum(budget(e, max(0, f-j)) for j in range(b, f+b))
                        return q * (2*n + left + right)

                    for B in range(b, n//2 + 1):
                        exact = budget(B-b, B-b)
                        lists = [comb(B-1-(b-1)*u, u) for u in range((B-1)//b + 1)]
                        paths = sum(left * right * comb(u+v, u) * q**(u+v)
                                    for u, left in enumerate(lists)
                                    for v, right in enumerate(lists))
                        bound = sum((2*q)**k * comb(2*B, k)
                                    for k in range(2*B//b + 1))
                        self.assertEqual(exact, 2*n*q*paths)
                        self.assertLessEqual(paths, bound)

    def test_sandwich(self):
        for n in range(2, 18):
            lap = Lap(n)
            for b in range(1, min(n//2, 3) + 1):
                for i in range(n - 2*b + 1):
                    for j in range(i + 2*b, n + 1):
                        h = j - i - 2*b + 1
                        for order, rises in [(False, False), (True, False), (True, True)]:
                            best, _, images = chains(lap, i, j, b, order, rises)
                            complete = {}
                            for x, depth in zip(lap.rows, depths(images)):
                                if depth > 0:
                                    row = tuple(v - x[i] for v in x[i:j])
                                    complete[row] = max(complete.get(row, 0), depth)
                            for row, depth in best.items():
                                self.assertLessEqual(depth, complete.get(row, 0))
                            for r in set(best.values()) | set(complete.values()):
                                if r:
                                    self.assertLessEqual(count(complete, r), h * count(best, r))


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class Streaming(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = pathlib.Path(tmp.name) / "chains"
        source = pathlib.Path(__file__).with_name("rank_cover_chains.cpp")
        subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", cls.exe], check=True)

    def compare(self, lap, b, cap=None):
        cmd = [self.exe, str(lap.n), str(b), "9"]
        if cap is not None:
            cmd.append(str(cap))
        lines = subprocess.check_output(cmd, text=True).splitlines()
        length = len(lap.rows)
        expected = f"cap {cap}" if cap is not None and cap < length else f"lap {length}"
        self.assertEqual(lines[0], expected)
        self.assertEqual(lines[1], "start stop longest r1 r2 r4 r8")
        rows = [list(map(int, line.split())) for line in lines[2:]]
        pairs = [(i, j) for i in range(lap.n - 2*b + 1)
                 for j in range(i + 2*b, lap.n + 1)]
        self.assertEqual([(i, j) for i, j, *_ in rows], pairs)
        for i, j, run, *counts in rows:
            best, longest, _ = chains(lap, i, j, b, True, True, cap)
            self.assertEqual(run, longest)
            self.assertEqual(counts, [count(best, r) for r in (1, 2, 4, 8)])

    def test_all_ranges(self):
        for n in range(2, 19):
            lap = Lap(n)
            for b in range(1, n//2 + 1):
                self.compare(lap, b)

    def test_cap(self):
        lap = Lap(19)
        for cap in (1, 61, len(lap.rows) - 1, len(lap.rows), len(lap.rows) + 1):
            self.compare(lap, 3, cap)
