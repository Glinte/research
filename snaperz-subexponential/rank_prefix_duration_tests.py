"""Independent interval census for rank-prefix-duration.md."""

from collections import Counter
from math import comb
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from rank_release_images import Lap
from rank_window_tests import cyclic_masks


def catalan(n):
    return comb(2*n, n)//(n+1)


def intervals(lap):
    """Output indices start at zero. Each gap excludes its closing tick."""
    out = [[] for _ in range(lap.n+1)]
    for c in range(1, lap.n):
        start = 0
        for t, mask in enumerate(lap.masks):
            if (mask >> c) & 1:
                if start < t:
                    out[c].append((start, t))
                start = t+1
        assert start == len(lap.masks)
    out[lap.n] = [(0, len(lap.masks))]
    return out


def census(lap, d, floor=1):
    gaps = intervals(lap)
    n = lap.n
    rows = lap.rows[1:] + lap.rows[:1]
    overlap = max((t-max(i, j) for c in range(1, n)
                   for i, t in gaps[c] for a in range(max(1, c-d+2), c)
                   for j, v in gaps[a] if j < t < v), default=0)
    longest = [max((t-i for i, t in group), default=0) for group in gaps]
    result = []
    for m in range(1, n+1):
        need = max(floor, overlap+1, 1+max(longest[:max(1, m-d+1)]))
        k = 1 << (need-1).bit_length()
        total = repeats = maximum = 0
        for u, v in gaps[m]:
            counts = Counter(rows[t][:c+1] for c in range(max(1, m-d+1), m)
                             for i, t in gaps[c] if u <= t < v and t-i >= k)
            total += sum(counts.values())
            repeats += sum(counts.values())-len(counts)
            maximum = max(maximum, max(counts.values(), default=0))
        result.append((m, longest[m], k, total, repeats, maximum))
    return overlap, result


def prefix_windows(lap, k):
    for x, mask in zip(lap.rows, cyclic_masks(lap, k)):
        w = next((c for c in range(1, lap.n) if not (mask >> c) & 1), lap.n)
        yield x[:w]


class DurationTests(unittest.TestCase):
    def test_packing(self):
        for n in range(2, 20):
            lap = Lap(n)
            p = len(lap.rows)
            gaps = intervals(lap)
            rows = lap.rows[1:] + lap.rows[:1]
            windows = {}
            for m in range(2, n+1):
                for i, t in gaps[m]:
                    self.assertEqual(len({x[:m] for x in rows[i:t]}), t-i)
            for d in {2, min(n, 6), n}:
                overlap, table = census(lap, d)
                self.assertLess(overlap, catalan(d-2))
                for m, longest, k, total, repeats, maximum in table:
                    if not total:
                        continue
                    if k not in windows:
                        windows[k] = list(prefix_windows(lap, 2*k))
                    for c in range(max(1, m-d+1), m):
                        decode = {}
                        for i, t in gaps[c]:
                            if t-i < k:
                                continue
                            want = rows[t][:c+1]
                            for r in range(k):
                                key = windows[k][(t+r+1) % p]
                                self.assertGreater(len(key), c)
                                self.assertEqual(decode.setdefault(key, (want, r)), (want, r))

    @unittest.skipUnless(shutil.which("g++"), "needs g++")
    def test_measurement(self):
        source = Path(__file__).with_name("rank_prefix_duration.cpp")
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work)/"measure"
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
            for n in range(2, 21):
                lap = Lap(n)
                for d in {2, min(n, 6), n}:
                    for floor in (1, 11):
                        output = subprocess.check_output(
                            [exe, str(n), str(d), str(floor)], text=True).splitlines()
                        observed = [tuple(map(int, row.split())) for row in output[2:]]
                        self.assertEqual((int(output[0].split()[-1]), observed),
                                         census(lap, d, floor))
            self.assertEqual(census(Lap(19), 6)[1][-1], (19, 936, 32, 2, 1, 2))
