"""Recover a whole isolated history from a first-contact row and one cut."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from carry_return_activation import piles, positions
from local_history import inverse
from rank_cover import contacts
from rank_prefix_duration_tests import catalan, intervals
from rank_prefix_reach_tests import events
from rank_release_images import Lap
from rank_window_tests import relative


def ending(row, cut):
    """The cut has contact now. Stop at its preceding contact."""
    result = []
    for _ in range(catalan(len(row))):
        row = positions(inverse(piles(row)))
        if contacts(row) >> cut & 1:
            return result[::-1]
        result.append(relative(row[cut:]))
    raise AssertionError("closed row did not recur")


def pools(lap):
    """Group literal witnesses by the exact gap at their left exterior."""
    gaps = intervals(lap)
    gaps[0] = [(0, len(lap.rows))]
    result = {}
    owners = {}
    for c, group in enumerate(gaps[:-1]):
        for i, t in group:
            key = c, i, t
            result[key] = {}
            for j in range(i, t):
                owners[c, j] = key
    rows = lap.rows[1:] + lap.rows[:1]
    for c, b, t, d, _ in events(lap):
        pool = result[owners[c, t-1]]
        row = relative(rows[t-1][c:b])
        pool[row] = max(d, pool.get(row, 0))
    return result


def direct(n, minimum, data):
    peaks = [[c, 0, 0, 0, 0, 0] for c in range(n)]
    for (c, start, end), pool in data.items():
        if c and end-start < minimum:
            continue
        row = peaks[c]
        row[1] += 1
        if row[2] < len(pool):
            row[2], row[4], row[5] = len(pool), start+1, end-start
        row[3] = max(row[3], sum(d > minimum for d in pool.values()))
    return peaks


class DescentTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("g++"), "needs g++")
    def test_scanner(self):
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work)/"measure"
            source = Path(__file__).with_name("rank_merge_measure.cpp")
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
            for n in range(2, 19):
                lap = Lap(n)
                data = pools(lap)
                for minimum in (1, 2, 7, 32, len(lap.rows)+1):
                    cmd = [exe, str(n), "--gaps", str(minimum)]
                    output = subprocess.check_output(cmd, text=True).splitlines()
                    got = [list(map(int, line.split())) for line in output[2:]]
                    self.assertEqual(got, direct(n, minimum, data))

    def test_recovery(self):
        nested = clipped = 0
        for n in range(2, 20):
            lap = Lap(n)
            rows = lap.rows[1:] + lap.rows[:1]
            data = pools(lap)
            parent = {}
            for key in data:
                a, i, v = key
                for j in range(i, v):
                    parent[a, j] = key
            decoded = {}
            for (c, start, t), pool in data.items():
                if not c:
                    continue
                seen = 0
                for mask in lap.masks[start:t+1]:
                    seen |= mask
                a = max(j for j in range(c) if not (seen >> j & 1))
                b = next(j for j in range(c+1, n+1) if not (seen >> j & 1))
                row = relative(rows[t][a:b])
                key = parent[a, t]
                self.assertGreaterEqual(data[key][row], t-start+1)
                self.assertLess(t-start, catalan(c-a))
                self.assertTrue(all(len(y) <= b-c for y in pool))
                signature = row, c-a
                if signature not in decoded:
                    decoded[signature] = ending(*signature)
                self.assertEqual(decoded[signature], [relative(x[c:b]) for x in rows[start:t]])
                nested += bool(a)
                clipped += bool(lap.masks[start-1] & (1 << a | 1 << b))
        self.assertGreater(nested, 100)
        self.assertGreater(clipped, 100)

    def test_two_flanks(self):
        for n in range(3, 19):
            gaps = intervals(Lap(n))
            for c in range(2, n):
                for a in range(1, c):
                    bound = catalan(c-a)
                    for i, u in gaps[a]:
                        if u-i < bound:
                            continue
                        for j, v in gaps[c]:
                            if min(u, v)-max(i, j) >= bound:
                                self.assertTrue(j <= i and u <= v)
