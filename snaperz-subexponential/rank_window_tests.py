"""Verify the sliding contact windows and the shift count for first covers."""

from collections import defaultdict
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from carry_return_activation import measure, positions
from rank_cover import contacts, step
from rank_release_images import Lap
from rank_transfer_windows_tests import closed_inverse


def slices(mask, n):
    a = 0
    for b in range(1, n+1):
        if not (mask >> b) & 1:
            if b - a >= 2:
                yield a, b
            a = b


def relative(y):
    return tuple(v-y[0] for v in y)


def cyclic_masks(lap, k):
    p = len(lap.rows)
    if k >= p:
        yield from [2**lap.n - 2]*p
        return
    for t in range(p):
        seen = 0
        for s in range(t-k, t):
            seen |= lap.masks[s]
        yield seen


def counts(lap, k):
    left, right = set(), set()
    for x, seen in zip(lap.rows, cyclic_masks(lap, k)):
        for a, b in slices(seen, lap.n):
            (right if a else left).add(relative(x[a:b]))
    return (len(lap.rows), k, len(left | right), len(left), len(right),
            sum(len(y) == lap.n for y in left))


def witnesses(lap):
    """First-coverage intervals with free exteriors, in output time 1..p."""
    n = lap.n
    last = [0]*(n+1)
    for t, mask in enumerate(lap.masks, 1):
        before = last.copy()
        for c in range(1, n):
            if (mask >> c) & 1:
                last[c] = t
        for a in range(n):
            for b in range(a+2, n+1):
                u = max(last[a], last[b], min(before[a+1:b]))
                v = min(last[a+1:b])
                if u >= v:
                    continue
                for e in range((t-v+1).bit_length()-1, (t-u).bit_length()):
                    k = 1 << e
                    if k <= t-u and t-v+1 < 2*k:
                        c = min(range(a+1, b), key=before.__getitem__)
                        yield a, b, t, k, c


def replay(row, k):
    """Reconstruct forward outputs from the last row, using trailing zeros."""
    runs = []
    x = tuple(row.count(i) for i in range(len(row)))
    for _ in range(k):
        runs.append(positions(x))
        x = closed_inverse(x)
    return runs[::-1]


class WindowTests(unittest.TestCase):
    def test_histories(self):
        for n in range(2, 14):
            lap = Lap(n)
            p = len(lap.rows)
            pool = {positions(x) for x in measure(n)[1]}
            for k in (1, 2, 3, 5, 8, 16, 32, p+1):
                words = {}
                for t, mask in enumerate(cyclic_masks(lap, k)):
                    for a, b in slices(mask, n):
                        row = relative(lap.rows[t][a:b])
                        if row not in words:
                            words[row] = replay(row, k)
                        word = words[row]
                        x = word[0]
                        covered = 0
                        connected = False
                        for j, y in enumerate(word):
                            self.assertEqual(y, relative(lap.rows[(t+1-k+j) % p][a:b]))
                            self.assertEqual(y, x)
                            x = step(y)
                            covered |= contacts(y)
                            if not connected and covered == 2**len(y)-2:
                                self.assertIn(y, pool)
                                connected = True
                        self.assertTrue(connected)
                self.assertLessEqual(len(words), k*len(pool))

    def test_shift_charge(self):
        for n in range(2, 16):
            lap = Lap(n)
            p = len(lap.rows)
            masks, history = {}, {}
            charges = defaultdict(lambda: defaultdict(set))
            taken = set()
            for a, b, t, k, c in witnesses(lap):
                end = relative(lap.rows[t % p][a:b])
                if (end, k) in taken:
                    continue
                taken.add((end, k))
                if k not in masks:
                    masks[k] = list(cyclic_masks(lap, 4*k))
                for r in range(k):
                    u = (t+r) % p
                    i, j = next((i, j) for i, j in slices(masks[k][u], n)
                                if i <= a and j >= b)
                    row = relative(lap.rows[u][i:j])
                    if (k, row) not in history:
                        history[k, row] = replay(row, 4*k)
                    runs = history[k, row][-k:]
                    f = next(z for z, y in enumerate(runs) if contacts(y) >> (c-i) & 1)
                    self.assertEqual(f, k-1-r)
                    self.assertEqual(relative(runs[f][a-i:b-i]), end)
                    charges[k, row][c-i].add((a-i, b-i, end, r))
            self.assertEqual({y for y, k in taken}, {positions(x) for x in measure(n)[1]})
            for (k, row), by_cut in charges.items():
                for records in by_cut.values():
                    self.assertLessEqual(len(records), len(row)-1)
                    self.assertEqual(len({b-a for a, b, _, _ in records}), len(records))

    @unittest.skipUnless(shutil.which("g++"), "needs g++")
    def test_scanner(self):
        source = Path(__file__).with_name("rank_window_measure.cpp")
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work)/"measure"
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
            for n in range(2, 18):
                lap = Lap(n)
                out = subprocess.check_output([exe, str(n)], text=True)
                table = [tuple(map(int, line.split())) for line in out.splitlines()[1:]]
                self.assertEqual(table, [counts(lap, 1 << e)
                                         for e in range((len(lap.rows)-1).bit_length()+1)])
                extra = subprocess.check_output([exe, str(n), "7"], text=True)
                self.assertEqual(tuple(map(int, extra.splitlines()[1].split())), counts(lap, 7))
