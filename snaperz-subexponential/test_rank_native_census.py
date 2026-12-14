"""Direct code matching on small packed laps."""

import pathlib
import shutil
import subprocess
import tempfile
import unittest
from itertools import pairwise

from rank_native_collision import MASK, STEP, phases
from test_rank_spread_code import lap


def reference(n):
    rows, masks, _ = lap(n)
    words = ["".join(map(str, w)) for w in masks]
    labels = {w: next(iter(v)) for w, v in phases(STEP).items()}
    hits, runs = [0]*4, [[] for _ in range(4)]
    switches, widths, changes = [0]*4, [0]*4, [0]*4

    def aligned(j, t, r, b):
        width = 0
        while j > 0 and t >= 0 and words[j][t:t+STEP] == MASK[r][b]:
            width += 1
            j -= 1
            t -= 1 if r else 11
            r = (r - 1) % 4
        return width

    for j in range(1, n):
        w = words[j]
        items = [labels.get(w[t:t+STEP]) for t in range(len(rows))]
        for t, item in enumerate(items):
            if item is None:
                continue
            r, i = item
            hits[r] += 1
            if i == 0:
                bit = MASK[r].index(w[t:t+STEP])
                width = aligned(j, t, r, bit)
                widths[r] = max(widths[r], width)
                change = min(width, aligned(j, t-STEP, r, 1-bit))
                changes[r] = max(changes[r], change)
            if t and items[t-1] is not None:
                continue
            finish = t
            bits = []
            while items[finish] is not None:
                if items[finish] == (r, 0):
                    bits.append(w[finish:finish+STEP])
                finish += 1
            count = sum(a != b for a, b in pairwise(bits))
            switches[r] = max(switches[r], count)
            runs[r].append((finish-t+STEP-1, -t, -j))

    for r in range(4):
        length, start, edge = max(runs[r], default=(0, 0, 1))
        yield (n, len(rows), r, hits[r], length, -edge, -start,
               switches[r], widths[r], changes[r])


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class Census(unittest.TestCase):
    def test_scanner(self):
        widths = (*range(2, 27, 2), 36)
        with tempfile.TemporaryDirectory() as temp:
            scan = pathlib.Path(temp, "scan")
            source = pathlib.Path(__file__).with_name("rank-native-census.cpp")
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", scan], check=True)
            out = subprocess.check_output([scan, *map(str, widths)], text=True)
        self.assertEqual([tuple(map(int, row.split())) for row in out.splitlines()[1:]],
                         [row for n in widths for row in reference(n)])
