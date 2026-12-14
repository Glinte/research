"""Cross-check cyclic charge complexity with literal packed laps."""

import shutil
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path
from unittest import TestCase

from test_rank_block_mass import lap


def charges(rows):
    n = len(rows[0])
    words = [[0] * len(rows) for _ in range(n)]
    for i in range(1, n):
        for t, x in enumerate(rows):
            if x[i] or not rows[(t + 1) % len(rows)][i]:
                continue
            h = rows[t + 1][i]
            end = t + 1
            while end < len(rows) and rows[end][i]:
                end += 1
            words[i][t] = sum(row[i - 1] > 0 for row in rows[t + 1 : end]) - h
    return words


def literal(words, first, width):
    word = list(zip(*words[first : first + width], strict=True))
    cutoff = 2 * len(words)
    p = len(word)
    ids = [0] * p
    counts = {}
    for k in range(1, max(p, cutoff) + 1):
        labels = {}
        ids = [
            labels.setdefault((ids[t], word[(t + k - 1) % p]), len(labels))
            for t in range(p)
        ]
        counts[k] = len(labels)
    result = [sum(any(a) for a in word), counts[cutoff]]
    for lengths in (range(1, cutoff + 1), range(cutoff, max(p, cutoff) + 1)):
        k = max(lengths, key=lambda a: Fraction(counts[a], a))
        result.extend((counts[k], k))
    return result


class SpectrumTests(TestCase):
    def test_sizes(self):
        compiler = shutil.which("g++")
        if not compiler:
            self.skipTest("g++ required")
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work) / "charge-spectrum"
            source = Path(__file__).with_name("rank-charge-spectrum.cpp")
            subprocess.run(
                [compiler, "-std=c++17", "-O2", source, "-o", exe], check=True
            )
            for n in range(2, 19):
                rows = lap(n)
                words = charges(rows)
                for width in (1, 7, 8):
                    if width >= n:
                        continue
                    out = subprocess.check_output([exe, str(n), str(width)], text=True)
                    self.assertEqual(len(out.splitlines()), n - width)
                    for line in out.splitlines():
                        a, p, i, *stats = map(int, line.split())
                        self.assertEqual((a, p), (n, len(rows)))
                        self.assertEqual(stats, literal(words, i, width), (n, width, i))
