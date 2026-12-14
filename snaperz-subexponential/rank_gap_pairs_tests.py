"""Cross-check the two projections of a rank gate and their separate clocks."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from level_history import Frame
from local_history_words import Words
from rank_gap_pairs import GapPairs, Verify, ordinary, records, reflected
from rank_release_images import Lap
from snaperz import reference_count
from test_rank_alignment_census import least
from test_rank_separation import encode


def trace(n):
    rows = Lap(n).rows
    return rows, [records(x, y) for x, y in zip(rows, rows[1:]+rows[:1])]


class GapPairTests(unittest.TestCase):
    def test_gate(self):
        for a in range(7):
            for b in range(7):
                if a == 0 and b:
                    want = 1, b-1
                elif a == 1:
                    want = 0, b+1
                else:
                    want = a, b
                for c in range(8):
                    for d in range(8):
                        if (c, b) == (1, 0) or (a, d) == (1, 0):
                            continue
                        x, hit = ordinary((c, b))
                        y, match = reflected((a, d))
                        self.assertEqual(x == y and not (hit and match), (c, d) == want)

    def test_mirror(self):
        for n in range(2, 22):
            rows, events = trace(n)
            for t, e in enumerate(events, 1):
                for i in range(n-1):
                    self.assertEqual(e[i, 1], events[(n-i-t-2) % len(rows)][i, 0])
                    key, a = ordinary(e[i, 0])
                    mirror, b = reflected(e[i, 1])
                    self.assertEqual(key, mirror)
                    self.assertFalse(a and b)

    def test_counter(self):
        for n in range(1, 16):
            c = GapPairs()
            self.assertEqual(c.packed(n), reference_count(n))
            if n > 1:
                wanted = encode(c.words, trace(n)[1][:-1])
                for i, h in c.histories.items():
                    self.assertTrue(c.words.equal(h.data, wanted[i]))
        self.assertGreater(c.work.copied, 0)
        for n in (False, 0, -3, 1.0):
            with self.assertRaises(ValueError):
                GapPairs().packed(n)

    def test_verifier(self):
        w = Words()
        checker = Verify(w)
        rows, events = trace(8)
        words = encode(w, events[:-1])
        for k in range(1, len(rows)):
            self.assertEqual(checker.prefix(events[0], words, k),
                             Frame(rows[k], dict.fromkeys(words, k)))
        for key, x in words.items():
            for i, item in enumerate(events[:-1]):
                j = next((j for j, y in enumerate(events[:-1]) if y[key] != item[key]), None)
                if j is None:
                    continue
                bad = w.join(w.slice(x, 0, i), w.slice(x, j, j+1))
                self.assertIsNone(checker.prefix(events[0], {**words, key: bad}, i+1))

    @unittest.skipUnless(shutil.which("g++"), "needs g++")
    def test_scales(self):
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work)/"measure"
            source = Path(__file__).with_name("rank_alignment_census.cpp")
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
            out = subprocess.check_output([exe, "--gaps", *map(str, range(2, 14))], text=True)
            for line in out.splitlines():
                n, period, _, scale, *_ = map(int, line.split())
                rows, events = trace(n)
                self.assertEqual(period, len(rows))
                worst = 1
                for i in range(n-1):
                    seq = [ordinary(e[i, 0])[0] for e in events[:-1]]
                    marks = ''.join('A' if ordinary(e[i, 0])[1] else
                                    'B' if reflected(e[i, 1])[1] else '.' for e in events[:-1])
                    worst = max(worst, least(seq, marks))
                self.assertEqual(worst, scale)
