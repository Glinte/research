"""Independent witness lengths and replay from the first component."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from rank_cover import contacts, step
from carry_return_activation import positions
from rank_release_images import Lap, links
from rank_source_grafting_tests import closed_width, sources
from rank_window_tests import relative


def events(lap, cap=None):
    """Longest witness per endpoint by enumerating every possible start."""
    for a in range(lap.n):
        for b in range(a+2, lap.n+1):
            first = {}
            for u, t in enumerate(links(lap.masks[:cap], a, b, 1)):
                if t != -1:
                    first.setdefault(t, u)
            for t, u in first.items():
                target = (1 << b)-2
                seen = 0
                for start in range(t, -1, -1):
                    seen |= lap.masks[start-1] if start else 2**lap.n-2
                    if (seen & target) == target:
                        break
                yield a, b, t, t-u, t-start+1


def direct(lap, cap):
    hits, names, peak = Counter(), defaultdict(set), Counter()
    rows = lap.rows + lap.rows[:1]
    for a, b, t, d, k in events(lap, cap):
        w = b-a
        hits[w] += 1
        if not a:
            names[w].add(rows[t][:b])
        peak[w] = max(peak[w], Fraction(k, d))
    return [(w, hits[w], len(names[w]), peak[w]) for w in range(2, lap.n+1)]


class ReachTests(unittest.TestCase):
    def test_long_gap_segment(self):
        examples = 0
        for n in range(3, 20):
            lap = Lap(n)
            time = {x: t for t, x in enumerate(lap.rows)}
            runs = defaultdict(list)
            for h, rows in sources(n):
                c = sum(rows[0][:h])
                w = closed_width(rows[0][h:])
                first = time[positions(rows[0])] + 1
                for t in range(first, first+len(rows)-2):
                    runs[t].append((c, c+w, first))
            for a, b, t, d, k in events(lap):
                if k > d:
                    self.assertTrue(any(c <= a and b <= end and first <= t-k+2
                                        for c, end, first in runs[t]))
                    examples += 1
        self.assertGreater(examples, 100)

    @unittest.skipUnless(shutil.which("g++"), "needs g++")
    def test_measurement(self):
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work)/"measure"
            source = Path(__file__).with_name("rank_merge_measure.cpp")
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
            for n in range(2, 19):
                lap = Lap(n)
                for cap in (None, n+1):
                    cmd = [exe, str(n)] + ([str(cap)] if cap else []) + ["--prefix"]
                    output = subprocess.check_output(cmd, text=True).splitlines()
                    got = []
                    for line in output[2:]:
                        w, hits, count, k, d = map(int, line.split())
                        got.append((w, hits, count, Fraction(k, d)))
                    self.assertEqual(got, direct(lap, cap))
                    self.assertEqual(int(output[0].split()[-1]), sum(r[2] for r in got))

    def test_replay(self):
        distant = 0
        for n in range(2, 17):
            lap = Lap(n)
            rows = lap.rows + lap.rows[:1]
            history = list(map(contacts, rows))
            prefix = {rows[t][:b] for a, b, t, _, _ in events(lap) if not a}
            for a, b, t, d, k in events(lap):
                seen = 0
                for mask in history[t-k+1:t+1]:
                    seen |= mask
                stop = next((i for i in range(1, n) if not (seen >> i) & 1), n)
                self.assertGreaterEqual(stop, b)
                seen = 0
                for s in range(t-k+1, t+1):
                    seen |= history[s]
                    if (seen & (2**stop-2)) == 2**stop-2:
                        break
                x = rows[s][:stop]
                self.assertIn(x, prefix)
                if s == t:
                    continue
                distant += 1
                earlier = 0
                for mask in history[t-d+1:t]:
                    earlier |= mask
                cut = next(c for c in range(a+1, b) if not (earlier >> c) & 1)
                length = 1 << (d.bit_length()-1)
                last = None
                hits = []
                for tick in range(s+1, t+1):
                    x = step(x)
                    if contacts(x) >> cut & 1:
                        if last is None or tick-last >= length:
                            hits.append(tick)
                        last = tick
                self.assertEqual(hits[-1], t)
                self.assertLessEqual(len(hits), 1+2*Fraction(k, d))
                self.assertEqual(relative(x[a:b]), relative(rows[t][a:b]))
        self.assertGreater(distant, 100)
