"""Verify demand times, component births and prefixes of the rank merge counter."""

from collections import Counter, defaultdict
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import unittest

from rank_cover import contacts, step
from rank_merge import Merge, Run
from rank_release_images import Lap, links
from snaperz import reference_count


def literal(x, ticks):
    peak, parity = -1, 0
    for _ in range(ticks):
        parity ^= 1 << x[-1]
        x = step(x)
        peak = max(peak, x[-1])
    return Run(ticks, x, peak, parity)


def normalize(x):
    return tuple(v - x[0] for v in x)


def endpoints(n, cap=None):
    """All possible starts for each range. Deduplicate events before their rows."""
    lap = Lap(n)
    masks = lap.masks[:cap]
    rows = lap.rows + [lap.rows[0]]
    counts = Counter()
    distinct = defaultdict(set)
    for w in range(2, n+1):
        for i in range(n-w+1):
            events = set(links(masks, i, i+w, 1)) - {-1}
            counts[w] += len(events)
            for t in events:
                distinct[w].add(normalize(rows[t][i:i+w]))
    return counts, distinct


class Trace(Merge):
    def __init__(self):
        super().__init__()
        self.events = []

    def _merge(self, event):
        self.events.append(event)
        super()._merge(event)


def check_events(test, m, n):
    """Look up every event directly on the packed trajectory, including its last tick."""
    root = x = (0,) * n
    lap = [root]
    while True:
        x = step(x)
        lap.append(x)
        if x == root:
            break
    base = 0
    for ticks, row, local in m.events:
        start, stop = base + ticks - local, base + ticks
        test.assertTrue(0 <= start < stop < len(lap))
        cuts = 0
        for y in lap[start+1:stop+1]:
            cuts |= contacts(y)
        found = False
        for a in range(n-len(row)+1):
            b = a + len(row)
            if not (cuts & (1 << a | 1 << b)) and normalize(lap[start][a:b]) == row:
                test.assertEqual(literal(row, local).end, normalize(lap[stop][a:b]))
                found = True
                break
        test.assertTrue(found, (n, start, stop, row))
        if len(row) == n and m.cache[row][0].ticks == local:
            base += local
    test.assertEqual(base, len(lap)-1)


class MergeTests(unittest.TestCase):
    def test_packed(self):
        for n in range(1, 29):
            m = Trace()
            self.assertEqual(m.packed(n), reference_count(n))
            if 1 < n <= 22:
                check_events(self, m, n)
            if n > 2:
                self.assertLessEqual(m.work.merges, (n-1)*len(m.frames))
        self.assertGreater(m.work.ties, 0)

    def test_births_and_histories(self):
        m = Merge()
        m.packed(28)
        for row, history in m.frames.items():
            x, total, seen = row, 0, 0
            for frame in history[1:]:
                t = frame.prefix.ticks
                for s in range(total+1, t+1):
                    x = step(x)
                    if s < t:
                        self.assertFalse(contacts(x) & ~seen)
                    else:
                        self.assertTrue(contacts(x) & ~seen)
                    seen |= contacts(x)
                self.assertEqual(frame.prefix, literal(row, t))
                self.assertEqual(m._read(row, t), frame.prefix)
                starts = [i for i in range(len(row)) if not (seen >> i) & 1]
                self.assertEqual([p.start for p in frame.parts], starts)
                for p, end in zip(frame.parts, starts[1:] + [len(row)]):
                    self.assertEqual(p.row, normalize(p.birth.end[p.start:end]))
                    self.assertEqual(p.site, p.birth.end[p.start])
                total = t

    def test_key_bound(self):
        for n in range(2, 20):
            m = Merge()
            m.packed(n)
            _, names = endpoints(n)
            for key, history in m.frames.items():
                self.assertIn(key, names[len(key)])
                for frame in history[1:]:
                    for part in frame.parts:
                        if len(part.row) > 1:
                            self.assertIn(part.row, names[len(part.row)])

    def test_arbitrary_windows(self):
        rng = random.Random(435)
        m = Merge()
        for _ in range(500):
            w = rng.randrange(1, 16)
            x = tuple(sorted([0] + [rng.randrange(2*w) for _ in range(w-1)]))
            for t in (3, 35, 18, 53):
                while (event := m._pending(x, t)) is not None:
                    self.assertTrue(0 < event.ticks <= t)
                    m._merge(event)
                self.assertEqual(m._read(x, t), literal(x, t))

    def test_long_silent_gaps(self):
        m = Merge()
        x = (0, 0, 4, 4)
        duration = 2**1100 + 1
        while (event := m._pending(x, duration)) is not None:
            m._merge(event)
        self.assertEqual(m._read(x, duration), Run(duration, (0, 1, 4, 5), 5, 1 << 4))
        self.assertNotIn(x, m.cache)


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class EndpointScan(unittest.TestCase):
    def test_last_contact_stack(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "measure"
            source = Path(__file__).with_name("rank_merge_measure.cpp")
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", path], check=True)
            for n in range(1, 21):
                for cap in (None, 1, n+3, 32):
                    cmd = [path, str(n)] + ([] if cap is None else [str(cap)])
                    output = subprocess.check_output(cmd, text=True).splitlines()
                    counts, names = endpoints(n, cap)
                    total = sum(map(len, names.values()))
                    period = len(Lap(n).rows)
                    expected = f"cap {cap}" if cap and cap < period else f"lap {period}"
                    self.assertEqual(output[0], f"{expected} distinct {total}")
                    self.assertEqual(len(output), n+1)
                    for w in range(2, n+1):
                        solid = sum(all(b-a < 2 for a, b in zip(x, x[1:]))
                                    for x in names[w])
                        self.assertEqual(output[w], f"{w} {counts[w]} {len(names[w])} {solid}")
