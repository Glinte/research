"""Check the first divergence clock and prefix forecasts against literal sweeps."""

import pathlib
import shutil
import subprocess
import tempfile
import unittest

from carry_return_activation import piles, positions
from defect_front import front
from paired_layers import paired_count
from rank_cover import step
from rank_release_images import Lap, links
from rank_shadow import Reply, Shadow, letter, project
from snaperz import reference_count, states


def naive(row, m, cap, stop_at_root, binary=False):
    x = project(row, m) if binary else row[:m]
    parity = changed = longest = streak = 0
    signal = []
    stop = ''
    for _ in range(cap):
        a, b = step(x), step(row)
        if a[:-1] != b[:m-1]:
            stop = 'fault'
            break
        signal.append(letter(x, a, m-2))
        x, row = a, b
        if x[-1] != row[m-1]:
            changed += 1
            streak += 1
            longest = max(longest, streak)
        else:
            streak = 0
        if stop_at_root:
            parity ^= int(row[-1] == len(row)-1)
            if not row[-1]:
                stop = 'root'
                break
    return Reply(len(signal), row, parity, stop), signal, changed, longest


def endpoints(lap, b):
    """First covers retained on the true lap when cuts b onward are ignored."""
    masks = [mask & ((1 << b)-1) for mask in lap.masks]
    rows = lap.rows + [lap.rows[0]]
    out = set()
    for stop in range(2, b+1):
        for start in range(stop-1):
            for t in set(links(masks, start, stop, 1)) - {-1}:
                row = rows[t][start:stop]
                out.add(tuple(p-row[0] for p in row))
    return out


def birth_rows(prefixes, n):
    """Extend a retained endpoint either immediately or at a new record high."""
    out = prefixes | {(0, 0), (0, 1)}
    for row in prefixes:
        out.update(row+(y,) for y in range(row[-1], n))
        peak = row[-1]
        x = row
        seen = set()
        while x not in seen:
            seen.add(x)
            x = step(x)
            if x[-1] > peak:
                peak = x[-1]
                out.add(x+(peak,))
    return out


class Trace(Shadow):
    def __init__(self):
        super().__init__()
        self.starts = set()

    def forecast(self, row, m, cap, **kwargs):
        self.starts.add(row[:m])
        return super().forecast(row, m, cap, **kwargs)


class ShadowTests(unittest.TestCase):
    def test_forecasts(self):
        counter = Shadow()
        for n in range(2, 8):
            for state in states(n):
                row = positions(state)
                for m in range(2, n+1):
                    for cap in (0, 1, 21):
                        stop = cap != 1
                        expected, signal, *_ = naive(row, m, cap, stop)
                        self.assertEqual(counter.forecast(row, m, cap, stop_at_root=stop),
                                         expected)
                        v = counter.signal(row[:m], len(signal), m-2)
                        self.assertEqual(counter.words.size[v], len(signal))
                        self.assertEqual([counter.words.at(v, i) for i in range(len(signal))],
                                         signal)

    def test_rounding(self):
        counter = Shadow()
        raised = failed = 0
        for n in range(2, 11, 2):
            for state in states(n):
                if front(state) is not None:
                    continue
                row = positions(state)
                after = step(row)
                for m in range(2, n, 2):
                    x = project(row, m)
                    next_x = project(after, m)
                    self.assertIsNone(front(piles(x)))
                    self.assertEqual(piles(x)[0] % 2, state[0] % 2)
                    forecast = step(x)
                    blocked = x[-1] > row[m-1]
                    raised += blocked
                    failure = blocked and forecast[-1] > x[-1]
                    self.assertEqual(forecast != next_x, failure)
                    if failure:
                        failed += 1
                        self.assertEqual(next_x, after[:m])
                        self.assertEqual(next_x[-2:], (x[-1]-1,)*2)
                    if n <= 8:
                        expected = naive(row, m, 53, False, binary=True)[0]
                        answer = counter.forecast(row, m, 53, stop_at_root=False, binary=True)
                        self.assertEqual(answer, expected)
        self.assertGreater(raised, failed)
        self.assertGreater(failed, 0)

    def test_periods(self):
        self.assertEqual(Shadow().packed(1), reference_count(1))
        for n in range(2, 19):
            expected = reference_count(n)
            for m in range(2, n+1):
                self.assertEqual(Shadow().packed(n, m), expected, (n, m))

    def test_merge_charge(self):
        for n in range(2, 17):
            lap = Lap(n)
            full = endpoints(lap, n)
            crops = {tuple(p-x[i] for p in x[i:j])
                     for x in full for i in range(len(x)) for j in range(i+2, len(x)+1)}
            for m in range(2, n+1):
                prefixes = endpoints(lap, m-1)
                self.assertLessEqual(prefixes, crops)
                table = Trace()
                table.packed(n, m)
                self.assertLessEqual(len(table.starts), table.failures+1)
                self.assertLessEqual(set(table.frames)-table.starts, birth_rows(prefixes, n))
                tails = {row[m-1:] for row in lap.rows}
                for _, tail, _, _ in table.replies:
                    self.assertIn(tail[1:], tails)

    def test_large_power(self):
        # The second particle of width 2 has a formal missing right neighbor.
        # With m=2 the first rank is fixed and its word is a repeated F.
        counter = Shadow()
        duration = (1 << 60)+13
        row = tuple(range(6))
        reply = counter.forecast(row, 2, duration, stop_at_root=False)
        self.assertEqual(reply.ticks, duration)
        for _ in range(duration % reference_count(6)['period']):
            row = step(row)
        self.assertEqual(reply.tail, row)
        self.assertLess(len(counter.words.size), 300)

    def test_return_gap(self):
        periods = {n: (reference_count(n) if n%2 else paired_count(n))['period']
                   for n in range(3, 29)}
        early = tight = 0
        for n in range(4, 29):
            for m in range(3, n):
                reply, *_ = naive(tuple(range(n)), m, periods[n], False)
                self.assertEqual(reply.stop, 'fault')
                length = reply.ticks+1
                multiple = (periods[n]-(n-m)) % periods[m] == 0
                if periods[n] == n-3+length:
                    early += 1
                    self.assertTrue(multiple)
                else:
                    slack = periods[n]-(n+m-5+2*length)
                    tight += slack == 0
                    self.assertGreaterEqual(slack, 2 if multiple else int(n%2 == m%2 == 0))
        self.assertEqual((early, tight), (25, 16))

    @unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
    def test_cutoffs(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = pathlib.Path(__file__).with_name('rank_shadow.cpp')
            exe = pathlib.Path(tmp)/'shadow'
            subprocess.run(['g++', '-std=c++17', '-O3', source, '-o', exe], check=True)
            out = subprocess.check_output([exe], text=True)
            self.assertIn('verified 22578', out)
            for m, k in [(3, 5), (10, 4), (18, 7), (35, 8), (50, 2), (82, 6)]:
                cap = 6000
                expected, _, d, r = naive(tuple(range(m+k)), m, cap, False)
                out = subprocess.check_output([exe, str(m), str(k), str(cap)], text=True)
                self.assertEqual(list(map(int, out.split())), [expected.ticks+1, d, r])
                if m%2 == k%2 == 0:
                    out = subprocess.check_output(
                        [exe, '--paired', str(m), str(k), str(cap)], text=True)
                    self.assertEqual(int(out), expected.ticks+1)


if __name__ == "__main__":
    unittest.main()
