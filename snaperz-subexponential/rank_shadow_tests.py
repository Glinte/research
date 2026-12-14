"""Check the first divergence clock and prefix forecasts against literal sweeps."""

import pathlib
import shutil
import subprocess
import tempfile
import unittest

from carry_return_activation import piles, positions
from defect_front import front
from rank_cover import step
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


if __name__ == "__main__":
    unittest.main()
