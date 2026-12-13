"""Last idle bounds for the packed return. See carry-return-streak.md."""

import json
import unittest
from pathlib import Path

from carry_return_streak import certificate, paths
from snaperz import sweep


class StreakTests(unittest.TestCase):
    def test_idle_bound(self):
        for n in range(5, 33):
            ordinary = eroder = (1,)*n
            packed = (n,)+(0,)*(n-1)
            h = run = 0
            clock = []
            while ordinary != packed:
                ordinary = sweep(ordinary)
                h += 1
                if eroder:
                    eroder = sweep(eroder)
                if eroder and eroder[-1]:
                    eroder = eroder[:-1]
                    run += 1
                else:
                    run = 0
                if len(eroder) < n:
                    self.assertEqual(eroder, ordinary[:len(eroder)])
                    a = ordinary[len(eroder)]
                    clock.append((h, h-2*(n-len(eroder))+a))
            self.assertFalse(eroder)
            for t, bound in clock:
                if t < h-run:
                    self.assertGreaterEqual(h+run-2*n, bound, (n, t))

    def test_window_idle(self):
        window = Path(__file__).with_name('results') / 'erasure-window.json'
        data = json.loads(window.read_text())
        t, d = data['steps'], data['start']-data['left']
        self.assertEqual(t-2*d, 243765)
        row, m = data['state'], data['left']
        self.assertEqual(sweep(row[:m])[-1], 0)
        self.assertEqual(sweep(row[m:])[-1], 0)

    def test_packed_completion_paths(self):
        hits = []
        for n in range(5, 33):
            ordinary = eroder = (1,)*n
            code = []
            while eroder:
                ordinary = sweep(ordinary)
                eroder = sweep(eroder)
                code.append(eroder[-1])
                if eroder[-1]:
                    eroder = eroder[:-1]
            if ordinary[0] != n:
                continue
            hits.append(n)
            reverse = code[::-1]
            r = reverse.index(0)
            times = []
            t = 0
            for bit in reverse[r:]:
                if bit:
                    times.append(t)
                else:
                    t += 1
                    active, _ = paths(n, [r], t)
                    self.assertEqual(active[r+len(times)], (r, tuple(times)))
        self.assertEqual(hits, [5, 6, 8, 9, 10, 12, 16, 17, 18, 20])

    def test_bulk_certificate(self):
        times = tuple(range(436, 444))
        self.assertEqual(certificate(),
                         (times, times, ({88: (80, (428,)*8)}, 34)))


if __name__ == '__main__':
    unittest.main()
