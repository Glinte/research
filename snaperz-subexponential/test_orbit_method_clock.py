import os
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile
import unittest

from orbit_method_scattering import marker_bits
from snaperz import sweep


class ClockTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.binary = Path(cls.tmp.name, "clock")
        source = Path(__file__).with_name("orbit_method_clock.cpp")
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O2",
                        str(source), "-o", str(cls.binary)], check=True)

    def count(self, k, d):
        out = subprocess.check_output([self.binary, str(k), str(d)])
        width, delay, nodes, hits, total, least, *q = map(int, out.split())
        self.assertEqual((width, delay), (k, d))
        self.assertGreaterEqual(nodes, hits)
        if hits:
            self.assertEqual(len(q), k)
            self.assertEqual(q[0], 1)
            self.assertEqual(marker_bits(q)[-1], least)
        else:
            self.assertFalse(q)
            self.assertEqual(least, -1)
        return hits, total, least

    def test_all_compositions(self):
        for limit in range(1, 13):
            for k in range(1, limit + 1):
                times = []
                first_one = 0
                for cuts in combinations(range(1, limit + 1), k):
                    q = tuple(b - a for a, b in zip((0,) + cuts, cuts))
                    t = marker_bits(q)[-1]
                    if t <= limit:
                        times.append(t)
                        first_one += q[0] == 1
                self.assertEqual(self.count(k, limit - k),
                                 (first_one, len(times), min(times, default=-1)))

    def test_last_queue(self):
        def step(q):
            y = sweep(q)
            if not y or not y[-1]:
                return y, "Z"
            if y[-1] == 1:
                return y[:-1], "D"
            return y[:-1] + (y[-1]-1,), "P"

        for k in range(1, 10):
            for cuts in combinations(range(1, 10), k):
                q = tuple(b - a for a, b in zip((0,) + cuts, cuts))
                full, earlier = q, q[:-1]
                time = marker_bits(q)[-1]
                budget = time-sum(q)
                queue = q[-1:]
                idles = arrivals = out_idle = 0
                merged = None
                for t in range(1, time+1):
                    earlier, event = step(earlier)
                    full, output = step(full)
                    if merged is not None:
                        self.assertEqual(full, earlier)
                        self.assertEqual(output, event)
                        continue
                    if event == "D":
                        queue = (1,) + queue
                        arrivals += 1
                    elif event == "P":
                        queue = (queue[0]+1,) + queue[1:]
                    else:
                        idles += 1
                    queue, emitted = step(queue)
                    out_idle += emitted == "Z"
                    self.assertEqual(full, earlier + queue)
                    self.assertEqual(output, emitted)
                    charge = idles + (queue[0] if queue else 0) - q[-1]
                    self.assertLessEqual(charge, budget)
                    self.assertGreaterEqual(charge, arrivals)
                    if not queue:
                        merged = t
                        self.assertEqual(charge, out_idle)
                        self.assertLessEqual(t, 2*budget+1+sum(q)-k)
                    if not earlier and queue:
                        self.assertGreaterEqual(time, k-1+sum(q))
                self.assertIsNotNone(merged)

    def test_witnesses(self):
        for k, d, count in [(15, 4, 7), (18, 4, 7), (19, 4, 1),
                            (22, 8, 11), (25, 7, 1)]:
            self.assertEqual(self.count(k, d), (count, count, k + d))
        self.assertEqual(self.count(1, 9999), (1, 10000, 1))

    def test_guards(self):
        for k, d in [(0, 0), (1, -1), (1, 10000), (1, "two"),
                     (2, 2**31 - 1), (2**32, 1), (1, "0.5")]:
            result = subprocess.run([self.binary, str(k), str(d)])
            self.assertEqual(result.returncode, 2)


if __name__ == "__main__":
    unittest.main()
