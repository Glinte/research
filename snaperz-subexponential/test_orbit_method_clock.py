import os
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile
import unittest

from orbit_method_scattering import marker_bits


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
