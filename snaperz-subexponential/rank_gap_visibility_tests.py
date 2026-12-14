"""Literal comparison of every matching interval, without suffix sorting."""

from fractions import Fraction
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from rank_prefix_duration_tests import intervals
from rank_release_images import Lap
from rank_window_tests import relative


def measure(lap, cut, start, end, phase):
    rows = (lap.rows[1:] + lap.rows[:1])[start:end]
    masks = lap.masks[start:end]
    n = len(rows)
    head = bytes(x.count(x[cut]) for x in rows)
    # First component row for every nonempty subinterval.
    component = {}
    ratio = Fraction(0)
    for i in range(n):
        mask = 0
        for j in range(i, n):
            mask |= masks[j]
            stop = next(h for h in range(cut+1, lap.n+1) if not mask >> h & 1)
            component[i, j] = relative(rows[j][cut:stop])
    for k in range(1, n+1):
        ratio = max(ratio, Fraction(len({head[i:i+k] for i in range(n-k+1)}), k))

    radius = match = 0
    for i in range(n):
        for j in range(i+phase, n, phase):
            for k in range(1, n-j+1):
                if head[i+k-1] != head[j+k-1]:
                    break
                match = max(match, k)
                while 2*radius < k:
                    if component[i+radius, i+k-radius-1] == component[j+radius, j+k-radius-1]:
                        break
                    radius += 1
    return cut, start+1, n, ratio, match, radius


def direct(n, minimum, phase):
    lap = Lap(n)
    gaps = intervals(lap)
    yield measure(lap, 0, 0, len(lap.rows), phase)
    for c in range(1, n):
        for i, t in gaps[c]:
            if t-i >= minimum:
                yield measure(lap, c, i, t, phase)


@unittest.skipUnless(shutil.which("g++"), "needs g++")
class VisibilityTests(unittest.TestCase):
    def test_scanner(self):
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work)/"visibility"
            source = Path(__file__).with_name("rank_gap_visibility.cpp")
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)

            def results(n, minimum, phase):
                cmd = [exe, str(n), "2000", str(minimum), str(phase)]
                for line in subprocess.check_output(cmd, text=True).splitlines()[1:]:
                    c, start, length, a, b, common, radius = map(int, line.split())
                    yield c, start, length, Fraction(a, b), common, radius

            for n in range(2, 15):
                for minimum, phase in ((1, 1), (3, 4), (7, 5)):
                    self.assertEqual(list(results(n, minimum, phase)),
                                     list(direct(n, minimum, phase)))
            # The right block is highly periodic but keeps few hidden distinctions.
            for c, start, length, ratio, common, radius in results(19, 32, 1):
                if c == 16:
                    self.assertEqual((length, ratio, common, radius), (435, 3, 430, 1))
            self.assertNotEqual(subprocess.run([exe, "19", "100", "8", "1"],
                                               capture_output=True).returncode, 0)
