"""Verify the C++ substring maxima using forward laps and literal sets."""

import pathlib
import shutil
import subprocess
import tempfile
import unittest
from fractions import Fraction

from snaperz import sweep


def forward_lap(n):
    root = (n,) + (0,) * (n-1)
    state = sweep(root)
    rows = []
    while state != root:
        rows.append(state)
        state = sweep(state)
    return rows[::-1]


def peak(word):
    d, k = 0, 1
    for size in range(1, len(word)+1):
        windows = len(word)-size+1
        if windows*k <= size*d:
            break
        count = len({word[t:t+size] for t in range(windows)})
        if count*k > size*d:
            d, k = count, size
    return d, k


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class LocalHistory(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = pathlib.Path(tmp.name) / "measure"
        source = pathlib.Path(__file__).with_name("local_history_measure.cpp")
        subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", cls.exe], check=True)

    def compare(self, n, rows, cap=None, site=None):
        cmd = [self.exe, str(n)]
        if cap is not None:
            cmd.append(str(cap))
        if site is not None:
            cmd.append(str(site))
        output = subprocess.check_output(cmd, text=True).splitlines()
        history = rows[:cap]
        status = "lap" if len(history) == len(rows) else "cap"
        self.assertEqual(output[0], f"{status} {len(history)}")
        self.assertEqual(output[1],
                         "site pair_d pair_k occupancy_d occupancy_k support_d support_k")
        sites = range(n) if site is None else [site]
        self.assertEqual(len(output), len(sites)+5)
        expected = []
        for i, line in zip(sites, output[2:]):
            pair = tuple((x[i], i+1 < n and x[i+1] > 0) for x in history)
            occupancy = tuple(x[i] for x in history)
            support = tuple(x[i] > 0 for x in history)
            row = (i, *peak(pair), *peak(occupancy), *peak(support))
            self.assertEqual(tuple(map(int, line.split())), row, (n, cap, i))
            expected.append(row)
        for j, name, line in zip((1, 3, 5), ("pair", "occupancy", "support"), output[-3:]):
            row = max(expected, key=lambda a: Fraction(a[j], a[j+1]))
            label, i, d, k, ratio = line.split()
            self.assertEqual(label, name)
            self.assertEqual((int(i), int(d), int(k)), (row[0], row[j], row[j+1]))
            self.assertAlmostEqual(float(ratio), row[j]/row[j+1], places=7)

    def test_complete(self):
        for n in range(1, 21):
            self.compare(n, forward_lap(n))

    def test_caps_and_sites(self):
        rows = forward_lap(28)
        for cap in (0, 1, 25, 137):
            self.compare(28, rows, cap)
        for i in (0, 7, 18, 27):
            self.compare(28, rows, 357, i)
        for cap in (32, 33, 34):
            self.compare(12, forward_lap(12), cap)

    def test_width_above_byte_range(self):
        from arithmetic_return_family import inverse_sweep

        n = 300
        x = (n,) + (0,) * (n-1)
        rows = []
        for _ in range(101):
            x = inverse_sweep(x)
            rows.append(x)
        for i in (0, 1, 23, n-1):
            self.compare(n, rows, 100, i)

    def test_validation(self):
        for args in ([], ["0"], ["32769"], ["17", "-1"], ["5", "3", "5"],
                     ["2x"], ["2", "2147483647"]):
            status = subprocess.run([self.exe, *args], capture_output=True)
            self.assertNotEqual(status.returncode, 0)
