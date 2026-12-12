"""Verify moved-rank exclusions and first peak times independently."""

import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

from colex_sweep import ballot, state
from snaperz import sweep


def positions(x):
    return [i for i, a in enumerate(x) for _ in range(a)]


def literal(width, cap):
    x = (1,) * width
    excluded = set()
    ticks, candidate = 0, 4
    while x and ticks < cap and candidate > 2*ticks + 1:
        ticks += 1
        y = sweep(x)
        for i, (a, b) in enumerate(zip(positions(x), positions(y)), 1):
            if a != b:
                excluded.add(2*ticks + i - 2)
        x = y[:-1] if y[-1] else y
        while candidate in excluded:
            candidate += 1
    return dict(width=width, ticks=ticks, remaining=len(x),
                first_unexcluded=candidate, period_minus_n_lower_bound=candidate-1)


class LayerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.exe = Path(temp.name) / "carry_layers"
        source = Path(__file__).with_name("carry_return_layers.cpp")
        subprocess.run(["g++", "-std=c++17", "-O3", str(source),
                        "-o", str(cls.exe)], check=True)

    def verify(self, width, cap):
        return json.loads(subprocess.check_output([self.exe, str(width), str(cap)]))

    def test_literal(self):
        for b in (5, 6, 8, 9, 15, 16, 17, 26, 32, 63, 64, 224):
            for cap in (1, 2, 8, 28, 136, 2000):
                self.assertEqual(self.verify(b, cap), literal(b, cap), (b, cap))

    def test_arbitrary_suffix(self):
        for b in range(5, 18):
            stop = self.verify(b, 600)["first_unexcluded"]
            for k in range(1, 6):
                for j in range(ballot(k-1, k)):
                    x = (1,)*b + state(k, j)
                    for _ in range(stop):
                        self.assertFalse(x[0] > b and not any(x[1:b+1]))
                        x = sweep(x)

    def test_width_64(self):
        result = self.verify(64, 439773)
        self.assertEqual(result["first_unexcluded"], 877223)
        self.assertEqual(result["ticks"], 438611)
        self.assertEqual(result["remaining"], 24)

    def test_invalid(self):
        for args in ((4, 10), (6, 0), (12, -1), ("b", 2), (224, 2**62)):
            with self.assertRaises(subprocess.CalledProcessError):
                subprocess.run([self.exe, *map(str, args)], capture_output=True, check=True)
