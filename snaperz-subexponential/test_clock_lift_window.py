import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

from clock_lift import window


class WindowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.exe = Path(temp.name) / "clock"
        source = Path(__file__).with_name("clock_lift_window.cpp")
        subprocess.run(["g++", "-std=c++17", "-O3", str(source),
                        "-o", str(cls.exe)], check=True)

    def verify(self, width, horizon):
        return json.loads(subprocess.check_output([self.exe, str(width), str(horizon)]))

    def test_literal_comparison(self):
        for b, t in [(1, 0), (1, 1), (2, 1), (4, 5), (8, 15),
                     (16, 435), (32, 1871), (224, 5000)]:
            w = window(b, t)
            data = self.verify(b, t)
            if w is None:
                self.assertEqual(data, dict(loss=t))
            else:
                self.assertEqual((data['remaining'], data['oldest'], data['gap']),
                                 (w.remaining, w.oldest, w.gap))
        self.assertEqual(self.verify(32, 3000), dict(loss=1872))

    def test_width_64(self):
        self.assertEqual(self.verify(64, 366775), dict(
            remaining=56, oldest=56, gap=366482, gates=20176141))
        self.assertEqual(self.verify(64, 366776), dict(loss=366776))

    def test_invalid(self):
        for args in ((1, -3), (0, 0), ("b", 2), (224, 2**62)):
            with self.assertRaises(subprocess.CalledProcessError):
                subprocess.run([self.exe, *map(str, args)], capture_output=True, check=True)
