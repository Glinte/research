import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

from erasure_bulk import bulks
from eroding_prefix import erase_step
from transposed_caps import is_catalan


HERE = Path(__file__).resolve().parent


class WindowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.exe = Path(temp.name) / "window"
        subprocess.run(["g++", "-std=c++17", "-O3", str(HERE / "erasure_window.cpp"),
                        "-o", str(cls.exe)], check=True)

    def verify(self, k, d, t):
        return json.loads(subprocess.check_output([self.exe, str(k), str(d), str(t)]))

    def test_literal_comparison(self):
        for k, d, t in [(0, 1, 0), (0, 2, 1), (2, 2, 2), (0, 8, 9), (0, 16, 23),
                        (0, 16, 436), (16, 16, 437), (32, 32, 475), (61, 17, 100)]:
            widths = [max(0, k-1), k, k+d-1, k+d]
            states = [(1,)*n for n in widths]
            merged, lost, gates = 0 if d == 1 else -1, 0, 0
            result = self.verify(k, d, t)
            for s in range(1, t+1):
                gates += len(states[-1])-1
                states = [erase_step(x) for x in states]
                a, b, c, e = map(len, states)
                if e-b != d:
                    self.assertEqual(result, {"failed_at": s})
                    break
                if k and c-a != d and not lost:
                    lost = s
                if c == b and merged < 0:
                    merged = s
            else:
                self.assertEqual(result["gates"], gates)
                self.assertEqual(result["merge"], merged)
                self.assertEqual(result["prior_mismatch"], lost)
                self.assertEqual(result["state"], list(states[-1]))
                for key, x in zip(("prior", "left", "inside", "right"), states):
                    self.assertEqual(result[key], len(x))

    def test_small_minimal_periods(self):
        for i, row in enumerate(bulks(500)):
            if i in (0, 1, 6, 8, 16, 436, 444, 452, 475, 500):
                data = self.verify(row.start, row.period, i)
                self.assertEqual(tuple(data["state"]), row.cap+row.tile)
                self.assertEqual(data["inside"]-data["left"], row.cuts[-1])
                self.assertEqual(bool(data["prior_mismatch"]), row.start > 0)

    def test_full_certificate(self):
        data = self.verify(5376, 64, 246317)
        self.assertEqual(data, json.loads((HERE / "results/erasure-window.json").read_text()))
        self.assertEqual((data["merge"], data["prior_mismatch"]), (246317, 246168))
        self.assertEqual((data["left"], data["inside"], data["right"]), (4100, 4100, 4164))
        x = data["state"]
        self.assertTrue(is_catalan(x[:-64]) and is_catalan(x[-64:]))
        self.assertNotEqual(x[-64], x[-32])

    def test_bad_arguments(self):
        for args in [(-1, 2, 0), (0, 0, 0), (0, 13, -1), (1000000, 1, 2)]:
            with self.assertRaises(subprocess.CalledProcessError):
                self.verify(*args)
