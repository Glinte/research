import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

from eroding_prefix import erase_step
from queue_cycles import cycles, drive, events
from ring_spatial_basin import compile_basin
from snaperz import states
from transposed_caps import is_catalan


HERE = Path(__file__).resolve().parent


class WindowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with TemporaryDirectory() as temp:
            exe = Path(temp)/"queue_windows"
            subprocess.run(["g++", "-std=c++17", "-Wall", "-Wextra", "-Werror",
                            "-O3", str(HERE/"queue_windows.cpp"), "-o", str(exe)], check=True)
            cls.data = json.loads(subprocess.check_output([exe]))
        cls.events = cls.data["events"][:-1]

    def test_complete_replay(self):
        self.assertEqual(self.data, json.loads((HERE/"results/queue-windows.json").read_text()))
        self.assertEqual(sum(d*c for d, c, _ in self.data["complete"]), 21252323)
        self.assertEqual(self.data["complete"][-1], [32, 663754, 336925])
        windows = [v for v in self.events if v["d"] == 64]
        self.assertEqual([(v["t"], v["bound"]) for v in windows],
                         [(246317, 7878420), (142383, 4548340), (336991, 10775540)])
        old = json.loads((HERE/"results/erasure-window.json").read_text())
        self.assertEqual(windows[0]["word"], old["state"][-64:])
        self.assertTrue(all(is_catalan(v["word"]) for v in self.events))

    def test_independent_ring_basin(self):
        basin = compile_basin(16)
        for d, c, h in self.data["complete"][:-1]:
            levels = [v["depth"] for v in basin.records if v["period"] == d]
            self.assertEqual((len(levels), max(levels)), (c, h))

    def test_python_tree(self):
        small = [(v["t"], v["event"], tuple(v["word"])) for v in self.events
                 if v["t"] < 1000 and v["event"] != "merged"]
        self.assertEqual(small, [(t, kind, sum(q, ())) for t, kind, q in events((1,), 1000)])
        for v in self.events:
            t, d = v["t"], v["d"]
            if t > 1000 or v["event"] != "merged":
                continue
            self.assertTrue(any(q == ((),)*(d-1)+(tuple(v["word"]),)
                                for w, q in cycles((1,), t)))

    def test_tail_action(self):
        # A cyclic prefix suffices even for an arbitrary continuation.
        import random
        rng = random.Random(490)
        for t in (3, 9, 23, 475, 647):
            for c, q in cycles((1,), t):
                if q[-1] == () or q.count(()) != len(q)-1:
                    continue
                for j, prefix in enumerate(c):
                    rest = tuple(rng.randrange(2) for _ in range(60))
                    x = prefix+rest
                    for length in range(1, len(c)+2):
                        x = drive((1,), x)
                        wraps, pos = divmod(j+length, len(c))
                        self.assertEqual(x, c[pos]+drive(q[-1]*wraps, rest))

    def test_ordinary_suffix(self):
        for t in (3, 9, 23):
            (c, q), = cycles((1,), t)
            for x in states(4):
                z = x+(1,)*25
                record = []
                for _ in range(t):
                    y = erase_step(z)
                    record.append(len(z)-len(y))
                    z = y
                j = c.index(tuple(record))
                for k in range(50):
                    y = x+(1,)*(25+k)
                    for _ in range(t):
                        y = erase_step(y)
                    self.assertEqual(y, z+q[-1]*((j+k)//len(c)))
