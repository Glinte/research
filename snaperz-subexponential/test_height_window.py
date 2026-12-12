import shutil
import subprocess
import tempfile
import unittest
from itertools import product
from pathlib import Path

from height_rows import branch, lifts, saturated
from height_window import complementary, cycles, graphs


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tables = list(graphs())

    def test_complementary(self):
        self.assertEqual(len(self.tables), 31)
        hit = {}
        for (g, *_), graph in self.tables:
            c = cycles(complementary(graph))
            self.assertEqual(c, cycles(complementary(graph, 4)))
            if c:
                hit[g] = c
        self.assertEqual(hit, {2: ('01',), 5: ('0011',), 7: ('01',), 25: ('000111',)})

    def test_periodic_words(self):
        for m in range(1, 9):
            for word in product((0, 1), repeat=m):
                first = tuple(a for x in word for a in (2*x, 1))
                level = set() if all(word) else {first}
                for (g, *_), graph in self.tables:
                    self.assertEqual(any(map(saturated, level)), graph.supports(word), (g, word))
                    level = {c for a in level for b in lifts(a) for c in lifts(b)}

    def test_step_after_split(self):
        for choices in (0, 1):
            rows = list(branch(630, choices))
            for s, b in enumerate(rows[:628]):
                if not s or not saturated(b):
                    continue
                x = rows[s+1]
                self.assertEqual(x[1::2], x[2::2]+x[:1])
                y = rows[s+2]
                self.assertEqual(y[1::2], (1,)*(len(y)//2))
                self.assertEqual(y[2::2]+y[:1], tuple(2*z for z in x[1::2]))
                if b.count(0) % 2:
                    d = len(b)
                    self.assertEqual(x[d:], tuple(1-a for a in x[:d]))

    @unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
    def test_regenerate(self):
        src = Path(__file__).with_name("height_window.cpp")
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp)/"height-window"
            subprocess.run(["g++", "-std=c++17", "-O2", str(src), "-o", str(exe)], check=True)
            data = subprocess.check_output([exe, "14"])
            self.assertTrue((src.parent/"results"/"height-window.txt").read_bytes().startswith(data))
