import shutil
import subprocess
import tempfile
import unittest
from itertools import product
from pathlib import Path

from cyclic_fuss import binary_return
from height_rows import branch, lifts, saturated
from height_window import complementary, cycles, extra_graphs, graphs
from mass_kernel_saturation import _cyclic


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tables = list(graphs())
        cls.extra = list(extra_graphs())

    def test_complementary(self):
        self.assertEqual(len(self.tables), 31)
        hit = {}
        for (g, *_), graph in self.tables:
            c = cycles(complementary(graph))
            self.assertEqual(c, cycles(complementary(graph, 4)))
            if c:
                hit[g] = c
        self.assertEqual(hit, {2: ('01',), 5: ('0011',), 7: ('01',), 25: ('000111',)})

    def test_extra(self):
        self.assertEqual([info[0] for info, _ in self.extra], list(range(32, 53)))
        for (g, *_), graph in self.extra:
            c = cycles(complementary(graph))
            self.assertEqual(c, cycles(complementary(graph, 6)))
            self.assertEqual(c, ('00001111',) if g == 32 else (), g)
        word = tuple(map(int, "00001111"))
        for s in ("01000100", "10111011", "10111011"):
            word, duration = binary_return(word, 2)
            self.assertEqual((word, duration), (tuple(map(int, s)), 7))

    def test_periodic_words(self):
        for m in range(1, 9):
            for word in product((0, 1), repeat=m):
                first = tuple(a for x in word for a in (2*x, 1))
                level = set() if all(word) else {first}
                tables = self.tables+self.extra if m <= 5 else self.tables
                for (g, *_), graph in tables:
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
            down = Path(tmp)/"down.txt"
            down.write_bytes(subprocess.check_output([exe, "--down", "1", "18"]))
            tables = list(graphs(down))
            self.assertEqual(len(tables), 18)
            for (info, x), (old, y) in zip(tables, self.tables):
                self.assertEqual(info[0], old[0])
                self.check_equal_paths(x, y)

    def check_equal_paths(self, x, y):
        # Inside components every finite word extends to a periodic word.
        pair = tuple(map(_cyclic, (x, y)))
        queue = [tuple(frozenset(i for i, t in enumerate(g.label) if t == b)
                       for g in pair) for b in (0, 1)]
        seen = set()
        for state in queue:
            if state in seen:
                continue
            seen.add(state)
            self.assertEqual(bool(state[0]), bool(state[1]))
            for b in (0, 1):
                queue.append(tuple(frozenset(j for i in v for j in g.edges[i]
                                             if g.label[j] == b)
                                   for g, v in zip(pair, state)))
