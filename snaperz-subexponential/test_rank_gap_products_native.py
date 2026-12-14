"""Cross-check the native queue scanner against the separate tape census."""

from collections import Counter
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from rank_gap_products import census, copies, outside
from rank_gap_tapes import scanned


@unittest.skipUnless(shutil.which("g++"), "needs g++")
class NativeProductTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        work = tempfile.TemporaryDirectory()
        cls.addClassCleanup(work.cleanup)
        cls.exe = Path(work.name)/"products"
        source = Path(__file__).with_name("rank_gap_products.cpp")
        subprocess.run(["g++", "-std=c++17", "-O3", source, "-o", cls.exe], check=True)

    def scan(self, *args):
        cmd = [self.exe, *map(str, args)]
        lines = subprocess.check_output(cmd, text=True).splitlines()
        return [tuple(map(int, line.split())) for line in lines[1:]]

    def test_tape_census(self):
        widths = [*range(2, 21), 25, 28, 29, 31]
        expected = {r: [] for r in (1, 2, 5)}
        for n in widths:
            layout, pieces = scanned(n)
            right = outside(layout, pieces)
            for r, rows in expected.items():
                pairs = dict(copies(layout, pieces, r))
                below = Counter(z for x, z in pairs)
                above = Counter(x for x, z in pairs)
                triples = sum(below[x] for x, z in pairs)
                quadruples = sum(below[x]*above[z] for x, z in pairs)
                proper = sum(right[z] > 0 for x, z in pairs)
                inner = [layout.span[x] for x, z in pairs if right[z] >= layout.span[z]**2]
                rows.append((n, layout.period, *census(layout, pieces, r), triples, quadruples,
                             0, 0, 0, proper, len(inner), max(inner, default=0)))
        self.assertEqual(self.scan(*widths), [row[:7] for row in expected[1]])
        for r, rows in expected.items():
            self.assertEqual(self.scan("--witness", "--cube", "--exterior", "--repeats",
                                       r, *widths), rows)

    def test_square_witnesses(self):
        self.assertEqual(self.scan("--witness", "--cube", "--exterior", 54, 58), [
            (54, 5194040, 1342, 4, 9416, 588, 6, 404, 0, 0, 0, 0, 836, 0, 0,
             428, 16, 30, 42, 54, 2352970, 2354858, 2838314, 2840202),
            (58, 7763970, 3931, 16, 108102, 4504, 16, 355, 122, 0, 0, 0, 1623, 0, 0,
             511, 24, 34, 44, 58, 670336, 764776, 1491652, 1586092),
        ])

    def test_exterior_threshold(self):
        # Abstract path counts, without claiming physical realizability.
        # The ancestor two levels above the square supplies the large score.
        code = """
        #define main census_main
        #include "rank_gap_products.cpp"
        #undef main
        #include <cassert>
        int main() {
            Graph g(2, 1, true);
            g.nodes = {
                {24,0,1,16,{}},
                {24,2,1,18,{0}}, {24,3,25,18,{0}},
                {48,1,1,20,{1,2}},
                {48,2,1,22,{3}}, {48,4,49,22,{3}},
                {96,1,1,24,{4,5}},
                {96,0,1,26,{6}}, {9120,0,97,26,{}},
                {9216,0,1,64,{7,8}}
            };
            Census full(g,1,true,true);
            assert(full.squares == 1 && full.extended == 1 && full.inner_span == 48);
            g.nodes.back().clock = 9215;
            Census one(g,1,true,true);
            assert(one.squares == 1 && !one.extended && one.inner_span == 24);
            g.nodes.back().clock = 1;
            Census none(g,1,true,true);
            assert(none.squares == 1 && !none.extended_pairs && !none.inner_span);
        }
        """
        check = self.exe.with_name("threshold")
        subprocess.run(["g++", "-std=c++17", "-I", Path(__file__).parent, "-x", "c++",
                        "-", "-o", check], text=True, input=code, check=True)
        subprocess.run([check], check=True)
