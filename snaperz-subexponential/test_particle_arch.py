import itertools
import shutil
import subprocess
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from particle_arch import graphs, heights, rotate, successors
from particle_contact_transfer import Ledger, next_profiles, particle_graph


def as_profile(word):
    return heights(word), tuple({"D": 0, "J": 1}.get(c, -1) for c in word)


class ArchTests(unittest.TestCase):
    def test_exact_choices(self):
        for p in range(1, 8):
            for letters in itertools.product("FUDJ", repeat=p):
                if letters.count("U") != letters.count("D"):
                    continue
                w = "".join(letters)
                if heights(w)[0] != 1:
                    continue
                expected = next_profiles(as_profile(w), Ledger(10**7))
                self.assertEqual(Counter(expected),
                                 Counter(map(as_profile, successors(w))), w)

    def test_rotation(self):
        for w in ["FFUUJDD", "UUJDJDDU", "UDUD"]:
            for t in range(-10, 11):
                self.assertEqual(rotate(heights(w), t), heights(rotate(w, t)))


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class ThresholdTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name) / "arch"
        subprocess.run(["g++", "-std=c++17", "-O3",
                        Path(__file__).with_name("particle_arch.cpp"),
                        "-o", cls.exe], check=True)
        cls.gs = {g.p: g for g in graphs(cls.exe, range(1, 27))}

    def test_previous_transfer(self):
        for p in range(1, 21):
            old, g = particle_graph(p), self.gs[p]
            self.assertEqual(len(old.rows), g.reachable)
            self.assertEqual(sum(m for row in old.rows for _, m in row), g.edges)
            self.assertEqual(old.counts(55), g.counts(55))

    def test_every_smaller_period(self):
        for p in range(1, 26):
            g = self.gs[p]
            self.assertEqual([(len(s), k) for s, k in g.cycles],
                             [(21, 21)] if p == 21 else [])
        g = self.gs[21]
        self.assertEqual((g.reachable, g.edges, len(g.words)), (48560, 72052, 156))
        self.assertEqual(max(g.counts(100)), 252)
        self.assertEqual(self.gs[13].counts(12), [1, 1, 0, 0, 0, 13, 13, 13] + [0]*5)

    def test_first_branch(self):
        g = self.gs[26]
        self.assertEqual((g.reachable, g.edges, len(g.words)), (599375, 863337, 259))
        (component, count), = g.cycles
        self.assertEqual((len(component), count), (86, 91))
        common = g.words.index("F"*18 + "UUUUDDDD")
        layer = Counter({common: 1})
        for d in range(1, 48):
            next_layer = Counter()
            for v, paths in layer.items():
                for j, _ in g.rows[v]:
                    next_layer[j] += paths
            layer = next_layer
            if d >= 46:
                self.assertEqual(layer[common], d - 45)
        self.assertEqual(g.counts(500)[::100], [1, 572, 81224, 8638032,
                                                670958210, 55926474474])

    def test_bad_period(self):
        for invalid in ["0", "33", "2x", ""]:
            with self.assertRaises(subprocess.CalledProcessError):
                subprocess.run([self.exe, invalid], check=True, capture_output=True)


if __name__ == "__main__":
    unittest.main()
