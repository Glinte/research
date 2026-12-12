import shutil
import subprocess
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from particle_arch import graphs
from period26_code import Program
from period26_inventory import Inventory, intervals, within


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class InventoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as td:
            exe = Path(td)/"arch"
            subprocess.run(["g++", "-std=c++17", "-O3",
                            Path(__file__).with_name("particle_arch.cpp"),
                            "-o", exe], check=True)
            cls.graph, = graphs(exe, [26])
        cls.inv = Inventory.build(cls.graph)

    def test_loops(self):
        cycles = list(self.inv.loops())
        self.assertEqual(sorted((len(s), k) for s, k in cycles),
                         [(24, 77), (24, 90), (46, 166),
                          (47, 166), (47, 167), (52, 208)])
        disjoint = [(a, b) for s, a in cycles for t, b in cycles
                    if a < b and s.isdisjoint(t)]
        self.assertEqual(disjoint, [(77, 90)])

    def test_proper_divisors(self):
        # The only terminal profiles with more than one completion phase
        # are the five shorter-period profiles, reached before width 8.
        inv = self.inv
        for i in inv.terminal:
            f = inv.profiles[i]
            self.assertEqual(set(f), set(range(-25, 1)))
            self.assertEqual(len({(t+v) % 26 for t, v in enumerate(f)}), 1)
        self.assertEqual(len(inv.terminal), 48)
        old = {i for i, w in enumerate(self.graph.words)
               if "J" not in w and i not in inv.terminal}
        self.assertEqual(len(old), 5)
        pred = [set() for _ in inv.rows]
        for i, row in enumerate(inv.rows):
            for j, _ in row:
                pred[j].add(i)
        active = set(old)
        queue = list(old)
        for k in queue:
            for i in pred[k] - active:
                active.add(i)
                queue.append(i)
        counts = []
        layer = {0: 1}
        for _ in range(7):
            counts.append(sum(v for i, v in layer.items() if i in old))
            following = Counter()
            for i, v in layer.items():
                for j, _ in inv.rows[i]:
                    if j in active:
                        following[j] += v
            layer = following
        self.assertFalse(layer)
        self.assertEqual(counts, [1, 2, 0, 0, 13, 13, 13])

    def test_intervals(self):
        self.inv.check_recurrence()
        self.assertEqual(intervals(563), ((1774, 2223), (2236, 2261)))
        self.assertEqual(intervals(118), ((353, 465),))
        with self.assertRaises(ValueError):
            intervals(117)
        values = [v for _, v in self.inv.layers(117)]
        self.assertEqual(max(i for i, v in enumerate(values, 1) if not v), 71)
        self.assertEqual(values[-1], within(354, 422) | within(426, 452))
        self.assertEqual((values[-1].bit_length(), (values[-1] & -values[-1]).bit_length()),
                         (453, 355))

    def test_maximum_counts(self):
        counts = self.graph.counts(300)
        coded = {q.width: 52+q.weight for msg in ("", "a", "0", "b", "c0ac", "1a0bac")
                 for q in [Program.literal(msg)]}
        for n, result in enumerate(self.inv.maximum_counts(300), 1):
            self.assertEqual(sum(result.values())*26, counts[n] if n > 7 else 0)
            if n in coded:
                self.assertGreater(result[coded[n]], 0)


if __name__ == "__main__":
    unittest.main()
