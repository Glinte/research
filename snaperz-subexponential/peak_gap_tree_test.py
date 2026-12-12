"""Controls for the stopped tree, the reversal and the fibre recursion."""

from collections import Counter
import unittest

from mass_prefix import partial_sweep, root_closure
from peak_gap_graph import pile, reflect
from peak_gap_release import gap, last
from peak_gap_tree import Component, reverse_stopped
from snaperz import reference_count, states, sweep


class TestTree(unittest.TestCase):
    def test_reverse(self):
        for n in range(1, 9):
            for x in states(n):
                y = reverse_stopped(x)
                self.assertEqual(y, reflect(partial_sweep(reflect(x))))
                self.assertEqual(partial_sweep(y), x if gap(x) != 1 else x[:last(x)-1] +
                                 (x[last(x)-1]+1,) + (0,)*(n-last(x)))

    def test_tree(self):
        table = Component.packed(1)
        rows = [(1,)]
        sizes = [0]
        for n in range(1, 10):
            self.assertEqual(table.width, n)
            self.assertEqual(set(rows), set(root_closure(n)["states"]))
            self.assertEqual(len(rows), len(set(rows)))
            indegree = Counter(table.stopped)
            sizes.append(len(rows))
            for i, x in enumerate(rows):
                self.assertEqual(table.site[i], last(x))
                self.assertEqual(rows[table.ordinary[i]], sweep(x))
                self.assertEqual(rows[table.stopped[i]], partial_sweep(x))
                if n >= 2:
                    self.assertEqual(indegree[i], 2 if gap(x) == 0 else 0 if gap(x) == 1 else 1)
            if n >= 2:
                self.assertGreaterEqual(len(rows), 2*sizes[-2]+sizes[-3]+2*sum(sizes[:-3]))
            if n < 9:
                rows = [pile(x, q) for x, b in zip(rows, table.top)
                        for q in range(last(x), b+2)]
                table = table.extend()

    def test_packed(self):
        table = Component.packed(1)
        for n in range(1, 13):
            p, v = table.packed_count()
            expected = reference_count(n)
            self.assertEqual(p, expected["period"])
            self.assertEqual(v % 2 if n > 1 else 0, expected["epsilon"])
            if n < 12:
                table = table.extend()


if __name__ == "__main__":
    unittest.main()
