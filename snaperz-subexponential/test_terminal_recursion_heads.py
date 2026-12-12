import unittest

from peak_gap_terminal import count as original
from terminal_recursion_growth import tree
from terminal_recursion_heads import Heads


class HeadTests(unittest.TestCase):
    def test_queries(self):
        full = tree(2)
        labels = [()]
        oracle = Heads()
        for r in range(2, 12):
            c = full.growth()
            new = []
            self.assertEqual(oracle.packed_leaf(r), labels[-1])
            for i, leaf in enumerate(labels):
                self.assertEqual(oracle.run(leaf), c.runs[i])
                self.assertEqual(oracle.height(leaf), c.heights[i])
                self.assertEqual(oracle.stays(leaf), c.stays[i])
                self.assertEqual(oracle.slot(*oracle.locate(leaf)), leaf)
                self.assertEqual(oracle.successor(leaf), labels[full.successor[i]])
                self.assertEqual(oracle.previous(oracle.successor(leaf)), leaf)
                self.assertEqual(oracle.match(leaf), labels[c.match[i]])
                self.assertEqual(oracle.unmatch(leaf)[1], c.duration[i])
                self.assertEqual(oracle.unmatch(oracle.match(leaf))[0], leaf)
                for head in (0, 1):
                    (j, b), cost, visits = c.advance(i, head)
                    self.assertEqual(oracle.advance(leaf, head), (labels[j], b))
                    self.assertEqual(oracle.retreat(labels[j], b), (leaf, head))
                    self.assertEqual(oracle.cost(leaf, head), cost)
                    self.assertEqual(oracle.visits(leaf, head), visits)
                    end, a, v = oracle.jump(leaf, head)
                    while (labels[j], b) != end:
                        (j, b), t, w = c.advance(j, b)
                        cost += t
                        visits += w
                    self.assertEqual((a, v), (cost, visits))
                new.extend(leaf+(a,) for a in range(c.stays[i]+2))
            labels = new
            full = c.grow()

    def test_packed(self):
        oracle = Heads()
        for n in range(2, 31):
            c = original(n)
            self.assertEqual(oracle.count(n), (c.period, c.visits))

    def test_validation(self):
        for n in (0, 1, 4.0):
            with self.assertRaises(ValueError):
                Heads().packed_leaf(n)
            with self.assertRaises(ValueError):
                Heads().count(n)


if __name__ == "__main__":
    unittest.main()
