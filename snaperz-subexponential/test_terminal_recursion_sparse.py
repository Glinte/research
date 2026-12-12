import unittest

from peak_gap_terminal import count as original
from terminal_recursion_dyck import tree
from terminal_recursion_sparse import E, S, Sparse


class SparseTests(unittest.TestCase):
    def test_all_queries(self):
        full = tree(2)
        labels = [()]
        sparse = Sparse()
        for r in range(2, 17, 2):
            c = full.growth()
            new = []
            for i, leaf in enumerate(labels):
                self.assertEqual(sparse.height(leaf), c.heights[i])
                self.assertEqual(sparse.run(leaf), c.runs[i])
                self.assertEqual(sparse.slot(*sparse.locate(leaf)), leaf)
                self.assertEqual(sparse.successor(leaf), labels[full.successor[i]])
                self.assertEqual(sparse.previous(sparse.successor(leaf)), leaf)
                self.assertEqual(sparse.match(leaf), labels[c.match[i]])
                self.assertEqual(sparse.half(leaf), c.half[i])
                self.assertEqual(sparse.unmatch(sparse.match(leaf))[0], leaf)
                self.assertEqual(sparse.advance(leaf), labels[c.advance(i)])
                self.assertEqual(sparse.retreat(sparse.advance(leaf)), leaf)
                new.extend(leaf+(a,) for a in [E, S]+list(range(c.half[i]-1, -1, -1)))
            labels = new
            full = c.grow()

    def test_packed(self):
        sparse = Sparse()
        for n in range(2, 35, 2):
            c = original(n)
            self.assertEqual(sparse.count(n), (c.period, c.visits))
        self.assertEqual(Sparse(50).count(18), (468, 218))

    def test_validation(self):
        for n in (0, 1, 3, 4.0):
            with self.assertRaises(ValueError):
                Sparse().count(n)


if __name__ == "__main__":
    unittest.main()
