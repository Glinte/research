import unittest

from peak_gap_terminal import Thresholds, count as original, reverse
from terminal_recursion_boundary import Folded
from terminal_recursion_path import boundary, count
from test_terminal_recursion import vertices


class BoundaryTests(unittest.TestCase):
    def test_reflected_return(self):
        table = Thresholds(None)
        folded = Folded(None)
        for total in range(8):
            for j in range(total+1):
                s = total-j
                for x in vertices(j, s):
                    y, d = boundary(reverse(x, s), s, table)
                    self.assertEqual(folded.bound(x, s), (y, d))
                    self.assertEqual(folded.bound(y, s), (x, d))
                    for h in (1, 2):
                        self.assertEqual(folded.hit(x, s, h), table.hit(x, s, h))

    def test_packed(self):
        table = Thresholds(None)
        folded = Folded(None)
        for n in range(2, 31):
            self.assertEqual(count(n, folded), original(n, table))
        self.assertEqual(count(25, Folded()), original(25, table))

    def test_validation(self):
        for x, s in (((), -1), ((2,), 0)):
            with self.assertRaises(ValueError):
                Folded().bound(x, s)
            with self.assertRaises(ValueError):
                Folded().hit(x, s, 2)
        with self.assertRaises(ValueError):
            Folded().hit((), 0, 3)


if __name__ == "__main__":
    unittest.main()
