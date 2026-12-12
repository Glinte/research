import unittest

from peak_gap_code import encode, extend
from peak_gap_terminal import Thresholds, lift, reverse, slack
from reflection_bridge import contact_reflection_diagonal
from snaperz import states
from terminal_recursion import exact_slack, marker, marker_direct, marker_product


def vertices(j, s):
    for x in states(j+s+1):
        if x[j] and not any(x[j+1:]) and encode(x[:j]) is not None:
            yield x[:j]


class MarkerTests(unittest.TestCase):
    def test_reflection(self):
        table = Thresholds(None)
        for total in range(8):
            for j in range(total+1):
                s = total-j
                for u in vertices(j, s):
                    padded = lift(u, s)+(0,)*s
                    self.assertEqual(reverse(u, s), contact_reflection_diagonal(padded)[:j])
                    self.assertEqual(reverse(lift(u, s), s), extend(reverse(u, s), 1))
                    expected = ((reverse(u, s-1), 1) if slack(u) < s
                                else exact_slack(u, table))
                    self.assertEqual(table.edge(u, s, 1), expected)

    def test_contraction(self):
        table = Thresholds(None)
        for total in range(8):
            for j in range(total+1):
                s = total-j
                for u in vertices(j, s):
                    w, t = marker_direct(u, s)
                    self.assertEqual(marker_product(u, s, table), (w, t))
                    self.assertEqual(marker(u, s, table), (w, t))
                    self.assertEqual(marker(reverse(w, s), s, table), (reverse(u, s), t))

    def test_validation(self):
        for method in (marker_direct, marker_product, marker):
            with self.assertRaises(ValueError):
                method((2,), 0)


if __name__ == "__main__":
    unittest.main()
