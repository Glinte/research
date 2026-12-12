import unittest
from fractions import Fraction
from itertools import accumulate, combinations

from clock_window import TRADES, augmented_rank, best_clock, boolean_search
from pair_marginal_obstruction import histogram_residual, initial_history


class WindowTests(unittest.TestCase):
    def test_histograms(self):
        for n in (16, 33, 50):
            data = [tuple(zip(x, accumulate(x, initial=0))) for x in initial_history(n)]
            for plus, minus in TRADES:
                charge = [(t, 1) for t in plus]+[(t, -1) for t in minus]
                for ij in combinations(range(n), 2):
                    self.assertFalse(histogram_residual(data, charge, ij, parity=True))

    def test_optimum(self):
        self.assertEqual(best_clock(), Fraction(2185805369232, 11198878543))

    def test_rank(self):
        for r in range(16):
            self.assertEqual(augmented_rank(r), 430 if r <= 2 else 436)

    def test_rigidity(self):
        self.assertEqual(boolean_search(True), (6, None))
        self.assertEqual(boolean_search(False), (18, None))


if __name__ == "__main__":
    unittest.main()
