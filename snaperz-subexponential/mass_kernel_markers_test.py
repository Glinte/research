import unittest
from itertools import product

from height_rows import back, branch, saturated, window
from mass_kernel_markers import choices, lower


class PairedMarkerTests(unittest.TestCase):
    def test_return_windows(self):
        gaps = set()
        for d in range(2, 9):
            for y in product(range(2), repeat=d):
                b = tuple(v for v in y for _ in range(2))
                b = b[-1:]+b[:-1]
                for gap in range(1, 41):
                    if min(b) == max(b):
                        break
                    b = back(b)
                    if min(b) == 0 and max(b) == 1 and gap % 2 == 0:
                        z = window(y, 0, d+gap-2)
                        self.assertEqual(lower(z, gap), b[1::2])
                        gaps.add(gap)
        self.assertTrue({4, 6, 8, 10, 14} <= gaps)

    def test_single_zero_proof(self):
        # A true zero is always computed. A one can follow from failure
        # to compute a value by the end of the truncated cone.
        upper = (0, 0, 1, 1)
        self.assertEqual(lower(upper[:3], 4), (0,))
        self.assertEqual(lower(upper[1:], 4), (1,))

    def test_multi_gap(self):
        for flags in range(2):
            rows = list(branch(470, flags))
            levels = [i for i in range(2, len(rows)) if saturated(rows[i-1])]
            gaps = [b-a for a, b in zip(levels, levels[1:])]
            top = rows[levels[-1]][1::2]
            length = 1+sum(g-2 for g in gaps)
            for i in range(len(top)):
                expected = tuple(rows[j][(2*i+1) % len(rows[j])] for j in levels)
                self.assertEqual(choices(window(top, i, length), gaps), expected)

    def test_reject(self):
        for gap in (1, 2, 3, 5, 6):
            with self.assertRaises(ValueError):
                lower((0, 1, 1), gap)


if __name__ == "__main__":
    unittest.main()
