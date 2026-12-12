from collections import Counter
from itertools import product
import unittest

from clock_lift_differences import BLOCKS, construct, valuation, verify_blocks
from orbit_lift_flow import flow


class ClockLiftDifferencesTests(unittest.TestCase):
    def test_loops_and_identities(self):
        self.assertTrue(verify_blocks())
        self.assertTrue(all(len(x) == 32 for pair in BLOCKS for x in pair))
        for side in (0, 1):
            combined = tuple(sum(map(int, bits)) % 2 for bits in zip(
                *(pair[side] for pair in BLOCKS)))
            self.assertEqual([i for i, x in enumerate(combined) if x],
                             [7, 8, 9] if not side else [])
        self.assertEqual(valuation(tuple(int(a)^int(b)
                                         for a, b in zip(BLOCKS[0][1], BLOCKS[1][1]))), 4)

    def test_order_by_direct_differences(self):
        for r in (1, 2, 4, 8):
            for word in product((0, 1), repeat=r):
                x = word
                k = 0
                while any(x):
                    x = tuple(a^b for a, b in zip(x, x[1:]+x[:1]))
                    k += 1
                self.assertEqual(valuation(word), r-k)

    def test_all_masks(self):
        for r in (2, 4):
            counts = Counter()
            for word in product((0, 1), repeat=2*r):
                c, d = word[:r], word[r:]
                e, f = construct(c, d)
                row = tuple((1-x, x) for x in e)
                for t in range(1, 15):
                    row = flow(row)
                    self.assertEqual(all(a+b == 1 for a, b in row), t == 14)
                self.assertEqual(tuple(b for a, b in row), f)
                self.assertEqual(valuation(f), 32*r-28)
                j = valuation(tuple(1^a^b for a, b in zip(c, d)))
                if j < r-1:
                    counts[j] += 1
                    self.assertEqual(valuation(e), 32*j)
            self.assertEqual(counts, {j: 1 << (2*r-j-1) for j in range(r-1)})

    def test_longer_rows(self):
        for r in (8, 16, 128):
            c = tuple(i%2 for i in range(r))
            d = tuple(1^x^(i < 2) for i, x in enumerate(c))
            e, f = construct(c, d)
            self.assertEqual((valuation(e), valuation(f)), (32, 32*r-28))

    def test_validation(self):
        for a, b in (((), ()), ((1,), (1,)), ((0, 1), (2, 1)), ((0, 1), (1,)*4)):
            with self.assertRaises(ValueError):
                construct(a, b)


if __name__ == "__main__":
    unittest.main()
