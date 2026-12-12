import unittest
from itertools import product
from random import Random

from arithmetic_return_family import inverse_sweep
from frontier_divider import SLOT, advance, ages, certificate, lap, retreat, state
from snaperz import sweep
from two_cut import contacts


class DividerTest(unittest.TestCase):
    def test_blocks(self):
        self.assertEqual(certificate(), 11)

    def test_permutation_and_ages(self):
        for r in range(6):
            for z in product(range(4), repeat=r):
                x = advance(z)
                self.assertEqual(retreat(x), z)
                a, b = ages(z), ages(x)
                for j in range(r):
                    if not j or x[j-1] == 3:
                        self.assertEqual((a[j], b[j]), (0, 0))
                    else:
                        self.assertEqual(b[j], (a[j]+1) % 3)

    def test_literal_increments(self):
        rng = Random(933)
        for r in (0, 1, 2, 4, 8, 41):
            for _ in range(4):
                z = tuple(rng.randrange(4) for _ in range(r))
                x = state(z)
                for t in range(SLOT):
                    self.assertEqual(x, state(z, t))
                    x = inverse_sweep(x)
                self.assertEqual(x, state(advance(z)))

    def test_literal_laps(self):
        for z in [(), (2,), (1, 3), (0, 1, 0, 2), (1, 0, 2, 0, 3, 3, 1)]:
            first = x = state(z)
            seen = set()
            count = mask = 0
            for _ in range(lap(z).period):
                self.assertNotIn(x, seen)
                seen.add(x)
                count += x[-1]
                mask |= contacts(x)
                x = sweep(x)
            self.assertEqual(x, first)
            self.assertEqual(count, lap(z).visits)
            self.assertEqual(mask, (1 << (len(x)+1))-1)

    def test_errors(self):
        with self.assertRaises(ValueError):
            state((4,))
        with self.assertRaises(ValueError):
            state((0, 1), SLOT)
        with self.assertRaises(ValueError):
            lap((-1,))


if __name__ == "__main__":
    unittest.main()
