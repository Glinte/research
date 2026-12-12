import unittest
from math import comb
from random import Random

from frontier_counter import advance
from ternary_jump import _times, jump, rank, unrank


class TernaryJumpTests(unittest.TestCase):
    def test_packed_translation(self):
        for d in range(1, 21):
            for m in range(40):
                u = sum((comb(m, k) % 2) << k for k in range(min(m+1, d)))
                self.assertEqual(_times(1, m, d), u)
                self.assertEqual(_times(3 & ((1 << d)-1), m, d),
                                 (u ^ (u << 1)) & ((1 << d)-1))

    def test_all_phases(self):
        for n in range(10):
            x = (0,)*n
            for t in range(3**n):
                self.assertEqual(unrank(n, t), x)
                self.assertEqual(rank(x), t)
                x = advance(x)

    def test_signed(self):
        rng = Random(2601)
        for n in [1, 4, 17, 200, 4096]:
            t = rng.randrange(-(3**n), 3**n)
            x = tuple(rng.randrange(3) for _ in range(n))
            self.assertEqual(jump(x, 1), advance(x))
            self.assertEqual(jump(advance(x), -1), x)
            self.assertEqual(jump(jump(x, t), -t), x)
            self.assertEqual(rank(unrank(n, t)), t % (3**n))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            rank([1, 3])
        with self.assertRaises(ValueError):
            unrank(-1, 0)


if __name__ == "__main__":
    unittest.main()
