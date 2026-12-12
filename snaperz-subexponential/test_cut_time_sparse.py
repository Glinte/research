import unittest
from itertools import product

from cut_time_peaks import extend, rho
from cut_time_sparse import Counts, count, follow
from queue_cycles import drive
from reverse_erasure import dual
from snaperz import states
from tail_clock import collapse, long_family


class SparseTests(unittest.TestCase):
    def test_literal_long_tails(self):
        for m in range(10):
            results = [[0] * 3 for _ in range(5)]
            for u in states(m):
                f = long_family(u, 4)
                if f is None:
                    continue
                q = collapse(u, f.threshold).gaps
                self.assertEqual(extend((), q), u)
                self.assertEqual(follow((0,) * f.s, q), ())
                row = results[f.s]
                row[0] += 1
                if f.surplus == 0:
                    row[1] += 1
                    if dual(f.cross) == u + (1,) * f.s:
                        row[2] += 1
            for s, row in enumerate(results):
                self.assertEqual(count(m, s), Counts(*row))

    def test_binary_width(self):
        self.assertEqual(count(10**100, 1), Counts(*([5 * 10**99] * 3)))
        self.assertEqual(count(10**60, 2), Counts(*([10**120 // 8] * 3)))
        self.assertEqual(
            count(10**9, 3),
            Counts(20833333364583333375000000, 20833333239583333375000000,
                   20833333239583333275000000),
        )
        self.assertEqual(count(20, 5), Counts(1222, 461, 429))

    def test_small_packets(self):
        x = (0, 0)
        for expected in [(1, 0), (0, 1), (1, 1), (0, 0)]:
            x = drive((1,), x)
            self.assertEqual(x, expected)
        for x in product((0, 1), repeat=2):
            valid = [q for q in states(2) if follow(x, q) is not None]
            self.assertEqual(len(valid), x[0])
        for q in states(2):
            self.assertEqual(rho(q), q)
            self.assertNotEqual(rho(q, 0), q)
        pairs = set()
        for d in range(5):
            for q in states(3):
                self.assertEqual(rho(q, d), rho(q, d + 5))
                p = rho(q, d)
                if p == q:
                    continue
                for x in product((0, 1), repeat=4):
                    y, z = follow(x, q + (0,)), follow(x, p + (0,))
                    if y is not None and z is not None:
                        pairs.add((d, q, p, x))
                        self.assertNotEqual(y[0], z[0])
        a, b = (2, 0, 1), (3, 0, 0)
        expected = {(1, q, p, (1, 1) + x)
                    for q, p in ((a, b), (b, a))
                    for x in product((0, 1), repeat=2)}
        self.assertEqual(pairs, expected)

    def test_invalid_args(self):
        for m, s in [(0, -1), (-1, 0), (2, None)]:
            with self.assertRaises(ValueError):
                count(m, s)


if __name__ == "__main__":
    unittest.main()
