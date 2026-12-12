import unittest

from all_one_projection import Loss, certificate, direct_extension, loss
from snaperz import height, reference_count, sweep


def literal(m, k):
    """Compare every retained coordinate directly until the first mismatch."""
    x = (1,)*(m+k)
    u = (1,)*m
    guard = joined = None
    for t in range(1, 920):
        x = sweep(x)
        u = sweep(u)
        if guard is None and sum(x[:m-1]) > m-1 and sum(x[:m]) > m:
            guard = t
            joined = x[m-2]-2
        # The projection matches iff the positions before the isolated
        # last pile agree and the shared pile has enough particles.
        r = m-height(u)
        if x[:r] != u[:r] or x[r] < u[r]:
            return Loss(guard, t, joined, r-1)
    raise AssertionError("projection did not fail")


class AllOneTests(unittest.TestCase):
    def test_domain(self):
        for m, k in [(1, 3), (2, 0), (2, False), (2.5, 3)]:
            with self.assertRaises(ValueError):
                loss(m, k)

    def test_certificate(self):
        self.assertTrue(certificate())

    def test_representatives_and_large_tails(self):
        for m in (*range(2, 18), *range(32, 64), 97, 112, 145, 161, 192, 257):
            for k in (*range(1, 18), 54):
                self.assertEqual(loss(m, k), literal(m, k), (m, k))

    def test_extrema(self):
        rows = {(m, k): loss(m, k)
                for m in (*range(2, 18), *range(32, 64)) for k in range(1, 17)}
        self.assertEqual(max(r.clock for r in rows.values()), 919)
        self.assertEqual({pair for pair, r in rows.items() if r.clock == 919},
                         {(17, k) for k in (2, 4, 6, 10, 14)})
        self.assertEqual(loss(32*10**100+1, 14), Loss(498, 506, 3, 32*10**100-8))
        self.assertEqual(loss(32*10**100, 10**100), Loss(437, 444, 2, 32*10**100-8))

    def test_direct_extensions(self):
        expected = {2: [1, 2], 3: [1], 4: [1, 2], 5: [1, 2],
                    8: [1, 2, 4], 9: [1, 2, 3], 16: [1, 2, 4], 17: [1, 2, 3]}
        actual = {}
        for m in (*range(2, 18), *range(32, 64)):
            for k in range(1, 17):
                result = direct_extension(m, k)
                if result is not None:
                    actual.setdefault(m, []).append(k)
                    self.assertEqual(result, reference_count(m+k))
        self.assertEqual(actual, expected)
