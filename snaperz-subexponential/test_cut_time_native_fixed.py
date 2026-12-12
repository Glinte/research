import unittest

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from cut_time_native_fixed import NativeFixed
from cut_time_pair_path import Boundary, reflect
from local_score_obstruction import sector
from snaperz import sweep
from test_cut_time_releases import lap, native


class NativeFixedTests(unittest.TestCase):
    def test_exact_sets(self):
        table = NativeFixed(6)
        for q in range(1, 7):
            rows = list(native(2*q))
            for phase, action in ((1, lambda x: sweep(retiming_word(x))),
                                  (-1, lambda x: inverse_sweep(retiming_word(x))),
                                  (1-2*q, reflect)):
                for s in (0, 1):
                    expected = {x for x in rows if sector(x) == s and action(x) == x}
                    n = table.count(s, q, phase)
                    actual = [table.unrank(s, q, i, phase) for i in range(n)]
                    self.assertEqual(len(expected), n)
                    self.assertEqual(expected, set(actual))
                    self.assertEqual([table.rank(x, phase) for x in actual], list(range(n)))

    def test_cycles_and_crossings(self):
        table = NativeFixed(6)
        for q in range(1, 7):
            seen = set()
            reversible = crossings = 0
            for x in native(2*q):
                if x not in seen:
                    rows = lap(x)
                    seen.update(rows)
                    reversible += retiming_word(x) in rows
                if q > 1:
                    u = Boundary.read(x, 2)
                    if u is not None:
                        crossings += u.crossed() == u
            self.assertEqual(table.reversible_cycles(q), reversible)
            if q > 1:
                self.assertEqual(table.crossing_count(q), crossings)

    def test_large_indices(self):
        table = NativeFixed(64)
        for s in (0, 1):
            n = table.count(s, 64)
            self.assertEqual(n, table.count(s, 64, 10**400+1))
            self.assertEqual(0, table.count(s, 64, 0))
            for i in (0, n//3, n//2, n-1):
                x = table.unrank(s, 64, i)
                self.assertEqual(sector(x), s)
                self.assertEqual(table.rank(x), i)

    def test_reject(self):
        table = NativeFixed(3)
        with self.assertRaises(ValueError):
            table.unrank(0, 1, 1)
        with self.assertRaises(ValueError):
            table.rank((1, 1, 1, 1))
        with self.assertRaises(ValueError):
            table.rank((1, 2, 1, 0))


if __name__ == "__main__":
    unittest.main()
