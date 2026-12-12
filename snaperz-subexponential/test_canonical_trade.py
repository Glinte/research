import unittest
from collections import Counter
from itertools import combinations

from canonical_trade import certificate, cycle, removed, sections
from snaperz import sweep


class CanonicalTradeTests(unittest.TestCase):
    def test_exact(self):
        self.assertEqual(certificate(), 5644)

    def test_full_sets(self):
        data = cycle()
        skip = removed()
        before = [x for t, x in enumerate(data) if t not in skip]
        after = [sweep(x) for x in before]
        self.assertNotEqual(set(before), set(after))
        self.assertEqual(sum(row[-1] for row in before), 78)
        for i, j in combinations(range(3), 2):
            def counts(records, i=i, j=j):
                return Counter((y[i], y[j]) for y in map(sections, records))
            self.assertEqual(counts(before), counts(after))


if __name__ == "__main__":
    unittest.main()
