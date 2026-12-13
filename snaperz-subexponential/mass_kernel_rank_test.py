from collections import Counter
from unittest import TestCase

from mass_kernel_debit import DebitWall
from mass_kernel_rank import charges, sample_rows
from rank_cover import step
from test_rank_merge import endpoints, normalize


class RankTest(TestCase):
    def test_charges(self):
        for n in range(2, 19):
            _, rows = endpoints(n)
            table = DebitWall()
            table.count(n)
            actual = set()
            for block, y in charges(n):
                actual.add(block.digits)
                self.assertIn(y, rows[len(y)])
            self.assertEqual(actual, {x for x, k in table.choice.items() if k is None})

    def test_every_contact_interval(self):
        for n in range(2, 20):
            table = DebitWall()
            count = table.count(n)
            factors = set()
            for row in sample_rows(n, table):
                self.assertLessEqual(sum(row), n)
                y = tuple(i for i, size in enumerate(row) for _ in range(size))
                for l in range(len(y)-1):
                    for r in range(l+2, len(y)+1):
                        factors.add(normalize(y[l:r]))
            x = (0,)*n
            contact = [0]*n
            hit = Counter()
            for tick in range(1, count.period+1):
                x = step(x)
                for k in range(1, n):
                    if x[k]-x[k-1] <= 1:
                        contact[k] = tick
                for l in range(n-1):
                    last = tick
                    for r in range(l+1, n):
                        last = min(last, contact[r])
                        if normalize(x[l:r+1]) in factors:
                            hit[l, r] = tick
                        self.assertGreaterEqual(hit[l, r], last)
