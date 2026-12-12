import unittest
from itertools import product

from erasure_bulk import bulks, paired_necklaces
from ring_dynamics import ring_inverse
from ring_spatial_basin import primitive_word
from snaperz import sweep
from transposed_caps import canonical_lassos, is_catalan


def expand(row, n):
    head, tile, j, tail = row.endpoint(n)
    return head+tile*j+tail


class BulkTests(unittest.TestCase):
    def test_minimal_records(self):
        words = [(1,)*i for i in range(129)]
        records = [0]*len(words)
        for t, row in enumerate(bulks(520)):
            seen = {}
            for n, trace in enumerate(records):
                if trace in seen:
                    break
                seen[trace] = n
            self.assertEqual((seen[trace], n-seen[trace]), (row.start, row.period))
            self.assertEqual([expand(row, j) for j in range(row.start, len(words))],
                             words[row.start:])
            for j, x in enumerate(words):
                y = sweep(x)
                bit = y[-1] if y else 0
                words[j] = y[:-1] if bit else y
                records[j] = 2*records[j]+bit

    def test_lassos(self):
        changes = []
        prev = None
        for t, (row, lasso) in enumerate(zip(bulks(5000), canonical_lassos(5000))):
            self.assertEqual(row.period, lasso.rho)
            self.assertEqual(primitive_word(row.tile), row.tile)
            self.assertTrue(is_catalan(row.tile) and is_catalan(row.cap))
            self.assertEqual(len(row.cuts), row.period)
            self.assertEqual(row.cuts[0], 0)
            self.assertEqual(tuple(sorted(row.cuts)), row.cuts)
            self.assertLessEqual(row.cuts[-1], row.period)
            if prev:
                if prev.period != row.period or prev.start != row.start:
                    changes.append((t, row.start, row.period))
                ancestor = ring_inverse(row.tile)
                rotated = prev.tile*(row.period//prev.period)
                self.assertIn(ancestor, [rotated[i:]+rotated[:i]
                                         for i in range(prev.period)])
            self.assertLess(t, paired_necklaces(row.period))
            prev = row
        self.assertEqual(changes, [(1, 0, 2), (2, 0, 4), (6, 0, 8), (16, 0, 16),
                                   (436, 16, 16), (444, 32, 16), (452, 32, 32),
                                   (1872, 64, 32), (4864, 96, 32), (4888, 128, 32)])

    def test_necklace_bound(self):
        for m in (1, 2, 4):
            orbits = set()
            for word in product(range(m+1), repeat=2*m):
                if sum(word) == m:
                    orbits.add(min(word[2*i:]+word[:2*i] for i in range(m)))
            self.assertEqual(len(orbits), paired_necklaces(2*m))

    def test_endpoints(self):
        row = list(bulks(475))[-1]
        h, v, j, z = row.endpoint(10**100+27)
        self.assertEqual((len(h), len(v), j, z), (24, 32, 10**100//32-1, ()))
        with self.assertRaises(ValueError):
            row.endpoint(31)
        with self.assertRaises(ValueError):
            list(bulks(-1))
        with self.assertRaises(ValueError):
            paired_necklaces(6)
