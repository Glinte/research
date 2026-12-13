import unittest
from collections import defaultdict
from itertools import combinations_with_replacement, product

import fuss_sweep
import height_particles as hp
import height_rows as hr


class TestHeightParticles(unittest.TestCase):
    def test_inverse(self):
        for m in range(1, 6):
            for n in (2*m, 2*m+1, 2*m+2):
                rows = [hp.occupancy(n, p)
                        for p in combinations_with_replacement(range(n), m)]
                sources = defaultdict(list)
                for x in rows:
                    if x in ((1, 0)*m, (0, 1)*m):
                        with self.assertRaises(ValueError):
                            hp.sweep(x)
                        with self.assertRaises(ValueError):
                            hp.via_heights(x)
                        continue
                    y = hp.sweep(x)
                    sources[y].append(x)
                    self.assertEqual(y, hp.via_heights(x))
                for y in rows:
                    self.assertCountEqual(hp.inverses(y), sources[y])
                    if n > 2*m:
                        self.assertEqual(len(sources[y]), 1)
                        continue
                    a = hp.height(y)
                    self.assertEqual(hp.differences(a), tuple(2*v for v in y))
                    self.assertEqual(len(sources[y]),
                                     2*(1-a.count(0)%2) if hr.saturated(a) else 1)

    def test_odd_levels(self):
        for branch in range(2):
            cols = list(hr.branch(651, branch))
            for t in range(3, len(cols), 2):
                row = hp.differences(cols[t])
                self.assertTrue(all(v % 2 == 0 for v in row))
                row = tuple(v//2 for v in row)
                self.assertEqual(hp.height(row), cols[t])
                b = hr.back(hr.back(cols[t]))
                self.assertEqual(b, cols[t-2]*(len(row)//len(cols[t-2])))
                self.assertEqual(hp.height(hp.sweep(row)), b[-2:]+b[:-2])

    def test_open(self):
        for m in range(1, 8):
            for w in fuss_sweep.words(m, 2):
                y = fuss_sweep.sweep(w, 2)
                for n in (2*m, 2*m+1):
                    if n == 2*m and w[-1] == n-2:
                        continue
                    x = hp.occupancy(n, w)
                    self.assertEqual(hp.positions(hp.sweep(x)), y)
                    self.assertEqual(hp.positions(hp.via_heights(x)), y)
                    self.assertIn(x, hp.inverses(hp.occupancy(n, y)))

    def test_antiperiodic(self):
        for m in range(1, 9):
            targets = defaultdict(list)
            for half in product((0, 1), repeat=m):
                bits = half+tuple(1-b for b in half)
                row = hp.occupancy(4*m, (2*i-b for i, b in enumerate(bits)))
                y = hp.sweep(row)
                self.assertEqual(y[:2*m], y[2*m:])
                self.assertEqual(sum(v > 0 for v in y[:2*m]) % 2, 1)
                self.assertTrue(hr.saturated(hp.height(y)))
                targets[y].append(row)
            self.assertEqual(len(targets), 2**(m-1))
            for y, rows in targets.items():
                self.assertCountEqual(hp.inverses(y), rows)
