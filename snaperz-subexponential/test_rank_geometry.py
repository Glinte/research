from collections import Counter, deque
from itertools import accumulate, product
from math import comb
import unittest

from arithmetic_return_family import inverse_sweep
from depth_layers import depths
from facilitated_sweep import gaps, scheduled
from rank_geometry import distance, labels, middle, projection, shortest, word
from snaperz import states, sweep


class RankGeometryTests(unittest.TestCase):
    def test_labels(self):
        for n in range(1, 10):
            seen = set()
            for x in states(n):
                e = labels(depths(x))
                seen.update(e)
                self.assertEqual(len(e), sum(depths(x)))
                self.assertEqual(word(n, e), depths(x))
                z = gaps(x)
                for i in range(n-1):
                    y = scheduled(z, [i])
                    dy = tuple(j-p for j, p in enumerate(accumulate(y, initial=0))
                               if j < n)
                    change = e ^ labels(dy)
                    self.assertEqual(len(change), int(z != y))
                    self.assertTrue(all(j == i+2 for j, _ in change))
                self.assertEqual(distance(x, sweep(x)),
                                 sum(a != b for a, b in zip(depths(x), depths(sweep(x)))))
            self.assertEqual(len(seen), 2**n-n-1)
            self.assertEqual(Counter(j for j, _ in seen),
                             Counter({j: comb(n, j-1)-1 for j in range(2, n+1)}))

    def test_all_shortest(self):
        for n in range(1, 7):
            verts = {gaps(w): w for w in states(n)}
            for root, x in verts.items():
                queue = deque([root])
                dist = {root: 0}
                while queue:
                    z = queue.popleft()
                    for i in range(n-1):
                        y = scheduled(z, [i])
                        if y not in dist:
                            dist[y] = dist[z]+1
                            queue.append(y)
                for tail, v in verts.items():
                    path = shortest(x, v)
                    self.assertEqual(len(path), dist[tail])
                    self.assertEqual(distance(x, v), dist[tail])
                    self.assertEqual(scheduled(root, (i-1 for i in path)), tail)

    def test_medians(self):
        for n in range(1, 6):
            by_coord = {labels(depths(w)): w for w in states(n)}
            for a, b, c in product(by_coord, repeat=3):
                e = a & b | a & c | b & c
                self.assertIn(e, by_coord)
                self.assertEqual(middle(by_coord[a], by_coord[b], by_coord[c]), by_coord[e])

    def test_interval(self):
        for n in range(1, 10):
            ones = (1,)*n
            root = (n,)+(0,)*(n-1)
            interval = set()
            for x in states(n):
                pr = projection(x)
                self.assertEqual(middle(ones, x, root), pr)
                self.assertTrue(all(not b or a for a, b in zip(pr, pr[1:])))
                if x == pr:
                    interval.add(x)
            self.assertEqual(len(interval), 2**(n-1))
            l = r = root
            for t in range(n):
                self.assertEqual(depths(projection(l)), tuple(min(i, n-1-t) for i in range(n)))
                self.assertEqual(depths(projection(r)), tuple(max(0, i-t) for i in range(n)))
                l, r = sweep(l), inverse_sweep(r)

    def test_domain(self):
        for f, args in [(distance, ((1,), (1,1))), (shortest, ((1,), (1,1))),
                        (middle, ((1,), (1,), (1,1)))]:
            with self.assertRaises(ValueError):
                f(*args)


class ClosureTests(unittest.TestCase):
    def test_descending_induction(self):
        from rank_geometry import column_height, median_step

        for n in range(2, 11):
            number = 0
            for x in states(n):
                if x[1] != 0:
                    continue
                m = x[0]
                self.assertGreaterEqual(m, 2)
                if m != n:
                    witness = median_step(x)
                    for key in ("plus", "minus", "high"):
                        u = witness[key]
                        self.assertGreater(column_height(u), m)
                        depths(u)  # validate
                    y = middle(witness["plus"], witness["minus"], witness["third"])
                    self.assertEqual(y, witness["hit"])
                    self.assertEqual(column_height(y), m)
                z = x
                for _ in range(m):
                    self.assertEqual(column_height(z), m)
                    number += 1
                    z = sweep(z)
                self.assertEqual(z[1], 0)
            self.assertEqual(number, sum(1 for _ in states(n)))

    def test_peak_domain(self):
        from rank_geometry import median_step

        for x in [(1,), (2, 0), (1, 1, 1), (2, 1, 0)]:
            with self.assertRaises(ValueError):
                median_step(x)
