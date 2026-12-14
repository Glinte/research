"""Check phase inclusion, packing, and the packed projection restriction."""

from collections import Counter
import unittest

from rank_cover import contacts, step
from rank_prefix_excursions import active, intervals, measure
from rank_release_images import Lap
from rank_window_tests import counts, witnesses
from section_prefix_recognizer import section_membership
from snaperz import states


def occupancy(y):
    return tuple(y.count(i) for i in range(len(y)))


class ExcursionTests(unittest.TestCase):
    def test_histories(self):
        nested = 0
        for n in range(2, 21):
            lap = Lap(n)
            endpoints = Counter(map(len, {lap.rows[t % len(lap.rows)][:b]
                                for a, b, t, _, _ in witnesses(lap) if a == 0}))
            total = 0
            for m in range(2, n+1):
                group = list(active(lap, m))
                origins = {lap.rows[a][:m]: (a, b) for a, b in group}
                kept = list(intervals(lap, m, origins))
                numbers = measure(lap, m)
                self.assertEqual(numbers.endpoints, endpoints[m])
                self.assertTrue(numbers.covers <= numbers.endpoints
                                <= ((m+1)//2)*numbers.covers)
                total += numbers.covers
                if m == n:
                    continue
                walks = []
                for a, b in group:
                    y = lap.rows[a-1][:m]
                    q = lap.rows[a][m]
                    self.assertEqual(y[-1], q-1)
                    walk = set()
                    for t in range(a, b):
                        y = step(y)
                        self.assertEqual(y, lap.rows[t][:m])
                        self.assertLess(y[-1], q-1)
                        walk.add(y)
                    self.assertEqual(step(y)[-1], q-1)
                    self.assertEqual(len(walk), b-a)
                    for w in walks:
                        if w & walk:
                            self.assertTrue(w <= walk or walk <= w)
                            nested += w != walk
                    walks.append(walk)
                maxima = {frozenset(w) for w in walks if not any(w < v for v in walks)}
                self.assertEqual(len(maxima), len(kept))
                self.assertEqual(sum(map(len, maxima)), sum(b-a for a, b in kept))
            for k in (1, 2, 3, 5, 10, 25):
                self.assertLessEqual(counts(lap, k)[3], k*total)
        self.assertGreater(nested, 0)

    def test_long_covers(self):
        for n in range(2, 19):
            lap = Lap(n)
            for u in (2, 4, 8, 16, 32):
                total = sum(measure(lap, m, u).covers for m in range(2, n+1))
                for k in (u, u+1, 2*u):
                    self.assertLessEqual(counts(lap, k)[3], k*total+k-1)

    def test_autonomous_maximum(self):
        for m in range(2, 10):
            for x in states(m):
                y = tuple(i for i, count in enumerate(x) for _ in range(count))
                orbit = [y]
                while (z := step(orbit[-1])) != y:
                    orbit.append(z)
                top = max(z[-1] for z in orbit)
                seen = 0
                touched = set()
                for z in reversed(orbit):
                    if z[-1] == top:
                        break
                    seen |= contacts(z)
                    touched.update(z)
                if seen == (1 << m)-2:
                    self.assertEqual(touched, set(range(top)))

    def test_suspension(self):
        for n in (17, 19, 25, 30):
            lap = Lap(n)
            for x in lap.rows:
                for m in range(17, n+1):
                    y = occupancy(x[:m])
                    self.assertEqual(section_membership(y)['status'], 'in_suspension')
                    if m < n and x[m] - x[m-1] >= 2:
                        self.assertGreaterEqual(x[m], 17)
