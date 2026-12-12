import unittest
from itertools import combinations

from arithmetic_return_family import inverse_sweep
from orbit_lift_metric import decode, extend_reflection, profile
from rank_geometry import distance, middle
from reflection_bridge import contact_reflection_diagonal as reflection
from snaperz import states, sweep


def literal(x):
    seen = set()
    idle = []
    deleted = []
    t = 0
    while x and x not in seen:
        seen.add(x)
        t += 1
        x = sweep(x)
        if x[-1]:
            x = x[:-1]
            deleted.append(t)
        else:
            idle.append(t)
    return tuple(deleted), tuple(idle), len(x)


def controls(n):
    return states(n) if n else [()]


class ReflectionMetric(unittest.TestCase):
    def test_reflection_and_projection(self):
        for m in range(7):
            for x in controls(m):
                z = inverse_sweep(reflection(x))+(1,) if m else (1,)
                deleted, _, core = literal(x)
                for k in range(1, 8):
                    n = m+k
                    y = reflection(x+(k,)+(0,)*(k-1))
                    result = profile(x, k)
                    self.assertEqual(y, result["reflection"]+(0,)*(k-1))
                    self.assertEqual(z, result["reflection"])
                    root, ones = (n,)+(0,)*(n-1), (1,)*n
                    projected = middle(y, root, ones)
                    self.assertEqual(projected, result["projection"]+(0,)*(k-1))
                    self.assertEqual(distance(ones, y), result["distance_ones"])
                    self.assertEqual(distance(root, y), result["distance_root"])
                    self.assertEqual(distance(y, projected), result["interval_distance"])
                    self.assertEqual(distance(ones, projected), result["projected_length"])
                    self.assertEqual(y == projected,
                                     core == 0 and (not deleted or deleted[-1] < n))
                    z = inverse_sweep(z[:-1]+(z[-1]+1,))

    def test_time_and_inverse(self):
        for m in range(7):
            for x in controls(m):
                deleted, idle, core = literal(x)
                previous = 0
                for k in range(1, 8):
                    result = profile(x, k)
                    self.assertEqual(result["projected_length"], previous)
                    t = idle[k-1] if k <= len(idle) else k+len(deleted)
                    previous += t
                    self.assertEqual(result["idle_time"], t)
                    self.assertEqual(result["reflection"][-1],
                                     min(k, deleted[0]) if deleted else k)
                record = decode(m, lambda k: profile(x, k)["projected_length"])
                self.assertEqual(record["deletions"], deleted)
                self.assertEqual(record["core"], core)
                self.assertLessEqual(record["queries"], 4*m*m+2)

    def test_right_extension(self):
        for m in range(8):
            for x in controls(m):
                z = reflection(x)
                for p in range(m+1):
                    if any(x[p+1:]):
                        continue
                    y = x[:p]+((x+(0,))[p]+1,)+(0,)*(m-p)
                    self.assertEqual(extend_reflection(z, p), reflection(y))

    def test_isometry(self):
        for m in range(1, 6):
            data = {}
            bound = 1
            for x in states(m):
                deleted, _, core = literal(x)
                if not core:
                    data[x] = deleted
                    bound = max(bound, deleted[-1]-m+1)
            words = {x: profile(x, bound)["projection"]+(0,)*(bound-1)
                     for x in data}
            for x, y in combinations(data, 2):
                distance_sum = sum(abs(a-b) for a, b in zip(data[x], data[y]))
                self.assertEqual(distance(words[x], words[y]), distance_sum)

    def test_huge_width_and_guards(self):
        k = 10**120
        result = profile((1,)*16, k)
        self.assertEqual(result["reflection"][0], k+16-451)
        self.assertEqual(result["interval_distance"], 0)
        self.assertEqual(result["idle_time"], k+16)
        result = profile((3, 0, 2, 0, 0), k)
        self.assertGreater(result["interval_distance"], 0)
        self.assertEqual(result["idle_time"], k)
        self.assertEqual(result["zeros"], k-1)
        with self.assertRaises(ValueError):
            profile((1,), 0)
        with self.assertRaises(ValueError):
            profile((2,), 1)
        with self.assertRaises(ValueError):
            decode(-1, None)
        with self.assertRaises(ValueError):
            decode(2, lambda _: 0)
