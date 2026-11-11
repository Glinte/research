import itertools
import random
import unittest
from bisect import bisect_left
from fractions import Fraction as F
from math import comb, floor

from coordinate_lap_certificates import explicit_cycle
from dense_clock_obstruction import (RationalClock, floor_bound, hyperplane_face_bound,
                                     interval_bound, pullback_counts, support_frames)


class DenseClockTests(unittest.TestCase):
    def test_all_faces_include_boundary_patterns(self):
        self.assertEqual(hyperplane_face_bound(0, 10), 1)
        for N in range(10):
            self.assertEqual(hyperplane_face_bound(N, 1), 2*N+1)
            self.assertEqual(hyperplane_face_bound(N, N), 3**N)
            for d in range(1, 6):
                expected = sum(comb(N, k)*sum(comb(N-k, j) for j in range(min(N-k, d-k)+1))
                               for k in range(min(N, d)+1))
                self.assertEqual(hyperplane_face_bound(N, d), expected)

    def test_rational_strata_determine_complete_words_even_at_boundaries(self):
        rng = random.Random(591)
        for _ in range(30):
            H = rng.randrange(1, 8)
            clocks = tuple(RationalClock(F(rng.randrange(-12, 13), 11),
                                         (F(0),)+tuple(F(rng.randrange(11), 11) for _ in range(3)))
                           for _ in range(2))
            grids = [sorted({(e-k*c.speed) % 1 for e in c.boundaries for k in range(H)})
                     for c in clocks]

            def stratum(z, grid):
                index = bisect_left(grid, z)
                return ("point", index) if index < len(grid) and grid[index] == z else ("arc", index % len(grid))

            representatives = []
            for grid in grids:
                representatives.append(grid+[((a*(4-j)+b*j)/4) % 1
                                              for a, b in zip(grid, grid[1:]+[grid[0]+1])
                                              for j in (1, 2, 3)])
            words = {}
            # Include both point strata and arc interiors. Values at boundaries
            # are separate symbols, not silently assigned to a neighboring arc.
            for z in itertools.product(*representatives):
                word = tuple(tuple(tuple((phase > e)-(phase < e) for e in c.boundaries)
                                   for c, phase in zip(clocks, ((a+k*c.speed) % 1 for a, c in zip(z, clocks))))
                             for k in range(H))
                key = tuple(stratum(a, grid) for a, grid in zip(z, grids))
                if key in words:
                    self.assertEqual(words[key], word)
                words[key] = word
            result = pullback_counts(clocks, H)
            self.assertEqual(result["counts"], list(map(len, grids)))
            capacity = interval_bound(3, result["counts"], already_pulled_back=True)
            self.assertLessEqual(len(set(words.values())), capacity["mask_window_capacity_per_chart"])

    def test_support_separation_and_actual_single_clock_lap_encodings(self):
        for n in range(1, 13):
            rows = explicit_cycle((n,)+(0,)*(n-1))
            p, H = len(rows), support_frames(n)
            masks = [tuple(value > 0 for value in row) for row in rows]
            windows = {tuple(masks[(t+k) % p] for k in range(H)) for t in range(p)}
            self.assertEqual(len(windows), p)
            boundaries = tuple(F(t, p) for t in range(p) if masks[t] != masks[t-1])
            exact = pullback_counts((RationalClock(F(1, p), boundaries),), H)
            bound = interval_bound(n, exact["counts"], already_pulled_back=True, candidate_period=p)
            self.assertEqual(bound["status"], "not_excluded")
            # Every actual occupancy word has a paid one-slope floor expansion.
            # Check it, including negative times and times beyond the lap.
            for i in range(n):
                values = [row[i] for row in rows]
                changes = [(s, values[s % p]-values[s-1]) for s in range(1, p+1)]
                for t in range(-p, 2*p):
                    value = values[0]+sum(delta*((t+p-s)//p) for s, delta in changes)
                    self.assertEqual(value, values[t % p])
            offsets = len({s % p for s in range(1, p+1) if rows[s % p] != rows[s-1]})
            self.assertEqual(floor_bound(n, (offsets,), candidate_period=p)["status"], "not_excluded")

    def test_floor_pullback_identity_for_signed_rational_coefficients(self):
        rng = random.Random(92)
        for _ in range(1000):
            alpha, beta = (F(rng.randrange(-100, 101), rng.randrange(1, 30)) for _ in range(2))
            t, k = rng.randrange(-1000, 1000), rng.randrange(20)
            z = (alpha*t) % 1
            self.assertEqual(floor(alpha*(t+k)+beta), alpha*t-z+floor(z+k*alpha+beta))

    def test_binary_counter_boundary_accounting(self):
        for bits in range(1, 9):
            n, p = 2*bits, 1 << bits
            rows = [tuple(x for j in range(bits) for x in (2-((t >> j) & 1), (t >> j) & 1)) for t in range(p)]
            self.assertEqual(len(set(rows)), p)
            for row in rows:
                self.assertEqual(sum(row), n)
                self.assertTrue(all(sum(row[:j]) >= j for j in range(1, n+1)))
            self.assertEqual(interval_bound(n, (2,)*bits, candidate_period=p)["status"], "not_excluded")
            # Union of all bit-decoding boundaries in a single common phase.
            endpoints = {F(t, p) for t in range(p) if rows[t] != rows[t-1]}
            self.assertEqual(len(endpoints), p)
            self.assertEqual(interval_bound(n, (len(endpoints),), candidate_period=p)["status"], "not_excluded")

    def test_huge_denominators_empty_clocks_and_caps(self):
        clock = RationalClock(F(1, 10**100+7), (0, F(1, 2), 1, -1))
        self.assertEqual(len(clock.boundaries), 2)
        self.assertEqual(pullback_counts((clock,), 100)["counts"], [200])
        capped = pullback_counts((clock,), 100, max_translations=199)
        self.assertEqual(capped["status"], "inconclusive")
        self.assertNotIn("counts", capped)
        self.assertEqual(interval_bound(20, (), candidate_period=37)["status"], "excluded")
        self.assertEqual(interval_bound(20, (0,))["conditional_period_upper_bound"], 36)
        self.assertEqual(floor_bound(20, (0,))["affine_dimension"], 1)
        self.assertEqual(interval_bound(20, (2,), pieces=3)["conditional_period_upper_bound"], 3*(35+144))
        for action in (lambda: RationalClock(0.1, (0,)), lambda: RationalClock(True, (0,)),
                       lambda: interval_bound(True, (2,)), lambda: floor_bound(3, (-1,)),
                       lambda: interval_bound(3, (1,), pieces=0),
                       lambda: pullback_counts((clock,), 0)):
            with self.assertRaises(ValueError):
                action()


if __name__ == "__main__":
    unittest.main()
