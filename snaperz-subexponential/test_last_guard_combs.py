"""Independent checks of the comb family, phase queries, and scope."""

from collections import Counter
from itertools import product
import unittest

from last_guard_combs import classify, evaluate, prefix_visits, seed, step
from last_guard_combs_audit import canonical_escape, check_query, cycle, literal
from snaperz import states


class CombTests(unittest.TestCase):
    def test_contour_against_independent_gates(self):
        for n in range(1, 8):
            for x in states(n):
                self.assertEqual(step(x), literal(x))

    def test_primitive_histories_and_disjoint_cycles(self):
        for n in range(3, 10):
            union = set()
            for bits in product((0, 1), repeat=n - 3):
                source = seed(bits)
                orbit = cycle(source, 2*n - 1)
                self.assertEqual(len(orbit), 2*n - 1)
                self.assertEqual([x[-1] for x in orbit],
                                 [0, 0] + [1]*(source[0] - 1) + [0]*(2*n - source[0] - 2))
                self.assertTrue(union.isdisjoint(orbit))
                union.update(orbit)
            self.assertEqual(len(union), (2*n - 1)*2**(n - 3))

    def test_membership_including_rejection(self):
        n = 7
        union = {}
        for bits in product((0, 1), repeat=n - 3):
            source = seed(bits)
            for phase, x in enumerate(cycle(source, 2*n - 1)):
                union[x] = (source, phase)
        for x in states(n):
            work = Counter()
            answer = classify(x, work)
            self.assertLessEqual(work["modified_sweeps"], 2*n - 2)
            if x in union:
                self.assertEqual((answer["source"], answer["phase"]), union[x])
            else:
                self.assertIsNone(answer)
                self.assertEqual(evaluate(x, 10**100), {"status": "outside_certified_family"})

    def test_arbitrary_phase_queries_and_boundary_counts(self):
        construction = Counter()
        for bits in ((), (0, 1), (1, 0, 1, 1, 0)):
            orbit = cycle(seed(bits), 2*len(bits) + 5)
            for phase in range(len(orbit)):
                for time in (0, 1, 2, 3, len(orbit)-1, len(orbit), len(orbit)+1, (1 << 1000)+23):
                    check_query(orbit, phase, time, construction)
            for time in range(3*len(orbit)):
                self.assertEqual(prefix_visits(orbit[0][0], len(orbit), time),
                                 sum(orbit[t % len(orbit)][-1] for t in range(time)))

    def test_canonical_bridge_failure(self):
        self.assertEqual(canonical_escape()["one_guard_period"], 22)

    def test_domain_validation(self):
        for bits in ((2,), (-1,), (True,), (0.0,)):
            with self.assertRaises(ValueError):
                seed(bits)
        for x in ((), (0,), (2, 1), (1, 0, 2), (3, -1, 1), (True,)):
            with self.assertRaises(ValueError):
                step(x)
        for x in ((1,), (2, 0)):
            with self.assertRaises(ValueError):
                classify(x)
        for time in (-1, 1.0, True):
            with self.assertRaises(ValueError):
                evaluate(seed(()), time)


if __name__ == "__main__":
    unittest.main()
