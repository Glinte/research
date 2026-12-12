from itertools import product
import unittest

from frontier_counter import catalan
from frontier_low import high_split, low_step, next_low
from frontier_zero import physical, step
from snaperz import states, sweep


class LowTests(unittest.TestCase):
    def test_return(self):
        for n in range(4, 10):
            for w in states(n):
                if not min(w[:2]):
                    continue
                self.assertEqual(step(w, 2), low_step(w))
                actual = next_low(w)
                if actual is None:
                    self.assertIsNotNone(high_split(w))
                    continue
                v = step(w, 2)
                elapsed = w[0]+4
                while v[2] >= 3:
                    elapsed += v[0]+4
                    v = step(v, 2)
                self.assertLess(3*elapsed, 8*n)
                self.assertEqual(actual, (v, elapsed))

    def test_factors(self):
        hits = []
        for n in range(6, 11):
            count = 0
            for w in states(n):
                if not min(w[:2]):
                    continue
                plan = high_split(w)
                if plan is None:
                    continue
                count += 1
                self.assertIsNotNone(high_split(step(w, 2)))
                self.assertTrue(catalan(plan.core))
                self.assertEqual(plan.state(), physical(w, 2))
                self.assertEqual(plan.assemble(sweep(plan.core), tuple(map(sweep, plan.groups))),
                                 sweep(plan.state()))
                self.assertLessEqual(plan.count().period,
                                     plan.core_bound()*4**sum(map(len, plan.groups)))
            hits.append(count)
        self.assertEqual(hits, [1, 6, 27, 111, 438])

    def test_multiple_high_letters(self):
        for pre in product((3, 4), repeat=3):
            for low in ((0, 0), (1,), (2,)):
                u = (1, 2)+pre+low
                w = u+(0,)*(sum(u)-len(u))
                v, elapsed = next_low(w)
                self.assertLessEqual(v[2], 2)
                y = physical(w, 2)
                for _ in range(elapsed):
                    y = sweep(y)
                self.assertEqual(y, physical(v, 2))
