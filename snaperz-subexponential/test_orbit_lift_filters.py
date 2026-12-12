from itertools import permutations, product
import unittest

from arithmetic_return_family import inverse_sweep
from balanced_block_filters import DeterministicAutomaton
from controlled_peak import positions
from cubic_boolean_invariants import second_color
from local_score_obstruction import sector
from orbit_lift_filters import (
    block_multiple, collision, inverse_ramp, select_loop, universal_bound,
)
from reflection_bridge import contact_reflection_diagonal as reflection
from section_prefix_recognizer import section_prefix_clock
from snaperz import sweep
from template_synthesis import prefix_color


class ReflectionFilters(unittest.TestCase):
    def test_bounds(self):
        for q in range(1, 150):
            unit = block_multiple(q)
            n = 3*unit*8**q
            self.assertLessEqual(unit, 24*4**q)
            self.assertIsNone(universal_bound(n-2, q))
            for w in (n, 2*n-2, 2*n, 109*n):
                bound = universal_bound(w, q)
                self.assertGreaterEqual(bound["common_prefix"]*12, w)
                self.assertLessEqual(3*bound["width"], w)
                self.assertEqual(bound["exponent"], bound["base"]//4-2)
                self.assertGreaterEqual(bound["exponent"], 4)

    def test_ramp_and_optional_permutations(self):
        for n in range(1, 25):
            x = (n,)+(0,)*(n-1)
            for h in range(n):
                self.assertEqual(inverse_ramp(n, h), x)
                x = inverse_sweep(x)
        for q in (1, 2, 3):
            for actions in product(permutations(range(q)), repeat=q):
                for start in range(q):
                    chosen = select_loop(start, actions)
                    self.assertTrue(chosen)
                    self.assertEqual(tuple(sorted(set(chosen))), chosen)
                    s = start
                    for i in chosen:
                        s = actions[i][s]
                    self.assertEqual(s, start)

    def check_output(self, model, n, result):
        x, y = result["anchor"], result["candidate"]
        self.assertEqual(len(y), n)
        self.assertEqual(len(x), n)
        self.assertNotEqual(x, y)
        self.assertEqual(model.read(x), model.read(y))
        h = result["delay"]
        self.assertEqual(x[:h], y[:h])
        self.assertEqual(y[-23:], (0,)*23)
        self.assertEqual(x[h], n-h)
        self.assertEqual(y[h], n-3*h)
        self.assertEqual(sector(y), 1)
        self.assertEqual(prefix_color(y[:3]), 0)
        self.assertEqual(second_color(y), 0)
        clock = section_prefix_clock(y[:17])
        self.assertEqual(clock, section_prefix_clock(x[:17]))
        self.assertEqual(clock["status"], "in_suspension")

    def test_distinct_and_eligible(self):
        model = DeterministicAutomaton((0,), (0,))
        words = set()
        for bits in product(range(2), repeat=4):
            result = collision(model, 576, bits)
            self.check_output(model, 576, result)
            words.add(result["candidate"])
        self.assertEqual(len(words), 16)
        for x in sorted(words)[:2]:
            self.assertEqual(reflection(x), x)
            unseen = set(range(len(x)))
            for _ in range(len(x)):
                for i, site in enumerate(positions(x)):
                    if i == site:
                        unseen.discard(i)
                x = sweep(x)
            self.assertFalse(unseen)

    def test_noncommuting(self):
        counts = {False: 0, True: 0}
        for a in permutations(range(3)):
            for b in permutations(range(3)):
                model = DeterministicAutomaton(a, b)
                result = collision(model, 576, (0,)*4, 24)
                counts[result is not None] += 1
                if result:
                    self.check_output(model, 576, result)
        self.assertEqual(counts, {False: 6, True: 30})
        model = DeterministicAutomaton((0, 1, 3, 2), (2, 0, 3, 1))
        result = collision(model, 4608, (0,)*4, 24)
        self.check_output(model, 4608, result)
        self.assertEqual(result["chosen"], (192, 24))

    def test_guards(self):
        model = DeterministicAutomaton((0, 1), (1, 0))
        with self.assertRaises(ValueError):
            collision(model, 575, (0,)*4)
        with self.assertRaises(ValueError):
            collision(model, 576, (0,)*4)
        with self.assertRaises(ValueError):
            collision(model, 4608, (0,)*5)
        with self.assertRaises(ValueError):
            collision(DeterministicAutomaton((0, 1), (0, 0)), 4608, (0,)*4)
