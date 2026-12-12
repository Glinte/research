import unittest
from itertools import permutations

from arithmetic_return_family import inverse_sweep
from balanced_block_filters import DeterministicAutomaton
from controlled_peak import positions
from crossing_duality import retiming_word
from cubic_boolean_invariants import second_color
from local_score_obstruction import sector
from orbit_lift_margins import margin_plan, margin_word
from section_prefix_recognizer import section_prefix_clock
from snaperz import sweep
from template_synthesis import prefix_color


class MarginCollisions(unittest.TestCase):
    def check_plan(self, model, n):
        plan = margin_plan(model, n)
        c = plan["c"]
        a, b, g, d, e = plan["periods"]
        self.assertEqual(c % (3*b), 0)
        self.assertEqual(c % a, 0)
        self.assertEqual(c % g, 0)
        self.assertGreaterEqual(25*c, 12*n)
        self.assertLessEqual(2*c, n)
        self.assertGreaterEqual(plan["count"], n//(100*model.size**4))
        params = plan["parameters"]
        self.assertEqual(plan["count"], (params.stop-1-params.start)//params.step+1)
        for h in (params[0], params[-1]):
            self.assertEqual(h % (2*b), 0)
            self.assertEqual((c-h) % e, 0)
            self.assertEqual((3*h-c) % d, 0)
            self.assertEqual((3*h-c) % g, 0)
            self.assertGreaterEqual((c-2*h)*25, 2*n)
            self.assertGreaterEqual((3*h-c)*50, 3*n)
        return plan

    def test_symbolic(self):
        for q in (1, 2, 3):
            for x in permutations(range(q)):
                for y in permutations(range(q)):
                    for s in range(q):
                        model = DeterministicAutomaton(y, x, s)
                        self.check_plan(model, 320*q**4)
                        self.check_plan(model, 10**200+238)
        q = 660
        model = DeterministicAutomaton(tuple((k+4) % q for k in range(q)),
                                       tuple((k+6) % q for k in range(q)), 19)
        self.check_plan(model, 320*q**4+14)

    def test_actual_words(self):
        for q in (1, 2, 3):
            n = 320*q**4+2
            for x in permutations(range(q)):
                for y in permutations(range(q)):
                    model = DeterministicAutomaton(y, x, q-1)
                    plan = self.check_plan(model, n)
                    c, params = plan["c"], plan["parameters"]
                    anchor = margin_word(n, c)
                    self.assertEqual(model.read(anchor), plan["output"])
                    for h in (params[0], params[-1]):
                        word = margin_word(n, c, h)
                        self.assertEqual(model.read(word), plan["output"])
                        self.assertEqual(word[:c-2*h], anchor[:c-2*h])
                        self.assertNotEqual(word[c-2*h], anchor[c-2*h])
                        self.assertEqual(word[-(3*h-c):], anchor[-(3*h-c):])
                        self.assertEqual(sector(word), 0)
                        self.assertEqual(prefix_color(word[:3]), 0)
                        self.assertEqual(second_color(word), 0)
                        clock = section_prefix_clock(word[:17])
                        self.assertEqual(clock, section_prefix_clock(anchor[:17]))
                        self.assertEqual(clock["status"], "in_suspension")

    def test_isolation_and_contacts(self):
        n = 320
        plan = margin_plan(DeterministicAutomaton((0,), (0,)), n)
        c = plan["c"]
        root = (n,)+(0,)*(n-1)
        for _ in range(c-1):
            root = sweep(root)
        self.assertEqual(root, margin_word(n, c))
        words = set()
        for h in plan["parameters"]:
            word = margin_word(n, c, h)
            words.add(word)
            for _ in range(c-2*h-1):
                word = inverse_sweep(word)
            head = n-2*h
            self.assertEqual(word[:head], (head,)+(0,)*(head-1))
            self.assertEqual(sweep(retiming_word(word[head:])), word[head:])
            unseen = set(range(n))
            for _ in range(head):
                for i, site in enumerate(positions(word)):
                    if i == site:
                        unseen.discard(i)
                word = sweep(word)
            self.assertFalse(unseen)
        self.assertEqual(len(words), plan["count"])

    def test_guards(self):
        with self.assertRaises(ValueError):
            margin_plan(DeterministicAutomaton((0,), (0,)), 318)
        with self.assertRaises(ValueError):
            margin_plan(DeterministicAutomaton((0,), (0,)), 321)
        with self.assertRaises(ValueError):
            margin_plan(DeterministicAutomaton((0, 0), (0, 1)), 6000)
        with self.assertRaises(ValueError):
            margin_word(320, 176)
        with self.assertRaises(ValueError):
            margin_word(320, 144, 55)
        with self.assertRaises(ValueError):
            margin_word(320, 144, 62)
