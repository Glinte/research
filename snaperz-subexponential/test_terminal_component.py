import unittest

from local_score_obstruction import sector
from section_prefix_recognizer import section_membership
from snaperz import reference_count, sweep
from terminal_component import Vertex, component, packed
from terminal_release import birth, full_source, record
from terminal_turns import Link, enter
from test_terminal_turns import all_turns, runs


class TerminalComponentTest(unittest.TestCase):
    def test_graph(self):
        for d in range(9):
            vertices = {Vertex(bool(r), t) for r in range(min(1, d)+1)
                        for t in all_turns(d-r)}
            for v in vertices:
                label = v.turn.read()
                other = v.cross(label)
                self.assertIn(other, vertices)
                self.assertEqual(other.cross(other.turn.read()), v)
                self.assertIn(v.mirror(), vertices)
                self.assertEqual(v.mirror().mirror(), v)
                p, t = v.weight(label)
                self.assertGreaterEqual(p, 1)
                self.assertLessEqual(p, 3*d+2)
                self.assertLessEqual(0, t)
                self.assertLessEqual(t, p)

    def test_path(self):
        for n in range(2, 26):
            path = list(component(n))
            start = Vertex(False, enter((1,)*(n-2)))
            self.assertEqual(path[0][0], start)
            self.assertEqual(start.mirror(), start)
            vertices = {v for v, _ in path}
            self.assertEqual(len(path), len(vertices))
            for v, label in path:
                self.assertIn(v.mirror(), vertices)
                self.assertIn(v.cross(label), vertices)
                if n % 2 == 0:
                    self.assertFalse(v.lower)
                    if not isinstance(label, Link) and label:
                        self.assertEqual(sector(label), 0)

    def test_counts(self):
        for n in range(1, 28):
            r = packed(n)
            self.assertEqual(r["visits"], runs(n))
            for field, a in reference_count(n).items():
                self.assertEqual(r[field], a)
        self.assertEqual(packed(16)["vertices"], 44)
        self.assertEqual(packed(17)["vertices"], 44)
        with self.assertRaises(ValueError):
            packed(0)

    def test_section(self):
        for paired in (False, True):
            for m in (17, 18, 19, 20):
                for i in range(0, 1 << ((m-1)//2), 5):
                    x = full_source(m, i, paired=paired)
                    b = record(birth(x[:-2]).inner)
                    k = len(b)
                    while not b[k-1]:
                        k -= 1
                    j = k
                    while j and b[j-1]:
                        j -= 1
                    self.assertEqual(section_membership(x)["status"] == "in_suspension",
                                     k-j >= 16)
        for n in (18, 23, 24):
            x = (1,)*n
            while True:
                if x[-2:] == (1, 1):
                    r = birth(x[:-2])
                    self.assertTrue(r.ticks == n or r.ticks <= n-16)
                x = sweep(x)
                if x == (1,)*n:
                    break
