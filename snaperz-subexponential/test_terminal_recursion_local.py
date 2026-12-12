import unittest

from mass_prefix import partial_sweep
from peak_gap_code import row
from peak_gap_release import last
from peak_gap_terminal import count as original
from snaperz import sweep
from terminal_recursion_growth import tree
from terminal_recursion_heads import Heads
from terminal_recursion_local import Local
from terminal_recursion_translation import Suffixes
from test_terminal_recursion_translation import raw


class LocalTests(unittest.TestCase):
    def test_forward_margins(self):
        labels, oracle, lower = [()], Heads(), {(1,): 0}
        for m in range(2, 12):
            potential = {}
            for x, value in lower.items():
                h = last(x)
                tied = x[:h]+(x[h]+1,)+x[h+1:]+(0,)
                potential[tied] = value
            for z in labels:
                y = row(raw(z, oracle), m)
                clocks = [len(raw(z[:j], oracle)) for j in range(len(z)+1)]
                for t in range(oracle.stays(z)+1):
                    self.assertNotIn(y, potential)
                    potential[y] = max(clocks)-clocks[-1]+t
                    y = sweep(y)
            for x, value in potential.items():
                self.assertLessEqual(potential[sweep(x)], value+1)
                self.assertLessEqual(potential[partial_sweep(x)], value+1)
            labels = [z+(k,) for z in labels for k in range(oracle.stays(z)+2)]
            self.assertEqual(len(potential), len(labels))
            lower = potential

    def test_all_queries(self):
        full, labels = tree(2), [()]
        oracle = Local(Suffixes(6))
        for _ in range(2, 12):
            c = full.growth()
            for k, x in enumerate(labels):
                self.assertEqual(oracle.summary(x)[0], len(raw(x, oracle)))
                self.assertEqual(oracle.stays(x), c.stays[k])
                self.assertEqual(oracle.successor(x), labels[full.successor[k]])
                self.assertEqual(oracle.previous(oracle.successor(x)), x)
                self.assertEqual(oracle.match(x), labels[c.match[k]])
                self.assertEqual(oracle.unmatch(x)[1], c.duration[k])
                self.assertEqual(oracle.unmatch(oracle.match(x))[0], x)
                for b in (0, 1):
                    (j, head), _, _ = c.advance(k, b)
                    self.assertEqual(oracle.advance(x, b), (labels[j], head))
                    self.assertEqual(oracle.retreat(labels[j], head), (x, b))
            labels = [x+(a,) for k, x in enumerate(labels) for a in range(c.stays[k]+2)]
            full = c.grow()

    def test_packed(self):
        tables = Suffixes(9)
        for limit in (9, None):
            oracle = Local(tables, limit)
            for n in range(2, 31):
                c = original(n)
                self.assertEqual(oracle.count(n), (c.period, c.visits))

    def test_validation(self):
        tables = Suffixes(3)
        for limit in (1, 4.0):
            with self.assertRaises(ValueError):
                Local(tables, limit)
        oracle = Local(tables)
        for name in ((-1,), (2,), (1, 3), (2, 0)):
            self.assertIsNone(oracle.summary(name))


if __name__ == "__main__":
    unittest.main()
