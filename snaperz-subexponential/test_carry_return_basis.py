import random
import unittest

from arithmetic_return_family import inverse_sweep
from carry_return_basis import Node, conflict, discrepancy, gate, path, totals
from snaperz import states, sweep


def split_paths(entries):
    # Every word gets a private path. Prefix letters can be highly ambiguous.
    start, end = Node((), 0), Node(None, 0)
    for x, cost in entries.items():
        u = start
        for i, a in enumerate(x):
            v = Node(x[:i+1], 0) if i+1 < len(x) else end
            u.connect(a, v, cost if i == 0 else 0)
            u = v
    return start, end


class ComparisonTests(unittest.TestCase):
    def test_gate(self):
        for x in states(6):
            for reverse in (False, True):
                c = None
                out = []
                z = x[::-1] if reverse else x
                for a in z:
                    c, b = gate(c, a, reverse)
                    if b is not None:
                        out.append(b)
                out.append(c)
                self.assertEqual(tuple(out[::-1] if reverse else out),
                                 inverse_sweep(x) if reverse else sweep(x))

    def test_comparison(self):
        rng = random.Random(1729)
        for n in range(1, 7):
            root = (n,)+(0,)*(n-1)
            for _ in range(9):
                entries = {x: rng.randrange(2**90) for x in states(n)
                           if rng.randrange(5) == 1}
                entries[root] = 0
                start, end = split_paths(entries)
                self.assertIsNone(conflict(start, end))
                self.assertEqual(totals(start, end),
                                 (len(entries), sum(x[-1] for x in entries)))
                for x, cost in entries.items():
                    self.assertEqual(path(start, end, x)[0], cost)
                moved = {sweep(x): t+1 for x, t in entries.items()}
                moved[root] = 0
                errors = {(t, x, flag) for z, other, flag in
                          ((entries, moved, True), (moved, entries, False))
                          for x, t in z.items() if other.get(x) != t}
                d = discrepancy(start, end, root)
                if errors:
                    self.assertIn(d, errors)
                    self.assertEqual((d.phase, not d.excess),
                                     min((t, not e) for t, _, e in errors))
                else:
                    self.assertIsNone(d)

    def test_complete(self):
        for n in range(1, 9):
            root = x = (n,)+(0,)*(n-1)
            entries = {}
            while x not in entries:
                entries[x] = len(entries)
                x = sweep(x)
            start, end = split_paths(entries)
            self.assertIsNone(discrepancy(start, end, root))

    def test_conflict(self):
        start, end = split_paths({(2, 0): 0})
        middle = Node((2,), 9)
        start.connect(2, middle, 9)
        middle.connect(0, end, 0)
        self.assertEqual(conflict(start, end), (start, 2))


if __name__ == "__main__":
    unittest.main()
