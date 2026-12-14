import itertools
import random
import unittest

from carry_return_basis import Node
from carry_return_union import Trial, default_tag
from carry_return_xor import (avoid_one, basis, cancel, conflict, discrepancy,
                              evaluate, packed, terminal_parity)
from snaperz import reference_count, states, sweep


def marked(k):
    """Probe the parity terms, then list a disjoint pair of inner-product rows."""
    for j in range(-1, k+2):
        for z in itertools.product((0, 1), repeat=2*k+1):
            x, y, b = z[:k], z[k:-1], z[-1]
            mark = 0
            if j < 0:
                label = 0
            elif j < k:
                if x[j] and y[j]:
                    label = j+1
                else:
                    label = mark = k+6+2*j+x[j]
            elif j == k:
                if b:
                    label = k+1
                else:
                    label = mark = k+5
            else:
                bit = b ^ (sum(a*d for a, d in zip(x, y)) % 2)
                label = k+2+bit
            yield (label,)+z+(mark,)


def add_path(start, end, word, cost):
    u = start
    for i, a in enumerate(word):
        v = Node(word[:i+1], 0) if i+1 < len(word) else end
        u.connect(a, v, cost if i == 0 else 0)
        u = v


class XorTests(unittest.TestCase):
    def test_exclusion(self):
        rng = random.Random(2026)
        for _ in range(40):
            v = [(rng.randrange(64), rng.randrange(5)) for _ in range(20)]
            keep = avoid_one(v)
            self.assertLessEqual(len(keep), 2*len(basis(v)))
            for f in range(64):
                for label in range(6):
                    for i, (x, d) in enumerate(v):
                        if (x & f).bit_count() % 2 and label != d:
                            self.assertIn(i, keep)
                            break

    def test_conflict(self):
        u, v = Node((), 0), Node(None, 0)
        add_path(u, v, (2, 0), 0)
        add_path(u, v, (2, 0), 0)
        self.assertIsNone(conflict(u, v))
        self.assertIsNone(evaluate(u, v, (2, 0)))
        add_path(u, v, (2, 0), 1)
        self.assertEqual(conflict(u, v), (u, 2))

    def test_comparison(self):
        rng = random.Random(271828)
        for n in range(2, 6):
            root = (n,)+(0,)*(n-1)
            for _ in range(9 if n < 5 else 1):
                entries = {}
                u, v = Node((), 0), Node(None, 0)
                for x in states(n):
                    copies = 3 if x == root else rng.randrange(5)
                    cost = 0 if x == root else rng.randrange(2**90)
                    for _ in range(copies):
                        add_path(u, v, x, cost)
                    if copies % 2:
                        entries[x] = cost
                self.assertIsNone(conflict(u, v))
                self.assertEqual(terminal_parity(u, v), sum(x[-1] for x in entries) % 2)
                moved = {sweep(x): t+1 for x, t in entries.items()}
                moved[root] = 0
                errors = {(t, x, flag) for z, other, flag in
                          ((entries, moved, True), (moved, entries, False))
                          for x, t in z.items() if other.get(x) != t}
                d = discrepancy(u, v, root)
                if errors:
                    self.assertIn(d, errors)
                    self.assertEqual((d.phase, not d.excess),
                                     min((t, not e) for t, _, e in errors))
                else:
                    self.assertIsNone(d)

    def test_packed(self):
        for n in range(1, 13):
            r = packed(n)
            target = reference_count(n)
            self.assertEqual((r.period, r.epsilon, r.pulses),
                             tuple(target[k] for k in ("period", "epsilon", "pulses")))
            root = x = (n,)+(0,)*(n-1)
            entries = {}
            while x not in entries:
                entries[x] = len(entries)
                self.assertEqual(r.phase(x), len(entries)-1)
                x = sweep(x)
            if n <= 8:
                for x in states(n):
                    self.assertEqual(r.phase(x), entries.get(x))
            self.assertLessEqual(max(a for a, _ in r.trials), 2*r.trials[-1][0])

    def test_marked(self):
        for k in range(1, 5):
            t = Trial(set(), default_tag)
            for s, x in enumerate(marked(k)):
                if x[0] in (k+2, k+3):
                    other = (2*k+5-x[0],)+x[1:]
                    if evaluate(t.start, t.end, other) is not None:
                        self.assertTrue(cancel(t, other, s))
                    self.assertIsNone(evaluate(t.start, t.end, other))
                if evaluate(t.start, t.end, x) is None:
                    self.assertIsNone(t.insert(x, s))
                self.assertEqual(evaluate(t.start, t.end, x), s)
            self.assertIsNone(conflict(t.start, t.end))
            for s, x in enumerate(marked(k)):
                self.assertEqual(evaluate(t.start, t.end, x), s)
            self.assertLess(len(t.canonical), 8*(k+1)**2)
            self.assertLess(t.insertions, 8*(k+1)**2)


if __name__ == "__main__":
    unittest.main()
