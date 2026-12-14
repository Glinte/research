import unittest

from snaperz import states, sweep
from terminal_atoms import size
from terminal_passage import forest, literal, one
from test_terminal_atoms import vertices
from test_terminal_turns import parked


def follow(v, steps):
    p = one(v)
    for _ in range(1, steps):
        p = p.then(one(p.end))
    return p


def marked(v):
    return v.turn.state + (1,)*v.lower


class PassageTest(unittest.TestCase):
    def test_return(self):
        for n in range(2, 11):
            for v in vertices(n):
                p = one(v)
                x = marked(v)
                count = 0
                for _ in range(p.ticks):
                    x = sweep(x)
                    count += x[-1]
                self.assertEqual((x, count), (marked(p.end), p.visits))

    def test_forest(self):
        for n in range(8):
            for x in parked(n):
                self.assertEqual(forest(x, 19, literal), literal(x, 19))

    def test_reduction(self):
        counts = [0, 0]
        for n in range(2, 10):
            for v in vertices(n):
                p = one(v)
                for k in range(1, 5):
                    for margin in (0, n//2):
                        small, x, r = p.reduce(margin)
                        self.assertEqual(size(small.start)+len(x)+sum(r or ()), n)
                        self.assertEqual(small.lift(x, r), p)
                        if x or r:
                            self.assertEqual(follow(small.start, k), small)
                        if k > 1:
                            counts[0] += int(bool(x))
                            counts[1] += int(bool(r))
                        if margin == 0:
                            self.assertEqual(small.reduce(), (small, (), None))
                    p = p.then(one(p.end))
        self.assertTrue(all(counts))

    def test_replacements(self):
        both = 0
        for n in range(2, 9):
            for v in vertices(n):
                p = follow(v, 2)
                if not p.levels:
                    continue
                small, _, _ = p.reduce()
                for h in range(small.levels):
                    r = (0,)*h+(2, 0)
                    for x in [()] + list(states(4)):
                        bigger = small.lift(x, r)
                        if bigger is not None:
                            self.assertEqual(follow(bigger.start, 2), bigger)
                            self.assertEqual(bigger.reduce()[0], small)
                            both += int(bool(x))
        self.assertGreater(both, 0)
