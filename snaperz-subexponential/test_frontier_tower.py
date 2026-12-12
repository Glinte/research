"""Small direct-orbit oracle for towers with temporary caps."""

import unittest
from functools import cache

from arithmetic_return_family import inverse_sweep
from frontier_divider import HIDDEN, IDLE, PACKET, ROWS, SEED, _block, _gate, lap, state
from frontier_tower import count
from snaperz import states


@cache
def orbit(x):
    out = [x]
    while True:
        x = inverse_sweep(x)
        if x == out[0]:
            return tuple(out)
        out.append(x)


def primitive(w):
    return next(w[:d] for d in range(1, len(w)+1)
                if len(w) % d == 0 and w == w[:d]*(len(w)//d))


def pieces(word, bound):
    best = [0]
    for j in range(1, len(word)+1):
        best.append(1+min(best[i] for i in range(j)
                          if any(word[i:j-p] == word[i+p:j]
                                 for p in range(1, min(bound, j-i)+1))))
    return best[-1]


def direct(x, width, cap, bound, breaks):
    """Match literal periodic prefix trajectories, without a flux simulation."""
    reached = {0: {((),)}}
    for j in range(1, len(x)+1):
        reached[j] = set()
        for c in range(1 if j == len(x) else min(cap+1, width)):
            for y in states(c+1):
                z = x[:j]+y[1:]
                if sum(z) != len(z):
                    continue
                rows = orbit(z)
                if j < len(x):
                    # A prefix determines flux from its successive masses.
                    signal = primitive(tuple(
                        (bool(u[j-1]), sum(u[:j])-sum(v[:j]))
                        for u, v in zip(rows, rows[1:]+rows[:1])))
                    if pieces(signal, bound) > breaks+1:
                        continue
                for m in range(max(0, j+c-width), j):
                    if primitive(tuple(u[:m] for u in rows)) in reached[m]:
                        reached[j].add(primitive(tuple(u[:j] for u in rows)))
                        break
    return bool(reached[len(x)])


def erodible(rows):
    return all(any(sum(x[:j]) == j for x in rows) for j in range(1, len(rows[0])))


class TowerTest(unittest.TestCase):
    def test_direct_oracle(self):
        for n in range(1, 7):
            for x in states(n):
                for args in ((2, 0, 3, 0), (3, 1, 2, 2), (4, 2, 5, 1)):
                    result = count(x, *args)
                    self.assertEqual(result is not None, direct(x, *args), (x, args))
                    if result:
                        rows = orbit(x)
                        self.assertEqual(result.period, len(rows))
                        self.assertEqual(result.erodible, erodible(rows))
                        bits = tuple(y[-1] for y in rows)
                        self.assertEqual(result.terminal_period, len(primitive(bits)))
                        self.assertEqual(result.visits(2*len(rows)+1), 2*sum(bits)+bits[0])
                        for t, y in enumerate(rows):
                            self.assertEqual(result.at(t-len(rows)), y)

    def test_divider(self):
        z = (0, 1, 2, 3, 0)
        x = state(z)
        tower = count(x, 14, 2, 56, 200)
        expected = lap(z)
        self.assertTrue(tower.erodible)
        self.assertEqual(tower.period, expected.period)
        self.assertEqual(tower.visits(tower.period), expected.visits)
        self.assertEqual(len(tower.levels), len(z)+1)
        self.assertTrue(all(len(level.cap) == 2 for level in tower.levels[:-1]))
        ticks = 10**120+123
        y = x
        for _ in range(ticks % tower.period):
            y = inverse_sweep(y)
        self.assertEqual(tower.at(ticks), y)
        self.assertEqual(tower.visits(ticks),
                         ticks//tower.period*expected.visits+tower.visits(ticks % tower.period))

    def test_halves(self):
        def shorten(y):
            k = 4 if y[0] else 6
            bit = int(sum(y[:k]) == 4)
            return y[:k]+(bit, bit)

        for row in (SEED, *ROWS, *HIDDEN[1:]):
            for active in (False, True):
                if active and row not in ROWS:
                    continue
                tape, nxt = _block(row, active)
                y = shorten(tape[0])
                for x, symbol in zip(tape, PACKET if active else IDLE):
                    self.assertEqual(len(y)-sum(y), len(x)-sum(x))
                    self.assertEqual(y[:-2], x[:len(y)-2])
                    y = _gate(y, symbol)
                self.assertEqual(y, shorten(nxt))
        x = state((0,))
        self.assertIsNone(count(x, 8, 1, 56, 200))
        self.assertEqual(count(x, 8, 2, 56, 200).period, 224)

    def test_rejections(self):
        for args in (((), 1, 0, 1, 0), ((2, 1), 1, 0, 1, 0),
                     ((1,), 1, -1, 1, 0), ((1,), 1, 0, 0, 0)):
            with self.assertRaises(ValueError):
                count(*args)
        tower = count((1,), 1, 0, 1, 0)
        with self.assertRaises(ValueError):
            tower.visits(-1)
        with self.assertRaises(ValueError):
            tower.at(1.0)
