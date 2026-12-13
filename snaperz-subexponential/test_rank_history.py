"""Independent checks for position-indexed particle history counters."""

import unittest
from itertools import product
from random import Random

from rank_history import D, F, J, U, Visit, Walks, Words


def direct(stacks, ticks):
    j = 0
    counts = [0]*len(stacks)
    for _ in range(ticks):
        if counts[j] == len(stacks[j]):
            return None
        m = stacks[j][counts[j]]
        counts[j] += 1
        if m in (U, D):
            j += m
            if not 0 <= j < len(stacks):
                return None
    return j, counts


class WalkTests(unittest.TestCase):
    def setUp(self):
        self.words = Words()
        self.walks = Walks(self.words)

    def check(self, stacks):
        offers = [self.words.build(Visit(m, 0, 0) for m in stack) for stack in stacks]
        for t in range(sum(map(len, stacks))+2):
            answer = direct(stacks, t)
            self.assertEqual(self.walks.read(offers, t), answer, (stacks, t))
            if answer is None:
                break
            j, counts = answer
            self.assertEqual(self.walks.exits(offers, j, counts[j]), counts)

    def test_short(self):
        for moves in product((U, D, F), repeat=6):
            self.check([moves[:2], moves[2:4], moves[4:]])

    def test_broken_and_complete(self):
        rng = Random(87)
        for _ in range(120):
            n = rng.randrange(2, 9)
            stacks = [[] for _ in range(n)]
            j = 0
            for _ in range(70):
                m = rng.choice([F, J] + [U]*(j > 0) + [D]*(j < n-1))
                stacks[j].append(m)
                if m in (U, D):
                    j += m
            self.check(stacks)
            stacks[rng.randrange(n)].clear()
            self.check(stacks)

    def test_large(self):
        w = self.words
        offers = [w.build(Visit(m, 0, 0) for m in row)
                  for row in ((F, D), (D, U), (F, F, U))]
        for _ in range(90):
            offers = [w.join(x, x) for x in offers]
        laps = 1 << 90
        self.assertEqual(self.walks.read(offers, 7*laps-1),
                         (1, [2*laps, 2*laps-1, 3*laps]))
        self.assertEqual(self.walks.read(offers, 7*laps),
                         (0, [2*laps, 2*laps, 3*laps]))
        self.assertIsNone(self.walks.read(offers, 7*laps+1))


if __name__ == "__main__":
    unittest.main()
