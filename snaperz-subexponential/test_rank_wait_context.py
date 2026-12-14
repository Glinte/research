"""Compare the gap-window test with exhaustive comparisons of decorated codes."""

import unittest
from itertools import combinations
from random import Random

from rank_wait_context import Block, check, conflicts, encoding, reference


def explicit(blocks, radius):
    def neighborhood(word, i):
        return tuple(word[(i+d) % len(word)] for d in range(-radius, radius+1))

    h = [b.shared for b in blocks]
    c = [x for b in blocks for x in b.code]
    decorated = [neighborhood(c, i) for i in range(len(c))]
    starts = []
    pos = 0
    for i, block in enumerate(blocks):
        starts.append((neighborhood(h, i), decorated[pos:pos+len(block.code)]))
        pos += len(block.code)
    bad = set()
    for (a, x), (b, y) in combinations(starts, 2):
        if a != b or len(x) == len(y):
            continue
        if len(x) > len(y):
            x, y = y, x
        if x == y[:len(x)]:
            letters = x[0]+tuple(window[-1] for window in x[1:])
            bad.add((a, letters))
    return bad


class ContextTests(unittest.TestCase):
    def test_comparison(self):
        random = Random(933)
        for n in range(1, 25):
            for _ in range(12):
                data = []
                for i in range(n):
                    h = (random.randrange(2),)
                    s = random.randrange(2)
                    word = tuple(random.randrange(2) for _ in range(h[0]+1+s))
                    data.append(Block(h, s, word))
                for radius in (0, 1, 2, n+1):
                    self.assertEqual(conflicts(data, radius), explicit(data, radius))

    def test_witness(self):
        columns = reference["inverse_columns"](31)
        mask, expected = reference["inputs"](*columns[24:27])
        right, _ = reference["inputs"](*columns[25:28])
        data = encoding(mask, right, expected)
        self.assertEqual(data[269], Block(((), (), 1, 3), True, ((3, 2), (1, 2))))
        self.assertEqual(data[365], Block(((), (), 1, 3), False, ((3, 2),)))
        self.assertEqual(len(conflicts(data, 0)), 2)
        self.assertFalse(conflicts(data, 1))

    def test_packed(self):
        for n in range(2, 26):
            self.assertEqual(check(n, [0, 1])[-2:], (0, 0))
        self.assertEqual(check(25, [0, 1]), (25, 813, 212, 0, 0))
