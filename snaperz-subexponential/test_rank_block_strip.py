"""Verify the six-site reflected strip separating ordinary and paired mass scores."""

from itertools import accumulate, product
from unittest import TestCase

from test_rank_block_mass import lap

N = 22
PERIOD = 940
CUTS = range(11, 18)
TYPES = tuple(product((0, 1), repeat=2))


def pieces():
    rows = lap(N)
    assert len(rows) == PERIOD
    base = [tuple(accumulate(row, initial=0)) for row in rows]
    changed = [list(row) for row in base]
    for t in range(723, 730):
        changed[t][13:18] = base[t-204][13:18]
    for t, value in enumerate((12, 12, 13, 14, 12, 12), 723):
        changed[t][11] = value
    for t, value in enumerate((13, 14, 14, 14, 13), 724):
        changed[t][12] = value

    mirror = [list(row) for row in base]
    for t, row in enumerate(changed):
        for j in CUTS:
            for h in range(1, N+1):
                delta = (row[j] >= h) - (base[t][j] >= h)
                mirror[(h-N-t) % PERIOD][j] += delta

    return {
        (a, b): [
            {j: x[j] + a*(y[j]-x[j]) + b*(z[j]-x[j]) for j in CUTS}
            for x, y, z in zip(base, changed, mirror, strict=True)
        ]
        for a, b in TYPES
    }


def mass(row):
    return row[17] - row[13]


def first_pile(row):
    return row[14] - row[13]


def triples(word):
    values = [tuple(row[j] for j in range(12, 18)) for row in word]
    values += values[:2]
    return {(t % 2, *values[t:t+3]) for t in range(PERIOD)}


class StripTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.words = pieces()

    def test_strip(self):
        for word in self.words.values():
            self.assertEqual(word[:32], self.words[0, 0][:32])
            self.assertEqual(word[-32:], self.words[0, 0][-32:])
            for j in CUTS:
                self.assertEqual(min(row[j] for row in word), j)
            flux = [
                {j: row[j]-word[(t+1) % PERIOD][j] for j in CUTS}
                for t, row in enumerate(word)
            ]
            # The right support starts empty. Advance it by its incoming flux.
            support = [False]
            for t, flow in enumerate(flux):
                f = flow[17]
                following = flux[(t+1) % PERIOD][17]
                support.append(f > 0 or f == 0 and support[t] or f < 0 and following < 0)
            self.assertFalse(support[-1])

            for t, row in enumerate(word):
                self.assertTrue(all(j <= row[j] <= N for j in CUTS))
                self.assertTrue(all((j+t) % 2 == 0 or row[j] % 2 == 0 for j in CUTS))
                piles = {j: row[j+1]-row[j] for j in range(11, 17)}
                # Witnesses for this transition only at the two exterior sites.
                f = flux[t][11]
                piles[10] = f+1 if f > 0 else int(f != 0 or flux[t-1][11] < 0)
                piles[17] = int(support[t]) * (1 + ((17+t) % 2 == 0 and not piles[16]))
                self.assertGreaterEqual(row[11]-piles[10], 10)
                self.assertLessEqual(row[17]+piles[17], N)
                self.assertGreaterEqual(min(piles.values()), 0)
                for j in CUTS:
                    x, y = piles[j-1], piles[j]
                    self.assertEqual(flux[t][j], x*(y == 0)-(x > 0))
                    if (j+t) % 2 == 0:
                        self.assertTrue((x == 0 and y % 2 == 0) or x % 2 == y % 2 == 1)

    def test_rank_reflection(self):
        for a, b in TYPES:
            word = self.words[a, b]
            opposite = self.words[b, a]
            for t, row in enumerate(word):
                for h in range(1, N+1):
                    target = h-N-t
                    if not -PERIOD <= target < 0:
                        for other in self.words.values():
                            self.assertEqual(other[target % PERIOD], opposite[target % PERIOD])
                    for j in CUTS:
                        self.assertEqual(row[j] >= h, opposite[target % PERIOD][j] >= h)

    def test_readings(self):
        known = triples(self.words[0, 0])
        for a, b in TYPES:
            word = self.words[a, b]
            self.assertTrue(triples(word) <= known)
            self.assertEqual(list(map(mass, word)), list(map(mass, self.words[0, b])))
            self.assertEqual(mass(word[205]), 2+b)
            self.assertEqual(first_pile(word[205]), 1+b)
            self.assertEqual(first_pile(word[725]), 2*a)
            for t in (723, 729):
                self.assertEqual([word[t][j] for j in range(13, 18)],
                                 [self.words[0, 0][t][j] for j in range(13, 18)])
            if a:
                self.assertEqual([row[17]-row[16] for row in word[722:728]], [2, 1, 2, 1, 2, 3])
