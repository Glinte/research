"""Check the constant-alphabet gain histories from literal support diagrams."""

import unittest

import carry_return_masks as masks
from carry_return_gains import GAIN, HIGH, INC, LEFT, PLAIN, SUM, Gains, Verify, advance
from local_history_words import Words
from snaperz import reference_count
from test_carry_return_bits import digits


def records(n, laps=1):
    path, data = digits(n, laps)
    for i in range(n):
        def add(kind, t, letter):
            data.setdefault((i, (kind, t)), []).append(letter)

        data.pop((i, masks.PENDING), None)
        places = range(max(1, (n-1).bit_length()))
        for l, c in data.pop((i, masks.GAIN), []):
            prior = int(c > 0)
            for t in places:
                b = (c >> t) & 1
                u = ((c-1) >> t) & 1 if c else 0
                add(GAIN, t, (l, b))
                add(PLAIN, t, (l, u if c else -1))
                add(INC, t, (u, prior))
                prior = prior & u
                if not i:
                    above = int(c//(2 << t) == (n-1)//(2 << t))
                    add(HIGH, t, (b, above))

        gains = 0
        for t, x in enumerate(path[:-1]):
            l = i and x[i-1]
            if x[i] and not l:
                add(LEFT, 0, 0)
            if x[i] and not l and i+1 < n and x[i+1]:
                for j in places:
                    if (gains+1) >> j != gains >> j:
                        add(SUM, j, 0)
                gains += 1
            else:
                gains = 0
            if l and x[i] and not (t and path[t-1][i-1] and path[t-1][i]):
                add(LEFT, 0, 1)
                for j in places:
                    add(SUM, j, 1)
    return path, data


class GainCheck(unittest.TestCase):
    def test_prefixes(self):
        for n in range(1, 13):
            path, data = records(n)
            w = Words()
            v = Verify(w)
            offers = {k: w.build(s) for k, s in data.items()}
            tails, counts = masks.initial(n), {}
            for t, row in enumerate(path):
                frame = v.prefix(n, offers, t)
                self.assertEqual(frame.tails, tails)
                self.assertEqual(frame.counts, counts)
                self.assertEqual(tuple(s.x for s in tails), row)
                if t+1 < len(path):
                    tails, emitted = advance(tails)
                    for k, c in emitted.items():
                        pos = counts.get(k, 0)
                        self.assertEqual(data[k][pos], c)
                        counts[k] = pos+1
            self.assertEqual(counts, {k: len(s) for k, s in data.items()})
            self.assertIsNone(v.prefix(n, offers, len(path)))

    def test_corruption(self):
        n = 7
        path, data = records(n)
        w = Words()
        v = Verify(w)
        offers = {k: w.build(s) for k, s in data.items()}
        for k, seq in data.items():
            if type(k[1]) is not tuple:
                continue
            j = len(seq)//2
            c = seq[j]
            variants = [(1-c[0], c[1]), (c[0], int(c[1] != 1))] if type(c) is tuple else [1-c]
            for other in variants:
                bad = {**offers, k: w.build(seq[:j]+[other]+seq[j+1:])}
                self.assertIsNone(v.prefix(n, bad, len(path)-1), (k, j, c, other))
            self.assertIsNone(v.prefix(n, {**offers, k: w.build(seq[:j])}, len(path)-1))

    def test_powers(self):
        n = 7
        path, data = records(n)
        _, both = records(n, 2)
        w = Words()
        v = Verify(w)
        repeat = {k: w.build(both[k][len(s):]) for k, s in data.items()}
        for _ in range(32):
            repeat = {k: w.join(x, x) for k, x in repeat.items()}
        offers = {k: w.join(w.build(s), repeat[k]) for k, s in data.items()}
        ticks = (len(path)-1)*((1 << 32)+1)-3
        self.assertIsNone(v.prefix(n, offers, ticks))
        frame = v.prefix(n, offers, ticks, exclude_return=False)
        self.assertEqual(tuple(s.x for s in frame.tails), path[-4])

    def test_discovers(self):
        counter = Gains()
        for n in range(1, 14):
            self.assertEqual(counter.packed(n), reference_count(n))
            _, data = records(n)
            w = counter.words
            self.assertEqual(data.keys(), counter.histories.keys())
            for k, seq in data.items():
                self.assertLessEqual(len(set(seq)), 6)
                self.assertTrue(w.equal(w.build(seq), counter.histories[k].data), (n, k))
