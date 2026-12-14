"""Check the bit-plane histories against independent whole transfer lists."""

import unittest

from carry_return_bits import CARRY, FIRST, MARK, OUT, SECOND, Digits, Verify, advance, key
from carry_return_masks import DELAY, TIME, initial
from local_history_words import Words
from snaperz import reference_count
from test_carry_return_masks import observations


def digits(n, laps=1):
    path, data = observations(n, laps)
    for i in range(n):
        for j in range(2):
            amounts = data.pop((i, TIME+2*j), [])
            marked = data.pop((i, DELAY+2*j), [])
            for t in range(max(1, (n-1).bit_length())):
                place = 1 << t
                if amounts:
                    data[i, key(j, t, OUT)] = [(l, (g-1)//place % 2) for l, g in amounts]
                if not marked:
                    continue
                u = [(g-1)//place % 2 if g else -1 for _, g in marked]
                data[i, key(j, t, MARK)] = u
                # Incoming carry from the three truncated lower parts.
                r = [(c % place + (g-c) % place - g % place)//place
                     for c, g in marked]
                r = [int(g > 0 and not g % place)-v for v, (_, g) in zip(r, marked)]
                if t:
                    data[i, key(j, t, CARRY)] = r
                data[i, key(j, t, FIRST)] = [
                    c//place % 2 + (g-c)//place % 2 for c, g in marked]
                data[i, key(j, t, SECOND)] = [max(0, a)+b for a, b in zip(u, r)]
    return path, data


class BitClocks(unittest.TestCase):
    def test_prefixes(self):
        for n in range(1, 13):
            path, data = digits(n)
            w = Words()
            v = Verify(w)
            offers = {k: w.build(s) for k, s in data.items()}
            tails, counts = initial(n), {}
            for t, row in enumerate(path):
                frame = v.prefix(n, offers, t)
                self.assertEqual(frame.tails, tails)
                self.assertEqual(frame.counts, counts)
                self.assertEqual(tuple(s.x for s in tails), row)
                if t+1 < len(path):
                    tails, records = advance(tails)
                    for k, c in records.items():
                        pos = counts.get(k, 0)
                        self.assertEqual(data[k][pos], c)
                        counts[k] = pos+1
            self.assertEqual(counts, {k: len(s) for k, s in data.items()})
            self.assertIsNone(v.prefix(n, offers, len(path)))

    def test_corruption(self):
        n = 7
        path, data = digits(n)
        w = Words()
        v = Verify(w)
        offers = {k: w.build(s) for k, s in data.items()}
        for k, seq in data.items():
            if k[1] >= 0:
                continue
            j = len(seq)//2
            c = seq[j]
            variants = [(1-c[0], c[1]), (c[0], 1-c[1])] if type(c) is tuple else [c+1, c-1]
            for other in variants:
                bad = {**offers, k: w.build(seq[:j]+[other]+seq[j+1:])}
                self.assertIsNone(v.prefix(n, bad, len(path)-1), (k, j, c, other))
            self.assertIsNone(v.prefix(n, {**offers, k: w.build(seq[:j])}, len(path)-1))

    def test_powers(self):
        n = 7
        path, data = digits(n)
        _, both = digits(n, 2)
        w = Words()
        v = Verify(w)
        repeat = {k: w.build(both[k][len(s):]) for k, s in data.items()}
        for _ in range(38):
            repeat = {k: w.join(x, x) for k, x in repeat.items()}
        offers = {k: w.join(w.build(s), repeat[k]) for k, s in data.items()}
        ticks = (len(path)-1)*((1 << 38)+1)-3
        self.assertIsNone(v.prefix(n, offers, ticks))
        frame = v.prefix(n, offers, ticks, exclude_return=False)
        self.assertEqual(tuple(s.x for s in frame.tails), path[-4])

    def test_discovers(self):
        counter = Digits()
        for n in range(1, 14):
            self.assertEqual(counter.packed(n), reference_count(n))
            _, data = digits(n)
            w = counter.words
            self.assertEqual(data.keys(), counter.histories.keys())
            for k, seq in data.items():
                self.assertTrue(w.equal(w.build(seq), counter.histories[k].data), (n, k))
        self.assertGreater(counter.work.copied, 0)
