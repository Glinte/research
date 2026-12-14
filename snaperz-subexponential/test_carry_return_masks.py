"""Check thresholds independently from discharges and the support diagram."""

import unittest

from carry_return_gaps import DROP, WALK
from carry_return_masks import (
    BASE, DELAY, GAIN, MASK, MASS, PENDING, TIME, Thresholds, Verify, advance, initial,
)
from local_history_words import Words
from snaperz import reference_count
from test_carry_return_gaps import trace


def observations(n, laps=1):
    path, raw = trace(n, laps)
    words = {k: v for k, v in raw.items() if k[1] == WALK}
    for i in range(n):
        def add(key, c):
            words.setdefault((i, key), []).append(c)

        fresh = int(i > 0)
        for x, left, k, c, g in raw.get((i, DROP), []):
            add(DROP, (left, int(x > 1)))
            add(GAIN, (left, c))
            if g:
                add(TIME, (left, g))
            if left:
                add(DELAY, (c, g))
            if x > 1:
                add(MASS, (fresh, x-1))
            if fresh:
                add(BASE, (c, x-1))
            fresh = left
            for j in [*range(i+2, n), n+1]:
                if k >= j:
                    add(MASK+j, (1 if x > 1 else -left, int(k == j)))

        for t, x in enumerate(path[:-1]):
            if not x[i]:
                continue
            if (i == 0 or not x[i-1]) and i+1 < n and x[i+1]:
                add(PENDING, 0)
            if i and x[i-1] and not (t and path[t-1][i-1] and path[t-1][i]):
                add(PENDING, 1)
    return path, words


def variants(key, c):
    kind = key[1]
    if kind == PENDING:
        return [1-c]
    if kind == WALK:
        return [x for x in (-1, 0, 1) if x != c]
    a, b = c
    if kind >= MASK:
        return [(a, 1-b)] + [(x, b) for x in (-1, 0, 1) if x != a]
    if kind in (BASE, DELAY):
        return [(a, b+1), (a+1, b), (a, max(0, b-1))]
    if kind == DROP:
        return [(1-a, b), (a, 1-b)]
    return [(1-a, b), (a, b+1), (a, max(0, b-1))]


class Masks(unittest.TestCase):
    def test_prefixes(self):
        for n in range(1, 14):
            path, data = observations(n)
            w = Words()
            v = Verify(w)
            offers = {key: w.build(seq) for key, seq in data.items()}
            tails, counts = initial(n), {}
            for t, row in enumerate(path):
                frame = v.prefix(n, offers, t)
                self.assertEqual(frame.tails, tails)
                self.assertEqual(frame.counts, counts)
                self.assertEqual(tuple(s.x for s in tails), row)
                if t+1 < len(path):
                    tails, records = advance(tails)
                    for key, c in records.items():
                        pos = counts.get(key, 0)
                        self.assertEqual(data[key][pos], c)
                        counts[key] = pos+1
            self.assertEqual(counts, {key: len(seq) for key, seq in data.items()})
            self.assertIsNone(v.prefix(n, offers, len(path)))

    def test_bad_records(self):
        for n in range(2, 9):
            path, data = observations(n)
            w = Words()
            v = Verify(w)
            offers = {key: w.build(seq) for key, seq in data.items()}
            for key, seq in data.items():
                for j, c in enumerate(seq):
                    for other in variants(key, c):
                        if other != c:
                            bad = {**offers, key: w.build(seq[:j]+[other]+seq[j+1:])}
                            frame = v.prefix(n, bad, len(path)-1)
                            self.assertIsNone(frame, (n, key, j, c, other))
                    short = {**offers, key: w.build(seq[:j])}
                    self.assertIsNone(v.prefix(n, short, len(path)-1))

    def test_powers(self):
        n = 7
        path, data = observations(n)
        _, both = observations(n, 2)
        w = Words()
        v = Verify(w)
        repeat = {key: w.build(both[key][len(seq):]) for key, seq in data.items()}
        for _ in range(50):
            repeat = {key: w.join(x, x) for key, x in repeat.items()}
        offers = {key: w.join(w.build(seq), repeat[key]) for key, seq in data.items()}
        ticks = (len(path)-1)*((1 << 50)+1)-3
        self.assertIsNone(v.prefix(n, offers, ticks))
        frame = v.prefix(n, offers, ticks, exclude_return=False)
        self.assertEqual(tuple(s.x for s in frame.tails), path[-4])

    def test_discovers(self):
        table = Thresholds()
        longest = conflicts = 0
        for n in range(1, 17):
            self.assertEqual(table.packed(n), reference_count(n))
            longest = max(longest, table.work.longest)
            conflicts += table.work.conflicts
            _, data = observations(n)
            w = table.words
            self.assertEqual(data.keys(), table.histories.keys())
            for key, seq in data.items():
                self.assertTrue(w.equal(w.build(seq), table.histories[key].data), (n, key))
        self.assertGreater(longest, 1)
        self.assertGreater(conflicts, 0)
