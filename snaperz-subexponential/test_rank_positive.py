"""Check the even-width counter against every tick of short packed laps."""

import unittest
from itertools import pairwise

from local_history_words import Words
from rank_positive import Positive, Site, Verify, step
from snaperz import reference_count, sweep
from test_support_product import repeat


def lap(n):
    root = (n,)+(0,)*(n-1)
    forward = [root]
    while (row := sweep(forward[-1])) != root:
        forward.append(row)
    inverse = [root, *reversed(forward[1:]), root]
    tails = [tuple(map(Site, root))]
    tapes = {(i, j): [] for i in range(n) for j in range(3)}
    counts = [dict.fromkeys(tapes, 0)]
    parity = [0]
    for old, new in pairwise(inverse):
        after, records = step(tails[-1])
        assert tuple(s.x for s in after) == new
        expected = {(i, j) for i in range(n) for j in range(2)}
        for i, (x, y) in enumerate(zip(old, new)):
            if not x and y:
                expected.add((i, 2))
                amount, selected, first = records[i, 2]
                assert amount == y and selected in (0, 1)
                assert first in (0, 1) and (selected or not first)
        assert set(records) == expected
        for key, letter in records.items():
            tapes[key].append(letter)
        tails.append(after)
        counts.append({k: len(v) for k, v in tapes.items()})
        parity.append(parity[-1] ^ old[-1])
    assert not tapes[0, 2]
    assert tails[-1] == tails[0]
    return tails, tapes, counts, parity


def mutations(key, record):
    for field, value in enumerate(record):
        changed = list(record)
        if key[1] == 2 and field == 0:
            changed[field] = 2 if value == 1 else value-1
        else:
            changed[field] ^= 1
        yield field, tuple(changed)


class PositiveTests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(2, 13, 2):
            tails, tapes, counts, parity = lap(n)
            w = Words()
            data = {k: w.build(v) for k, v in tapes.items()}
            verify = Verify(w, n)
            for t, state in enumerate(tails):
                exact = {k: w.slice(v, 0, counts[t][k]) for k, v in data.items()}
                for offer in (exact, data):
                    frame = verify.prefix(offer, t)
                    self.assertIsNotNone(frame, (n, t))
                    self.assertEqual(frame.tails, state)
                    self.assertEqual(frame.parity, parity[t])
                    self.assertEqual(frame.counts, counts[t])
            self.assertIsNone(verify.prefix(data, len(tails)))

    def test_corruption(self):
        n = 8
        tails, tapes, counts, _ = lap(n)
        w = Words()
        data = {k: w.build(v) for k, v in tapes.items()}
        verify = Verify(w, n)
        period = len(tails)-1
        for key, tape in tapes.items():
            for i, record in enumerate(tape):
                consumed = next(t for t, c in enumerate(counts) if c[key] > i)
                for field, change in mutations(key, record):
                    altered = tape.copy()
                    altered[i] = change
                    bad = {**data, key: w.build(altered)}
                    for t in (consumed, period):
                        self.assertIsNone(verify.prefix(bad, t), (key, i, field, t))
                short = {**data, key: w.slice(data[key], 0, i)}
                self.assertIsNone(verify.prefix(short, consumed), (key, i))

    def test_compressed_repetitions(self):
        n = 6
        tails, tapes, counts, parity = lap(n)
        p = len(tails)-1
        copies = 1 << 35
        w = Words()
        data = {k: repeat(w, w.build(v), copies) for k, v in tapes.items()}
        verify = Verify(w, n)
        ticks = copies*p-3
        self.assertIsNone(verify.prefix(data, ticks))
        frame = verify.prefix(data, ticks, unique=False)
        self.assertIsNotNone(frame)
        self.assertEqual(frame.tails, tails[-4])
        self.assertEqual(frame.parity, parity[-1] ^ parity[-4])
        for key, word in data.items():
            end = (copies-1)*counts[-1][key]+counts[-4][key]
            self.assertEqual(frame.counts[key], end)
            if not end:
                continue
            _, change = next(mutations(key, w.at(word, end-1)))
            altered = w.join(w.slice(word, 0, end-1), w.letter(change))
            self.assertIsNone(verify.prefix({**data, key: altered}, ticks, unique=False), key)

    def test_discovery(self):
        for n in range(2, 15, 2):
            self.assertEqual(Positive().packed(n), reference_count(n))

    def test_width(self):
        for n in (1, 3, 5, 13):
            with self.assertRaises(ValueError):
                Positive().packed(n)
