"""Check the even-width counter against every tick of short packed laps."""

import unittest
from itertools import combinations

from local_history_words import Words
from rank_positive import Positive, Site, Verify, step
from snaperz import reference_count, sweep
from test_support_product import repeat


def reference(rows, t):
    """Read each run back to its birth to avoid using the online mode."""
    row, nxt = rows[t:t+2]
    tails, records = [], {}
    for i, x in enumerate(row):
        start = t
        while start and x and rows[start-1][i]:
            start -= 1
        # At even width selection is the parity of the initial pile.
        selected = bool(x and rows[start][i] % 2 == 0)
        right = i+1
        u = int(right < len(row) and row[right] > 0)
        v = int(right < len(row) and nxt[right] > 0)
        hit = int(i > 0 and x > 0 and row[i-1] > 0)
        records[i, 0] = (int(x > 0), int(nxt[i] > 0), hit, int(selected),
                         0 if selected else u, 0 if selected else v)
        records[i, 1] = (1, hit, u, v) if selected else (0, 0, 0, 0)
        prior = any(right == len(row) or not r[right] for r in rows[start:t])
        if not u and v:
            first = int(i > 0 and selected and not prior)
            records[right, 2] = (nxt[right], int(selected), first)
        mode = 0
        if i and selected and nxt[i]:
            mode = 2 if prior or not u else 1
        tails.append(Site(nxt[i], mode))
    return tuple(tails), records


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
    for t, old in enumerate(inverse[:-1]):
        after, records = reference(inverse, t)
        assert step(tails[-1]) == (after, records), (n, t)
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

    def test_birth_amount_order(self):
        # Swap distinct amounts while preserving every flag, receiver
        # selection and total on each tape.
        n = 8
        tails, tapes, _, _ = lap(n)
        w = Words()
        data = {k: w.build(v) for k, v in tapes.items()}
        verify = Verify(w, n)
        tested = set()
        for i in range(1, n):
            key = i, 2
            tape = tapes[key]
            for a, b in combinations(range(len(tape)), 2):
                (h, *flags), (other, *rest) = tape[a], tape[b]
                if flags != rest or h == other or h % 2 != other % 2:
                    continue
                altered = tape.copy()
                altered[a], altered[b] = tape[b], tape[a]
                bad = {**data, key: w.build(altered)}
                self.assertIsNone(verify.prefix(bad, len(tails)-1), (i, a, b))
                tested.add(tuple(flags))
        self.assertEqual(tested, {(0, 0), (1, 0), (1, 1)})

    def test_compressed_repetitions(self):
        n = 4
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
        for key in data:
            end = (copies-1)*counts[-1][key]+counts[-4][key]
            self.assertEqual(frame.counts[key], end)
        for key in ((n-1, 0), (n-1, 1), (1, 2)):
            end, word = frame.counts[key], data[key]
            _, change = next(mutations(key, w.at(word, end-1)))
            altered = w.join(w.slice(word, 0, end-1), w.letter(change))
            self.assertIsNone(verify.prefix({**data, key: altered}, ticks, unique=False), key)

    def test_discovery(self):
        for n in range(2, 15, 2):
            counter = Positive()
            self.assertEqual(counter.packed(n), reference_count(n))
            _, tapes, _, _ = lap(n)
            w = counter.words
            for key, tape in tapes.items():
                self.assertTrue(w.equal(counter.histories[key].data, w.build(tape)), (n, key))
        self.assertGreater(counter.work.copied, 0)

    def test_width(self):
        for n in (1, 3, 5, 13):
            with self.assertRaises(ValueError):
                Positive().packed(n)
            with self.assertRaises(ValueError):
                Verify(Words(), n)
