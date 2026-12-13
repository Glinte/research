import random
from collections import defaultdict
from dataclasses import replace
from unittest import TestCase

from local_history_words import Words
from mass_kernel_events import D, GATE, J, LEFT, RIGHT, U, EventCheck, EventHistories, events
from rank_cover import step
from snaperz import reference_count


def lap(n):
    row = (0,)*n
    states = [row]
    streams = defaultdict(list)
    while True:
        after, records = events(row)
        assert after == step(row)
        states.append(after)
        for key, letter in records.items():
            streams[key].append(letter)
        if not after[-1]:
            return states, streams
        row = after


class EventTests(TestCase):
    def test_packed(self):
        table = EventHistories()
        for n in range(1, 14):
            self.assertEqual(table.packed(n), reference_count(n))
        self.assertGreater(table.work.longest, 1)

    def test_prefixes(self):
        rng = random.Random(127)
        for n in range(2, 18):
            w = Words()
            check = EventCheck(w)
            rows, streams = lap(n)
            words = {k: w.build(s) for k, s in streams.items()}
            p = len(rows)-1
            ticks = range(1, p) if n < 13 else rng.sample(range(1, p), 8)
            for t in ticks:
                self.assertEqual(check.prefix(n, words, t).row, rows[t])
            self.assertIsNone(check.prefix(n, words, p))
            found = check.prefix(n, words, p, exclude_return=False)
            self.assertEqual(found.row, rows[0])
            self.assertEqual(found.counts, {k: len(v) for k, v in streams.items()})

    def test_corruption(self):
        n = 9
        w = Words()
        check = EventCheck(w)
        rows, streams = lap(n)
        initial = {k: w.build(s) for k, s in streams.items()}

        def mutate(keys, offset, **fields):
            data = initial.copy()
            for k in keys:
                s = streams[k].copy()
                s[offset] = fields["neighbor"] if k[1] == LEFT else replace(s[offset], **fields)
                data[k] = w.build(s)
            self.assertIsNone(check.prefix(n, data, len(rows)-1, exclude_return=False))

        for i in range(1, n):
            both = ((i, RIGHT), (i, GATE))
            for offset, event in enumerate(streams[i, GATE]):
                mutate(both, offset, resume=not event.resume)
                for motion in (D, U, J):
                    if motion != event.motion:
                        mutate(((i, GATE),), offset, motion=motion)
            for k, choices in (((i, LEFT), range(1, i)), ((i, RIGHT), range(i+1, n+1))):
                for offset, event in enumerate(streams[k]):
                    for j in choices:
                        if j != (event if k[1] == LEFT else event.neighbor):
                            mutate((k,), offset, neighbor=j)

    def test_compressed(self):
        n = 9
        w = Words()
        check = EventCheck(w)
        rows, streams = lap(n)
        data = {k: w.build(s) for k, s in streams.items()}
        ticks = len(rows)-1
        for _ in range(70):
            data = {k: w.join(x, x) for k, x in data.items()}
            ticks *= 2
        self.assertIsNone(check.prefix(n, data, ticks))
        found = check.prefix(n, data, ticks-7, exclude_return=False)
        self.assertEqual(found.row, rows[-8])
