import random
from collections import defaultdict
from dataclasses import replace
from unittest import TestCase

from local_history_words import Words
from mass_kernel_positions import D, EDGE, J, SITE, U, PositionCheck, PositionHistories, events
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


class PositionTests(TestCase):
    def test_packed(self):
        table = PositionHistories()
        for n in range(1, 14):
            self.assertEqual(table.packed(n), reference_count(n))
        self.assertGreater(table.work.copied, 0)

    def test_prefixes(self):
        rng = random.Random(127)
        for n in range(2, 16):
            w = Words()
            check = PositionCheck(w)
            rows, streams = lap(n)
            words = {k: w.build(s) for k, s in streams.items()}
            p = len(rows)-1
            ticks = range(1, p) if n < 10 else rng.sample(range(1, p), 6)
            for t in ticks:
                self.assertEqual(check.prefix(n, words, t).row, rows[t])
            self.assertIsNone(check.prefix(n, words, p))
            found = check.prefix(n, words, p, exclude_return=False)
            self.assertEqual(found.row, rows[0])
            self.assertEqual(found.counts, {k: len(v) for k, v in streams.items()})

    def test_corruption(self):
        n = 7
        w = Words()
        check = PositionCheck(w)
        rows, streams = lap(n)
        data = {k: w.build(s) for k, s in streams.items()}
        ticks = len(rows)-1

        def mutate(**fields):
            s = streams[k].copy()
            s[offset] = replace(s[offset], **fields)
            self.assertIsNone(check.prefix(n, data | {k: w.build(s)}, ticks, exclude_return=False))

        for k, s in streams.items():
            i, track, z = k
            self.assertIsNone(check.prefix(n, data | {k: w.build(s[:-1])}, ticks, exclude_return=False))
            for offset, event in enumerate(s):
                if track in (SITE, EDGE):
                    mutate(resume=not event.resume)
                    for move in (D, U, J):
                        if event.move != move:
                            mutate(move=move)
                if track == SITE:
                    mutate(left=not event.left)
                    for field in ("route", "prior"):
                        q = getattr(event, field)
                        target = (q.target+1) % q.cut
                        mutate(**{field: replace(q, target=target)})
                        mutate(**{field: replace(q, base=q.base+1)})
                        if i+1 < n:
                            cut = i+1 if q.cut > i+1 else n
                            mutate(**{field: replace(q, cut=cut)})
                elif track == EDGE:
                    mutate(parent=U if event.parent != U else D)
                else:
                    mutate(old=(event.old+1) % (i+1))
                    mutate(new=(event.new+1) % (i+1))
                    if i >= 3:
                        mutate(cut=1 if event.cut > 1 else i-1)

    def test_compressed(self):
        n = 5
        w = Words()
        check = PositionCheck(w)
        rows, streams = lap(n)
        data = {k: w.build(s) for k, s in streams.items()}
        ticks = len(rows)-1
        for _ in range(31):
            data = {k: w.join(x, x) for k, x in data.items()}
            ticks *= 2
        self.assertIsNone(check.prefix(n, data, ticks))
        found = check.prefix(n, data, ticks-7, exclude_return=False)
        self.assertEqual(found.row, rows[-8])
