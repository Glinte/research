from collections import defaultdict
from dataclasses import fields, replace
from random import Random
import unittest

from carry_return_branches import BranchCheck, Branches, Route, events
from local_history_words import Words
from rank_cover import step
from snaperz import reference_count


def lap(n):
    streams = defaultdict(list)
    row = (0,)*n
    rows = [row]
    while True:
        after, records = events(row)
        assert after == step(row)
        for key, letter in records.items():
            streams[key].append(letter)
        rows.append(after)
        if not after[-1]:
            return streams, rows
        row = after


def changes(letter):
    for key in fields(letter):
        x = getattr(letter, key.name)
        if isinstance(x, Route):
            for other in changes(x):
                yield replace(letter, **{key.name: other})
        else:
            yield replace(letter, **{key.name: not x if isinstance(x, bool) else x+1})


class SplitTests(unittest.TestCase):
    def test_packed(self):
        table = Branches()
        for n in range(1, 14):
            self.assertEqual(table.packed(n), reference_count(n))
        self.assertGreater(table.work.copied, 0)

    def test_prefixes(self):
        rng = Random(23)
        for n in range(2, 17):
            streams, rows = lap(n)
            w = Words()
            data = {k: w.build(x) for k, x in streams.items()}
            check = BranchCheck(w)
            p = len(rows)-1
            for t in (range(1, p) if n < 10 else rng.sample(range(1, p), 8)):
                self.assertEqual(check.prefix(n, data, t).row, rows[t])
            self.assertIsNone(check.prefix(n, data, p))
            full = check.prefix(n, data, p, exclude_return=False)
            self.assertEqual(full.row, rows[0])
            self.assertEqual(full.counts, {k: len(v) for k, v in streams.items()})

    def test_corruption(self):
        n = 6
        streams, rows = lap(n)
        w = Words()
        data = {k: w.build(x) for k, x in streams.items()}
        check = BranchCheck(w)
        p = len(rows)-1
        for key, word in streams.items():
            corrupted = data.copy()
            corrupted[key] = w.build(word[:-1])
            self.assertIsNone(check.prefix(n, corrupted, p, exclude_return=False))
            for i, e in enumerate(word):
                for other in changes(e):
                    corrupted[key] = w.build(word[:i] + [other] + word[i+1:])
                    self.assertIsNone(check.prefix(n, corrupted, p, exclude_return=False),
                                      (key, i, e, other))

    def test_compressed(self):
        n = 7
        streams, rows = lap(n)
        w = Words()
        data = {k: w.build(x) for k, x in streams.items()}
        check = BranchCheck(w)
        for _ in range(17):
            data = {k: w.join(x, x) for k, x in data.items()}
        p = (len(rows)-1) << 17
        self.assertIsNone(check.prefix(n, data, p))
        self.assertEqual(check.prefix(n, data, p-7, exclude_return=False).row, rows[-8])
