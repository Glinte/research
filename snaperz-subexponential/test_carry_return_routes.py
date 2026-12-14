from collections import defaultdict
from dataclasses import replace
from random import Random
import unittest

from carry_return_routes import (
    D, FROM, J, LEFT, RIGHT, TO, U, RouteCheck, Routes, routed_events,
)
from local_history_words import Words
from rank_cover import step
from snaperz import reference_count


def lap(n):
    streams = defaultdict(list)
    row = (0,)*n
    states = [row]
    while True:
        after, records = routed_events(row)
        assert after == step(row)
        states.append(after)
        for key, letter in records.items():
            streams[key].append(letter)
        if not after[-1]:
            return streams, states
        row = after


class RouteTests(unittest.TestCase):
    def test_packed(self):
        t = Routes()
        for n in range(1, 14):
            self.assertEqual(t.packed(n), reference_count(n))
        self.assertGreater(t.work.longest, 1)

    def test_prefixes(self):
        rng = Random(31)
        for n in range(2, 17):
            streams, states = lap(n)
            w = Words()
            data = {k: w.build(x) for k, x in streams.items()}
            check = RouteCheck(w)
            p = len(states)-1
            for t in (range(1, p) if n < 12 else rng.sample(range(1, p), 8)):
                self.assertEqual(check.prefix(n, data, t).row, states[t])
            self.assertIsNone(check.prefix(n, data, p))
            full = check.prefix(n, data, p, exclude_return=False)
            self.assertEqual(full.row, states[0])
            self.assertEqual(full.counts, {k: len(v) for k, v in streams.items()})

    def test_corruption(self):
        n = 7
        streams, states = lap(n)
        w = Words()
        data = {k: w.build(x) for k, x in streams.items()}
        check = RouteCheck(w)
        p = len(states)-1
        for key, word in streams.items():
            for i, e in enumerate(word):
                if key[1] in (LEFT, RIGHT):
                    changes = [replace(e, direct=not e.direct)]
                    changes.extend(replace(e, motion=k) for k in (U, D, J) if k != e.motion)
                elif key[1] == TO:
                    changes = [replace(e, hit=not e.hit)]
                    changes.extend(replace(e, tag=k) for k in range(3) if k != e.tag)
                else:
                    self.assertEqual(key[1], FROM)
                    changes = [replace(e, start=not e.start)]
                    changes.extend(replace(e, level=k) for k in range(3) if k != e.level)
                for other in changes:
                    altered = data.copy()
                    altered[key] = w.build(word[:i] + [other] + word[i+1:])
                    self.assertIsNone(check.prefix(n, altered, p, exclude_return=False),
                                      (key, i, e, other))

    def test_compressed(self):
        n = 9
        streams, states = lap(n)
        w = Words()
        data = {k: w.build(x) for k, x in streams.items()}
        check = RouteCheck(w)
        for _ in range(35):
            data = {k: w.join(x, x) for k, x in data.items()}
        length = (len(states)-1) << 35
        self.assertIsNone(check.prefix(n, data, length))
        self.assertEqual(check.prefix(n, data, length-3, exclude_return=False).row, states[-4])
