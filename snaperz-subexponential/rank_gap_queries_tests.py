"""Verify the one-prefix counter and its individual suffix queries."""

import random
import unittest

from local_history import Work
from rank_cover import contacts, step
from rank_gap_queries import Queries, Suffix
from rank_gap_word import marks
from rank_merge import Run
from rank_release_images import Lap
from snaperz import reference_count


def span(row, width, ticks):
    seen = parity = 0
    peak = -1
    for _ in range(ticks):
        if row[-1] == width-1:
            parity ^= 1 << (width-1)
        row = step(row)
        seen |= contacts(row)
        peak = max(peak, row[-1])
    return Run(ticks, row, peak, parity), seen


class QueryTests(unittest.TestCase):
    def test_isolated_suffix(self):
        randomizer = random.Random(557)
        work = Work()
        for width in range(2, 13):
            for _ in range(8):
                size = randomizer.randrange(1, width+1)
                row = tuple(sorted(randomizer.randrange(width-size+j+1) for j in range(size)))
                suffix = Suffix(row, width)
                while suffix.length < 82:
                    suffix.grow(work)
                for ticks in (0, 1, 2, 12, 81, suffix.length):
                    self.assertEqual(suffix.read(ticks), span(row, width, ticks))
        self.assertGreater(work.conflicts, 0)
        self.assertGreater(work.copied, 0)

    def test_high_power(self):
        row = (3, 3)
        width = 5
        period = reference_count(2)['period']
        ticks = period*2**35+11
        suffix = Suffix(row, width)
        work = Work()
        while suffix.length < ticks:
            suffix.grow(work)
        cycle, seen = span(row, width, period)
        tail, _ = span(row, width, 11)
        self.assertEqual(suffix.read(ticks),
                         (tail._replace(ticks=ticks, peak=cycle.peak), seen))
        self.assertGreater(work.longest, 2**30)
        self.assertLess(work.rounds, 5000)

    def test_packed(self):
        for n in range(1, 24):
            table = Queries()
            self.assertEqual(table.packed(n), reference_count(n))
            words, roots = table.site_words(n)
            lap = Lap(n)
            for j, node in enumerate(roots):
                self.assertEqual(words.size[node], len(lap.rows))
                self.assertEqual([words.at(node, i) for i in range(len(lap.rows))],
                                 [row.count(j) for row in lap.rows[1:]+lap.rows[:1]])
            if n == 1:
                continue
            root = (0,)*n
            endpoints = {y for events in marks(lap.rows[1:]+[root])
                         for _, y in events.values()}
            # Each joined prefix is a rooted endpoint, possibly shorter
            # than the maximal prefix associated with that cut occurrence.
            keys = {y[:b] for y in endpoints for b in range(2, len(y)+1)}
            for row, history in table.frames.items():
                if len(history) == 1 and not history[0].right.length:
                    continue
                self.assertIn(row, keys)
                for prev, frame in zip(history, history[1:]):
                    self.assertIn(frame.left, keys)
                    self.assertGreater(len(frame.left), len(prev.left))
                    self.assertEqual((frame.prefix, frame.seen),
                                     span(row, len(row), frame.prefix.ticks))
            self.assertGreater(table.work.ties, 0)
