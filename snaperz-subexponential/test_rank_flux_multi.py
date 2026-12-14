"""Verify the common-schedule fallback independently of the earlier scanners."""

import unittest
from pathlib import Path
from random import Random
from runpy import run_path
from unittest.mock import patch

from local_history_words import Words
from rank_flux_multi import (
    MultiVerify,
    MultiVisible,
    _schedule,
    conditional,
    contexts,
    phases,
    schedule_contexts,
)
from rank_visible import FluxVerify
from snaperz import reference_count
from test_rank_visible import lap, setup
from test_support_product import repeat


class MultiTests(unittest.TestCase):
    def test_packed_contexts(self):
        counts = run_path(str(Path(__file__).with_name("rank-flux-multi.py")))
        cols = [bytes(c) for c in zip(*counts["reference"]["lap"](29), strict=True)]
        events = list(counts["events"](*cols[19:22]))
        w = Words()
        raw = w.build(((m, z), u) for (m, z, u, _), *_ in events)
        long = _schedule(w, raw)
        self.assertTrue(w.equal(long, w.build(e.long for e in events)))
        visible = w.build(e.visible for e in events)
        for r, expected in ((0, (9, 6)), (1, (0, 0))):
            keys = schedule_contexts(w, visible, long, r, 4096)
            actual = counts["unresolved"](
                events, [w.at(keys, i) for i in range(len(events))]
            )
            self.assertEqual(actual, expected)

    def test_schedule(self):
        random = Random(1977)
        w = Words()
        for size in (0, 1, 5, 97):
            data = [
                (
                    (random.choice((1, 1, 1, 2, 7)), random.randint(1, 8)),
                    random.randrange(2),
                )
                for _ in range(size)
            ]
            keys = _schedule(w, w.build(data))
            long = []
            positions = []
            end = None
            tick = 0
            for i, ((m, gap), u) in enumerate(data):
                tick += gap
                if m > 1:
                    long.append((m, -1 if end is None else tick - end, u))
                    positions.append(i)
                    end = tick + m
                tick += m
            for r in (0, 1, 5, 100):
                expected = [None] * size
                for i, j in enumerate(positions):
                    expected[j] = (
                        (
                            tuple(long[max(0, i - r) : i]),
                            long[i],
                            tuple(long[i + 1 : i + 1 + r]),
                        )
                        if r
                        else long[i]
                    )
                self.assertTrue(w.equal(contexts(w, keys, r), w.build(expected)))

    def test_long_gap(self):
        w = Words()
        count = 1 << 60
        unit = repeat(w, w.letter(((1, 5), 1)), count)
        episode = w.letter(((7, 9), 1))
        keys = _schedule(w, w.join(w.join(episode, unit), episode))
        self.assertEqual(w.at(keys, count + 1), (7, 6 * count + 9, 1))
        records = contexts(w, keys, 2)
        self.assertEqual(w.at(records, 0), ((), (7, -1, 1), ((7, 6 * count + 9, 1),)))
        self.assertEqual(w.at(records, count), None)

    def test_separate_contexts(self):
        # The two A positions carry unrelated periods in different streams.
        # The next key determines whether a or I is constant there.
        w = Words()
        p, q = 33, 35
        n = p * q

        def stream(period, base, exception):
            block = w.join(repeat(w, w.build(base), period - 1), w.build(exception))
            return repeat(w, block, n // period)

        keys = repeat(w, w.build("ABAC"), n)
        a = stream(p, [1, 0, 9, 0], [3, 0, 9, 0])
        right = stream(q, [(0, 0)] * 4, [(0, 0), (0, 0), (1, 5), (0, 0)])
        last = stream(q, [0] * 4, [0, 0, 4, 0])
        self.assertIsNone(conditional(w, keys, a, right, last, 200))
        phased = phases(w, keys, 4)
        self.assertTrue(conditional(w, phased, a, right, last, 200))
        self.assertEqual(w.at(phased, 4 * n - 2), (2, "A"))
        refined = contexts(w, keys, 1)
        self.assertTrue(conditional(w, refined, a, right, last, 200))
        bad = w.join(w.slice(last, 0, 4 * n - 2), w.build([3, 0]))
        self.assertFalse(conditional(w, refined, a, right, bad, 200))

    def test_mixed_classes(self):
        w = Words()
        classes = w.build("abccab")
        # Fixed a at a, fixed I at b, both varying at c.
        left = w.build([8, 5, 2, 4, 8, 6])
        right = w.build([(1, 3), (1, 4), (1, 1), (0, 0), (0, 0), (1, 5)])
        last = [5, 1, 1, 0, 0, 1]
        self.assertTrue(conditional(w, classes, left, right, w.build(last), 100))
        for i in range(len(last)):
            bad = last.copy()
            bad[i] += 1
            self.assertFalse(conditional(w, classes, left, right, w.build(bad), 100))

    def test_prefixes(self):
        for n in range(2, 16):
            tails, tapes, counts, parity = lap(n, waits=True)
            _, verify, data = setup(n, tapes, MultiVerify)
            verify.scale = 4096
            with patch.object(FluxVerify, "last_check", return_value=None):
                for i, state in enumerate(tails):
                    frame = verify.prefix(data, i)
                    self.assertEqual(
                        (frame.tails, frame.counts, frame.parity),
                        (state, counts[i], parity[i]),
                        (n, i),
                    )
                self.assertIsNone(verify.prefix(data, len(tails)))

    def test_discovery(self):
        with patch.object(FluxVerify, "last_check", return_value=None):
            for n in range(1, 16):
                self.assertEqual(MultiVisible().packed(n), reference_count(n))
