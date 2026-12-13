"""Align Snaperz height clocks without inserting their omitted ticks."""

import unittest
from random import Random

from level_history import Check, Frame, Levels, Words, agree, inverse, records
from snaperz import reference_count, states


def trace(w, x, ticks):
    letters = []
    data = {}
    for _ in range(ticks):
        y = inverse(x)
        row = records(x, y)
        letters.append(row)
        for key, c in row.items():
            data[key] = w.join(data.get(key, 0), w.letter(c))
        x = y
    return letters, data, x


def expand(w, offers, letters):
    counts = {}
    for j, tick in enumerate(letters):
        for key, code in tick.items():
            word = offers.get(key, 0)
            k = counts.get(key, 0)
            if w.size[word] == k or w.at(word, k) != code:
                return j
            counts[key] = k+1
    return len(letters)


class Clocks(unittest.TestCase):
    def test_from_arbitrary_rows(self):
        for n in range(1, 8):
            w = Words()
            checker = Check(w)
            for x in states(n):
                events, offers, last = trace(w, x, 9)
                self.assertTrue(all(len(e) == 2*n for e in events))
                counts = {key: w.size[v] for key, v in offers.items()}
                result = checker.prefix(events[0], offers, 9)
                self.assertEqual(result, Frame(last, counts))

    def test_single_faults(self):
        for n in range(2, 6):
            w = Words()
            checker = Check(w)
            for x in states(n):
                events, offers, _ = trace(w, x, 5)
                for key, v in offers.items():
                    for j in range(w.size[v]):
                        for mask in (1, 2, 4, 8):
                            bad = w.letter(w.at(v, j) ^ mask)
                            offers[key] = w.join(w.slice(v, 0, j),
                                                 w.join(bad, w.slice(v, j+1, w.size[v])))
                            self.assertIsNone(checker.prefix(events[0], offers, 5))
                    offers[key] = v

    def test_assorted_sources(self):
        rng = Random(579)
        for n in range(2, 12):
            w = Words()
            checker = Check(w)
            events, original, _ = trace(w, (n,)+(0,)*(n-1), 32)
            for _ in range(40):
                offers = dict(original)
                for _ in range(rng.randrange(1, n+1)):
                    key = rng.choice(list(original))
                    v = original[key]
                    if w.size[v] == 1:
                        continue
                    split = rng.randrange(1, w.size[v])
                    suffix = rng.randrange(split, w.size[v]+1)
                    offers[key] = w.join(w.slice(v, 0, split), w.slice(v, suffix, w.size[v]))
                expected = expand(w, offers, events)
                y = inverse((n,)+(0,)*(n-1))
                length, result = agree(checker, events[0], y, offers)
                self.assertEqual(length, expected)
                self.assertEqual(result, checker.prefix(events[0], original, length))

    def test_huge_lap_powers(self):
        w = Words()
        checker = Check(w)
        root = (7,)+(0,)*6
        period = reference_count(7)["period"]
        events, offers, last = trace(w, root, period)
        self.assertEqual(last, root)
        for _ in range(75):
            offers = {key: w.join(v, v) for key, v in offers.items()}
        ticks = period << 75
        result = checker.prefix(events[0], offers, ticks)
        self.assertEqual(result.row, root)
        self.assertEqual(sum(result.counts.values()), ticks*14)
        # A rare missing visit in the final row must fail at its own clock.
        v = offers[0, 7]
        offers[0, 7] = w.slice(v, 0, w.size[v]-1)
        self.assertIsNone(checker.prefix(events[0], offers, ticks))
        self.assertIsNotNone(checker.prefix(events[0], offers, ticks-1))

    def test_discovery(self):
        engine = Levels()
        for n in range(1, 15):
            result = engine.packed(n)
            self.assertEqual(result, reference_count(n))
            t = result["period"]-1
            self.assertEqual(t, engine.work.literals+engine.work.copied)
            _, actual, _ = trace(engine.words, (n,)+(0,)*(n-1), t)
            self.assertEqual(actual.keys(), engine.histories.keys())
            for key, val in actual.items():
                self.assertTrue(engine.words.equal(engine.histories[key].data, val))
        self.assertGreater(engine.work.copied, 0)
