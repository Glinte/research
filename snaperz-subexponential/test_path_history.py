"""Check forward binary visits without recovering gaps between visits."""

import unittest
from random import Random

from level_history import Frame
from local_history_words import Words
from path_history import Check, Paths, Tile, sweep
from snaperz import reference_count, states, sweep as ordinary


def binary(x):
    return tuple(b for a in x for b in (1,)*a+(0,))


def trace(w, bits, ticks, trim=False):
    events, words = [], {}
    for _ in range(ticks):
        bits, records = sweep(bits, trim)
        events.append(records)
        for key, letter in records.items():
            words[key] = w.join(words.get(key, 0), w.letter(letter))
    return events, words, bits


class VisitChecks:
    trim = False
    def test_from_arbitrary_rows(self):
        for n in range(1, 8):
            w = Words()
            checker = Check(w, self.trim)
            for x in states(n):
                b = binary(x)
                self.assertEqual(sweep(b)[0], binary(ordinary(x)))
                events, words, last = trace(w, b, 7, self.trim)
                if self.trim:
                    self.assertTrue(all(j < n for e in events for _, j in e))
                else:
                    self.assertTrue(all(len(e) == 2*n for e in events))
                counts = {k: w.size[v] for k, v in words.items()}
                self.assertEqual(checker.prefix(b, words, 7), Frame(last, counts))

    def test_shortages_and_single_faults(self):
        for n in range(1, 6):
            w = Words()
            checker = Check(w, self.trim)
            for x in states(n):
                b = binary(x)
                _, words, _ = trace(w, b, 5, self.trim)
                for k, v in words.items():
                    words[k] = w.slice(v, 0, w.size[v]-1)
                    self.assertIsNone(checker.prefix(b, words, 5))
                    for j in range(w.size[v]):
                        c = w.at(v, j)
                        for field in range(3):
                            bad = list(c)
                            bad[field] ^= 1
                            tail = w.join(w.letter(Tile(*bad)), w.slice(v, j+1, w.size[v]))
                            words[k] = w.join(w.slice(v, 0, j), tail)
                            self.assertIsNone(checker.prefix(b, words, 5))
                    words[k] = v

    def test_mixed_sources(self):
        rng = Random(572)
        for n in range(2, 11):
            w = Words()
            checker = Check(w, self.trim)
            root = binary((n,)+(0,)*(n-1))
            events, original, _ = trace(w, root, 21, self.trim)
            for _ in range(40):
                offers = dict(original)
                for _ in range(rng.randrange(1, n+1)):
                    k = rng.choice(list(original))
                    v = original[k]
                    p = rng.randrange(w.size[v])
                    q = rng.randrange(p+1, w.size[v]+1)
                    offers[k] = w.join(w.slice(v, 0, p), w.slice(v, q, w.size[v]))
                counts = {}
                for t, tick in enumerate(events, 1):
                    for k, c in tick.items():
                        j = counts.get(k, 0)
                        if j >= w.size[offers[k]] or c != w.at(offers[k], j):
                            break
                        counts[k] = j+1
                    else:
                        continue
                    break
                self.assertIsNone(checker.prefix(root, offers, t))
                self.assertIsNone(checker.prefix(root, offers, 21))
                if t > 1:
                    self.assertEqual(checker.prefix(root, offers, t-1),
                                     checker.prefix(root, original, t-1))

    def test_huge_lap_powers_and_stop(self):
        n = 4
        root = binary((n,)+(0,)*(n-1))
        p = reference_count(n)['period']
        w = Words()
        checker = Check(w, self.trim)
        _, words, last = trace(w, root, p, self.trim)
        self.assertEqual(last, root)
        for _ in range(72):
            words = {k: w.join(v, v) for k, v in words.items()}
        t = p << 72
        result = checker.prefix(root, words, t)
        self.assertEqual(result.row, root)
        self.assertEqual(sum(result.counts.values()), sum(w.size[v] for v in words.values()))
        self.assertIsNotNone(checker.prefix(root, words, p-1, stop=True))
        for length in (p, p+1, t-1):
            self.assertIsNone(checker.prefix(root, words, length, stop=True))
        key = (n-1, n-1) if self.trim else (n, n)
        v = words[key]
        words[key] = w.slice(v, 0, w.size[v]-1)
        self.assertIsNone(checker.prefix(root, words, t))
        self.assertIsNotNone(checker.prefix(root, words, t-p))

    def test_discovery(self):
        engine = Paths(self.trim)
        for invalid in (0, -1, True, 2.5):
            with self.assertRaises(ValueError):
                engine.packed(invalid)
        for n in range(1, 16):
            result = engine.packed(n)
            self.assertEqual(result, reference_count(n))
            t = result['period']-1
            self.assertEqual(t, engine.work.copied+engine.work.literals)
            root = binary((n,)+(0,)*(n-1))
            _, actual, _ = trace(engine.words, root, t, self.trim)
            self.assertEqual(actual.keys(), engine.histories.keys())
            for key, v in actual.items():
                self.assertTrue(engine.words.equal(engine.histories[key].data, v))
        self.assertGreater(engine.work.copied, 0)


class PathVisits(VisitChecks, unittest.TestCase):
    pass


class InteriorVisits(VisitChecks, unittest.TestCase):
    trim = True
