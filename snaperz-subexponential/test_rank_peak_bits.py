import unittest

from level_history import Frame
from local_history_words import Words
from pruned_forest import peaks, positions
from rank_peak_bits import PeakBits, Verify, advance, root
from rank_peak_census import census, outcomes
from snaperz import reference_count


def trace(n, radius=0):
    events = []
    row = root(n)
    while True:
        row, event = advance(row, radius)
        if not event:
            return events
        events.append(event)


def encode(w, events):
    data = {}
    for step in events:
        for key, letter in step.items():
            data[key] = w.join(data.get(key, 0), w.letter(letter))
    return data


class PeakBitTests(unittest.TestCase):
    def test_strips_and_bits(self):
        for n in range(2, 25):
            paths = positions(n)
            events = trace(n)
            self.assertEqual(len(events), len(paths[n])-2)
            predicted = [{} for _ in events]
            for i in range(2, n-1, 1 if n % 2 else 2):
                x, y, z = (paths[r] for r in range(i, i+3))
                j = i-1
                for t, tick in enumerate(events, 1):
                    strip = tick[j].new
                    self.assertEqual(strip.left.site, x[t])
                    self.assertEqual(strip.right.site, y[t])
                    if n % 2:
                        continue
                    # Ties to the right survive U. The first non-U step
                    # after t determines whether the tie is present now.
                    u = t
                    while u+1 < len(x) and x[u+1] < x[u]:
                        u += 1
                    self.assertEqual(x[t] == y[t], x[(u+1) % (len(x)-1)] == x[u])
                for s, e in peaks(y):
                    if 2 <= e-s <= n and e <= len(events):
                        hidden = x[s+1] < x[s]
                        split = max(z[s:e-1]) > y[s]
                        self.assertTrue(hidden or not split)
                        predicted[e-1][j, y[s], e-s-1, ()] = int(hidden and not split)
            for want, event in zip(predicted, events):
                self.assertEqual(want, {k: v for k, v in event.items() if isinstance(k, tuple)})

    def test_partial_runs_and_bad_bits(self):
        events = trace(16)
        w = Words()
        checker = Verify(w)
        for start, end in [(0, 465), (11, 45), (24, 58), (37, 202)]:
            data = encode(w, events[start:end])
            counts = {key: w.size[x] for key, x in data.items()}
            row = tuple(events[end-1][i].new for i in range(15))
            self.assertEqual(checker.prefix(events[start], data, end-start), Frame(row, counts))
            for key, x in data.items():
                if isinstance(key, tuple):
                    k = w.size[x]-1
                    bad = w.join(w.slice(x, 0, k), w.letter(1-w.at(x, k)))
                    for y in (bad, w.slice(x, 0, k)):
                        self.assertIsNone(checker.prefix(events[start], {**data, key: y}, end-start))

    def test_count(self):
        for n in range(1, 19):
            c = PeakBits()
            self.assertEqual(c.packed(n), reference_count(n))
            expected = encode(c.words, trace(n))
            self.assertEqual(c.histories.keys(), expected.keys())
            for key, h in c.histories.items():
                self.assertTrue(c.words.equal(h.data, expected[key]))
        self.assertGreater(c.work.copied, 0)
        for n in (0, -1, 4.0):
            with self.assertRaises(ValueError):
                PeakBits().packed(n)

    def test_contexts(self):
        n = 16
        paths = positions(n)
        for radius in (0, 8, n, 4*n):
            events = trace(n, radius)
            for i in range(2, n, 2):
                for s, e, kind in outcomes(paths, i):
                    past = tuple(paths[i+1][max(0, s-radius):s])
                    self.assertEqual(events[e-1][i-1, paths[i+1][s], e-s-1, past],
                                     int(kind == 'hidden'))
            c = PeakBits()
            self.assertEqual(c.packed(n, radius), reference_count(n))
            self.assertEqual(len(c.histories)-(n-1), census(paths, radius)[3])
        self.assertEqual(census(paths, 0)[-2:], (1, 8))
        self.assertEqual(census(paths, 8)[-2:], (0, 0))
