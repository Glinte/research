import unittest

from level_history import Frame
from local_history_words import Words
from pruned_forest import positions
from rank_separation import AlignedRanks, Verify, records
from snaperz import reference_count


def trace(n):
    rows = list(zip(*positions(n).values()))
    return rows, [records(x, y) for x, y in zip(rows, rows[1:-1])]


def encode(w, events):
    return {i: w.build(e[i] for e in events) for i in events[0]}


class CounterTests(unittest.TestCase):
    def test_packed(self):
        for n in range(1, 17):
            c = AlignedRanks()
            self.assertEqual(c.packed(n), reference_count(n))
            if n > 1:
                data = encode(c.words, trace(n)[1])
                for i, h in c.histories.items():
                    self.assertTrue(c.words.equal(h.data, data[i]))
        self.assertGreater(c.work.copied, 0)
        for n in (0, -4, 1.0, False):
            with self.assertRaises(ValueError):
                AlignedRanks().packed(n)

    def test_compressed_true_prefixes(self):
        w = Words()
        checker = Verify(w)
        for n in (16, 19, 21):
            rows, events = trace(n)
            stream = encode(w, events)
            for k in (1, 220, len(events)):
                self.assertEqual(checker.prefix(events[0], stream, k),
                                 Frame(rows[k], dict.fromkeys(stream, k)))
        self.assertGreater(checker.groups, 0)

    def test_wrong_copies(self):
        w = Words()
        check = Verify(w)
        rows, events = trace(8)
        words = encode(w, events)
        for key, x in words.items():
            for i, item in enumerate(events):
                j = next(j for j, event in enumerate(events) if event[key] != item[key])
                bad = w.join(w.slice(x, 0, i), w.slice(x, j, j+1))
                changed = {**words, key: bad}
                if i:
                    self.assertEqual(check.prefix(events[0], changed, i).row, rows[i])
                self.assertIsNone(check.prefix(events[0], changed, i+1))

    def test_refine_after_false_rejection(self):
        w = Words()
        check = Verify(w)
        left = w.build((0, i == 511) for i in range(1024))
        right = w.build((0, i == 510) for i in range(1024))
        self.assertTrue(check.compatible([(left, right)], 1024))
        self.assertGreater(check.scale, 1)
        self.assertFalse(check.compatible([(left, left)], 1024))
