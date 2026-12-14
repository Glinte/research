"""Cross-check pair-only proposals against literal packed trajectories."""

import unittest

from local_history_words import Words
from snaperz import reference_count
from idle_history import Idle
from support_pairs import RunTail
from support_unmarked import Unmarked, UnmarkedVerify
from test_support_repeat import lap, records


def proposal(w, n, ticks):
    data = {}
    tails = (RunTail(n, 0, 0),) + (RunTail(0, 0, 0),)*(n-1)
    for _ in range(ticks):
        tails, symbols = Unmarked.advance(tails)
        for key, x in symbols.items():
            data[key] = w.join(data.get(key, 0), w.letter(x))
    return data, tails


class UnmarkedTests(unittest.TestCase):
    def test_records(self):
        for n in range(2, 19):
            w = Words()
            v = UnmarkedVerify(w, n)
            rows = [x+(0,) for x in lap(n)]
            data, _ = proposal(w, n, len(rows))
            for i in range(1, n):
                left = v.records(data[i-1, 0], True)
                right = v.records(data[i, 0], False)
                found = list(records(rows, i))
                self.assertEqual(w.size[left], len(found))
                self.assertEqual(w.size[right], len(found))
                for j, (c, b, chi, *_) in enumerate(found):
                    self.assertEqual(w.at(left, j), (c, b-1))
                    self.assertEqual(w.at(right, j), (c, chi))

    def test_endpoints(self):
        for n in range(1, 14):
            w = Words()
            v = UnmarkedVerify(w, n)
            rows = lap(n)
            data, _ = proposal(w, n, len(rows))
            for t in range(len(rows)+1):
                frame = v.prefix(data, t)
                self.assertEqual(tuple(a.x for a in frame.tails), rows[t % len(rows)])
                self.assertEqual(frame.parity, sum(x[-1] for x in rows[:t]) % 2)
                self.assertEqual(frame.counts, {key: t for key in data})

    def test_wrong_frames(self):
        w = Words()
        v = UnmarkedVerify(w, 7)
        data, _ = proposal(w, 7, 28)
        for key, word in data.items():
            for j in (0, 14, 27):
                for index in range(len(w.at(word, j))):
                    letter = list(w.at(word, j))
                    letter[index] ^= 1
                    alt = w.join(w.slice(word, 0, j),
                                 w.join(w.letter(tuple(letter)), w.slice(word, j+1, 28)))
                    self.assertIsNone(v.prefix({**data, key: alt}, 28))

    def test_compressed(self):
        w = Words()
        v = UnmarkedVerify(w, 7)
        data, tails = proposal(w, 7, 28)
        for _ in range(22):
            data = {key: w.join(word, word) for key, word in data.items()}
        self.assertIsNone(v.prefix(data, 28 << 22))
        frame = v.prefix(data, 28 << 22, unique=False)
        self.assertEqual((frame.tails, frame.parity), (tails, 0))

    def test_counter(self):
        counter = Unmarked()
        for n in range(1, 16):
            self.assertEqual(counter.packed(n), reference_count(n))
            self.assertEqual(len(counter.histories), 2*n)
        self.assertGreater(counter.work.longest, 1)

    def test_refine_on_inconclusive_check(self):
        class SmallTrial(UnmarkedVerify):
            def prefix(self, data, ticks, *, unique=True):
                if self.scale < 4:
                    return None
                return super().prefix(data, ticks, unique=unique)

        class NoShortcut(Unmarked):
            verifier = SmallTrial
            probe = Idle.probe

        counter = NoShortcut()
        self.assertEqual(counter.packed(15), reference_count(15))
        self.assertEqual(counter.verify.scale, 4)

    def test_short_offers(self):
        counter = Unmarked()
        w = counter.words = Words()
        counter.verify = UnmarkedVerify(w, 7)
        data, _ = proposal(w, 7, 29)
        for time in (0, 17, 25, 28):
            frame = counter.verify.prefix(data, time)
            for ticks in range(time+1, min(time+7, 29)+1):
                self.assertEqual(counter.probe(data, ticks, time, frame.tails, frame.parity),
                                 counter.verify.prefix(data, ticks))
        for key in data:
            missing = {**data, key: w.slice(data[key], 0, 3)}
            self.assertEqual(counter.horizon(w, missing, 3, {}), 3)
            frame = counter.verify.prefix(data, 3)
            self.assertIsNone(counter.probe(missing, 4, 3, frame.tails, frame.parity))

    def test_record_phases(self):
        w = Words()
        v = UnmarkedVerify(w, 7)
        a = w.build([((1, 5), x) for x in (2, 4, 2, 2, 2, 2)])
        for _ in range(30):
            a = w.join(a, a)
        self.assertEqual(v.tag(a, 1), a)
        for q in (2, 3, 5, 13):
            tagged = v.tag(a, q)
            self.assertEqual(w.size[tagged], w.size[a])
            for j in (0, 7, w.size[a]//3, w.size[a]-1):
                key, value = w.at(a, j)
                self.assertEqual(w.at(tagged, j), ((key, j % q), value))
