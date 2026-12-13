"""Local copy verification and construction of the Snaperz period."""

from random import Random
import unittest

from local_history import History, Local, agree, inverse, messages
from local_history_words import Words
from snaperz import reference_count, states, sweep


class Predictions(unittest.TestCase):
    def test_inverse(self):
        for n in range(1, 10):
            for x in states(n):
                self.assertEqual(inverse(sweep(x)), x)
                self.assertEqual(sweep(inverse(x)), x)

    def test_alignment(self):
        rng = Random(31)
        for n in range(2, 13):
            row = (n,) + (0,)*(n-1)
            samples = [row]
            for _ in range(160):
                samples.append(inverse(samples[-1]))
            coded = list(map(messages, samples))
            w = Words()
            histories = [History(w) for _ in row]
            for line in coded:
                for h, z in zip(histories, line):
                    h.put(z)
            for _ in range(120):
                pos = rng.randrange(80)
                starts = [pos]*n
                for _ in range(rng.randrange(n)):
                    starts[rng.randrange(n)] = rng.randrange(80)
                length = rng.randrange(1, 80)
                expected = next((k for k in range(length)
                                 if any(coded[start+k][i] != coded[pos+k][i]
                                        for i, start in enumerate(starts))), length)
                self.assertEqual(agree(histories, starts, length, samples[pos]), expected)

    def test_periods(self):
        counter = Local()
        for n in range(1, 18):
            got = counter.packed(n)
            self.assertEqual(got, reference_count(n))
            self.assertEqual(counter.work.literals + counter.work.copied, got["period"]-1)
            x = (n,) + (0,)*(n-1)
            for j in range(got["period"]-1):
                x = inverse(x)
                self.assertEqual(tuple(counter.words.at(h.data, j) for h in counter.histories),
                                 messages(x))
        self.assertGreater(counter.work.conflicts, 0)
        self.assertGreater(counter.work.longest, 1)

    def test_phrases(self):
        rng = Random(435)
        for _ in range(40):
            data = [rng.randrange(4) for _ in range(160)]
            h = History(Words())
            for t, z in enumerate(data):
                b = h.base
                guess = h.propose()
                if b < t and guess is None:
                    self.assertFalse(any(data[k:k+t-b+1] == data[b:t+1]
                                         for k in range(b-(t-b))))
                if guess is not None:
                    self.assertLessEqual(guess.start+guess.length, b)
                    self.assertEqual(data[guess.start-(t-b):guess.start], data[b:t])
                h.put(z)
            for a, end in zip([0] + [e+1 for e in h.anchor], h.anchor):
                prefix = data[a:end]
                self.assertTrue(any(data[k:k+len(prefix)] == prefix
                                    for k in range(a-len(prefix)+1)))
