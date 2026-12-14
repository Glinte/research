"""Exercise discovery of both repeated and interleaved pieces."""

from random import Random
import unittest

from carry_return_nested import Learner, Limit, Nested, Sample
from carry_return_nested_words import NestedWords
from carry_return_strides import Gaps, Parities
from snaperz import reference_count
from test_carry_return_linear import repeat


def learn(w, target, budget, stride=None, cap=None):
    h = Learner(Sample(w), budget, stride)
    t, rounds = 0, 0
    while t < w.size[target]:
        trial, limit = h.propose(t)
        size = min(limit, w.size[target]-t, cap or w.size[target])
        good = 0
        if size:
            offer = h.block(t, trial, size)
            good = w.common(target, t, offer.root, 0, size)
        lit = w.at(target, t+good) if good < size or not size else None
        h.accept(t, trial, good, lit)
        t += good+int(lit is not None)
        rounds += 1
    return h, rounds


class NestedTests(unittest.TestCase):
    def test_packed(self):
        for circuit in (Gaps, Parities):
            for n in range(1, 9):
                table = Nested(initial_budget=4, circuit=circuit)
                self.assertEqual(table.packed(n), reference_count(n))
                if n == 1:
                    continue
                spec = table.spec
                t = table.work.copied+table.work.literals
                data = {k: h.data(t) for k, h in table.histories.items()}
                state = spec.initial
                for i in range(t):
                    frame, state = spec.frame(state)
                    for key, text in data.items():
                        self.assertEqual(text.at(table.words, i), frame.get(key, 0))

    def test_budget(self):
        w = NestedWords()
        with self.assertRaises(Limit):
            learn(w, w.build(range(17)), 1)
        table = Nested(initial_budget=1)
        self.assertEqual(table.packed(8), reference_count(8))
        self.assertGreater(next(iter(table.histories.values())).budget, 1)

    def test_anchors(self):
        rng = Random(444)
        for stride in (None, 2, 3, 5):
            w = NestedWords()
            target = w.build([rng.randrange(4) for _ in range(67)]*2)
            h, _ = learn(w, target, 16, stride, 3)
            self.assertTrue(w.equal(h.data(w.size[target]).root, target))
            for book in h.books.values():
                word = [w.at(book.data, i) for i in range(w.size[book.data])]
                start = 0
                for end in book.anchors:
                    # Each phrase except its last letter has an earlier copy
                    # strictly before the phrase. Check this by literal search.
                    pattern = word[start:end]
                    self.assertTrue(any(word[i:i+len(pattern)] == pattern
                                        for i in range(start-len(pattern)+1)))
                    start = end+1
                self.assertEqual(start, len(word))

    def test_pulse_reuse(self):
        w = NestedWords()

        def pulses(q, times):
            return repeat(w, w.join(w.letter(1), repeat(w, w.letter(0), q-1)), times)

        body = w.interleave([pulses(17, 18), pulses(18, 17)])
        target = w.join(body, body)
        h, rounds = learn(w, target, 64, 2)
        self.assertTrue(w.equal(h.data(w.size[target]).root, target))
        self.assertTrue(all(h.used.values()))
        self.assertLess(rounds, w.size[target]//2)
