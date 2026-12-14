"""Test independent-stride histories against explicit interleavings."""

from random import Random
import unittest

from carry_return_strides import Gaps, History, Model, Parities, Sample, Stripe, Strides
from local_history_words import Progression, Words
from snaperz import reference_count
from test_carry_return_linear import repeat


def stripe(w, data, stride):
    return Stripe(tuple(w.build(data[i::stride]) for i in range(stride)), len(data))


def negative(x):
    return -x


class StrideTests(unittest.TestCase):
    def test_packed(self):
        for circuit in (Gaps, Parities):
            for n in range(2, 10):
                spec = circuit(n)
                fixed = {key: 1+i % 3 for i, key in enumerate(spec.keys)}
                for chosen in (fixed, None):
                    table = Strides(circuit=circuit)
                    self.assertEqual(table.packed(n, chosen), reference_count(n))
                    ticks = table.work.copied+table.work.literals
                    data = {k: h.model.data(ticks) for k, h in table.histories.items()}
                    row = spec.initial
                    for t in range(ticks):
                        frame, row = spec.frame(row)
                        for k, text in data.items():
                            self.assertEqual(text.at(table.words, t), frame.get(k, 0))

    def test_switch_during_lap(self):
        table = Strides(1)
        self.assertEqual(table.packed(5), reference_count(5))
        self.assertTrue(all(h.reparses for h in table.histories.values()))

    def test_independent_laws(self):
        for circuit in (Gaps, Parities):
            n = 6
            table = Strides(circuit=circuit)
            table.packed(n)
            spec, w = table.spec, table.words
            frames, row = [], spec.initial
            for _ in range(45):
                frame, row = spec.frame(row)
                frames.append(frame)
            values = {k: [f.get(k, 0) for f in frames] for k in spec.keys}
            offers = {k: stripe(w, data, 1+i % 4) for i, (k, data) in enumerate(values.items())}
            self.assertEqual(table.agree(frames[0], offers, 45), 45)
            for i, (k, data) in enumerate(values.items()):
                t = 13+i
                bad = list(data)
                bad[t] ^= 1
                altered = {**offers, k: stripe(w, bad, offers[k].stride)}
                self.assertEqual(table.agree(frames[0], altered, 45), t)

    def test_reparse(self):
        rng = Random(23)
        for old, new in ((1, 7), (5, 1), (6, 8), (13, 11)):
            data = [rng.randrange(4) for _ in range(391)]
            w = Words()
            sample = Sample(w)
            source = stripe(w, data, old)
            self.assertFalse(Model(w, new, 1).fit(sample, source))
            model = Model(w, new, len(data))
            self.assertTrue(model.fit(sample, source))
            text = model.data(len(data))
            self.assertEqual([text.at(w, t) for t in range(text.length)], data)

    def test_adaptive_prediction(self):
        rng = Random(332)
        w = Words()
        history = History(Sample(w), 1, None)
        data = [rng.randrange(2) for _ in range(8)]*20
        ticks = 0
        while ticks < len(data):
            trials, limit = history.model.propose(ticks)
            limit = min(limit, 3, len(data)-ticks)
            proposal = history.model.block(ticks, trials, limit)
            good = 0
            while good < limit and data[ticks+good] == proposal.at(w, good):
                good += 1
            literal = data[ticks+good] if not limit or good < limit else None
            history.accept(ticks, trials, good, literal)
            ticks += good+int(literal is not None)
        self.assertGreater(history.reparses, 1)
        text = history.model.data(len(data))
        self.assertEqual([text.at(w, t) for t in range(text.length)], data)

    def test_long_phase(self):
        w = Words()
        h = 7*5*(1 << 22)
        lanes = tuple(repeat(w, w.build((i+7*j) % 5 for j in range(5)), 1 << 23)
                      for i in range(7))
        text = Stripe(lanes, 2*h)
        self.assertEqual(text.matches(w), Progression(5, h, 5))

    def test_matches(self):
        rng = Random(21)
        for h in range(1, 50):
            for m in (1, 2, 5, 6, 12, 19, 51):
                pattern = [rng.randrange(2) for _ in range(rng.randrange(1, h+2))]
                data = (pattern * (2*h))[:2*h]
                w = Words()
                hits = stripe(w, data, m).matches(w)
                found = [] if hits is None else list(range(hits.first, hits.last+1, hits.step))
                expected = [s for s in range(1, h+1) if data[s:s+h] == data[:h]]
                self.assertEqual(found, expected)

    def test_common(self):
        rng = Random(515)
        w = Words()
        sample = Sample(w)
        data = [rng.randrange(5) for _ in range(73)]
        for old in range(1, 12):
            text = stripe(w, data, old)
            for new in range(1, 13):
                for i in range(new):
                    pattern = data[i::new]
                    end = rng.randrange(1, len(pattern)+1)
                    if end < len(pattern):
                        pattern[end] += 1
                    self.assertEqual(sample.common(w.build(pattern), text, i, new), end)

    def test_first_errors(self):
        rng = Random(22)
        for _ in range(45):
            w = Words()
            sample = Sample(w)
            n = rng.randrange(1, 201)
            end = rng.randrange(1, n+1)
            a, b = [[rng.randrange(5) for _ in range(n)] for _ in range(2)]
            c = [0]+[a[i]+b[i-1] for i in range(1, n)]
            if end < n:
                c[end] += 2
            offers = [stripe(w, data, rng.randrange(1, 8)) for data in (a, b, c)]
            law = [(0, 0, None), (1, -1, None), (2, 0, negative)]
            self.assertEqual(sample.sum(offers, law, n), end)
            self.assertEqual(sample.sum(offers, law, n, modulus=2), n)
            self.assertEqual(sample.sum(offers, law, n, modulus=4), end)
