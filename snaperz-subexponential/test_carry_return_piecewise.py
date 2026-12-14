"""Verify prefix search across changes of stride against literal matches."""

from random import Random
import unittest

from carry_return_piecewise import Segments
from carry_return_strides import Sample, Stripe
from local_history_words import Progression, Words
from test_carry_return_linear import repeat
from test_carry_return_strides import stripe


class SegmentTests(unittest.TestCase):
    def check(self, data, cuts, strides):
        w = Words()
        blocks = [stripe(w, data[a:b], m) for a, b, m in zip(cuts, cuts[1:], strides)]
        text = Segments(Sample(w), blocks)
        self.assertEqual([text.at(w, i) for i in range(len(data))], data)
        h = len(data)//2
        at = text.matches(w)
        hits = [] if at is None else list(range(at.first, at.last+1, at.step))
        want = [t for t in range(1, h+1) if data[t:t+h] == data[:h]]
        self.assertEqual(hits, want, (cuts, strides))

    def test_literal(self):
        rng = Random(21341)
        for _ in range(42):
            h = rng.randrange(1, 200)
            cuts = [0]+sorted(rng.randrange(2*h) for _ in range(rng.randrange(1, 6)))+[2*h]
            strides = [rng.randrange(1, 9) for _ in cuts[1:]]
            p = rng.randrange(1, 25)
            data = ([rng.randrange(2) for _ in range(p)]*(2*h))[:2*h]
            self.check(data, cuts, strides)
            data[rng.randrange(2*h)] ^= 1
            self.check(data, cuts, strides)

    def test_breaks(self):
        for j in (0, 3, 60, 130, 175, 199, 205, 260, 310, 388):
            data = [1, 0, 1, 0]*100
            data[j] ^= 1
            self.check(data, [0, 60, 180, 400], [3, 4, 2])
            if j < 200:
                data[j+154] ^= 1
                self.check(data, [0, 140, 400], [5, 6])

    def test_compressed(self):
        w = Words()
        h = 2*3*5*(1 << 19)
        blocks = []
        for m in (2, 3):
            lanes = tuple(repeat(w, w.build((i+j*m) % 5 for j in range(5)), h//(5*m))
                          for i in range(m))
            blocks.append(Stripe(lanes, h))
        text = Segments(Sample(w), blocks)
        self.assertEqual(text.matches(w), Progression(5, h, 5))
