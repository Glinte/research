"""Discover concatenations and copies of interleaved histories. See carry-return-nested.md."""

from bisect import bisect_left
from math import isqrt
from typing import NamedTuple

from carry_return_linear import first_nonzero
from carry_return_nested_words import NestedWords
from carry_return_strides import Model, Strides
from local_history import Predictor


class Limit(Exception):
    """The current budget did not cover all top phrases."""


class Text(NamedTuple):
    root: int

    def at(self, w, index):
        return w.at(self.root, index)

    def matches(self, w):
        half = w.size[self.root]//2
        prefix = w.slice(self.root, 0, half)
        return w.near(prefix, self.root, 1, half)


class Sample:
    def __init__(self, words):
        self.w = words

    def sum(self, offers, law, ticks, modulus=None):
        w = self.w
        terms = []
        for key, offset, f in law:
            x = w.slice(offers[key].root, 1+offset, ticks+offset)
            terms.append(w.image(x, f))
        return 1 + first_nonzero(w, terms, modulus=modulus)


class Dictionary:
    """Concatenation of committed lanes for one stride, with phrase anchors."""

    def __init__(self):
        self.data = 0
        self.anchors = []

    def append(self, w, lane, anchors):
        if lane:
            at = w.size[self.data]
            self.data = w.join(self.data, lane)
            self.anchors.extend(at+i for i in anchors)
            end = w.size[self.data]-1
            if not self.anchors or self.anchors[-1] != end:
                self.anchors.append(end)


class Learner:
    def __init__(self, sample, budget, fixed=None):
        self.w = sample.w
        self.budget = budget
        self.strides = range(1, isqrt(budget)+1) if fixed is None else (fixed,)
        self.books = {m: Dictionary() for m in self.strides}
        self.phrases = 0
        self.committed = 0
        self.anchors = []
        self.length = 0
        self.mode = 'seed'
        self.used = {'copy': 0, 'reuse': 0, 'fresh': 0}

    def _scale(self):
        self.goal = self.base + 2*(self.length-self.base)
        options = [('copy', None)]
        options.extend(('reuse', m) for m in self.strides if self.books[m].data)
        options.extend(('fresh', m) for m in self.strides)
        self.options = iter(options)
        self.mode = 'next'

    def _begin(self):
        self.mode, m = next(self.options, ('seed', None))
        self.start = self.length
        if self.mode == 'copy':
            h = self.copy = Predictor(self.w)
            h.data, h.base = self.committed, self.base
            h.anchor = self.anchors[:bisect_left(self.anchors, self.base)]
        elif self.mode in ('reuse', 'fresh'):
            self.model = Model(self.w, m, self.budget)
            self.book = self.books[m]
            self.skip = 0
            if self.mode == 'reuse':
                self.skip = self.w.size[self.book.data]
                for h in self.model.lanes:
                    h.data, h.base = self.book.data, self.skip
                    h.anchor = self.book.anchors.copy()

    def _lanes(self):
        return tuple(self.w.slice(h.data, self.skip, self.w.size[h.data]) for h in self.model.lanes)

    def data(self, ticks):
        assert ticks == self.length
        if self.mode == 'copy':
            return Text(self.copy.data)
        if self.mode in ('reuse', 'fresh'):
            return Text(self.w.join(self.committed, self.w.interleave(self._lanes())))
        return Text(self.committed)

    def _finish(self):
        if self.length > self.start:
            self.used[self.mode] += 1
            if self.mode == 'copy':
                self.committed = self.copy.data
            else:
                lanes = self._lanes()
                for x, h in zip(lanes, self.model.lanes):
                    # A reuse lane has a single phrase. Its last letter can
                    # be new, but the rest has a copy in the old dictionary.
                    self.book.append(self.w, x, h.anchor if self.mode == 'fresh' else ())
                self.committed = self.w.join(self.committed, self.w.interleave(lanes))
            self.anchors.append(self.length-1)
        self.mode = 'next'
        if self.length == self.goal:
            self._scale()

    def propose(self, ticks):
        assert self.length == ticks
        while True:
            if self.mode == 'next':
                self._begin()
            if self.mode == 'seed':
                if self.phrases == self.budget:
                    raise Limit
                return None, 0
            room = self.goal-self.length
            if self.mode == 'copy':
                trial = self.copy.propose()
                if trial is None:
                    self._finish()
                    continue
                return trial, min(room, trial.length)
            local = ticks-self.start
            trials, limit = self.model.propose(local)
            lane = self.model.lanes[local % len(trials)]
            # A lane rejected in advance can still be irrelevant to the
            # rest of the scale. Stop only when it is actually due.
            if self.mode == 'reuse' and not limit and lane.base > self.skip:
                self._finish()
                continue
            return trials, min(room, limit)

    def block(self, ticks, trials, length):
        if self.mode == 'copy':
            return Text(self.w.slice(self.copy.data, trials.start, trials.start+length))
        chunk = self.model.block(ticks-self.start, trials, length)
        return Text(self.w.interleave(chunk.lanes))

    def accept(self, ticks, trials, good, literal):
        assert ticks == self.length
        self.length += good+int(literal is not None)
        if self.mode == 'seed':
            self.phrases += 1
            self.base = ticks
            self.committed = self.w.join(self.committed, self.w.letter(literal))
            self.anchors.append(ticks)
            self._scale()
            return
        if self.mode == 'copy':
            if good:
                self.copy.copy(trials.start, good)
            if literal is not None:
                self.copy.put(literal)
        else:
            self.model.accept(ticks-self.start, trials, good, literal)
        if self.length == self.goal or (self.mode == 'fresh' and self.model.charges > self.budget):
            self._finish()


class Nested(Strides):
    """Learn a depth-one interleaving grammar separately for every history."""

    history = Learner
    word_table = NestedWords
    sample_table = Sample

    def packed(self, n, strides=None):
        if strides and any(type(m) is not int or m < 1 for m in strides.values()):
            raise ValueError('use positive strides')
        budget = self.initial_budget
        try:
            while True:
                try:
                    return super().packed(n, strides)
                except Limit:
                    self.initial_budget *= 2
        finally:
            self.initial_budget = budget
