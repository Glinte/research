"""Discover concatenations and copies of interleaved histories. See carry-return-nested.md."""

from bisect import bisect_left
from math import isqrt
from typing import NamedTuple

from carry_return_linear import first_nonzero
from carry_return_nested_words import UniformWords
from carry_return_strides import Gaps, Model, Strides, count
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
        self.books = {}

    def append(self, w, lane, anchors):
        if lane:
            at = w.size[self.data]
            self.data = w.join(self.data, lane)
            self.anchors.extend(at+i for i in anchors)
            end = w.size[self.data]-1
            if not self.anchors or self.anchors[-1] != end:
                self.anchors.append(end)

    def deposit(self, w, package):
        self.append(w, package.data, package.anchors)
        for m, lower in package.books.items():
            if lower.data:
                self.books.setdefault(m, Dictionary()).deposit(w, lower)


class OrdinaryLanes:
    """Bottom-level calls with ordinary predictors on the separate lanes."""

    def __init__(self, sample, m, budget, source):
        self.w = sample.w
        self.model = Model(self.w, m, budget)
        self.skip = 0
        if source is not None:
            self.skip = self.w.size[source.data]
            for h in self.model.lanes:
                h.data, h.base = source.data, self.skip
                h.anchor = source.anchors.copy()

    def propose(self, local):
        trials, limit = self.model.propose(local)
        lane = self.model.lanes[local % len(trials)]
        if self.skip and not limit and lane.base > self.skip:
            raise Limit
        return trials, limit

    def block(self, local, trials, length):
        return self.w.interleave(self.model.block(local, trials, length).lanes)

    def accept(self, local, trials, good, literal):
        self.model.accept(local, trials, good, literal)
        return not self.skip and self.model.charges > self.model.budget

    def lanes(self):
        return tuple(self.w.slice(h.data, self.skip, self.w.size[h.data]) for h in self.model.lanes)

    def seal(self):
        for x, h in zip(self.lanes(), self.model.lanes):
            book = Dictionary()
            book.append(self.w, x, () if self.skip else h.anchor)
            yield book


class RecursiveLanes:
    """Every lane sees the same frozen source during a reuse attempt."""

    def __init__(self, sample, m, budget, source, depth):
        self.w = sample.w
        self.m = m
        self.parsers = [Learner(sample, budget, depth=depth, source=source) for _ in range(m)]

    def propose(self, local):
        trials = [None]*self.m
        limits = []
        for i, parser in enumerate(self.parsers):
            delta = (i-local) % self.m
            try:
                trials[i], available = parser.propose(parser.length)
            except Limit:
                # This lane might have nothing left to do at this scale.
                if not delta:
                    raise
                available = 0
            limits.append(delta+self.m*available)
        return trials, min(limits)

    def block(self, local, trials, length):
        lanes = [0]*self.m
        for i in range(min(length, self.m)):
            j = (local+i) % self.m
            p = self.parsers[j]
            lanes[i] = p.block(p.length, trials[j], count(length, i, self.m)).root
        return self.w.interleave(lanes)

    def accept(self, local, trials, good, literal):
        for i, p in enumerate(self.parsers):
            take = count(good, (i-local) % self.m, self.m)
            value = literal if (local+good) % self.m == i else None
            if take or value is not None:
                p.accept(p.length, trials[i], take, value)
        return False

    def lanes(self):
        return tuple(p.data(p.length).root for p in self.parsers)

    def seal(self):
        for p in self.parsers:
            yield p.seal()


class Learner:
    def __init__(self, sample, budget, fixed=None, *, depth=1, source=None):
        self.sample = sample
        self.w = sample.w
        self.budget = budget
        self.depth = depth
        self.source = source
        self.offset = self.w.size[source.data] if source else 0
        self.strides = self._strides(fixed)
        self.books = {m: Dictionary() for m in self.strides}
        self.read = source.books if source else self.books
        self.phrases = 0
        self.committed = 0
        self.anchors = []
        self.length = 0
        self.mode = 'seed'
        self.used = {'copy': 0, 'reuse': 0, 'fresh': 0}

    def _strides(self, fixed):
        return range(1, isqrt(self.budget)+1) if fixed is None else (fixed,)

    def _scale(self):
        self.goal = self.base + 2*(self.length-self.base)
        options = [('copy', None)]
        options.extend(('reuse', m) for m in self.strides if m in self.read and self.read[m].data)
        if self.source is None:
            options.extend(('fresh', m) for m in self.strides)
        self.options = iter(options)
        self.mode = 'next'

    def _begin(self):
        self.mode, m = next(self.options, ('seed', None))
        self.start = self.length
        if self.mode == 'copy':
            self.copy = self._predictor()
        elif self.mode in ('reuse', 'fresh'):
            self.book = self.books[m]
            source = self.read[m] if self.mode == 'reuse' else None
            self.model = self._lanes(m, source)

    def _predictor(self):
        h = Predictor(self.w)
        if self.source is None:
            h.data, h.base = self.committed, self.base
            h.anchor = self.anchors[:bisect_left(self.anchors, self.base)]
        else:
            h.data = self.w.join(self.source.data, self.committed)
            h.base = self.offset
            h.anchor = self.source.anchors.copy()
        return h

    def _lanes(self, m, source):
        if self.depth == 1:
            return OrdinaryLanes(self.sample, m, self.budget, source)
        return RecursiveLanes(self.sample, m, self.budget, source, self.depth-1)

    def _deposit(self, package):
        self.book.deposit(self.w, package)

    def data(self, ticks):
        assert ticks == self.length
        if self.mode == 'copy':
            return Text(self.w.slice(self.copy.data, self.offset, self.offset+ticks))
        if self.mode in ('reuse', 'fresh'):
            return Text(self.w.join(self.committed, self.w.interleave(self.model.lanes())))
        return Text(self.committed)

    def seal(self):
        if self.mode not in ('seed', 'next'):
            self._finish()
        package = Dictionary()
        package.data, package.anchors, package.books = self.committed, self.anchors, self.books
        return package

    def _finish(self):
        if self.length > self.start:
            self.used[self.mode] += 1
            if self.mode == 'copy':
                self.committed = self.data(self.length).root
            else:
                # Freeze every lane before appending anything to the books
                # which supplied their earlier copies.
                packages = tuple(self.model.seal())
                for package in packages:
                    self._deposit(package)
                atom = self.w.interleave(p.data for p in packages)
                self.committed = self.w.join(self.committed, atom)
            self.anchors.append(self.length-1)
        self.mode = 'next'
        if self.length == self.goal:
            self._scale()

    def _exhausted(self):
        return self.phrases == (1 if self.source else self.budget)

    def propose(self, ticks):
        assert self.length == ticks
        while True:
            if self.mode == 'next':
                self._begin()
            if self.mode == 'seed':
                if self._exhausted():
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
            try:
                trials, limit = self.model.propose(local)
            except Limit:
                self._finish()
                continue
            return trials, min(room, limit)

    def block(self, ticks, trials, length):
        if self.mode == 'copy':
            return Text(self.w.slice(self.copy.data, trials.start, trials.start+length))
        return Text(self.model.block(ticks-self.start, trials, length))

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
        stopped = False
        if self.mode == 'copy':
            if good:
                self.copy.copy(trials.start, good)
            if literal is not None:
                self.copy.put(literal)
        else:
            stopped = self.model.accept(ticks-self.start, trials, good, literal)
        if self.length == self.goal or stopped:
            self._finish()


class Nested(Strides):
    """Learn a bounded-depth interleaving grammar separately for every history."""

    word_table = UniformWords
    sample_table = Sample

    def __init__(self, initial_budget=128, circuit=Gaps, depth=1):
        super().__init__(initial_budget, circuit)
        if type(depth) is not int or depth < 1:
            raise ValueError('use positive interleaving depth')
        self.depth = depth

    def history(self, sample, initial, fixed):
        return Learner(sample, initial, fixed, depth=self.depth)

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
