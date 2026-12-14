"""Nested discovery with shared prior fragments. See carry-return-pooled.md."""

from bisect import bisect_left

from carry_return_nested import Dictionary, Learner, Limit, RecursiveLanes, Sample
from carry_return_nested_words import UniformWords
from carry_return_strides import Gaps, Strides
from local_history import Predictor


def _cuts_at_end(w, book):
    cuts = getattr(book, 'cuts', ())
    end = w.size[book.data]
    return cuts if cuts and cuts[-1] == end else cuts+(end,)


def overlay(w, book):
    """Make private append space and remember all possibly unstable joins."""
    local = Dictionary()
    if book is not None and book.data:
        local.data = book.data
        local.anchors = book.anchors.copy()
        local.books = {m: overlay(w, b) for m, b in book.books.items() if b.data}
        local.cuts = _cuts_at_end(w, book)
    return local


class PooledLanes(RecursiveLanes):
    def __init__(self, sample, m, prior, reuse, depth, product, allowance):
        self.w = sample.w
        self.m = m
        self.parsers = [PooledLearner(sample, allowance*m, depth=depth,
                                      product=product, allowance=allowance,
                                      prior=prior, reuse=reuse)
                        for _ in range(m)]


class PooledLearner(Learner):
    """Each fresh task can also copy the frozen prefix known at its start."""

    def __init__(self, sample, budget, *, depth, product, allowance, prior=None, reuse=False):
        self.product = product
        self.allowance = allowance
        self.prior = prior
        super().__init__(sample, budget, depth=depth, source=prior if reuse else None)
        if prior is not None and not reuse:
            self.offset = self.w.size[prior.data]
            self.read = {m: overlay(self.w, prior.books.get(m)) for m in self.strides}

    def _strides(self, fixed):
        return range(2, self.product+1) if self.depth else ()

    def _predictor(self):
        self.seams = ()
        self.cuts = ()
        if self.prior is None:
            return super()._predictor()
        self.cuts = (_cuts_at_end(self.w, self.prior) if self.source is None
                     else getattr(self.prior, 'cuts', ()))
        h = Predictor(self.w)
        h.data = self.w.join(self.prior.data, self.committed)
        h.base = self.offset+self.base
        h.anchor = self.prior.anchors.copy()
        h.anchor.extend(self.offset+i for i in self.anchors[:bisect_left(self.anchors, self.base)])
        return h

    def _lanes(self, m, source):
        self.stride = m
        prior = self.read[m]
        return PooledLanes(self.sample, m, prior if prior.data else None,
                            source is not None, self.depth-1,
                            self.product//m, self.allowance)

    def _deposit(self, package):
        super()._deposit(package)
        if self.prior is not None and self.source is None:
            self.read[self.stride].deposit(self.w, package)

    def accept(self, ticks, trials, good, literal):
        if self.mode == 'copy' and self.cuts:
            # The last trial witnesses the piece through ticks+good, even
            # when its next letter fails. Mark any crossed insertion cuts.
            delta = ticks-trials.start
            self.seams = tuple(c+delta-1 for c in self.cuts
                               if self.start < c+delta < ticks+good)
        super().accept(ticks, trials, good, literal)

    def _finish(self):
        if self.mode == 'copy':
            self.anchors.extend(self.seams)
        super()._finish()


class Pooled(Strides):
    """Double the top phrase and path product budgets, sharing child books."""

    word_table = UniformWords
    sample_table = Sample

    def __init__(self, initial_budget=4, circuit=Gaps, depth=1):
        super().__init__(initial_budget, circuit)
        if type(depth) is not int or depth < 0:
            raise ValueError('use a nonnegative depth')
        self.depth = depth

    def history(self, sample, initial, fixed):
        return PooledLearner(sample, initial, depth=self.depth,
                             product=initial, allowance=self.allowance)

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError('positive width required')
        budget = self.initial_budget
        self.allowance = 128*(n+1)
        try:
            while True:
                try:
                    return super().packed(n)
                except Limit:
                    self.initial_budget *= 2
        finally:
            self.initial_budget = budget
