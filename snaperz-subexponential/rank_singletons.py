"""Predict positive-run records without the incoming marks at even widths."""

from functools import cache

from idle_history import _check
from rank_disjoint import Disjoint
from rank_positive import Positive
from rank_positive import Verify as PositiveVerify
from rank_positive import step as positive_step


def step(tails):
    after, records = positive_step(tails)
    for i in range(len(tails)):
        s, nxt, a, p, u, v = records[i, 0]
        records[i, 0] = (s, nxt, a, p, (1-u)*v)
        p, a, u, v = records[i, 1]
        records[i, 1] = (p, a, u, (1-u)*v)
    return after, records


def _late_hit(x, y):
    return x[1]*y[0]


class Verify(PositiveVerify):
    rises_only = True

    def __init__(self, words, n):
        super().__init__(words, n)
        self.scan = Disjoint(words, 1)

        @cache
        def every_other(node, start):
            if words.size[node] <= start:
                return 0
            if not words.children[node]:
                return node
            a, b = words.children[node]
            return words.join(every_other(a, start), every_other(b, (start+words.size[a]) % 2))

        self.every_other = every_other

    def refine(self):
        self.scan = Disjoint(self.w, 2*self.scan.scale)

    def supports(self, site, x, y, right, zeros):
        # The inherited check adds the two parts of S*U to get C. It
        # remains to exclude S=1 at positions where U=1 but C=0.
        if right is None:
            return
        if not site:
            self.same(right.s, right.hit)
            return
        left = 1-site % 2
        self.same(self.every_other(x.s, left), self.every_other(right.hit, left))

        # In a waiting run of U, C cannot turn on at a right tick of
        # site+1. Both fields already come from the same outer record.
        triple = self.add(right.hit, right.waiting, right.s)
        starts = self.image(triple, _late_hit, pairs=True)
        self.same(self.every_other(starts, 1-left),
                  self.every_other(self.w.slice(zeros, 0, self.w.size[starts]), 1-left))
        last = self.w.size[x.s]-1
        _check(not (self.w.at(x.s, last) and self.w.at(right.waiting, last)))

        # The previous tick of a conflicting positive site cannot be
        # positive either, since a hit persists on a continuing U run.
        _check(self.scan.certify(x.singleton, right.waiting))


class Singletons(Positive):
    verifier = Verify
    advance = staticmethod(step)
