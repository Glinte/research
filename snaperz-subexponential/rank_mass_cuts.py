"""Discover the packed lap with a single mass history per internal cut."""

from functools import cache
from itertools import accumulate, pairwise
from typing import NamedTuple

from idle_history import Frame, Synchronous, Tail, _check, _Wrong
from level_history import Check
from local_history import inverse
from rank_disjoint import Disjoint


class Cut(NamedTuple):
    p: int
    s: int
    after: int
    occupied: int


def step(tails):
    row = tuple(t.x for t in tails)
    out = inverse(row)
    before = accumulate(row, initial=0)
    after = accumulate(out, initial=0)
    letters = {(i, 0): Cut(next(before), int(x > 0), next(after), int(out[i] > 0))
               for i, x in enumerate(row)}
    return tuple(map(Tail, out)), letters


def queries(n):
    """Pairs of marks that must never meet. Each projection reads just one cut."""
    for b in (0, 1):
        # If both sites are occupied, R increases by one. With S zero
        # and U one the same right mass stays fixed.
        yield (lambda x, b=b: x.s == b,
               lambda y, b=b: y.s and y.after-y.p != b)
        # During an incoming collision the next S is precisely U.
        yield (lambda x, b=b: x.after > x.p and x.occupied == b,
               lambda y, b=b: y.s != b)
        # An empty right neighbor selects R' = P+S, one bit at a time.
        for bit in range(n.bit_length()):
            yield (lambda x, b=b, bit=bit: ((x.p+x.s) >> bit) & 1 == b,
                   lambda y, b=b, bit=bit: not y.s and (y.after >> bit) & 1 != b)


class Verify(Check):
    def __init__(self, words, n):
        super().__init__(words)
        self.n = n
        self.tests = tuple(queries(n))
        self.scan = Disjoint(words, 1)

        @cache
        def summary(word, i):
            """Check consecutive records, start and end data, roots and parity."""
            if not words.children[word]:
                c = words.value[word]
                p, s, q, t = c
                _check(s in (0, 1) and t in (0, 1))
                _check(i <= p <= n-s and i <= q <= n-t)
                if i == 0:
                    _check(c == Cut(0, 1, 0, 1))
                if not s:
                    _check(q <= p and t == (q < p))
                else:
                    _check(q in (p, p+1) and (q > p or t))
                return (p, s), (q, t), int(p == n), s
            a, b = words.children[word]
            start, mid, r, h = summary(a, i)
            head, end, u, v = summary(b, i)
            _check(mid == head)
            return start, end, r+u, h ^ v

        self.summary = summary

    def refine(self):
        self.scan = Disjoint(self.w, 2*self.scan.scale)

    def compatible(self, x, y):
        return all(self.scan.certify(self.image(x, a), self.image(y, b))
                   for a, b in self.tests)

    def prefix(self, data, ticks, *, unique=True):
        """Check an entire proposal, including its endpoint support and mass."""
        initial = (Tail(self.n),)+(Tail(0),)*(self.n-1)
        return self.segment(data, ticks, 0, initial, 0, unique=unique)

    def segment(self, data, ticks, time, first, parity, *, unique=True):
        """Only the suffix after the previously certified endpoint needs checking."""
        if type(ticks) is not int or ticks < time:
            raise ValueError("bad prefix length")
        w, n = self.w, self.n
        counts = {(i, 0): ticks for i in range(n)}
        if ticks == time:
            return Frame(first, counts, parity)
        if unique and n == 1 and ticks > 1:
            return None
        try:
            end = []
            x = initial_mass = 0
            for i in range(n):
                word = data.get((i, 0), 0)
                _check(w.size[word] >= ticks)
                y = w.slice(word, time, ticks)
                start, last, roots, part = self.summary(y, i)
                _check(start == (initial_mass, first[i].x > 0))
                initial_mass += first[i].x
                if i:
                    _check(not (unique and i == 1) or roots == int(time == 0))
                    _check(self.compatible(x, y))
                x = y
                end.append(last[0])
            exterior = self.image(x, self.exterior)
            _check(self.compatible(x, exterior))
            tails = tuple(Tail(b-a) for a, b in pairwise([*end, n]))
            return Frame(tails, counts, parity ^ part)
        except _Wrong:
            return None

    def exterior(self, _):
        return Cut(self.n, 0, self.n, 0)


class MassCuts(Synchronous):
    tapes = 1
    verifier = Verify
    advance = staticmethod(step)

    def probe(self, data, ticks, time, tails, parity):
        if ticks-time <= len(tails):
            return super().probe(data, ticks, time, tails, parity)
        return self.verify.segment(data, ticks, time, tails, parity)
