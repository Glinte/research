"""Count with unmarked edge collision bits in the two directions of time."""

from functools import cache
from itertools import pairwise
from typing import NamedTuple

from crossing_duality import retiming_word
from idle_history import Frame, Synchronous, Tail, _check, _Wrong
from local_history import inverse
from rank_relation import Relation
from snaperz import sweep


def masks(row):
    return (0,)+tuple(int(bool(a and b)) for a, b in pairwise(row))


def step(tails):
    row = tuple(t.x for t in tails)
    out = inverse(row)
    streams = masks(row), masks(retiming_word(out))
    return tuple(map(Tail, out)), {(j, k): x for k, stream in enumerate(streams)
                                  for j, x in enumerate(stream)}


class Label(NamedTuple):
    rank: int
    ends: int
    bit: int


class Look(NamedTuple):
    rank: int
    ends: int
    bits: tuple


class Reading(NamedTuple):
    mass: int
    support: int
    after: int


def annotations(w, n):
    # Use an even modulus above n so the terminal cut also gives parity.
    modulus = n+2-(n % 2)

    @cache
    def mark(node, rank=0, ends=0, prev=0):
        if not w.children[node]:
            bit = w.value[node]
            _check(bit in (0, 1))
            ends ^= prev*(1-bit)
            return w.letter(Label(rank, ends, bit)), (rank+1-bit) % modulus, ends, bit
        a, b = w.children[node]
        x, *middle = mark(a, rank, ends, prev)
        y, *after = mark(b, *middle)
        return w.join(x, y), *after

    @cache
    def look(node):
        """One rule seam contributes at most n complete crossing windows."""
        if w.size[node] <= n:
            return 0
        a, b = w.children[node]
        lo = max(0, w.size[a]-n)
        hi = min(w.size[a], w.size[node]-n)
        labels = [w.at(node, i) for i in range(lo, hi+n)]
        letters = [Look(x.rank, x.ends, tuple(y.bit for y in labels[i:i+n+1]))
                   for i, x in enumerate(labels[:hi-lo])]
        return w.join(w.join(look(a), w.build(letters)), look(b))

    return mark, look, modulus


class Verify:
    relation = Relation

    def __init__(self, words, n):
        self.w, self.n, self.scale = words, n, 1
        self.mark, self.look, self.modulus = annotations(words, n)
        x = (n,)+(0,)*(n-1)
        ramp = []
        for _ in range(n):
            ramp.append(masks(x))
            x = sweep(x)
        self.ramp = [words.build(bits) for bits in zip(*ramp)]

        @cache
        def read(j, m, y):
            if j == 0:
                return Reading(0, 1, 0)
            if j == n:
                return Reading(n, 0, n)
            end = y.ends
            left = (m.rank-y.rank) % self.modulus
            for d in range(n-j+1):
                if d and y.bits[d-1] and not y.bits[d]:
                    end ^= 1
                if y.bits[d]:
                    continue
                if left:
                    left -= 1
                    continue
                if m.bit:
                    if not d:
                        return None
                    jump = -1
                else:
                    # The next zero must lie at or before t+1+n-j.
                    stop = next((k for k in range(d+1, n-j+2) if not y.bits[k]), None)
                    if stop is None:
                        return None
                    jump = stop-d-1
                return Reading(n-d, m.ends ^ end, n-d-jump)
            return None

        @cache
        def parity(word):
            if words.children[word]:
                a, b = words.children[word]
                return parity(a) ^ parity(b)
            c = words.value[word]
            return (c.rank+(c.bits[0] if isinstance(c, Look) else 0)) & 1

        self.read = read
        self.parity = parity

    def refine(self):
        self.scale *= 2

    def allowed(self, i, a, b, c, d, *, exclude_root=False):
        x, y = self.read(i, a, b), self.read(i+1, c, d)
        if x is None or y is None or (exclude_root and y.mass == self.n):
            return False
        return (y.mass >= x.mass and x.support == (y.mass > x.mass) and
                y.after == x.support+(y.mass if y.support else x.mass))

    def prefix(self, data, ticks, *, unique=True, start=0):
        """Verify through ticks, assuming [0,start) was already verified."""
        n, w = self.n, self.w
        if type(ticks) is not int or ticks < start or start < 0:
            raise ValueError("bad interval")
        counts = {(i, j): ticks for i in range(n) for j in range(2)}
        if not ticks:
            return Frame((Tail(n),)+(Tail(0),)*(n-1), counts, 0)
        if unique and n == 1 and ticks > 1:
            return None
        try:
            zero = self.zeros(ticks)
            for k in range(2):
                dummy = data.get((0, k), 0)
                _check(w.size[dummy] >= ticks and w.equal(w.slice(dummy, 0, ticks), zero))
            normal, reverse = [zero], [zero]
            for j in range(1, n):
                x, y = (data.get((j, k), 0) for k in range(2))
                _check(min(w.size[x], w.size[y]) >= ticks)
                ordinary = self.mark(w.slice(x, 0, ticks))[0]
                back = self.mark(w.join(self.ramp[j], w.slice(y, 0, ticks)))[0]
                normal.append(ordinary)
                reverse.append(self.look(back))

            normal.append(zero)
            reverse.append(zero)
            end = [0]
            for i in range(n):
                streams = normal[i], reverse[i], normal[i+1], reverse[i+1]
                if not start:
                    _check(self.allowed(i, *(w.at(x, 0) for x in streams)))
                if ticks > max(1, start):
                    def check(*args, site=i):
                        return self.allowed(site, *args, exclude_root=unique and not site and n > 1)

                    scan = self.relation(w, self.scale, check)
                    _check(scan.certify(*(w.slice(x, max(start, 1), ticks) for x in streams)))
                last = self.read(i+1, w.at(streams[2], ticks-1), w.at(streams[3], ticks-1))
                _check(last is not None)
                end.append(last.after)
            row = tuple(b-a for a, b in pairwise(end))
            dual = retiming_word(row)
            # Even the unconsumed part of every reflected prediction must agree.
            for u in range(ticks-1, max(-1, ticks-n-1), -1):
                _check(masks(dual) == tuple(w.at(data[j, 1], u) for j in range(n)))
                dual = inverse(dual)
            parity = self.parity(normal[n-1]) ^ self.parity(reverse[n-1]) if n > 1 else ticks & 1
            return Frame(tuple(map(Tail, row)), counts, parity)
        except _Wrong:
            return None

    def zeros(self, length):
        word, bit = 0, self.w.letter(0)
        while length:
            if length & 1:
                word = self.w.join(word, bit)
            length >>= 1
            if length:
                bit = self.w.join(bit, bit)
        return word


class MaskClock(Synchronous):
    tapes = 2
    verifier = Verify
    advance = staticmethod(step)

    def probe(self, data, ticks, time, tails, parity):
        if ticks-time <= len(tails):
            return super().probe(data, ticks, time, tails, parity)
        return self.verify.prefix(data, ticks, start=time)
