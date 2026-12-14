"""Packed counter predicting only the two directions of adjacent supports.

See support-product.md. Scale grows only on a demonstrated false rejection.
"""

from functools import cache

from idle_history import Frame, Idle, _check
from support_pairs import PairVerify, step
from support_product import Product


def _combine(a, b):
    return a[0]+b[0], a[1]+b[1], a[2]+b[2]


def _mark(totals, left):
    z, m, count = totals
    return (z, m), count-1 if left else int(count > 1)


def _records(w):
    # Each fragment counts zeros, ones and either overlaps or discharges.
    # A rule stores its first fragment through a closing tick, its interior
    # list of complete records, and the unclosed fragment after the last end.
    @cache
    def parse(word, left):
        if not w.children[word]:
            s, u, a, b = w.value[word]
            if left:
                own, after, hit = u, b, s*u
            else:
                own, after, hit = s, a, s*(1-u)
            fragment = 1-own, own, hit
            if own and not after:
                return fragment, 0, (0, 0, 0)
            return None, 0, fragment
        x, y = w.children[word]
        first, mid, last = parse(x, left)
        head, body, tail = parse(y, left)
        if head is None:
            return first, mid, _combine(last, tail)
        joined = _combine(last, head)
        if first is None:
            return joined, body, tail
        seam = w.letter(_mark(joined, left))
        return first, w.join(w.join(mid, seam), body), tail

    @cache
    def records(word, left):
        if not word:
            return 0
        first, mid, _ = parse(word, left)
        if first is None:
            return 0
        return w.join(w.letter(_mark(first, left)), mid)

    return records


def _phases(w):
    @cache
    def tag(word, modulus, phase=0):
        if not word or modulus == 1:
            return word
        if not w.children[word]:
            key, value = w.value[word]
            return w.letter(((key, phase), value))
        a, b = w.children[word]
        return w.join(tag(a, modulus, phase),
                      tag(b, modulus, (phase+w.size[a]) % modulus))

    return tag


class UnmarkedVerify(PairVerify):
    marked_runs = False

    def __init__(self, words, n):
        super().__init__(words, n)
        self.product = Product(words)
        self.records = _records(words)
        self.tag = _phases(words)
        self.scale = 1

    def refine(self):
        self.scale *= 2

    def check_runs(self, get, site, left, right, overlap, flags, final, multi):
        # Both signed last-discharge lists include zero for a single discharge.
        if not site:
            _check(not (overlap or flags or final or multi))
            return
        a = self.records(left, True)
        b = self.records(right, False)
        _check(any(self.product.certify(self.tag(a, q), self.tag(b, q),
                                        (final, multi), self.scale)
                   for q in range(1, self.scale+1)))


class Unmarked(Idle):
    tapes = 2
    verifier = UnmarkedVerify

    @staticmethod
    def horizon(words, data, time, base):
        return min(words.size[word] for word in data.values())

    def probe(self, data, ticks, time, tails, parity):
        # All tapes are synchronous. For a short offer, compare from the
        # last certified endpoint instead of rechecking the entire lap.
        n = len(tails)
        if ticks-time > n:
            return super().probe(data, ticks, time, tails, parity)
        w = self.words
        if any(w.size[word] < ticks for word in data.values()):
            return None
        for t in range(time, ticks):
            if t and tails[0].x == n:
                return None
            parity ^= tails[-1].x & 1
            tails, symbols = self.advance(tails)
            if any(w.at(data[key], t) != value for key, value in symbols.items()):
                return None
        return Frame(tails, dict.fromkeys(data, ticks), parity)

    @staticmethod
    def advance(tails):
        out, records = step(tails)
        return out, {key: value for key, value in records.items() if key[1] < 2}
