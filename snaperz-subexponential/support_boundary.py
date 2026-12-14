"""Move products on stretches of short positive runs to their right ends.

See support-boundary.md. Both inputs to each check are projections of the
ordinary and reflected pair tapes. No boundary marks are predicted.
"""

from functools import cache
from typing import NamedTuple

from idle_history import _check
from support_unmarked import Unmarked, UnmarkedVerify


def _long(record):
    c, x = record
    return c, x if c[1] >= 4 else 0


def _credit(record):
    (_, m), chi = record
    return chi if m == 3 else 0


def _suffix_mask(record):
    c, count = record
    return c, int(c[1] == 1 or count > 0)


def _negative(record):
    return -record[1]


class Summary(NamedTuple):
    prefix: int
    reset: tuple | None
    rest: int
    tail: int


def _boundaries(w):
    # All passing records in a prefix output zero. The first reset after
    # them is the only output that could depend on an external carry.
    def emit(info, left, carry):
        prefix, reset, rest, tail = info
        count = carry+w.size[prefix]
        if reset is None:
            return prefix, count
        if reset[1] in (2, 3):
            _check(left or not count)  # A marked short record cannot precede this reset.
            count = 0
        return w.join(prefix, w.join(w.letter((reset, count)), rest)), tail

    @cache
    def parse(word, left):
        if not word:
            return Summary(0, None, 0, 0)
        if not w.children[word]:
            c, value = w.value[word]
            m = c[1]
            if left:
                # The input is b-1. Validate the short-run restriction on a.
                _check(0 <= value < m)
                if m <= 3:
                    _check(m-1-value <= 1)
            if m in (2, 3) and (value == m-2 if left else value):
                return Summary(w.letter((c, 0)), None, 0, 0)
            return Summary(0, c, 0, 0)
        a, b = w.children[word]
        x, y = parse(a, left), parse(b, left)
        if x.reset is None:
            return Summary(w.join(x.prefix, y.prefix), y.reset, y.rest, y.tail)
        output, tail = emit(y, left, x.tail)
        return Summary(x.prefix, x.reset, w.join(x.rest, output), tail)

    @cache
    def records(word, left):
        return emit(parse(word, left), left, 0)

    return records


class BoundaryVerify(UnmarkedVerify):
    def __init__(self, words, n):
        super().__init__(words, n)
        self.boundaries = _boundaries(words)

    def check_runs(self, get, site, left, right, overlap, flags, final, multi):
        if not site:
            _check(not (overlap or flags or final or multi))
            return
        a, b = self.records(left, True), self.records(right, False)
        x, last_left = self.boundaries(a, True)
        y, last_right = self.boundaries(b, False)
        _check(not last_right or last_right == last_left)
        image = self.product.image

        def test(first, second, terms):
            return any(self.product.certify(self.tag(first, q), self.tag(second, q),
                                            terms, self.scale)
                       for q in range(1, self.scale+1))

        _check(test(x, image(y, _suffix_mask), (image(y, _negative),)))
        _check(test(image(a, _long), image(b, _long), (final, multi, image(b, _credit))))


class Boundary(Unmarked):
    verifier = BoundaryVerify
