"""All-width counts for atom words as sums of z^m C(z)^k."""

from collections import Counter
from dataclasses import dataclass
from math import comb

from snaperz import catalan_number, states
from terminal_word import Word


def forests(power, mass):
    """Coefficient of z^mass in the indicated power of the Catalan series."""
    if mass < 0:
        return 0
    if not power:
        return int(not mass)
    return power * comb(2*mass+power, mass) // (2*mass+power)


def rows(h, mass):
    """Parked rows of given deficit and mass from their particle positions."""
    y = [0]*(h+mass)

    def visit(i, first):
        if i == mass:
            yield tuple(y)
            return
        for j in range(first, h+i+1):
            y[j] += 1
            yield from visit(i+1, j)
            y[j] -= 1

    yield from visit(0, 0)


def left_polynomial(w, cap=None):
    """Coefficients of the left series divided by C, optionally truncated."""
    _, length = w.left_window()
    if cap is not None:
        length = min(cap, length)
    counts = [sum(w.left(x) is not None for x in states(p))
              for p in range(length+1)]
    # 1/C = 1-zC.
    return tuple(value - sum(counts[i]*catalan_number(j-i-1) for i in range(j))
                 for j, value in enumerate(counts))


def right_terms(w, cap=None):
    """Return a Counter indexed by (mass, Catalan power)."""
    h = w.first.start.deficit
    if h is None:
        return Counter({(0, 0): 1}) if w.right(()) is not None else Counter()
    limit = w.right_window()
    if not limit:
        return Counter({(0, h+1): 1})
    out = Counter()
    for e in range((limit if cap is None else min(limit, cap))+1):
        for y in rows(h, e):
            if w.right(y) is None:
                continue
            if e < limit:
                out[e, 0] += 1
            else:
                last = max(i for i, a in enumerate(y) if a)
                out[e, h+e-last+1] += 1
    return out


@dataclass(frozen=True)
class Series:
    terms: dict
    cap: int | None

    def count(self, n):
        if self.cap is not None and n > self.cap:
            raise ValueError("outside the compiled width range")
        return sum(c*forests(k, n-i) for (i, k), c in self.terms.items() if i <= n)


def series(atoms, cap=None):
    """Count all marked starts reading this unlocated word of atoms."""
    w = Word(atoms)
    extra = None if cap is None else cap-w.width
    if extra is not None and extra < 0:
        return Series({}, cap)
    result = Counter()
    right = right_terms(w, extra)
    if right:
        for i, c in enumerate(left_polynomial(w, extra)):
            for (j, k), d in right.items():
                if extra is None or i+j <= extra:
                    result[w.width+i+j, k+1] += c*d
    return Series({term: c for term, c in result.items() if c}, cap)
