"""A rational series by ring width for any nonzero travelling displacement."""

from collections import Counter
from dataclasses import dataclass

from orbit_lift_returns import _determinant, _trace, components, restrict
from orbit_lift_waves import _parameters


def height_cap(p, r):
    """Bound on the normalized critical parking heights throughout the wave."""
    _parameters(p, r)
    if not r:
        raise ValueError("nonzero displacement required")
    return max(p, r)-1 if r > 0 else p-r-1


def _update(a, b, c):
    if a == b+1:
        return b
    if b == c+1:
        return a
    return b+1


def _edges(p, r, cap):
    left, right = max(p, r), max(p, -r)
    # Extend the bottom word and all newly determined heights above it.
    stack = [[()]*(p+1)]
    while stack:
        rows = stack.pop()
        word = rows[0]
        if len(word) == left+right+1:
            if word[left-r] == rows[p][left-p]:
                yield word[:-1], word[1:]
            continue
        low = max(0, word[-1]-1) if word else 0
        for a in range(low, cap+1):
            new = rows.copy()
            new[0] = word+(a,)
            for j in range(1, min(p, len(word)//2)+1):
                b = _update(*new[j-1][-3:])
                if b > cap:
                    break
                new[j] += (b,)
            else:
                stack.append(new)


def graph(p, r):
    """Return only the edges on cycles of the bounded-height transfer."""
    cap = height_cap(p, r)
    rows = {}
    for u, v in _edges(p, r, cap):
        rows.setdefault(u, []).append((v, v[-1]))
        rows.setdefault(v, [])
    return {u: edges for block in components(rows)
            for u, edges in restrict(rows, block).items()}


@dataclass(frozen=True)
class WaveSeries:
    # Each (D, m) represents -m*z*D'(z)/D(z).
    terms: tuple
    branching: bool
    vertices: int

    def count(self, n, modulus=None):
        """Nonconstant labelled waves at width n, optionally modulo modulus."""
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        if modulus is not None and (type(modulus) is not int or modulus < 1):
            raise ValueError("positive modulus required")
        value = sum(m*_trace(coeff, n, modulus) for coeff, m in self.terms)
        return value if modulus is None else value % modulus


def series(p, r):
    """Count F^p x = right_shift(r, x) using both normalized height caps."""
    g = graph(p, r)
    positive = restrict(g, {w for w in g if min(w) > 0})
    counts = Counter()
    for rows, sign in ((g, 1), (positive, -1)):
        for block in components(rows):
            counts[_determinant(restrict(rows, block))] += sign
    terms = tuple((d, m) for d, m in counts.items() if m)
    return WaveSeries(terms, any(len(row) > 1 for row in g.values()), len(g))
