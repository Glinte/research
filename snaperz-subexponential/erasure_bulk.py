"""Minimal width periods of all-one deletion records, one sweep per row."""

from dataclasses import dataclass
from math import comb

from snaperz import sweep


def _drive(tile, cuts, b):
    """Sweep (1^b, tile) and carry all balanced prefix markers with it."""
    x = sweep((1,)*b + tile)
    bits = tuple(int(i+b > 0 and x[i+b-1] > 0) for i in cuts)
    lengths = tuple(i+b-c for i, c in zip(cuts, bits))
    return (x[:-1] if x[-1] else x), lengths, bits, x[-1]


@dataclass(frozen=True)
class Bulk:
    """At width start+j*period+r the eroder is cap + tile*j + tile[:cuts[r]]."""
    start: int = 0
    cap: tuple = ()
    tile: tuple = (1,)
    cuts: tuple = (0,)

    @property
    def period(self):
        return len(self.tile)

    def endpoint(self, n):
        """Return (prefix, repeat, count, suffix) without expanding n."""
        if type(n) is not int or n < self.start:
            raise ValueError("width below the periodic part or invalid")
        j, r = divmod(n-self.start, self.period)
        return self.cap, self.tile, j, self.tile[:self.cuts[r]]

    def advance(self):
        x = sweep(self.cap)
        a = x[-1] if x else 0
        head = x[:-1] if a else x
        p, u, f, b = _drive(self.tile, self.cuts, a)
        if b == a:
            return Bulk(self.start, head, p, u)

        q, v, g, c = _drive(self.tile, self.cuts, b)
        joins = u + tuple(len(p)+j for j in v)
        if c == a:  # alternating inputs, even after arbitrarily many tiles
            return Bulk(self.start, head, p+q, joins)

        # First residual width at which the two new deletion bits agree.
        # Subsequent records then agree by deterministic singleton insertion.
        d = self.period
        r = next((i for i in range(d) if f[i] == g[i]), d)
        k = joins[r]
        return Bulk(self.start+r, head+p[:k], (p+q)[k:k+d],
                    tuple(j-k for j in joins[r:r+d]))


def bulks(steps):
    if type(steps) is not int or steps < 0:
        raise ValueError("nonnegative step count required")
    row = Bulk()
    yield row
    for _ in range(steps):
        row = row.advance()
        yield row


def paired_necklaces(d):
    """Upper bound on the number of rows through a dyadic period d."""
    if type(d) is not int or d < 1 or d & (d-1):
        raise ValueError("positive power of two required")
    if d == 1:
        return 1
    m = d//2
    total = comb(3*m-1, m)
    k = m//2
    while k:
        total += (m//(2*k))*comb(3*k-1, k)
        k //= 2
    return total//m
