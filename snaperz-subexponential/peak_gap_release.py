"""First releases of arbitrary ranks in Catalan sweeps, including free stays.

The ordinary arc and parked suffix callbacks are literal by default.
"""

from dataclasses import dataclass
from math import comb

from mass_prefix import partial_sweep, project
from sixteen_section import is_catalan
from snaperz import height, sweep


def last(y):
    return len(y) - height(y)


def gap(y):
    """Last particle gap, with None for a singleton row."""
    if len(y) == 1:
        return None
    r = last(y)
    if y[r] > 1:
        return 0
    return r - last(y[:r])


def _eligible(y):
    if not is_catalan(y) or gap(y) == 1:
        raise ValueError("the lower row must be Catalan with final gap other than one")


def _rank(width, rank):
    if type(rank) is not int or type(width) is not int or not 1 <= rank < width:
        raise ValueError("need a positive rank strictly below the width")


def _packed(n):
    return (n,) + (0,) * (n - 1)


def _inject(z):
    return sweep((z[0] + 1,) + z[1:])


@dataclass(frozen=True)
class Release:
    left: tuple
    right: tuple

    def row(self):
        return self.left[:last(self.left) + 1] + self.right

    @classmethod
    def read(cls, x, rank):
        """Read a release, returning None when the chosen section is missed."""
        x = tuple(x)
        if not is_catalan(x):
            raise ValueError("expected a nonempty Catalan row")
        _rank(len(x), rank)
        y = project(x, rank)
        r = last(y)
        if gap(y) != 1 and x[r] == y[r] and x[r+1]:
            return cls(y, x[r+1:])
        return None

    @classmethod
    def root(cls, width, rank):
        _rank(width, rank)
        return cls(_packed(rank), (1,) * (width-rank) + (0,) * (rank-1))


@dataclass(frozen=True)
class Deposit:
    left: tuple
    right: tuple
    shared: int

    def row(self):
        r = last(self.left)
        return self.left[:r] + (self.left[r]+self.shared,) + self.right


@dataclass(frozen=True)
class Return:
    end: Release
    deposit: Deposit
    advances: int
    arc: int
    joined: str
    visits: int

    @property
    def ticks(self):
        return self.advances + self.arc + len(self.joined)


def _arc(y):
    """First F or U ... D arc at an isolated nonadvancing position."""
    r = last(y)
    t = 1
    y = sweep(y)
    assert last(y) <= r
    while last(y) < r:
        y = sweep(y)
        t += 1
    return t, y


def _power(z, ticks):
    visits = 0
    for _ in range(ticks):
        visits += z[-1]
        z = sweep(z)
    return z, visits


def rho(y, arc=_arc):
    """First half of the single added particle bijection, R -> S."""
    y = tuple(y)
    _eligible(y)
    d = 0
    while True:
        v = sweep(y)
        if last(v) <= last(y):
            ticks, out = arc(y)
            return d, ticks, out
        y = v
        d += 1


def _drain(y, e):
    """Lower coordinate up to the last of e removals from the joined pile."""
    joined = []
    while e:
        v = sweep(y)
        if last(v) < last(y):
            joined.append("U")
            y = v
        else:
            joined.append("F" if last(v) == last(y) else "J")
            y = partial_sweep(y)
            e -= 1
    return "".join(joined), y


def sigma(y):
    """Second half S -> R. Return the number of U steps and the final row."""
    y = tuple(y)
    if not is_catalan(y) or gap(y) == 0:
        raise ValueError("need a Catalan row ending in a singleton pile")
    joined, end = _drain(y, 1)
    return len(joined)-1, end


def advance(source, arc=_arc, power=_power):
    """A first return from a Release, with terminal counts before each sweep."""
    y, z = source.left, source.right
    a = ticks = visits = 0
    while True:
        v = sweep(y)
        if last(v) <= last(y):
            ticks, y = arc(y)
            w, hits = power(z, ticks-1)
            visits += hits + w[-1]
            e, z = w[0], (0,) + sweep(w[1:])
            break
        visits += z[-1]
        a += 1
        e = z[0]-1
        y, z = v, _inject(z[1:])
        if e:
            break

    deposit = Deposit(y, z, e)
    joined, y = _drain(y, e)
    for letter in joined:
        visits += z[-1]
        z = (0,) + sweep(z) if letter == "U" else _inject(z)
    return Return(Release(y, z), deposit, a, ticks, joined, visits)


def _forests(b, j):
    return b * comb(2*j+b, j) // (2*j+b)


def branch_counts(y, extra):
    """Number of right inputs by (advances, uses arc, deposited mass)."""
    y = tuple(y)
    _eligible(y)
    if type(extra) is not int or extra < 1:
        raise ValueError("positive extra mass required")
    delta = height(y)-1
    d = 0
    counts = {}
    while True:
        v = sweep(y)
        if last(v) <= last(y):
            for e in range(1, extra+1):
                counts[d, True, e] = _forests(delta-d+e, extra-e)
            return counts
        y = v
        d += 1
        for e in range(1, extra):
            counts[d, False, e] = _forests(delta-d+e+2, extra-e-1)
