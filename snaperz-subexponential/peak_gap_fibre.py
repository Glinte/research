"""Sharp completion overhead for a stopped path and its reflected reverse."""

from dataclasses import dataclass
from math import comb

from arithmetic_return_family import inverse_sweep
from mass_prefix import partial_sweep
from peak_gap_graph import reflect
from peak_gap_reflect import shared_particle
from peak_gap_release import last
from peak_gap_stopped import settle
from snaperz import sweep


@dataclass(frozen=True)
class Path:
    """A stopped path represented by its initial row and two counts."""

    x: tuple
    ticks: int
    idle: int
    extra: int

    def count(self, k):
        """Number of fixed completions with k extra particles."""
        if k < self.extra:
            return 0
        power = len(self.x)+self.extra-last(self.x)+1
        j = k-self.extra
        return power*comb(2*j+power, j)//(2*j+power)

    def witness(self):
        """Unique narrowest full row producing the whole path."""
        r = last(self.x)
        tail = (self.x[r]+self.extra,) + (0,)*(len(self.x)+self.extra-r-1)
        for _ in range(self.idle):
            tail = inverse_sweep(tail)
        return self.x[:r] + tail

    def reverse_witness(self):
        """Unique narrowest row for the K-reflected reversed path."""
        y = self.witness()
        for _ in range(self.ticks):
            y = sweep(y)
        return shared_particle(y, len(self.x))


def stopped_path(x, ticks):
    """Find the initial free stays and number of suppressed right moves."""
    if type(ticks) is not int or ticks < 0:
        raise ValueError("nonnegative tick count required")
    y = x
    idle = extra = 0
    for _ in range(ticks):
        r = last(y)
        s = last(sweep(y))
        idle += s == r
        extra += s > r
        y = partial_sweep(y)
    return Path(tuple(x), ticks, idle, extra)


def shortest(x, *, outward=False):
    """Shortest time and one fixed witness, or None for an unreachable row.

    Default direction is from x to the packed fibre. Outward reverses it.
    """
    y = reflect(x) if outward else x
    out = settle(y)
    if not out.in_basin:
        return None
    path = stopped_path(y, out.transient)
    full = path.reverse_witness() if outward else path.witness()
    return out.transient, full
