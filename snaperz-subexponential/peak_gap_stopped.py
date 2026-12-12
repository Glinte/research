"""Stopped sweep components and descent clocks on a supplied ordinary lap."""

from dataclasses import dataclass

from mass_prefix import partial_sweep
from peak_gap_release import last
from snaperz import sweep


@dataclass(frozen=True)
class Settlement:
    """The stopped transient and minimum prefix on the eventual cycle."""

    transient: int
    prefix: tuple
    period: int

    @property
    def in_basin(self):
        return not self.prefix


def settle(x):
    """Classify a nonempty Catalan row using its stopped path alone."""
    seen = {}
    while x not in seen:
        seen[x] = len(seen)
        x = partial_sweep(x)
    start = seen[x]
    cut = last(x)
    key = min(y[:cut] for y, t in seen.items() if t >= start)
    return Settlement(start, key, len(seen)-start)


def pulls(x):
    """The effective ones at a sweep, including the final output bit."""
    carry = x[0]
    bits = int(carry == 1)
    for i, a in enumerate(x[1:], 1):
        carry = a if not carry else 0 if carry == 1 else a+1
        bits |= (carry == 1) << i
    return bits


def lap(x):
    """Materialize one ordinary period starting at x."""
    orbit = [x]
    y = sweep(x)
    while y != x:
        orbit.append(y)
        y = sweep(y)
    return tuple(orbit)


def descent(orbit):
    """Times from every marker and phase to marker zero, None for infinity.

    The input is one supplied ordinary lap. Row j and column t give the
    clock starting with j active sites just before the sweep at time t.
    """
    p = len(orbit)
    masks = tuple(pulls(x) for x in orbit)
    table = [(0,)*p]
    for i in range(len(orbit[0])):
        times = [None]*p
        value = None
        for t in range(2*p-1, -1, -1):
            if masks[t % p] >> i & 1:
                value = table[-1][(t+1) % p]
            if value is not None:
                value += 1
            if t < p:
                times[t] = value
        table.append(tuple(times))
    return tuple(table)


def clocks(orbit):
    """Return stopped, erasure and stopped marginal clocks on this lap."""
    table = descent(orbit)
    stopped = tuple(table[last(x)][t] for t, x in enumerate(orbit))
    marginal = None
    if stopped[0] is not None:
        marginal = tuple(1+h-stopped[t-1] for t, h in enumerate(stopped))
    return stopped, table[-1], marginal
