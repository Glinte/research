"""Last-gap counting by matching nonrising edges of a smaller sweep."""

from dataclasses import dataclass

from reflection_bridge import contact_reflection_diagonal as contact
from snaperz import sweep


def position(y):
    """Last occupied site, zero based."""
    return next(i for i in range(len(y)-1, -1, -1) if y[i])


def lift(y, gap):
    """Add one particle with the specified gap."""
    x = list(y) + [0]
    x[position(y)+gap] += 1
    return tuple(x)


def split(x):
    j = position(x)
    y = list(x)
    y[j] -= 1
    return tuple(y[:-1]), j - position(y)


def incoming(y):
    """Whether the incoming step of the rightmost position is nonrising."""
    return split(y)[1] != 1


def glue(y):
    """The one-tick involution, on targets of lower nonrising steps."""
    z, gap = split(y)
    if gap == 1:
        raise ValueError("incoming edge must not rise")
    return lift(contact(z), gap)


@dataclass(frozen=True)
class Match:
    target: tuple
    steps: int
    terminal: int
    gap: int


def match(y):
    """The other involution, charging a single matched excursion.

    The output is stored after reflecting its lower state. No complete
    lower cycle is constructed.
    """
    if not incoming(y):
        raise ValueError("incoming edge must not rise")
    d = len(y)
    # Strictly increasing flank and first nonrise.
    x = y
    start = position(x)
    level = start
    while True:
        x = sweep(x)
        if position(x) <= level:
            break
        level += 1
    # Match the descent to the first ascent returning to the same level.
    # A hold is already its own match.
    low = position(x)
    elapsed = 1
    while position(x) < level:
        x = sweep(x)
        low = min(low, position(x))
        elapsed += 1
    # Strictly decreasing flank.
    while True:
        v = sweep(x)
        if position(v) >= position(x):
            break
        x = v
    steps = 2*level - start - position(x) + elapsed
    visits = elapsed if level == d-1 else 0
    return Match(contact(x), steps, visits, level + 1 - low)


def portal_entry(d):
    """Reflected exit from the excursion through the lower root."""
    if d < 2:
        raise ValueError("expected d >= 2")
    if d % 2:
        return contact((1,) * d)
    r = 2 if d % 4 else 4
    return contact(((r,) + (0,) * (r-1)) * (d//r))


@dataclass(frozen=True)
class MatchedLap:
    period: int
    terminal: int
    max_last_gap: int
    matches: int
    glues: int


def matched_lap(n):
    """Traverse to the first fixed edge. The start has fixed glue."""
    if n < 3:
        raise ValueError("expected n >= 3")
    x = (n-1,) + (0,) * (n-2)
    period = 1
    visits = peak = matches = glues = 0
    while True:
        a = match(x)
        matches += 1
        peak = max(peak, a.gap)
        times = 1 if a.target == x else 2
        period += times * a.steps
        visits += times * a.terminal
        if a.target == x:
            break
        x = glue(a.target)
        glues += 1
        if x == a.target:
            period += 1
            break
        period += 2
    return MatchedLap(period, visits, peak, matches, glues)
