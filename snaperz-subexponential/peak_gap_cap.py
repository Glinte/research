"""One internal gap cap via ordinary smaller-wall returns."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from controlled_peak import occupancies, positions
from peak_gap_match import Match, glue, incoming, position
from snaperz import sweep


def wall_return(x):
    """First return of a wall state with final occupancy at least two.

    Returns the endpoint, elapsed time and smallest rightmost position
    up to and including this return.
    """
    if not x or x[-1] < 2:
        raise ValueError("the wall must end with at least two units")
    elapsed = 0
    low = len(x) - 1
    while True:
        x = sweep(x)
        elapsed += 1
        low = min(low, position(x))
        if x[-1] >= 2:
            return x, elapsed, low


def _next_nonrise(y, advance):
    while True:
        y = advance(y)
        if incoming(y):
            return y


def wall_match(y):
    """Compute the matched lower excursion as sigma^-1 J T sigma."""
    if not incoming(y):
        raise ValueError("incoming edge must not rise")
    d = len(y)
    u = _next_nonrise(y, sweep)
    r = position(u)
    if u[r] >= 2:
        level = r + 1
        v, t, low = wall_return(u[:level])
        v += (0,) * (d - level)
    else:
        level = low = r
        v, t = u, 0
    w = _next_nonrise(glue(v), inverse_sweep)
    steps = 2*level - position(y) - position(w) + t + 1
    return Match(w, steps, (t+1) if level == d-1 else 0, level+1-low)


@dataclass(frozen=True)
class GapReturn:
    target: tuple
    steps: int
    terminal: int
    peak: int


def cap_return(x, i, bound):
    """First positive return to z_i <= bound and pre-step counts.

    Uses one-based particle rank i. The maximum is over pre-step values
    of this gap, excluding the target. For a crossing, only a shorter
    wall and the suffix are iterated through the omitted interval.
    """
    n = len(x)
    if not 1 <= i < n or bound < 1:
        raise ValueError("internal rank and positive gap bound required")
    p = positions(x)
    left, right = p[i-1:i+1]
    gap = right - left
    if gap > bound:
        raise ValueError("initial gap exceeds its bound")
    if gap == bound:
        lower = sweep(occupancies(p[:i]))
        if position(lower) < left:
            wall, t, low = wall_return(lower[:left])
            tail = x[right:]
            visits = tail[-1]
            for _ in range(t):
                tail = sweep(tail)
                visits += tail[-1]
            # The last lower sweep pushes exactly one unit off the wall.
            # Finish with the rank-i gate, followed by one suffix sweep.
            if gap == 1:
                rest = (tail[0]+1, 0) + sweep(tail[1:])
            else:
                rest = (1,) + (0,) * (gap-1) + sweep(tail)
            y = wall[:-1] + (wall[-1]-1,) + rest
            return GapReturn(y, t+1, visits, right-low)
    return GapReturn(sweep(x), 1, x[-1], gap)


def bounded_step(x, i, bound):
    """Suppress the gap gate that would exceed the cap, with no correction."""
    p = positions(x)
    n = len(x)
    if not 1 <= i < n or bound < 1:
        raise ValueError("internal rank and positive gap bound required")
    g = [b-a for a, b in zip(p, p[1:] + (n,))]
    if g[i-1] > bound:
        raise ValueError("initial gap exceeds its bound")
    for j in range(n-1):
        if g[j] == 1:
            if j == i-2 and g[j+1] == bound:
                continue
            g[j] = 0
            g[j+1] += 1
        elif g[j] == 0 and g[j+1]:
            g[j] = 1
            g[j+1] -= 1
    out = [0]
    for v in g[:-1]:
        out.append(out[-1] + v)
    return occupancies(out)


def short_tail_lap(n, i):
    """Recover (period, terminal visits, full-gap tail) from one capped lap.

    Here the cap is i-1 at rank i, with one or two particles left over.
    An empty output tail indicates no full gap at rank i.
    """
    if i < 3 or n-i not in (1, 2):
        raise ValueError("expected i >= 3 and n-i in {1,2}")
    x = root = (n,) + (0,) * (n-1)
    witness = (1, i-1) + (0,) * (i-2)
    steps = visits = 0
    hits = []
    while True:
        visits += x[-1]
        if x[:i] == witness:
            hits.append((steps, visits, sweep(x[i:])))
        x = bounded_step(x, i, i-1)
        steps += 1
        if x == root:
            break
    if not hits:
        return steps, visits, ()
    if len(hits) != n-i:
        raise AssertionError("the two witnesses must occur together")
    a, left, v = hits[0]
    b, right, _ = hits[-1]
    return steps + a - b + 1, visits + left - right + v[-1], v
