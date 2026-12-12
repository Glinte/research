"""Root-orbit tests for the terminal pattern (1,...,1,b+1,0)."""

from dataclasses import dataclass

from reverse_erasure import dual
from snaperz import sweep


def _surplus(width, mass):
    if not 2 <= width <= mass:
        raise ValueError("expected 2 <= width <= mass")
    return mass - width + 1


def portal(width, mass):
    b = _surplus(width, mass)
    return (1,) * (width - 2) + (b + 1, 0)


def partner(width, mass):
    b = _surplus(width, mass)
    return (width - 1,) + (0,) * (width - 2) + (b,)


def possible_time(width, mass, period):
    """Only candidate root phase of partner, given the primitive period."""
    b = _surplus(width, mass)
    if period < mass:
        raise ValueError("period would miss part of the expansion")
    if width == 2:
        return mass - 1
    if (period + b) % 2:
        return None
    return (period + b) // 2


def short_walls(width, mass):
    """Exact (period, portal membership) in the classified wall families."""
    b = _surplus(width, mass)
    if width in (2, 3, 4, 5, 9, 17):
        extra = {2: 0, 3: 2, 4: 2, 5: 8, 9: 22, 17: 450}
        return mass + extra[width], width in (2, 3, 5)
    if width == 6:
        if b <= 3:
            return (14, 29, 16)[b-1], False
        return 2 * mass + 12, b == 4
    if width in (7, 8):
        return 2 * mass + 14, False
    raise ValueError("no short-wall formula at this width")


def terminal_return(v, b):
    """First return of v || b to terminal occupancy b. Input v is Catalan."""
    if not v or b < 1:
        raise ValueError("nonempty prefix and positive terminal required")
    x = v + (b,)
    t = 0
    while True:
        x = sweep(x)
        t += 1
        if x[-1] == b:
            return x[:-1], t


@dataclass(frozen=True)
class PairResult:
    present: bool
    period: int
    terminal_visits: int
    queries: int
    sweeps: int


def pair_path(n):
    """Trace half the path on C_(n-2) at the two terminal occupancies.

    sweeps counts the literal sweeps in terminal-return queries only.
    Each query also uses a full reflection of the shorter word.
    """
    if n < 3:
        raise ValueError("width at least three required")
    x = (1,) * (n - 2)
    target = dual(x)
    # The first endpoint is fixed under T_2 E. Its weight is explicit.
    period = 2 * n - 3
    visits = queries = sweeps = 0
    while True:
        for b in (1, 2):
            if b == 1:
                v, elapsed = terminal_return(x, 1)
                y = dual(v)
            else:
                y, elapsed = terminal_return(dual(x), 2)
            queries += 1
            sweeps += elapsed
            weight = elapsed if x == y else 2 * elapsed
            period += weight
            if b == 1:
                visits += weight
            if x == y:
                return PairResult(b == 1 and x == target, period, visits,
                                  queries, sweeps)
            x = y
