"""One total mass of ordinary steps in width-only bounded arithmetic work.

See frontier-mass-jump.md. All times and occupancies may be binary.
"""

from dataclasses import dataclass
from math import factorial

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


def _word(state):
    x = tuple(state)
    if not x or any(type(a) is not int or a < 0 for a in x):
        raise ValueError("nonempty nonnegative integer word required")
    return x


def _triangle(n):
    return n*(n-1)//2


def wait_bound(n):
    """Either a first hit or a silent return occurs by this time."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    return factorial(n) + _triangle(n)


def mixed_bound(n):
    """Upper bound on ticks with a zero after removing the silent prefix."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    return n*sum(wait_bound(i) for i in range(1, n)) + 3*_triangle(n)


@dataclass(frozen=True)
class Jump:
    endpoint: tuple
    visits: int
    silent_width: int
    silent_period: int
    prefix_sweeps: int
    mixed_sweeps: int
    positive_runs: int


def _silent_prefix(x):
    """Largest autonomous prefix whose whole cycle ends in zero."""
    sweeps = 0
    for j in range(len(x), 0, -1):
        if x[j-1]:
            continue
        z = y = x[:j]
        # An overlarge pile guarantees a hit even without simulating.
        if any(a >= j-i for i, a in enumerate(z)):
            continue
        period = 0
        while True:
            y = inverse_sweep(y)
            sweeps += 1
            period += 1
            if y[-1]:
                break
            if y == z:
                return j, period, sweeps
    return 0, 1, sweeps


def _jump(state, ticks, reverse):
    x = _word(state)
    if type(ticks) is not int or not 0 <= ticks <= sum(x):
        raise ValueError("ticks must lie between zero and total mass")
    step = inverse_sweep if reverse else sweep
    j, period, checks = _silent_prefix(x)
    z = x[:j]
    for _ in range(ticks % period):
        z = step(z)
        checks += 1
    y = x[j:]
    if not y:
        return Jump(z, 0, j, period, checks, 0, 0)
    if len(y) == 1:
        return Jump(z+y, ticks*int(y[0] == 1), j, period, checks, 0, 0)

    visits = mixed = runs = 0
    while ticks:
        if reverse and all(y):
            d = min(ticks, y[-1])
            visits += int(d == y[-1])
            y = (y[0]+d,) + y[1:-1] + (y[-1]-d,)
            ticks -= d
            runs += 1
        elif not reverse and y[0] >= 2 and all(y[1:-1]):
            d = min(ticks, y[0]-1)
            visits += int(0 <= 1-y[-1] < d)
            y = (y[0]-d,) + y[1:-1] + (y[-1]+d,)
            ticks -= d
            runs += 1
        else:
            visits += int(y[-1] == 1)
            y = step(y)
            ticks -= 1
            mixed += 1
    return Jump(z+y, visits, j, period, checks, mixed, runs)


def backward(state, ticks):
    """I^t endpoint and terminal-one count on pre-step states."""
    return _jump(state, ticks, True)


def forward(state, ticks):
    """A^t endpoint and terminal-one count on pre-step states."""
    return _jump(state, ticks, False)
