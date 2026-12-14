"""Threshold-two reflection between the two shortest controlled paths."""

from pulse_lift_extension import inverse, sweep
from pulse_lift_jumps import Jump, Work, _wait


def dual(x):
    """Reflect the ordinary trajectory at its current last position."""
    n = len(x)-1
    k = (2,)*n
    y = x
    for _ in range(x[-1]):
        y = inverse(y, k)
    rows = [y]
    for _ in range(2*n):
        rows.append(sweep(rows[-1], k))
    return tuple(next(i for i in range(2*j+1) if rows[n-j+i][j] <= i)
                 for j in range(n+1))


def packing_jump(x, k, memo=None, work=None):
    """Run F for the clamped packing time of x at any positive thresholds."""
    if work is None:
        work = Work()
    goal = sum(k)
    steps = visits = 0
    j = len(k)
    while x[j]:
        if x[j]-x[j-1] > k[j-1]:
            edge = _wait(x, k, j, goal, memo, work)
            x = edge.endpoint
            steps += edge.steps
            visits += edge.terminals
        x = sweep(x, k)
        work.full += 1
        steps += 1
        visits += x[-1] == goal
        j -= 1
    return Jump(x, steps, visits)


def jump(x, memo=None, work=None):
    """Advance a packed-cycle phase r by 1+g(x_(-r-1)) at threshold two."""
    if work is None:
        work = Work()
    k = (2,)*(len(x)-1)
    goal = sum(k)
    steps = visits = 0
    while True:
        x = sweep(x, k)
        work.full += 1
        steps += 1
        visits += x[-1] == goal
        if x[-1] < steps:
            break
    tail = packing_jump(x, k, memo, work)
    return Jump(tail.endpoint, steps+tail.steps, visits+tail.terminals)


def jumps(n, reuse=True, work=None):
    """Yield the jumps of one lap, in paired ticks, for even physical n."""
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("the physical width must be positive and even")
    memo = {} if reuse else None
    x = (0,)*(n//2)
    while True:
        edge = jump(x, memo, work)
        yield edge
        x = edge.endpoint
        if x[-1] == 0:
            break


def count(n, reuse=True, work=None):
    """Return physical counts with the period split at packed erasure."""
    lap = jumps(n, reuse, work)
    first = next(lap)
    erasure = period = 2*first.steps
    visits = first.terminals
    for edge in lap:
        period += 2*edge.steps
        visits += edge.terminals
    epsilon = visits % 2
    return dict(period=period, erasure=erasure, excess=period-erasure,
                epsilon=epsilon, pulses=(1+epsilon)*period-n+1)
