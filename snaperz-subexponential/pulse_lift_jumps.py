"""One packed lap by increasing ranks and strictly smaller position queries.

The input is a tuple of thresholds. All unit thresholds, if any, come
first. Work counters include all sweep calls in each of the three roles.
"""

from dataclasses import dataclass

from pulse_lift_extension import sweep
from pulse_lift_reverse import _check


@dataclass
class Work:
    full: int = 0
    prefix: int = 0
    suffix: int = 0
    cached: int = 0
    max_width: int = 0
    max_wait: int = 0
    waits: int = 0

    @property
    def ticks(self):
        return self.full+self.prefix+self.suffix


@dataclass(frozen=True)
class Jump:
    endpoint: tuple
    steps: int
    terminals: int


def _first_hit(u, k, target, memo, work):
    key = u, k, target
    work.waits += 1
    work.max_width = max(work.max_width, len(u))
    if memo is not None and key in memo:
        edge = memo[key]
        work.cached += edge[1]
        return edge
    y = u
    steps = 0
    while y[-1] < target:
        y = sweep(y, k)
        steps += 1
        if y == u:
            raise ValueError("the stationary particle is behind a permanent barrier")
    work.prefix += steps
    work.max_wait = max(work.max_wait, steps)
    if memo is not None:
        memo[key] = y, steps
    return y, steps


def blocks(x, k):
    """Split at violations of the translated rank bounds."""
    start = bound = 0
    for j in range(1, len(x)):
        bound += k[j-1]
        if x[j]-x[start] > bound:
            yield x[start], tuple(a-x[start] for a in x[start:j]), k[start:j-1]
            start = j
            bound = 0
    yield x[start], tuple(a-x[start] for a in x[start:]), k[start:]


def _power(x, k, steps, target, work):
    if not k:
        return x, steps*(x[-1] == target)
    y = x
    visits = 0
    for j in range(1, steps+1):
        y = sweep(y, k)
        work.suffix += 1
        visits += y[-1] == target
        if y == x:
            quotient, tail = divmod(steps, j)
            visits *= quotient
            for _ in range(tail):
                y = sweep(y, k)
                work.suffix += 1
                visits += y[-1] == target
            break
    return y, visits


def _wait(x, k, j, target, memo, work):
    u, t = _first_hit(x[:j], k[:j-1], x[j]-k[j-1], memo, work)
    out = list(u)
    for offset, block, thresholds in blocks(x[j:], k[j:]):
        row, visits = _power(block, thresholds, t, target-offset, work)
        out.extend(offset+a for a in row)
    return Jump(tuple(out), t, visits)


def jump(x, k, memo=None, work=None):
    """First t>0 with g(F^t x)<t. Requires a packable starting word."""
    _check(k)
    if work is None:
        work = Work()
    goal = sum(k)
    m = len(x)
    old = [True]*m
    visits = 0
    for t in range(1, m+1):
        x = sweep(x, k)
        work.full += 1
        visits += x[-1] == goal
        for j, a in enumerate(x):
            if a == 0:
                old[j] = t+j < m
            elif x[j-1] == a:
                old[j] = old[j-1]
        if not old[-1]:
            return Jump(x, t, visits)

    j = old.index(True)
    while j < m:
        if x[j]-x[j-1] > k[j-1]:
            edge = _wait(x, k, j, goal, memo, work)
            x = edge.endpoint
            t += edge.steps
            visits += edge.terminals
        x = sweep(x, k)
        t += 1
        work.full += 1
        visits += x[-1] == goal
        while j < m and x[j] == x[j-1]:
            j += 1
    return Jump(x, t, visits)


@dataclass(frozen=True)
class Lap:
    steps: int
    terminals: int
    jumps: int
    work: Work


def lap(k, reuse=True):
    """Take jumps until the first packed return, starting at packed."""
    memo = {} if reuse else None
    work = Work()
    x = (0,)*(len(k)+1)
    t = v = j = 0
    while True:
        edge = jump(x, k, memo, work)
        x = edge.endpoint
        t += edge.steps
        v += edge.terminals
        j += 1
        if x[-1] == 0:
            return Lap(t, v, j, work)


def count(n, paired=False, reuse=True):
    if type(n) is not int or n < 1 or (paired and n % 2):
        raise ValueError("positive width and an even width for pairing required")
    r = 2 if paired else 1
    result = lap((r,)*(n//r-1), reuse)
    p = r*result.steps
    epsilon = result.terminals % 2 if n > 1 else 0
    return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)
