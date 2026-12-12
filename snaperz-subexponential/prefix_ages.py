"""Forward propagation of zero-cost reverse erasure times."""

from dataclasses import dataclass
from math import comb

from snaperz import sweep


def next_ages(ages, y):
    """ages on all balanced cuts of x, y=A(x), including the empty cut."""
    result = {0: 0}
    height = 0
    for m, a in enumerate(y, 1):
        height += a-1
        if not height:
            result[m] = ages[m]+1 if not a else result[m-1]
    return result


def next_oldest(k, y):
    """Earliest nonempty cut retaining the starting time, or None after loss."""
    if not 1 <= k <= len(y):
        raise ValueError("the input cut must be nonempty")
    if y[k-1] == 0:
        return k
    height = 0
    for m, a in enumerate(y, 1):
        height += a-1
        if m > k and not height and a == 0:
            return m
    return None


def first_prime_length(x):
    height = 0
    for k, a in enumerate(x, 1):
        height += a-1
        if not height:
            return k
    raise ValueError("expected nonempty Catalan suffix")


@dataclass(frozen=True)
class Stage:
    begin: int
    left: tuple
    right: tuple
    wait: int


def stages(n, limit):
    """Reach the first loss on O_n by first-event and suffix queries.

    Literal subqueries. The limit is a cap on represented forward time,
    with at most two actual sweeps per tick.
    """
    if type(n) is not int or n < 1 or type(limit) is not int or limit < 1:
        raise ValueError("positive width and horizon required")
    x, y = (1,), (1,)*(n-1)
    t = 0
    chain = []
    while True:
        u = x
        for h in range(1, limit-t+1):
            u = sweep(u)
            if u[-1]:
                break
        else:
            return None
        chain.append(Stage(t, x, y, h))
        if not y:
            return chain
        for _ in range(h-1):
            y = sweep(y)
        j = first_prime_length(y)
        x = u[:-1]+sweep((1,)+y[:j])
        y = sweep(y[j:])
        t += h


def cutoff(n, limit):
    """Last time with a fully aged proper or full prefix in the finite eroder."""
    if type(n) is not int or n < 1 or type(limit) is not int or limit < 1:
        raise ValueError("positive width and horizon required")
    k, x = 1, (1,)*n
    for t in range(1, limit+1):
        x = sweep(x)
        if x[-1]:
            x = x[:-1]
        if len(x) < k:
            return t-1
        k = next_oldest(k, x)
        if k is None:
            return t-1
    return None


def age_bound(m):
    """A safe bound for a native erodible state of even width m."""
    if type(m) is not int or m < 0 or m % 2:
        raise ValueError("nonnegative even width required")
    return sum(2*(comb(3*j, j)//(2*j+1))-1 for j in range(1, m//2+1))
