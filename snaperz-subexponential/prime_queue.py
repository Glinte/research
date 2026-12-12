"""Dyck returns on the critical tape and the distinguished terminal singleton."""

from prime_slices import prime
from snaperz import sweep


def first(x):
    """Split a nonempty Catalan word as prime(u) || z."""
    surplus = 0
    for i, a in enumerate(x):
        surplus += a - 1
        if not surplus:
            return (((x[0] - 1,) + x[1:i]) if i else ()), x[i + 1:]
    raise ValueError("expected a nonempty Catalan word")


def emit(x):
    """Advance the critical tape to its next Dyck phase, in units of two turns."""
    if len(x) < 2:
        raise ValueError("need width at least two")
    if x[0] == 1:
        u, z = first(x[1:])
        y = prime(sweep((1,) + u))
    elif x[0] == 2:
        u, z = first(x)
        z = prime(u[1:]) + z
        y = (1,)
    else:
        u, z = first(x)
        y = prime(sweep(u))
    return z + y, len(y)


def delay(q, n):
    """First singleton time associated with the prime q at the queue front."""
    h, k = q[0], len(q)
    if h == 1:
        return 0
    if q == (h,) + (1,) * (k - h) + (0,) * (h - 1):
        return (h - 2) * n + k - 1
    return (h - 1) * n


def deadline(x):
    """First nonnegative singleton time by a linear scan of the forest."""
    n = len(x)
    cost = n * n
    surplus = start = 0
    for i, a in enumerate(x, 1):
        surplus += a - 1
        if not surplus:
            cost = min(cost, start + delay(x[start:i], n))
            start = i
    return cost


def singleton(v, marked=False):
    """Start with 1||v. Return next singleton suffix and cost.

    At a marked start, rotate the singleton alone before using normal steps.
    """
    if not v:
        raise ValueError("need width at least two")
    if marked:
        x, spent = v + (1,), 1
    else:
        x, spent = emit((1,) + v)
    total = spent + deadline(x)
    while spent < total:
        x, w = emit(x)
        spent += w
    assert spent == total and x[0] == 1
    return x[1:], total


def terminal(v):
    """First positive ordinary terminal return of v||1 and number of free steps."""
    n = len(v) + 1
    v, spent = singleton(v, marked=True)
    steps = 0
    while spent % n:
        v, w = singleton(v)
        spent += w
        steps += 1
    return v, spent // n, steps


def count(n):
    if type(n) is not int or n < 1:
        raise ValueError("need positive width")
    if n == 1:
        return dict(period=1, epsilon=0, pulses=1)
    v = origin = (1,) * (n - 1)
    p = visits = 0
    while True:
        v, dt, _ = terminal(v)
        p += dt
        visits += 1
        if v == origin:
            epsilon = visits % 2
            return dict(period=p, epsilon=epsilon, pulses=(1 + epsilon) * p - n + 1)
