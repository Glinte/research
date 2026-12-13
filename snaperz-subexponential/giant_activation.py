"""First hits from a pile larger than its distance. See giant-activation.md."""

from functools import cache
from itertools import product
from math import comb, isqrt

from arithmetic_return_family import inverse_sweep
from snaperz import catalan_number


def _crop(v):
    for i in range(len(v)-1, -1, -1):
        if v[i] > len(v)-i:
            return v[i+1:]
    return v


def _step(v):
    if not v:
        return None
    y = inverse_sweep((v if v[0] else v[1:]) + (0,))
    if y[-1]:
        return None
    if v[0]:
        return (y[0]-1,) + y[1:-1]
    return y[:-1]


def delay(v):
    """Time to hit the zero following the intervening nonnegative word v."""
    v = tuple(v)
    if any(type(x) is not int or x < 0 for x in v):
        raise ValueError("the intervening word must be nonnegative")
    v = _crop(v)
    t = 0
    while v is not None:
        t += 1
        v = _step(v)
    return t


def _validate(k):
    if type(k) is not int or k < 1:
        raise ValueError("distance must be positive")


def maxima(k):
    """Yield (maximum delay, maximum silent pushes) through distance k.

    The exact recurrence uses factorial space. Only use it at small distances.
    """
    _validate(k)

    @cache
    def time(v):
        w = _step(v)
        return 1 if w is None else 1 + time(_crop(w))

    best = 0
    for j in range(1, k+1):
        pushes = 0
        for v in product(*(range(d+1) for d in range(j-1, 0, -1))):
            t = time(v)
            best = max(best, t)
            if t == j+sum(v):
                pushes = max(pushes, t-j)
        yield best, pushes
    time.cache_clear()


def run_bound(k):
    """Bound (1) from consecutive strong piles."""
    _validate(k)
    a = (isqrt(8*(k-1)+49)-7)//2
    return k*(k+1)//2 - a*k + a*(a+1)*(a+14)//6


def upper_bound(k):
    """Combine the run bound with (A) from the spacing of surviving marks."""
    return min(run_bound(k), (5*k*k+606*k)//12)


def silent_capacity(j):
    """Mass bound on j cells before a zero that lasts j(j+1)/2 ticks."""
    _validate(j)
    k = j+1
    a = (isqrt(8*j+49)-7)//2
    return min(k*j//2, run_bound(k)-k+a, (5*k*k+594*k)//12)


def tower_budget(i, *, even=False):
    """Total h-1 over distinct far departure rows of rank i, all positions."""
    _validate(i)
    if even:
        if i % 2:
            return 0
        m = i//2
        return 2*comb(3*m+3, m+1)//(2*m+3) - 4*comb(3*m, m)//(2*m+1)
    return catalan_number(i+1) - 2*catalan_number(i)
