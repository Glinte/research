"""Last-prime coordinates and the first positive return of a balanced cut."""

from snaperz import sweep


def prime(v):
    """Wrap the Dyck word of v in one matched pair."""
    return (v[0]+1,)+v[1:]+(0,) if v else (1,)


def unpack(x):
    """Return u, v with x = u || prime(v)."""
    if not x:
        raise ValueError("the last prime needs nonempty input")
    m = surplus = 0
    for i, a in enumerate(x[:-1], 1):
        surplus += a-1
        if not surplus:
            m = i
    return x[:m], ((x[m]-1,)+x[m+1:-1] if m+1 < len(x) else ())


def transfer(a, v, cap):
    """Apply the adjacent exchanges in order of increasing cut index."""
    if a and a[-1]:
        return a[:-1], (1,)+v
    k = 0
    while k < min(len(v), cap-len(a)) and v[k] == 1:
        k += 1
    return a+v[:k], v[k:]


def step(u, v, cap=None):
    """Sweep the left, move the cut, then sweep the right."""
    if cap is None:
        cap = len(u)+len(v)
    if not len(u) <= cap <= len(u)+len(v):
        raise ValueError("cap must include the current cut")
    a, w = transfer(sweep(u), v, cap)
    return a, sweep(w)


def cut_return(u, v):
    """Return a, w, t at the first positive return of cut len(u).

    Start at u || prime(v). The physical endpoint is a || sweep(prime(w)).
    """
    if not u:
        return u, v, 1
    a = sweep(u)
    if a[-1] == 0:
        return a, v, 1
    left, right = a[:-1], (1,)+v
    t = 1
    while True:
        left, right, dt = cut_return(left, sweep(right))
        t += dt
        if right[0] == 1:
            return left+(1,), right[1:], t


def count(n):
    """Accumulate the return weights at cut n-1 from the all-one state."""
    if type(n) is not int or n < 1:
        raise ValueError("positive integer width required")
    start = u = (1,)*(n-1)
    period = visits = 0
    while True:
        u, _, dt = cut_return(u, ())
        period += dt
        visits += 1
        if u == start:
            epsilon = visits % 2 if n > 1 else 0
            return dict(period=period, epsilon=epsilon,
                        pulses=(1+epsilon)*period-n+1)
