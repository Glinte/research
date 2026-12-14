"""Increasing activation deadlines and the positive pieces of their recurrence."""

from arithmetic_return_family import inverse_sweep
from snaperz import sweep
from terminal_atom_growth import denominators


def counts(limit, allowance=0):
    """Return W(0..limit,u) and P(0..limit-1,u) by triangular inversion."""
    if limit < 0 or allowance < 0:
        raise ValueError("nonnegative limit and allowance required")
    d = denominators(limit, limit+allowance-1)
    empty = [1]+[0]*limit
    words = [1]
    parts = []
    for n in range(1, limit+1):
        j = n+allowance-1
        earlier = d[j-1] if j else empty
        words.append(-sum(a*d[j][n-i] for i, a in enumerate(words)))
        parts.append(sum(a*earlier[n-i] for i, a in enumerate(words)))
    return words, parts


def last_times(x, u):
    """Last positive times up to u+i, with -1 for a missed site."""
    times = [-1]*len(x)
    for t in range(u+len(x)):
        for i in range(max(t-u, 0), len(x)):
            if x[i]:
                times[i] = t
        x = inverse_sweep(x)
    return times


def piece(w, u):
    """Direct test of W(r,u) and silence through r+u after appending one."""
    if u < 0 or -1 in last_times(w, u):
        return False
    y = w+(1,)
    for _ in range(len(w)+u):
        y = inverse_sweep(y)
        if y[-1]:
            return False
    return True


def split(x, u=0):
    """Encode a Catalan input, returning None on an unmet deadline."""
    if u < 0:
        raise ValueError("nonnegative allowance required")
    result = []
    while x:
        times = last_times(x, u)
        if -1 in times:
            return None
        delay = min(times)
        for _ in range(delay):
            x = inverse_sweep(x)
        u -= delay
        r = max(i for i, t in enumerate(times) if t == delay)
        result.append((u, x[:r]))
        x = inverse_sweep(x)[r+1:]
        u += r
    return tuple(result)


def assemble(parts, u=0):
    """Decode a valid list of pieces from the specified initial allowance."""
    starts = []
    for a, w in parts:
        if not 0 <= a <= u:
            raise ValueError("unavailable allowance")
        starts.append(u-a)
        u = a+len(w)
    y = ()
    for delay, (_, w) in zip(reversed(starts), reversed(parts)):
        y = inverse_sweep(w+(1,))+y
        for _ in range(delay+1):
            y = sweep(y)
    return y
