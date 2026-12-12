"""Shortest directed paths from the packed root of the controlled sweep."""

from pulse_lift_extension import inverse, sweep


def retract(x, k):
    """L, the inverse sweep confined to the current final position."""
    return inverse(x, k, x[-1])


def _check(k):
    if any(type(a) is not int or a < 1 for a in k):
        raise ValueError("use positive thresholds")
    if any(a > 1 and b == 1 for a, b in zip(k, k[1:])):
        raise ValueError("unit thresholds must precede all larger thresholds")


def witness(y, k, t):
    """An ordinary extension realizing the t-step backward minimum."""
    _check(k)
    if type(t) is not int or t < 0:
        raise ValueError("use a nonnegative horizon")
    tail = []
    for _ in range(t):
        tail.append(y[-1])
        y = retract(y, k)
    return y+tuple(reversed(tail)), k+(k[-1] if k else 1,)*t


def distance(y, k):
    """Shortest time from the packed prefix under F/H choices, if finite."""
    _check(k)
    t = 0
    anchor = y
    length = power = 1
    while y[-1]:
        y = retract(y, k)
        t += 1
        if anchor == y:
            return None
        if length == power:
            anchor = y
            length = 0
            power *= 2
        length += 1
    return t


def ramp_drops(n, folded=True):
    """Strict drops from (0,1,...,n-1) under L. The last is its distance."""
    if type(n) is not int or n < 1:
        raise ValueError("use a positive width")
    k = 2 if folded else 1
    y = tuple(range(0, n, k))
    thresholds = (k,)*(len(y)-1)
    times = [1] if folded and n % 2 == 0 else []
    t = 0
    while y[-1]:
        z = retract(y, thresholds)
        t += 1
        if z[-1] < y[-1]:
            times.append(k*t+(folded and n % 2 == 0))
        y = z
    return tuple(times)


def root_times(n, folded=True):
    """Physical root's ordinary erasure times from shortest prefix paths."""
    g = ramp_drops(n, folded)
    if n == 1:
        return (1,)
    return (n-1,)+tuple(t+n-j for j, t in enumerate(g, 1))


def reflected(y, t):
    """The F2 reflection at time t of L^s y continued by F2 for s <= 0."""
    m = len(y)
    k = (2,)*(m-1)
    rows = {0: y}
    for s in range(1, t+m):
        rows[s] = retract(rows[s-1], k)
    for s in range(-1, t-m, -1):
        rows[s] = sweep(rows[s+1], k)
    return tuple(next((i for i in range(2*j) if rows[t+j-i][j] <= i), 2*j)
                 for j in range(m))
