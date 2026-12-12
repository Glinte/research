"""Outer symbol identities at any s >= 4, d >= 1, q >= 0."""

from peak_gap_wide import Wide


def mode_step(y, d, q):
    """One LS update in shifted coordinates with one small symbol."""
    s = len(y)
    if s < 4 or d < 1 or q < 0:
        raise ValueError("expected s >= 4, d >= 1, q >= 0")
    r, n = s-2, d+q
    a, e = y[0], y[-1]
    j = y.index(min(y))
    t = y[j]
    b = y[1:-1]
    if j == 0 and q == 0 and t == d:
        return (e, 0, b[0]+d, *b[1:])
    if j in range(1, r+1) and t == 0:
        u = list(b)
        del u[j-1]
        if j < r:
            u[j-1] += 1
        if j == q:
            return (e+int(j == r), 0, a-1, *u)
        if j > q:
            return (d+j-1, a, *u, e-d-j+int(j == r))
        return (e+int(j == r), n-j, a-n+j-1, *u)
    if j == 1 and t == 1:
        return (e, d, a-d-1, b[1]+2, *b[2:])
    if 2 <= j <= r and t == 1:
        u = list(b)
        u[j-2], u[j-1] = 1, u[j-2]
        if j < r:
            u[j-1] -= 2
            u[j] += 2
        return (e, a, *u)
    if j == r and 2 <= t <= d:
        return (e, d+1-t, a+t-d-2, *b[:-2], b[-2]+t+1)
    if j == r and d < t < d+r:
        h = t-d+1
        u = list(b[:-1])
        u[h-2] -= 1
        u[-1] += t+1
        u.insert(h-2, 0)
        return (e, a, *u)
    if j == r+1 and t < n:
        if t == n-1:
            return (b[-1]+n, 0, a-1, *b[:-1])
        return (b[-1]+t+1, n+d-t-1, a+t-n-d, *b[:-1])
    return (e, a, *b)


def check_table(s, d, q):
    """Verify every symbol at this parameter triple against defining operations."""
    f = Wide(s, d, q)
    n = 0
    for j in range(s):
        for v in range(f.offset[j]+(j == 0), f.threshold):
            probe = tuple(v if i == j else 4*(i+1)*f.threshold for i in range(s))
            ordinary = f.direct(probe).target
            explicit = mode_step(probe, d, q)
            if explicit != ordinary:
                raise AssertionError((s, d, q, j, v, probe, explicit, ordinary))
            n += 1
    return n
