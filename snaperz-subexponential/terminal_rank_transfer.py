"""Rank contacts and the activated interval of a passage of terminal atoms."""

from arithmetic_return_family import inverse_sweep
from snaperz import states, sweep
from terminal_opposite import cuts
from terminal_passage import f
from terminal_table import row


def positions(x):
    return tuple(i for i, a in enumerate(x) for _ in range(a))


def gaps(x):
    p = positions(x)
    return tuple(b-a for a, b in zip(p, p[1:]))


def occupancy(g):
    """Catalan occupancy row from its internal gaps."""
    x = [1]+[0]*len(g)
    q = 0
    for i, d in enumerate(g, 1):
        q += d
        if d < 0 or q > i:
            raise ValueError("invalid Catalan gaps")
        x[q] += 1
    return tuple(x)


def contacts(x, horizon, inverse=False):
    """First contact on each gap from time zero, with horizon+1 for misses."""
    g = gaps(x)
    seen = [None]*len(x)
    step = inverse_sweep if inverse else sweep
    for t in range(horizon+1):
        for i, a in enumerate(x):
            if a and seen[i] is None:
                seen[i] = t
        if t < horizon:
            x = step(x)
    q = 0
    result = []
    for d in g:
        q += d
        time = 0 if d <= 1 else seen[q-1]
        result.append(horizon+1 if time is None else time)
    return tuple(result)


def shifted(v):
    x = row(v)
    return sweep(x[:-1] if v.lower else x)


def rank_slice(p):
    """Return left mass, right mass and the shifted row of the shortened start."""
    x = shifted(p.start)
    s = len(p.start.turn.z)+1
    d = p.ticks+f(p.end)-1
    a, b = 0, len(x)
    for i, t in enumerate(contacts(x, d), 1):
        if i < s and t > d-i:
            a = i
        if i >= s and t >= p.ticks:
            b = i
            break
    return a, len(x)-b, occupancy(gaps(x)[a:b-1])


def path(x, h):
    """Encode an inverse-covered row. A down edge is None, other labels are gaps."""
    g = gaps(x)
    if not g:
        return (None,)*h
    c = contacts(x, h, inverse=True)
    if max(c) > h:
        return None
    start, u = 0, h
    edges = []
    for i in cuts(c):
        v = c[i]-(i-start)
        edges.extend([None]*(u-v))
        edges.append(g[start:i+1])
        start, u = i+1, c[i]
    return tuple(edges+[None]*u)


def jumps(h):
    """All labelled weakly upward edges for a horizon h."""
    for k in range(1, h+2):
        for x in states(k+1):
            g = gaps(x)
            if k > 1 and g[-1] <= 1:
                continue
            c = contacts(x, h, inverse=True)
            u = c[-1]-k+1
            if c[-1] <= h and all(t <= u+i for i, t in enumerate(c)):
                yield u, c[-1], g


def transfer(h, z=1):
    """Evaluate the polynomial transfer matrix at trailing-zero weight z."""
    if h < 0:
        raise ValueError("nonnegative horizon required")
    matrix = [[0]*(h+1) for _ in range(h+1)]
    for i in range(1, h+1):
        matrix[i][i-1] = 1
    for i, j, g in jumps(h):
        matrix[i][j] += z**(len(g)-sum(g))
    return matrix


def counts(matrix, n):
    """Weighted cover counts at widths 1 through n."""
    h = len(matrix)-1
    row = [0]*h+[1]
    values = []
    columns = tuple(zip(*matrix))
    for k in range(n+h):
        if k >= h:
            values.append(row[0])
        row = [sum(a*b for a, b in zip(row, column)) for column in columns]
    return values


def determinant(matrix, a, b):
    """det(a I - b N) from the unit subdiagonal and last columns."""
    values = [1]
    for j in range(len(matrix)):
        values.append(a*values[-1]-sum(b**(j-i+1)*matrix[i][j]*values[i]
                                         for i in range(j+1)))
    return values[-1]
