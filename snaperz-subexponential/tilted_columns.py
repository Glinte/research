"""Tilt the even-sector controlled swaps to ternary columns.

Sites increase toward the right.  A 2 marks a particle.  A 1 is an
occupied control without a particle on this diagonal.  Omit trailing zeros.
"""

from paired_layers import masks, step


def trim(y):
    n = len(y)
    while n and not y[n-1]:
        n -= 1
    return tuple(y[:n])


def column(word, m):
    """Sample x_s(-s) and its control from a row at time 0, even bonds first."""
    schedule = masks(m)
    y = []
    for s in range(3*m):
        left = (word >> (s-1)) & 1 if s else 0
        y.append(2 if word >> s & 1 else left)
        word = step(word, schedule[(s+1) % 2])
    return trim(y)


def _advance(y):
    """One column in time. Uses one binary register and one-site lookahead."""
    if not y or y[0] != 2:
        raise ValueError("the first site must be marked")
    result = [2]+[0]*len(y)
    v = [0]*len(result)
    h = 0
    for s in range(len(y)-1, -1, -1):
        a = int(y[s] == 2)
        if s == 0 or y[s-1] == 0:
            a, h = h, a
        v[s+1] = h
        result[s+1] = 2 if a else h
    return trim(result), v


def advance(y):
    """Advance one marked column, dropping auxiliary register values."""
    return _advance(y)[0]


def pulse_mask(y):
    return sum(1 << i for i, a in enumerate(y) if a == 2)


def shadows(bits):
    """Recover the pre-swap bit on the neighboring site for each time sample.

    bits are the diagonal pulse bits in increasing site order.  Row k of the
    triangle is the column k time steps earlier, shortened on the right.
    """
    if not bits or bits[0] != 1:
        raise ValueError("expected an occupied first site")
    rows = [list(bits)] + [[1]+[0]*j for j in range(len(bits)-2, -1, -1)]
    values = [[0]+[1]*(len(r)-1) for r in rows]
    # At (s,k), bit s+1 is given or comes from the same diagonal at k-1.
    # Earlier columns used for control need only bits through s-1.
    for diagonal in range(len(bits)-1):
        for k in range(diagonal+1):
            s = diagonal-k
            here = rows[k]
            before = rows[k+1]
            a, h = here[s+1], values[k][s+1]
            if s == 0 or not (before[s-1] or values[k+1][s-1]):
                a, h = h, a
            before[s] = a
            if s+2 < len(here):
                values[k][s+2] = h
    return tuple(values[0])


def mark(word, m):
    """Lift any 2-Dyck pulse word to its unique column."""
    c = [(word >> i) & 1 for i in range(3*m)]
    return trim([2 if b else h for b, h in zip(c, shadows(c))])


def row(word, m):
    """Invert the diagonal sampling on the 2-Dyck words."""
    y = mark(word, m)
    x = 1
    for j in range(1, (3*m+1)//2):
        y, v = _advance(y)
        if 2*j < len(y) and y[2*j] == 2:
            x |= 1 << (2*j)
        if 2*j < len(v) and v[2*j]:
            x |= 1 << (2*j-1)
    return x


def slack(y):
    """Least shift of the 2-Dyck bounds for both symbols."""
    j = -1
    d = 0
    for s, a in enumerate(y):
        j += a == 2
        if a:
            d = max(d, s-3*j-(a == 1))
    return d


def tilted_count(n):
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("expected a positive even width")
    m = n//2
    y = (2,)*m
    q = epsilon = 0
    while True:
        epsilon ^= int(len(y) >= 3*m-2 and y[3*m-3] == 2)
        y = advance(y)
        q += 1
        if y[:m] == (2,)*m:
            return dict(period=2*q, epsilon=epsilon, pulses=(1+epsilon)*2*q-n+1)
