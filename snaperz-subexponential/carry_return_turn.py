"""Section returns for the left-to-right inverse gates in opening coordinates."""

from carry_return_openings import scan


KERNELS = {1: 1, 2: 2, 3: 1, 4: 6, 8: 16, 16: 436}


def undo(row):
    """C = B^(-1), the ordinary gates from right to left."""
    row = list(row)
    for i in reversed(range(1, len(row))):
        if row[i-1] > 1:
            row[i-1] -= 1
            row[i] += 1
        elif row[i-1]:
            row[i-1] += row[i]
            row[i] = 0
    return tuple(row)


def marker(r):
    """The unique minimum-time B eroder at width r."""
    x = ()
    for _ in range(r):
        x = undo(x+(1,))
    return x


def drain(row):
    """Return Δ(row) and the pre-step terminal sum during removal."""
    t = v = 0
    while row[0]:
        v += row[-1]
        t += 1
        row = scan((row[0]-1,)+row[1:])
    return (t,)+row[1:], v


def undrain(code):
    row = (0,)+code[1:]
    for _ in range(code[0]):
        row = undo(row)
        row = (row[0]+1,)+row[1:]
    return row


def turn(row, r):
    """Go from W_r || row to X_r, omitting the fixed prefix in the result."""
    x, visits = drain(row)
    z = x[1:]
    for _ in range(2*r-2):
        visits += z[-1] if z else 0
        z = scan(z)
    return (x[0],)+z, x[0]+2*r-2, visits


def expand(x, r):
    return (x[0]+r,)+(0,)*r+x[1:]


def step(x, r):
    """First return to X_r, with a literal search outside the six kernels."""
    if r < 1:
        raise ValueError("the removed width must be positive")
    if r in KERNELS:
        t = KERNELS[r]
        visits = 0
        y = x
        for j in range(t):
            if j or len(y) > 1:
                visits += y[-1]
            y = scan(y)
    else:
        target = marker(r)
        row = expand(x, r)
        t = visits = 0
        while True:
            visits += row[-1]
            row = scan(row)
            t += 1
            if row[:r] == target:
                y = row[r:]
                break
    out, time, hits = turn(y, r)
    return out, time+t, visits+hits


def count(n, r=16):
    """Ordinary packed period and integer terminal visits for n>r>=1."""
    if not 1 <= r < n:
        raise ValueError("expected 1 <= r < n")
    x = root = (n-r,)+(0,)*(n-r-1)
    period = visits = 0
    while True:
        x, t, v = step(x, r)
        period += t
        visits += v
        if x == root:
            return period, visits
