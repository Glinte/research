"""One integer per stage for finite and circular inverse Fuss sweeps."""

from fuss_sweep import sweep


def gate(c, w, k):
    """Update a countdown and return the new value and outgoing mass."""
    if w:
        return k*w - (c > 0), c//k + (c > 0)
    return max(0, c-1), int(c > 0 and c % k == 0)


def scan(row, k, c=0):
    """Read site masses once and return the final state and shifted output."""
    z = []
    for w in row:
        c, a = gate(c, w, k)
        z.append(a)
    return c, tuple(z)


def circular(row, k):
    """All output mass words on this circumference, with the one-site shift."""
    if (type(k) is not int or k < 1 or not row
            or any(type(w) is not int or w < 0 for w in row)
            or k*sum(row) != len(row)):
        raise ValueError("nonempty site row of mass 1/k per site required")
    i = next(i for i, w in enumerate(row) if w)
    rotated = row[i:]+row[:i]
    result = []
    for bit in (0, 1):
        c, _ = scan(rotated, k, bit)
        if (c > 0) == bit:
            d, z = scan(rotated, k, c)
            assert c == d
            result.append(z[-i:]+z[:-i])
    return tuple(result)


def inverse(y, k):
    """One finite inverse on k-Dyck positions."""
    row = [0]*(k*(len(y)-1)+2)
    for i in y:
        row[i] += 1
    _, z = scan(row, k)
    return tuple(i for i, w in enumerate(z[1:]) for _ in range(w))


def counters(y, k):
    """Read the countdown at site i on the inverse scan of F^i(y)."""
    c = []
    for i in range(k*(len(y)-1)+1):
        row = [0]*(i+1)
        for p in y:
            if p > i:
                break
            row[p] += 1
        c.append(scan(row, k)[0])
        y = sweep(y, k)
    return tuple(c)


def decode(masses, k):
    """Recover the original k-Dyck positions from the retimed masses."""
    y = (0,)*masses[0]
    for i, count in enumerate(masses[1:], 1):
        last = y[-1]
        y = sweep(y, k)
        p = i if i-last > k else y[-1]
        y += (p,)*count
    for _ in range(len(masses)-1):
        y = inverse(y, k)
    return y


def advance(c, k):
    """Move the counter section forward one site, representing F^-1."""
    d = [0]*len(c)
    a = 0
    for j in reversed(range(len(c))):
        value, a = gate(c[j], a, k)
        if j+1 < len(c):
            d[j+1] = value
    d[0] = k*a
    return tuple(d)


def count(n, paired=True):
    """Count the packed period and terminal parity by the site counters."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    if n == 1:
        return dict(period=1, epsilon=0, pulses=1)
    k = 2 if paired and n % 2 == 0 else 1
    c = (n,)+(k-1,)*(n-k)
    ticks = epsilon = 0
    while True:
        ticks += 1
        epsilon ^= c[-1] >= k
        c = advance(c, k)
        if c[0] == n:
            p = ticks*k
            return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)
