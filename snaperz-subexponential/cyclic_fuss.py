"""Circular Fuss scans, binary sections, and the contact conjugacy on a ring."""

from cut_reflection import contact_conjugator


def rotate(x, t):
    """Shift left by t."""
    t %= len(x)
    return x[t:]+x[:t]


def _check(x, k):
    if (type(k) is not int or k < 1 or not x or min(x) != 0
            or any(type(v) is not int or v > x[i-1]+k for i, v in enumerate(x))):
        raise ValueError("normalized cyclic depths required")


def sweep(x, k):
    """Forward scan on normalized depths. The zero profile is the exit."""
    _check(x, k)
    n = len(x)
    t = next((i for i in range(n) if x[i] < x[i-1]), None)
    if t is None:
        raise ValueError("end of the path")
    y = [0]*n
    for j in range(n):
        i = (t+j) % n
        if x[i] < x[i-1]:
            y[i] = x[i]
        elif x[i] == x[i-1] or x[(i+1) % n] == x[i]+k:
            y[i] = y[i-1]+k
        else:
            y[i] = x[i]-1
    return tuple(y)


def saturated(y, k):
    return all(not v or v == y[i-1]+k for i, v in enumerate(y))


def parents(y, k):
    """All preimages on the very same circumference, including none."""
    _check(y, k)
    n = len(y)
    starts = [i for i in range(n) if y[i] != y[i-1]+k]
    result = []
    for bit in (0, 1):
        x = [0]*n
        x[starts[0]] = y[starts[0]]+bit
        for a, end in zip(starts, starts[1:]+[starts[0]+n]):
            z = y[end % n] + (y[end % n] >= x[a])
            for i in range(a+1, end):
                x[i % n] = max(x[a], z-k*(end-i))
            x[end % n] = z
        if x[starts[0]] == y[starts[0]]+bit:
            result.append(tuple(x))
    return tuple(result)


def lifts(y, k):
    """One or two preimages. Include a single doubled lift if needed."""
    return parents(y, k) or parents(y+y, k)[:1]


def ramps(bits, k):
    """Zero for a marked start, one for a straight step of slope k."""
    if not bits or 0 not in bits or any(v not in (0, 1) for v in bits):
        raise ValueError("binary word with a zero required")
    start = bits.index(0)
    y = [0]*len(bits)
    for j in range(1, len(bits)):
        i = (start+j) % len(bits)
        y[i] = y[i-1]+k if bits[i] else 0
    return tuple(y)


def section(bits, k):
    """Saturated input to first binary output, duration allowed to be zero."""
    y = ramps(bits, k)
    ticks = 0
    while max(y) > 1:
        y = sweep(y, k)
        ticks += 1
    return y, ticks


def back_section(bits, k):
    """Binary output to its unique saturated input."""
    if not bits or min(bits) != 0 or max(bits) > 1:
        raise ValueError("normalized binary word required")
    y, ticks = bits, 0
    while not saturated(y, k):
        y, = parents(y, k)
        ticks += 1
    return tuple(int(a > 0) for a in y), ticks


def binary_return(bits, k):
    if not bits or min(bits) != 0 or max(bits) != 1:
        raise ValueError("nonconstant binary word required")
    y, t = section(tuple(int(a == bits[i-1]) for i, a in enumerate(bits)), k)
    return y, t+1


def column(x, k):
    """Heights before each site of the occupancy of duplicated ranks."""
    _check(x, k)
    m = k*len(x)
    occ = [0]*m
    for i, a in enumerate(x):
        occ[(k*i-a) % m] += k
    height = [0]
    for b in occ[:-1]:
        height.append(height[-1]+b-1)
    lo = min(height)
    return tuple(a-lo for a in height)


def contact(x):
    """Apply the contact conjugator at any minimal cut on a critical ring."""
    if not x or min(x) < 0 or sum(x) != len(x):
        raise ValueError("critical ring required")
    h = lo = start = 0
    for i, v in enumerate(x):
        h += v-1
        if h < lo:
            lo, start = h, i+1
    return rotate(contact_conjugator(rotate(x, start)), -start)


def positions(x):
    """Normalized rank depths of a critical occupancy word, at the same origin."""
    h, lo = 0, 0
    for v in x:
        h += v-1
        lo = min(lo, h)
    p = []
    for j, v in enumerate(x):
        p.extend((j,)*v)
    return rotate(tuple(i-lo-j for i, j in enumerate(p)), lo)


def code(x, k):
    """Critical scalar word to cyclic depths in its contact coordinates."""
    z = contact(x)
    d = positions(z)
    if k == 1:
        return d
    if k != 2 or len(d) % 2 or any(b != a+1 for a, b in zip(d[::2], d[1::2])):
        raise ValueError("paired contact word required")
    return d[::2]
