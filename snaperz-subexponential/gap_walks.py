"""Gap units as ordered unit-speed walks on the vertices 0 through n.

Time zero is the first reflection at the packed end. Numbers on edges
1 through n are the ordinary gap entries before the next rank layer.
"""

from itertools import accumulate


def scatter(y, direction, n):
    """Return outgoing directions at one time, retaining the order of walkers."""
    out = []
    for i, (x, v) in enumerate(zip(y, direction)):
        reverse = (x in (0, n) or (i and y[i-1] == x)
                   or (i+1 < n and y[i+1] == x and v == direction[i+1] == 1))
        out.append(-v if reverse else v)
    return tuple(out)


def incoming(z, first):
    """Walkers about to use layer U (first=True) or V."""
    n = len(z)
    a, d = [], []
    for j, k in enumerate(z, 1):
        v = 1 if (n-j) % 2 == int(first) else -1
        a.extend([j-(v < 0)]*k)
        d.extend([v]*k)
    return tuple(a), tuple(d)


def edges(y, direction):
    """Count walkers on the incoming edges."""
    z = [0]*len(y)
    for x, v in zip(y, direction):
        z[x-(v > 0)] += 1
    return tuple(z)


def advance(y, d):
    out = scatter(y, d, len(y))
    return tuple(x+v for x, v in zip(y, out)), out


def packed(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    y, d = (n,)*n, (1,)*n
    t = 0
    while True:
        y, d = advance(y, d)
        t += 1
        if all(a != b for a, b in zip(d, scatter(y, d, n))):
            bit = int(t % 2 == 0 and edges(y, d)[-1] == 1)
            return dict(period=t, epsilon=bit, pulses=(1+bit)*t-n+1)


def walks(n):
    """Whole paths, including both copies of the initial vertices."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    y, d = (n,)*n, (1,)*n
    rows = [y]
    while True:
        y, d = advance(y, d)
        rows.append(y)
        if all(a != b for a, b in zip(d, scatter(y, d, n))):
            return list(zip(*(rows+rows[-2::-1])))


def extrema(y, peak=True):
    """Pairs (time, height) in cyclic order from time 0."""
    sign = 1 if peak else -1
    return [(t, x) for t, x in enumerate(y[:-1])
            if x-sign == (y[t-1] if t else y[-2]) == y[t+1]]


def valleys(y, z):
    """Contributions of peaks of y to the valleys of the next path z.

    S at a shared peak, T at contact with a valley, O when separate.
    """
    period = len(y)-1
    letters, points = [], set()
    for t, h in extrema(y):
        if z[t] > h:
            letters.append("O")
        elif z[t+1] > h:
            letters.append("T")
            points.add((t, h))
        else:
            letters.append("S")
            points.add(((t-1) % period, h-1))
            points.add(((t+1) % period, h-1))
    return "".join(letters), sorted(points)


def from_valleys(points, period):
    """Highest unit-speed path having precisely these cyclic valleys."""
    if not points or period < 2:
        raise ValueError("empty valley list or invalid period")
    out = [None]*period
    for (s, a), (t, b) in zip(points, points[1:]+[(points[0][0]+period, points[0][1])]):
        if not (0 <= s < period and t-s > abs(a-b) and (t-s+b-a) % 2 == 0):
            raise ValueError("incompatible consecutive valleys")
        for u in range(s, t):
            out[u % period] = min(a+u-s, b+t-u)
    return tuple(out+[out[0]])


def lift(y, letters):
    """Make the next walk from its choices at each lower peak.

    Check just the two edges immediately outside each shared peak.
    No width bound or lower neighbor is needed for this operation.
    """
    period = len(y)-1
    peaks = extrema(y)
    if len(letters) != len(peaks) or not set(letters) <= set("STO"):
        raise ValueError("one S,T,O per peak required")
    points = set()
    shared = {t for (t, _), tag in zip(peaks, letters) if tag == "S"}
    for (t, h), tag in zip(peaks, letters):
        if tag == "T":
            points.add((t, h))
        if tag == "S":
            for step in (-1, 1):
                u = (t+2*step) % period
                if y[u] == h and u not in shared:
                    raise ValueError("a shared unit leg must return to a shared peak")
                points.add(((t+step) % period, h-1))
    return from_valleys(sorted(points), period)


def legal(ys):
    """Local characterization of cyclic histories, with an arbitrary time origin."""
    n = len(ys)
    if not n or len(ys[0]) < 3:
        return False
    period = len(ys[0])-1
    previous = set()
    for i, y in enumerate(ys):
        if (len(y) != period+1 or y[0] != y[-1] or min(y) < 0 or max(y) > n
                or y[0] % 2 != ys[0][0] % 2
                or any(abs(a-b) != 1 for a, b in zip(y, y[1:]))):
            return False
        if not i and any(h for _, h in extrema(y, False)):
            return False
        if i+1 < n:
            z = ys[i+1]
            if len(z) != len(y):
                return False
            tags, _ = valleys(y, z)
            try:
                if lift(y, tags) != tuple(z):
                    return False
            except ValueError:
                return False
            shared = {t for (t, _), tag in zip(extrema(y), tags) if tag == "S"}
        else:
            shared = set()
        if any(h != n and t not in previous | shared for t, h in extrema(y)):
            return False
        previous = shared
    return True


def support_peaks(n, rows):
    """Predict all peak coordinates and letters directly from inverse rows."""
    points = [[] for _ in range(n)]
    for t, x in enumerate(rows):
        padded = x+(0, 0)
        for i, j in enumerate(accumulate(x), 1):
            if x[i-1] and padded[i]:
                continue
            letter = "S" if not padded[i] else "O" if padded[i+1] else "T"
            points[i-1].append((2*t+n-j, j, letter))
    return points
