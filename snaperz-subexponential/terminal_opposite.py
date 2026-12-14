"""Increasing activation deadlines and the positive pieces of their recurrence."""

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from snaperz import sweep
from terminal_atom_growth import denominators


def counts(limit, allowance=0):
    """Return W(0..limit,u) and P(0..limit-1,u) by triangular inversion."""
    if limit < 0 or allowance < 0:
        raise ValueError("nonnegative limit and allowance required")
    d = denominators(limit, limit+allowance-1)
    return _counts(d, limit, allowance)


def _counts(d, limit, allowance):
    empty = [1]+[0]*limit
    words = [1]
    parts = []
    for n in range(1, limit+1):
        j = n+allowance-1
        earlier = d[j-1] if j else empty
        words.append(-sum(a*d[j][n-i] for i, a in enumerate(words)))
        parts.append(sum(a*earlier[n-i] for i, a in enumerate(words)))
    return words, parts


def transfer(h):
    """Nonnegative matrix for the common deadline h, indexed by allowance."""
    if h < 0:
        raise ValueError("nonnegative deadline required")
    d = denominators(h+1, h)
    rows = []
    for u in range(h+1):
        _, p = _counts(d, h+1-u, u)
        prefix = [0]*u
        if u:
            prefix[-1] = 1
        rows.append(prefix+p)
    return rows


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


def _reflect(x, h):
    x = retiming_word(x)
    for _ in range(h):
        x = sweep(x)
    return x


def first_times(x, h, ring=False):
    """Return activation times if they are all at most h."""
    first = [None]*len(x)
    for t in range(h+1):
        for i, a in enumerate(x):
            if a and first[i] is None:
                first[i] = t
        if None not in first:
            return first
        if ring:
            flow = [a*(b == 0)-(a > 0) for a, b in zip(x, x[1:]+x[:1])]
            x = tuple(a+flow[j-1]-flow[j] for j, a in enumerate(x))
        else:
            x = inverse_sweep(x)
    return None


def cuts(first, ring=False):
    """Return the block ends, using strict records of activation time minus site."""
    n = len(first)
    if not n:
        return []
    high = max(t-i-n for i, t in enumerate(first)) if ring else -n
    result = []
    for i in reversed(range(n)):
        if first[i]-i > high:
            high = first[i]-i
            result.append(i)
    return result[::-1]


def activation_path(x, h):
    """Encode a Catalan input covered by inverse time h, returning None on failure.

    Start at h. None is a down step, a tuple w is an upward step of size len(w).
    """
    first = first_times(x, h)
    if first is None:
        return None
    result = []
    start, u = 0, h
    for end in cuts(first):
        a = first[end]-(end-start)
        result.extend([None]*(u-a))
        result.append(_reflect(x[start:end+1], a)[:-1])
        u = first[end]
        start = end+1
    result.extend([None]*u)
    return tuple(result)


def from_activation_path(path, h):
    """Invert an edge-labelled path from h to zero, entirely within 0..h."""
    u, row = h, []
    for edge in path:
        if edge is None:
            u -= 1
        else:
            row.extend(_reflect(edge+(1,), u))
            u += len(edge)
        if not 0 <= u <= h:
            raise ValueError("path leaves the allowed range")
    if u:
        raise ValueError("path does not end at zero")
    return tuple(row)


def ring_path(x, h):
    """Return a labelled closed walk as (initial allowance, edge sequence)."""
    if not x or sum(x) != len(x):
        raise ValueError("nonempty ring with mass equal to width required")
    first = first_times(x, h, ring=True)
    if first is None:
        return None
    n = len(x)
    ends = cuts(first, ring=True)
    start = ends[-1]+1-n
    edges = [None]*n
    for end in ends:
        u = first[end]-(end-start)
        z = tuple(x[i % n] for i in range(start, end+1))
        t = (start-u) % n
        edges[t] = _reflect(z, u)[:-1]
        start = end+1
    for i in range(t, n):
        u += -1 if edges[i] is None else len(edges[i])
    return u, tuple(edges)
