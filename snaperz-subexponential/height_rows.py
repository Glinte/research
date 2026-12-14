"""Triangular cycle columns in phase order and their local backward recursion."""


def _read(b, start):
    """Add one letter over one pass of the cyclic column b."""
    a = []
    x = start
    for s, u in enumerate(b):
        a.append(x)
        if b[(s+1) % len(b)] == u-1:
            x = min(x, u)
        else:
            x = u+1-(x == u+1)
    return tuple(a), x


def saturated(b):
    return all(not u or b[(s+1) % len(b)] == u-1 for s, u in enumerate(b))


def lifts(b):
    """Cyclic extensions, with the phase on b kept fixed."""
    if saturated(b):
        a, i = _read(b, 0)
        c = tuple(1-x for x in a)
        return (a+c,) if i else (a, c)
    _, i = _read(b, 0)
    a, j = _read(b, i)
    if i != j:
        raise ValueError('inconsistent cyclic column')
    return (a,)


def branch(t, choices=0):
    """Columns at levels 0 through t, consuming a low bit of choices per split."""
    b = (0,)
    yield b
    for _ in range(t):
        candidates = lifts(b)
        if len(candidates) == 1:
            b, = candidates
        else:
            b = candidates[choices & 1]
            choices >>= 1
        yield b


def back(a):
    """Preceding column of the same (possibly imprimitive) period."""
    s = next((i for i in range(len(a)) if a[i] != a[i-1]), None)
    if s is None:
        raise ValueError('no predecessor of a constant column')
    b = [0]*len(a)
    for i in range(s, s-len(a), -1):
        if a[i] == a[i-1]:
            b[i-1] = b[i]+1
        else:
            b[i-1] = a[i]-(a[i] > a[i-1])
    return tuple(b)


def local(a):
    """Compute every preceding value determined by an observed change to its right."""
    b = [None]*(len(a)-1)
    end = len(b)
    for i in reversed(range(len(b))):
        if a[i] != a[i+1]:
            b[i] = a[i+1]-(a[i] < a[i+1])
        elif i+1 == end:
            end = i
        else:
            b[i] = b[i+1]+1
    return tuple(b[:end])


def cone(a, levels):
    """All recoverable columns, working from a finite right window."""
    yield a
    for _ in range(levels):
        a = local(a)
        yield a


def state(a, t):
    """Recover the entire T state at the left endpoint from 2t heights of column t."""
    if t == 0:
        return (0,)
    if len(a) < 2*t:
        raise ValueError('provide at least 2t heights')
    return (0,)+tuple(w[0] for w in cone(a, t-1))[::-1]


def window(a, start, length):
    """A window, read cyclically."""
    return tuple(a[(start+j) % len(a)] for j in range(length))


def zero_step(a, cuts):
    """Transport zero cuts of the previous column through its lift a.

    Cuts are integer phases, without reduction modulo a period. Each drive
    bit is attached to a cut. The next cut carries the output of the queue
    between them.
    """
    cuts = tuple(cuts)
    moves = tuple(a[s % len(a)] for s in cuts)
    if any(v not in (0, 1) for v in moves):
        raise ValueError("the supplied cuts must be zeros of the lower column")
    return tuple(s+v for s, v in zip(cuts, moves)), tuple(1-v for v in moves)


def contact_interval(a, left, right):
    """Contact conjugate of the queue between two zeros of a column."""
    if left > right or a[left % len(a)] or a[right % len(a)]:
        raise ValueError("ordered zeros required")
    return tuple(1+a[(s+1) % len(a)]-a[s % len(a)] for s in range(left, right))


def strip(a):
    """Pair compression in the orientation with zero at even phases of column one."""
    if len(a) < 4 or len(a) % 2:
        raise ValueError('an even doubled column of period at least four is required')
    if a[1::2] != a[2::2]+a[:1]:
        raise ValueError('unpaired column')
    return a[1::2]
