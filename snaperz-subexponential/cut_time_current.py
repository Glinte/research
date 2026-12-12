"""Binary currents through one moving cut. See cut-time-current.md."""

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from cut_time import retime
from snaperz import sweep


def packet(x):
    """Ordinary binary word with a closing zero, or one zero for the empty word."""
    return tuple(int(k < a) for a in x for k in range(a + 1)) + (0,)


def unpack(w):
    if not w or w[-1] or not all(a in (0, 1) for a in w):
        raise ValueError("packet must end at a separator")
    x = []
    height = a = 0
    for bit in w[:-1]:
        height += 2 * bit - 1
        if height < 0:
            raise ValueError("packet crosses its starting height too early")
        if bit:
            a += 1
        else:
            x.append(a)
            a = 0
    if a or sum(x) != len(x):
        raise ValueError("invalid packet")
    return tuple(x)


def update(w):
    """Return one co-moving binary step and all rightward bond currents."""
    if not w or not all(a in (0, 1) for a in w) or all(w):
        raise ValueError("a binary ring with a vacant site is required")
    n = len(w)
    start = w.index(0)
    current = [0] * n
    for k in range(n):
        j = (start - k) % n
        current[j] = current[(j + 1) % n] if w[j] else 1 - w[(j + 1) % n]
    y = tuple(w[i] + current[i - 1] - current[i] for i in range(n))
    return y, tuple(current)


def observe(w, ticks, bond=0):
    """Complement of the current at one fixed bond, starting at time zero."""
    answer = []
    for _ in range(ticks):
        w, c = update(w)
        answer.append(1 - c[bond])
    return tuple(answer)


def diagonal(x, *, undo=False):
    """The packet transform J D, with zero-based offsets 0 through n-2."""
    if not x:
        return ()
    offsets = range(len(x) - 1)
    if undo:
        return retiming_word(retime(x, offsets, undo=True))
    return retime(retiming_word(x), offsets)


def _records(bits):
    h = low = 0
    for i, bit in enumerate(bits):
        h += 2 * bit - 1
        if h < low:
            yield i
            low = h


def recover(trace, n):
    """Recover a length-n ring with more zeros than ones from bond zero."""
    if n < 1 or len(trace) < 2 * n - 1 or not all(t in (0, 1) for t in trace):
        raise ValueError("need 2n-1 binary observations")
    last = max(_records(trace[:n]), default=-1)
    if last < 0:
        raise ValueError("no separator")
    b = (last + 1) % n
    section = trace[b : b + n]
    pieces = []
    left = 0
    for r in _records(section):
        y = unpack(section[left : r + 1])
        x = diagonal(y, undo=True)
        for _ in range(b + left + 1):
            x = sweep(x)
        pieces.extend(packet(x))
        left = r + 1
    if left != n:
        raise ValueError("unaligned history")
    # The first packet started at site b+1 at physical time zero.
    s = b + 1
    return tuple(pieces[-s:] + pieces[:-s])


def recover_one(trace, m):
    """Shorter sufficient horizon for m ones in 2m+1 sites, bond zero."""
    n = 2 * m + 1
    if (
        m < 1
        or len(trace) < max(n - 1, 2 * n - 6)
        or not all(t in (0, 1) for t in trace)
    ):
        raise ValueError("invalid width or insufficient binary observations")
    b = max(_records(trace[: n - 1]), default=-1) + 1
    if b >= n - 2:
        t = b - n
        bits = [1] + [None] * (-t - 1) + list(trace[:b])
        if t == -2:
            bits[1] = m - 1 - sum(bits[2:])
    else:
        t = b
        bits = list(trace[t : t + n - 3])
        bits.extend((m - sum(bits), 0, 0))
    if not all(a in (0, 1) for a in bits):
        raise ValueError("incorrect packet weight")
    x = diagonal(unpack(bits), undo=True)
    if t == -2:
        x = inverse_sweep(x)
    else:
        for _ in range(t + 1):
            x = sweep(x)
    s = t + 1
    y = packet(x)
    return y[-s:] + y[:-s]
