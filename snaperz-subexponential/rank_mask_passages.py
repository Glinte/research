"""Mask-only passage test and the change to noncollision indices."""

from bisect import bisect_left

from rank_mask_transport import witness


def passage(masks, edge, width, time):
    """Trace a witnessed pile backwards across width sites, or return None.

    Only bits edge-width-1 through edge are needed. The input time must
    have one future tick, and a past margin of 2*n+1 is always enough.
    """
    if not 1 <= width <= edge or time + 1 >= len(masks):
        raise ValueError("invalid strip or missing future margin")
    if (masks[time] >> edge) & 1:
        return None
    j = edge - 1
    path = []
    while time > 0 and witness(*masks[time-1:time+2], j):
        path.append((time, j))
        if j == edge - width:
            return tuple(reversed(path))
        time -= 1
        if not (masks[time] >> (j+1)) & 1:
            if (masks[time] >> j) & 1:
                return None
            j -= 1
    return None


def current(row, edge):
    """Flux across an internal edge in inverse time."""
    a = row[edge-1]
    return a * (not row[edge]) - int(a > 0)


def zero_shift(reflected_zeros, row, edge, time, offset, q):
    """The index of the reflected emission minus the ordinary zero index q.

    offset is the ordinary origin minus the reflected origin.
    """
    position = time + offset + len(row) - sum(row[:edge])
    index = bisect_left(reflected_zeros, position)
    if index == len(reflected_zeros) or reflected_zeros[index] != position:
        raise ValueError("missing reflected emission")
    return index - q


def alternatives(q, left, right, shifts):
    """Translate a disagreement at q to two candidate passages per shift."""
    return [(q + left - shift, q + right - shift) for shift in shifts]


def competing_phases(rows, edge, width, past):
    """Examples with different currents, one per repeated mask context.

    Each context ends one tick after the queried current. Cyclic time.
    """
    from rank_strip_entropy import collisions

    masks = list(map(collisions, rows))
    return _competing(rows, masks, edge, width, past)


def _competing(rows, masks, edge, width, past):
    if not 1 <= width < edge < len(rows[0]):
        raise ValueError("the observed mask strip must fit")
    shift = edge - width - 1
    bits = width + 2
    take = (1 << bits) - 1
    keep = (1 << (bits * (past + 2))) - 1
    key = 0
    first = {}
    examples = {}
    for t in range(-past-1, len(rows)):
        letter = (masks[(t+1) % len(rows)] >> shift) & take
        key = ((key << bits) | letter) & keep
        if t < 0 or (masks[t] >> edge) & 1:
            continue
        old = first.setdefault(key, t)
        if old != t and current(rows[old], edge) != current(rows[t], edge):
            examples.setdefault(key, (old, t))
    return list(examples.values())


def widest(rows, past=None):
    """Return maximum ambiguous width and one (edge, phase, phase) witness."""
    from rank_strip_entropy import collisions

    n = len(rows[0])
    if past is None:
        past = 2*n + 1
    masks = list(map(collisions, rows))
    best = 0
    example = None
    for edge in range(n-1, 1, -1):
        while best + 1 < edge:
            pairs = _competing(rows, masks, edge, best+1, past)
            if not pairs:
                break
            best += 1
            example = (edge, *pairs[0])
    return best, example
