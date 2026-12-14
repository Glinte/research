"""Restricted collision runs on the packed noncollision clock."""

from rank_strip_entropy import collisions


def preceding(masks, edge, t):
    """Previous run length at a zero of a cyclic mask, zero elsewhere."""
    p = len(masks)
    bit = 1 << edge
    if masks[t % p] & bit:
        return 0
    size = 0
    while masks[(t-size-1) % p] & bit:
        size += 1
    return size


def minimum(masks, edge, t, radius):
    """Minimum run length along a descending diagonal centered on (edge,t)."""
    if radius < 0:
        raise ValueError("negative radius")
    if edge <= radius:
        return 0
    value = preceding(masks, edge, t)
    for k in range(1, radius+1):
        if not value:
            break
        value = min(value, preceding(masks, edge-k, t+k),
                    preceding(masks, edge+k, t-k))
    return value


def diagonal_word(masks, edge, radius):
    """Use all zeros, including time zero. Masks start at the packed root."""
    if masks[0]:
        raise ValueError("expected an initial zero mask")
    return tuple(minimum(masks, edge, t, radius)
                 for t, m in enumerate(masks) if not (m >> edge) & 1)


def paired_word(rows, edge, radius):
    """The two directional readings on one clock, computed from masks alone."""
    word = diagonal_word(list(map(collisions, rows)), edge, radius)
    return tuple((a, word[-q]) for q, a in enumerate(word))


def path_values(rows, edge, time, radius):
    """Independently follow actual positive transfers on the pile path.

    A pair (j,t) identifies a transfer from j-1 to j at inverse time t.
    Return None if the required number of transfers fails in either direction.
    """
    p = len(rows)
    n = len(rows[0])

    def flux(j, t):
        x = rows[t % p]
        if not 0 < j < n or x[j]:
            return 0
        return max(0, x[j-1]-1)

    value = flux(edge, time)
    if not value:
        return None
    before = []
    t = time
    for j in range(edge-1, edge-radius-1, -1):
        while j > 0 and rows[(t-1) % p][j]:
            if not rows[(t-1) % p][j+1]:
                return None
            t -= 1
            if time-t > 2*n:
                return None
        t -= 1
        if not (amount := flux(j, t)):
            return None
        before.append(amount)
    after = []
    t = time
    for j in range(edge+1, edge+radius+1):
        t += 1
        while j < n and rows[t % p][j]:
            t += 1
            if t-time > 2*n:
                return None
        if not (amount := flux(j, t)):
            return None
        after.append(amount)
    return tuple(reversed(before)) + (value,) + tuple(after)
