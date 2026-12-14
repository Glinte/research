"""Reversible local records on a noncollision clock. See rank-mask-powers.md."""

from dataclasses import dataclass

from rank_mask_diagonals import preceding
from rank_strip_entropy import collisions


def _segment(value, radius):
    """Truncate a positive component around zero. Preserve short components."""
    center = value(0)
    if not center:
        return None
    left, right = [], []
    for side, direction in ((left, -1), (right, 1)):
        for j in range(1, radius+1):
            x = value(j*direction)
            if not x:
                break
            side.append(x)
    values = tuple(reversed(left))+(center,)+tuple(right)
    if len(left) == len(right) == radius:
        base = min(values)-1
        values = tuple(v-base for v in values)
    return len(left), values


def from_support(support, t, edge, radius):
    """Trace just support bits within the band, allowing either end to stop."""
    def bit(i, u):
        return (support[u % len(support)] >> i) & 1

    if bit(edge, t) or not bit(edge, t+1):
        return None

    # Track sizes relative to the as yet unknown central amount.
    before, after = [], []
    base = None
    u, size = t, 1
    for j in range(edge-1, edge-1-radius, -1):
        while bit(j, u-1) and bit(j+1, u-1):
            u -= 1
            size -= 1-bit(j-1, u)
        if bit(j, u-1):
            base = 1-size
            break
        before.append(size)
        u -= 1
        size += 1

    u, size = t+1, 0
    for j in range(edge, edge+radius):
        while bit(j+1, u):
            size += 1-bit(j-1, u)
            u += 1
        if not bit(j+1, u+1):
            base = 1-size
            break
        size -= 1
        after.append(size)
        u += 1
    shifts = tuple(reversed(before))+(0,)+tuple(after)
    if base is None:
        base = 1-min(shifts)
    return len(before), tuple(base+d for d in shifts)


@dataclass(frozen=True)
class Record:
    left: bool
    right: bool
    gain: bool
    path: tuple | None
    diagonal: tuple | None

    def mirror(self):
        return Record(self.left, self.right, self.gain, self.diagonal, self.path)


def records(rows, edge, radius, *, trace=False):
    """Return records in zero order, starting at the packed root.

    By default use both diagonal readings. With trace=True get the path
    component independently from support bits.
    """
    if not 0 <= radius < min(edge, len(rows[0])-edge):
        raise ValueError("invalid edge or radius")
    n = len(rows[0])
    if tuple(rows[0]) != (n,) + (0,)*(n-1):
        raise ValueError("expected the packed root")
    masks = list(map(collisions, rows))
    times = [t for t, m in enumerate(masks) if not (m >> edge) & 1]

    def diagonal(t):
        def read(d):
            if not 0 < edge+d < len(rows[0]):
                return 0
            return preceding(masks, edge+d, t-d)
        return _segment(read, radius)

    if trace:
        support = [sum((x > 0) << j for j, x in enumerate(row)) for row in rows]
    out = []
    for q, t in enumerate(times):
        path = from_support(support, t, edge, radius) if trace else diagonal(times[-q])
        out.append(Record(bool(rows[t][edge-1]), bool(rows[t][edge]),
                          bool(masks[t] >> (edge+1) & 1), path, diagonal(t)))
    return out
