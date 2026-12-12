"""Common orbit classes of particle extensions at adjacent thresholds.

All words are positions, including a fixed leading zero. The variable
thresholds k are positive, with one entry per subsequent rank.
"""

from pulse_lift_extension import sweep


def clamp(x, k):
    """The right wall placed anew at the current final particle each tick."""
    return sweep(x, k, x[-1])


def unit_wall(x, k):
    """Apply the sweep at wall one when admissible, fixing other inputs."""
    return sweep(x, k, 1) if x[-1] <= 1 else x


def _cycle(x, k):
    yield x
    y = sweep(x, k)
    while y != x:
        yield y
        y = sweep(y, k)


def label(x, k):
    """Return the last permanent barrier, or None for the packed basin.

    A barrier is identified by its zero-based rank, stationary position
    and the lexicographically least state of the earlier prefix cycle.
    This literal algorithm may enumerate full prefix cycles.
    """
    for j in reversed(range(1, len(x))):
        level = x[j]-k[j-1]
        if x[j-1] >= level:
            continue
        least = x[:j]
        for y in _cycle(least, k[:j-1]):
            if y[-1] >= level:
                break
            least = min(least, y)
        else:
            return j, x[j], least
    return None


def packing_time(x, k):
    """First time at the packed root under clamping, or None on failure."""
    seen = set()
    while x[-1]:
        if x in seen:
            return None
        seen.add(x)
        x = clamp(x, k)
    return len(seen)


def witness(x, k):
    """An extension that reaches the packed prefix using ordinary sweeps."""
    t = packing_time(x, k)
    if t is None:
        return None
    return x+(x[-1],)*t, k+(1,)*t, t
