"""Read the clamped exit list from ordinary paired site histories."""

from pulse_lift_clock import root_erasure


def exits(width, phase, first_mark):
    """Return one-based exit times, including partial erasures.

    first_mark(i, t) returns the first input row t, t+2, ... in which
    site i is occupied, or None if absent. Input rows start at zero.
    The histories may use any supplies at the right boundary.
    """
    if width < 1 or phase not in (0, 1):
        raise ValueError("invalid width or phase")
    t = (width-1-phase) % 2
    result = []
    for i in reversed(range(width)):
        mark = first_mark(i, t)
        hit = mark
        for j in range(max(0, i-2), i):
            other = first_mark(j, t)
            if other is not None and (hit is None or other < hit):
                hit = other
        if hit is None:
            break
        if hit != mark:
            result.append(hit+width-i)
        t = hit+1
    return tuple(result)


def deletions(m, phase, first_mark):
    """Ordinary deletion times for a phase in either even sector."""
    return tuple(t-j for j, t in enumerate(exits(3*m, phase, first_mark)))


def packed_exits(m, s):
    """All exits at width m+s from packed m, using only smaller erasure."""
    if m < 1 or not 1 <= s <= 2*m:
        raise ValueError("require m >= 1 and 1 <= s <= 2m")
    if s == 1:
        return (2*m,)
    n = s+s%2
    tail = root_erasure(n).times[1+s%2:]
    return (s-1,)+tuple(2*m-n+t+j for j, t in enumerate(tail, 1))
