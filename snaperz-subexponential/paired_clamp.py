"""Extremal right-boundary inputs on a finite paired tape."""

from paired_layers import masks, step


def advance(word, width, phase, supply):
    """Update bits 0 through width-1 with the given bit at site width."""
    mask = (1 << width) - 1
    return step((word & mask) | (supply << width), masks(width)[phase]) & mask


def fill_time(word, width, phase):
    """Least time to fill all sites under arbitrary inputs, or None."""
    if width < 1 or not 0 <= word < 1 << width or phase not in (0, 1):
        raise ValueError("invalid prefix or phase")
    full = (1 << width) - 1
    for t in range(2 << width):
        if word == full:
            return t
        word = advance(word, width, phase, 1)
        phase ^= 1
    return None


def period_bound(m, width):
    """Lower bound on p_(2m), exact at width 3m+1."""
    if m < 1 or not m <= width <= 3*m+1:
        raise ValueError("require m >= 1 and m <= width <= 3m+1")
    word = root = (1 << m) - 1
    phase = (m-1) % 2
    t = 0
    while True:
        word = advance(word, width, phase, 1)
        word = advance(word, width, phase ^ 1, 1)
        t += 2
        if word & root == root:
            return t


def erasure_bound(m, width):
    """Same bound at a proper cut, with work independent of the left padding."""
    from pulse_lift_clock import root_erasure

    if m < 1 or not m <= width <= 3*m:
        raise ValueError("require m >= 1 and m <= width <= 3m")
    k = (width-m+1)//2
    if not k:
        return 2
    return 2*(m-k)+root_erasure(2*k).times[-1]
