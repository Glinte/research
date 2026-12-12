"""Periodic inverse sweeps sampled along a stepped line in spacetime."""

from math import comb

from ring_dynamics import occupancy


def count(r, p):
    """Number of nonconstant labelled critical rows, all spatial periods."""
    if type(r) is not int or type(p) is not int or not 0 < p < r:
        raise ValueError("the duration must lie strictly between zero and displacement")
    return comb(2 * r - 1, r)


def profile(x):
    """Normalize the heights after cells of a mass-equals-width word."""
    x = occupancy(x)
    h = []
    b = 0
    for a in x:
        b += a - 1
        h.append(b)
    if b:
        raise ValueError("expected mass equal to width")
    m = min(h)
    return tuple(a - m for a in h)


def readout(h):
    return tuple(1 + b - h[i - 1] for i, b in enumerate(h))


def _update(a, b, c):
    if b == a - 1:
        return b
    if b == c + 1:
        return a
    return b + 1


def row(h):
    return tuple(_update(h[i - 1], b, h[(i + 1) % len(h)]) for i, b in enumerate(h))


def line(r, p):
    """Time at each position and a valid order for one parallel translate."""
    count(r, p)
    # Times min(i,p) at positions 0,...,r-1, extended by t_(i+r)=t_i+p.
    return (tuple(min(i, p) for i in range(r)),
            tuple(range(p)) + tuple(range(r - 1, p - 1, -1)))


def translate(h, order):
    """Advance the entire line by one in inverse time."""
    h = list(h)
    for i in order:
        h[i] = _update(h[i - 1], h[i], h[(i + 1) % len(h)])
    return tuple(h)


def sample(x, r, p):
    """Map a labelled critical wave to its width-r composition."""
    times, _ = line(r, p)
    h = profile(x)
    if max(h) == 0:
        raise ValueError("a nonconstant wave is required")
    history = [h]
    for _ in range(p):
        history.append(row(history[-1]))
    if any(history[-1][i] != h[(i - r) % len(h)] for i in range(len(h))):
        raise ValueError("this input is not a wave of the given direction")
    return readout(tuple(history[t][i % len(h)] for i, t in enumerate(times)))


def temporal_period(code, p):
    """Literal stepped-line period, with no bound below the composition count."""
    h = start = profile(code)
    _, order = line(len(code), p)
    ticks = 0
    while True:
        ticks += 1
        h = translate(h, order)
        if h == start:
            return ticks


def expand(code, p):
    """Recover one spatial period (possibly repeated) of a critical wave."""
    initial = profile(code)
    r = len(code)
    times, order = line(r, p)
    history = [initial]
    while True:
        h = translate(history[-1], order)
        if h == initial:
            break
        history.append(h)
    d = len(history)
    # H_(i+jr)(0)=H_i(-jp) is read on line -jp-times[i].
    return readout(tuple(history[(-j * p - t) % d][i]
                         for j in range(d) for i, t in enumerate(times)))
