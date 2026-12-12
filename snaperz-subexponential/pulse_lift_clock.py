"""Erasure as a shortest prefix motion under the particle sweep."""

from dataclasses import dataclass

import snaperz
from pulse_lift_basins import clamp
from pulse_lift_extension import inverse
from wall_returns import double, split


def positions(x):
    """J_n, the site diagonal with each impending deletion at the last rank."""
    n = len(x)
    w = []
    end = n
    for i in reversed(range(n)):
        count = sum(x[:i+1])
        w.extend([i+1]*(end-count))
        end = count
        x = snaperz.sweep(x)
    w.extend([0]*end)
    # A mass missing through i lies at i+1 or higher.
    return tuple(reversed(w))


def occupancies(w):
    n = len(w)
    x = [0]*n
    k = (1,)*(n-1)
    end = n
    for i in reversed(range(n)):
        count = sum(v <= i for v in w)
        if i+1 < n:
            x[i+1] = end-count
        end = count
        w = inverse(w, k)
    if n:
        x[0] = end
    return tuple(x)


@dataclass(frozen=True)
class Record:
    times: tuple
    core: int
    sweeps: int


def drops(y, k):
    """All strict drops of the last coordinate. Stop on zero or repetition."""
    anchor = y
    length = power = 1
    t = 0
    events = []
    while y[-1]:
        z = clamp(y, k)
        t += 1
        if z[-1] < y[-1]:
            events.append((t, z[-1]))
        y = z
        if y == anchor:
            break
        if length == power:
            anchor = y
            length = 0
            power *= 2
        length += 1
    return tuple(events), y[-1], t


def _record(w, paired):
    n = len(w)
    if not n:
        return Record((), 0, 0)
    stride, phase = 1, 0
    if paired and n % 2 == 0:
        u = w[::2]
        if w == double(u):
            stride, w = 2, u
        elif w == split(u, n):
            stride, w, phase = 2, u, 1
    k = (stride,)*len(w)
    events, core, t = drops(w+(n,), k)
    times = []
    for clock, level in events:
        while len(times) < n-level:
            times.append(stride*clock-phase+len(times))
    return Record(tuple(times), core, t)


def erasure(x, paired=True):
    """Deletion times, remaining width and number of clamped sweeps."""
    return _record(positions(x), paired)


def root_erasure(n, paired=True):
    """Avoid the diagonal calculation for the packed physical start."""
    if type(n) is not int or n < 0:
        raise ValueError("use a nonnegative width")
    return _record(tuple((j+1)//2 for j in range(n)), paired)
