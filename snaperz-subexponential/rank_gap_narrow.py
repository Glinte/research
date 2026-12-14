"""Scanner programs for long contacts with two branching levels."""

from frontier_rotation import decode
from snaperz import sweep


# Letter and its following number of one cells.
PULSES = ((2, 4), (3, 4), (4, 10))
Z = (1, 0, 1, 0, 1, 0, 1)


def tree(h):
    if not h:
        return (0, 0)
    return (h,)+2*tree(h-1)+(h,)


def tape(gap):
    """The extra idle copy after the program covers the physical offset."""
    if gap < 16 or gap % 12 != 4:
        raise ValueError("use a power of four at least 16")
    rest = ((0, (gap//4-4)//3),)*4
    main = []
    for j in tree(2):
        if main:
            main.extend(rest)
        main.append(PULSES[j])
    pad = [(0, k) for x, k in main]
    pad[-1] = (0, pad[-1][1]+1)  # Make the total width even.
    return tuple(main+pad)


def section(gap):
    """Materialize only small instances. The general width grows linearly."""
    scans = tape(gap)
    prefix = []
    for x, k in scans:
        prefix.extend((2+x,)+(1,)*k)
    i = len(prefix)
    d = len(scans)+1+sum(x for x, k in scans)+3
    code = tuple(prefix)+(0, 1)+Z+(0,)*(d-len(Z))
    return (1,)+decode(code), i+2


def pulses(gap):
    """Start times at the physical tail, relative to the first pulse."""
    t = 0
    for j in tree(2):
        yield t, j
        x, k = PULSES[j]
        t += 4+3*k+x+gap


def local(x, k):
    """Simulate the complete tail trace from a single pulse."""
    y = (0,)+Z+(0,)*x
    yield y
    for _ in range(x):
        y = sweep((1+y[0],)+y[1:])
        yield y
    for _ in range(3*k+3):
        y = sweep(y)
        yield y
