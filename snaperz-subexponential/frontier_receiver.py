"""Minimum possible widths for silent delay receivers. See frontier-receiver.md."""

from itertools import product

from delay_cell_families import DelayFamily
from snaperz import sweep


def tight_receivers(c, q):
    """Enumerate width c+1 solutions of the pulse (-c,1^c,0^q).

    This finite check is used only at small amplitudes in the theorem.
    A receiver is returned at the phase just before the negative input.
    """
    if any(type(n) is not int or n < 1 for n in (c, q)):
        raise ValueError("positive amplitude and idle count required")
    choices = [(1,) if i % 2 == 0 else range(1, c-i+1) for i in range(c)]
    if q == 1 and c >= 2:
        choices[1] = (c-1,)
    for run in product(*choices):
        charged = run+(0,)
        x = charged
        for _ in range(q):
            x = sweep(x)
            if x[-1]:
                break
        else:
            if x[0] != c:
                continue
            root = x
            for value in (-c,)+(1,)*c:
                x = sweep((x[0]+value,)+x[1:])
                if x[-1]:
                    break
            else:
                if x == charged:
                    yield root


def minimal_delay(c):
    """A silent DelayFamily at the staircase lower bound, or None."""
    if type(c) is not int or c < 1:
        raise ValueError("positive amplitude required")
    if c > 9:
        return None
    root, = tight_receivers(c, 1)
    return DelayFamily.compile(c, root)
