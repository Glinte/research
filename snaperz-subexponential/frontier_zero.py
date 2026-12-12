"""Two exact scanner maps at the ordinary two- and three-zero sections."""

from arithmetic_return_family import inverse_sweep
from frontier_retention import triangle, untriangle
from frontier_rotation import carry, decode
from snaperz import sweep


def physical(w, section):
    """The D_2 or D_3 phase of a normalized code."""
    if section not in (2, 3) or len(w) < 2:
        raise ValueError("two- or three-zero section on a code of length at least two")
    z = triangle(w[1:])
    for _ in range(section-1):
        z = inverse_sweep(z)
    return (w[0]+2*section-2,)+(0,)*section+z


def step(w, section):
    """D_2 requires w[0],w[1]>=1. D_3 allows zero in both slots."""
    if section not in (2, 3) or len(w) < 2:
        raise ValueError("two- or three-zero section on a code of length at least two")
    if section == 2 and not min(w[:2]):
        raise ValueError("D_2 branch requires a positive leading pair")
    z = triangle(carry(w[0], w[2:]))
    for _ in range(2*section-2):
        z = sweep(z)
    return (w[1],)+untriangle(z)


def lifted(w, section):
    """Add the two offsets to recover the ordinary head-one scanner."""
    d = 2*section-2
    return (w[0]+d, w[1]+d)+w[2:]


def aligned(w, section):
    """Two words with a common suffix and a common section clock."""
    x = physical(w, section)
    if section == 3:
        x = sweep(x)
    return x, (1,)+decode(lifted(w, section))
