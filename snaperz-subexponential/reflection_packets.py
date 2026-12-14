"""Symmetric terminal gaps from disjoint pairs of singletons."""

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


def slots(n, section=0):
    """Eligible indices j of sites (4j+1, 4j+2), without touching the terminal."""
    if type(n) is not int or n < 4:
        raise ValueError("width at least four required")
    if type(section) is not int or not 0 <= section < n:
        raise ValueError("section must lie between zero and n-1")
    return range(max(1, (section+3)//4), n//4)


def _selected(n, label, section):
    choices = slots(n, section)
    if type(label) is not int or label < 0 or label.bit_length() > len(choices):
        raise ValueError("label outside family")
    return tuple(j for i, j in enumerate(choices) if label >> i & 1)


def peak(n, label, section=0):
    """The row with a large head, reached r steps after the center."""
    chosen = _selected(n, label, section)
    x = [n-2*len(chosen)] + [0]*(n-1)
    for j in chosen:
        x[4*j+1] = x[4*j+2] = 1
    return tuple(x)


def center(n, label, section=0):
    """Contact-reflection fixed row in the middle of the terminal gap."""
    x = peak(n, label, section)
    for _ in range(label.bit_count()):
        x = inverse_sweep(x)
    return x


def label_of_center(x, section=0):
    """Invert center at known width, returning None for rows outside the family."""
    n = len(x)
    choices = slots(n, section)
    for r in range(len(choices)+1):
        if x[0] == n-2*r:
            label = sum(1 << i for i, j in enumerate(choices) if x[4*j+1])
            if label.bit_count() == r and peak(n, label, section) == x:
                return label
        x = sweep(x)
    return None


def terminal(n, label, section=0):
    """First terminal after the center, by growing the reflected prefix."""
    x = ()
    for j in _selected(n, label, section):
        x += (1,)*(4*j-len(x))
        x = sweep(sweep(x))
    return x + (1,)*(n-len(x))


def second_fixed_point(n, label, section=0):
    """A fixed input v of T_2 E at width n-2, and the query duration."""
    return terminal(n, label, section)[:-2], 2*n-3+2*label.bit_count()
