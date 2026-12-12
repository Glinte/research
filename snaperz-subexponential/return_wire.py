"""Prescribe an arbitrary finite sequence of arithmetic return durations."""

from arithmetic_return_family import Family, inverse_sweep


def previous(family, x):
    """General inverse, with a transparent cost of d+q+new head sweeps."""
    x = tuple(x)
    for _ in range(family.d):
        x = (x[0],)+inverse_sweep(x[1:])
    for _ in range(family.q):
        x = inverse_sweep(x)
    r = next((i for i, a in enumerate(x) if not a), len(x))
    for _ in range(r):
        x = inverse_sweep(x)
        x = (x[0]-1,)+x[1:]
    assert x[0] == 0
    return (r,)+x[1:]


def prescribe(family, heads, padding=0):
    """Start at the final section. The requested heads are in inverse order."""
    heads = tuple(heads)
    if not isinstance(family, Family) or not heads or any(
            type(x) is not int or x < 4 for x in heads):
        raise ValueError("use a family and a nonempty sequence of heads >=4")
    if type(padding) is not int or padding < 0:
        raise ValueError("nonnegative integer padding required")
    total = sum(heads)+len(heads)*family.constant
    x = [4, 4+padding]+[3]*total
    j = 0
    for a in heads:
        j += family.constant+a
        x[j:j+2] = 0, 2
    return tuple(x)+(0,)*(sum(x)-len(x))


def commutes(x):
    """Test A(x)=H_1 A H_1(x), using the ordinary first pair only."""
    return len(x) <= 2 or x[0] >= 4
