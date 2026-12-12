"""Many erodible, reflection-fixed gap centers with identical exterior histories."""

from itertools import product

from cut_time_peaks import extend, gamma, power


def schedule(n, choices):
    """Place a mass-two schedule packet in each chosen ten-cell window."""
    choices = tuple(choices)
    r = len(choices)
    if type(n) is not int or not r or n < 64 * r or any(
        bit not in (0, 1) for bit in choices
    ):
        raise ValueError("one or more bits and at least 64 cells per bit required")
    d = 2 * n // 3
    q = (0,) * d
    u = (1,) * d
    for bit in choices:
        for i in range(4 * bit, 4 * bit + 4):
            block = (0,) * i + (2,) + (0,) * (9 - i)
            v = extend(u, block)
            if v is not None:
                q += block
                u = v
                break
        else:
            raise AssertionError("missing two-bit phase")
    return q + (0,) * (n - len(q))


def center(n, choices):
    """F-fixed physical midpoint of a gap of duration 2n+2r-2."""
    q = schedule(n, choices)
    return power(gamma(q), -sum(q) // 2)


def key(n, choices, width):
    """Equal keys certify identical right observations over the complete gap."""
    choices = tuple(choices)
    r = len(choices)
    if type(width) is not int or not 1 <= width <= r:
        raise ValueError("positive observation width at most the number of bits")
    m = 2 * n // 3 + 10 * r
    x = power(gamma(schedule(n, choices)), -1 - 2 * r - m)
    return x[m + 1 - width:m + 1]


def largest(n, r, width):
    """Small controls by explicit enumeration. The existence bound is analytic."""
    groups = {}
    for bits in product(range(2), repeat=r):
        groups.setdefault(key(n, bits, width), []).append(bits)
    return max(groups.values(), key=len)
