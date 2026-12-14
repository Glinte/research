"""Alternating rotations on two families of necklaces.

An edge is a tuple b of n run lengths of total n-1. It encodes the
balanced binary word with these runs of ones and n-1 separating zeros.
"""

from itertools import accumulate


def depth(b):
    """Negative of the least prefix sum, counting one as +1."""
    return max(i - total for i, total in enumerate(accumulate(b[:-1], initial=0)))


def white(b):
    """Advance the occurrence of 00 in 00W to the next cyclic 00."""
    j = b.index(0)
    return b[j + 1:] + (0,) + b[:j]


def black(b):
    """Advance the occurrence of 01 in 01W to the next cyclic 01."""
    for k in range(1, len(b)):
        if b[k]:
            return (b[k] - 1,) + b[k + 1:] + (b[0] + 1,) + b[1:k]
    return b


def rotate(b, ceiling=None):
    """White then black, independently omitting marks deeper than h+1."""
    if ceiling is None:
        return black(white(b))
    if ceiling < 0 or depth(b) > ceiling + 1:
        raise ValueError("the starting edge must be retained")
    for successor in (white, black):
        b = successor(b)
        while depth(b) > ceiling + 1:
            b = successor(b)
    return b


def row_step(x, ceiling=None):
    """Return one full Dyck row later and the number of visited edges."""
    start = (x[0] - 1,) + x[1:]
    b = rotate(start, ceiling)
    edges = 1
    while depth(b) > 1:
        b = rotate(b, ceiling)
        edges += 1
    return (b[0] + 1,) + b[1:], edges


def scan(word, ceiling):
    """Swap on each one and each zero ending strictly above the ceiling."""
    if ceiling < 0:
        raise ValueError("negative ceiling")
    w = list(word)
    height = 0
    for i in range(len(w) - 2):
        height += 1 if w[i] == "1" else -1
        if w[i] == "1" or height > ceiling:
            w[i + 1], w[i + 2] = w[i + 2], w[i + 1]
    return "".join(w)


def packed(n):
    """Count the ordinary period, terminal parity and physical pulses."""
    if n < 1:
        raise ValueError("length must be positive")
    origin = b = (n - 1,) + (0,) * (n - 1)
    p = epsilon = 0
    while True:
        if depth(b) <= 1:
            p += 1
            epsilon ^= int(b[-1] > 0)
        b = rotate(b)
        if b == origin:
            return dict(period=p, epsilon=epsilon, pulses=(1 + epsilon) * p - n + 1)
