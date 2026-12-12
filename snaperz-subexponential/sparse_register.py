"""Snaperz as a quadratic feedback register on binary words."""

from itertools import accumulate
from operator import xor


def lift(tape, first=0):
    """Choose one of two lifts of a tape of length N, in bit order."""
    if len(tape) < 3 or first not in (0, 1) or any(t not in (0, 1) for t in tape):
        raise ValueError("expected at least three tape bits and one lift bit")
    y = tuple(tape[2:]) + (tape[0],)
    return tuple(accumulate(y, xor, initial=first))


def project(z, parity):
    """Project onto a tape whose weight has the given parity."""
    return ((z[-2] ^ z[-1], parity ^ z[0] ^ z[-1])
            + tuple(a ^ b for a, b in zip(z[:-2], z[1:-1])))


def turn(z, parity):
    """One clock. Apart from the outgoing bit there are just three taps."""
    output = z[0] ^ parity ^ ((z[-2] ^ z[-1]) & (1 ^ parity ^ z[1] ^ z[-2]))
    return z[1:] + (output,)


def count(n):
    """Stop when the initial register or its complement recurs."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    root = lift((1,) * n + (0,) * (n + 1))
    other = tuple(t ^ 1 for t in root)
    z = root
    epsilon = p = 0
    while True:
        for i in range(2 * n + 1):
            if n > 1 and i == 2 * n - 2:
                epsilon ^= z[-2] ^ z[-1]
            z = turn(z, n % 2)
        p += 1
        if z == root or z == other:
            assert (z == other) == (n * p % 2 == 1)
            return dict(period=p, epsilon=epsilon, pulses=(1 + epsilon) * p - n + 1)
