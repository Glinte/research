"""Finite compatible switch and the two directions of its diagonal relation."""

from arithmetic_return_family import inverse_sweep
from snaperz import catalan_number
from two_cut import contacts, right_step

BASE = (0,)*15 + (1,)*35
CONTROL = tuple(
    bit
    for a, b in ((1, 4), (17, 2), (3, 3), (5, 3), (8, 2),
                 (17, 2), (6, 7), (2, 6), (2, 2), (1, 12))
    for bit in (0,)*a+(1,)*b
)
STATES = (
    (1, 1, 2, 1, 2, 0, 0, 2, 0, 4, 2, 0, 0, 0, 0),
    (1, 1, 2, 1, 2, 0, 0, 3, 1, 2, 2, 0, 0, 0, 0),
)


def predicted(s, pulse):
    """Predicted terminal bits from state s, including the longer one-run."""
    pre = (0,)*(8-5*s)
    if not pulse:
        return pre + (1,)*35 + (0,)*(7+5*s)
    return pre + (1,)*(35+10*s) + (0,)*15 + (1,)*35 + (0,)*(12-5*s)


def switch(s, pulse):
    """Replay one block, checking output bits, state change and every contact."""
    y = STATES[s]
    seen = 0
    out = []
    for bit in CONTROL if pulse else BASE:
        y = right_step(y, bit)
        if y is None:
            raise AssertionError("rejected input")
        out.append(y[-1])
        seen |= contacts(y)
    if y != STATES[s ^ pulse] or seen != (1 << (1+len(y)))-1:
        raise AssertionError("wrong endpoint or missing contact")
    if tuple(out) != predicted(s, pulse):
        raise AssertionError("wrong terminal word")
    return s ^ pulse, tuple(out)


def bound(k, h):
    """State bound for the graph where b_t = e_(t+h), k particles added."""
    if type(k) is not int or k < 1 or type(h) is not int:
        raise ValueError("positive added width and integer shift required")
    return catalan_number(k+1) << max(0, h, -k-h)


def diagonal(y, h, memory=()):
    """One graph step in the more economical direction. None means rejection.

    At time t, positive h stores e_(t+1) to e_(t+h), and h < -k
    stores e_(t+1+h) to e_(t-k), both in chronological order.
    """
    k = len(y)-1
    if len(memory) != max(0, h, -k-h):
        raise ValueError("wrong memory length")
    z = y
    for _ in range(min(k-1, -h)):
        z = inverse_sweep(z)
    if h > -k:
        bit = memory[-1] if h > 0 else z[-1]
        if bit:
            x = inverse_sweep(y)
        elif y[0] == 1:
            x = (1,) + inverse_sweep(y[1:])
        else:
            return None
        return x, (y[-1],)+memory[:-1] if memory else ()
    bit = memory[0] if memory else z[-1]
    x = right_step(y, bit)
    if x is None:
        return None
    return x, memory[1:]+(z[-1],) if memory else ()
