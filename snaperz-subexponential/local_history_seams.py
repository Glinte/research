"""Finite certificate for active joins between rotating registers."""

from functools import cache
from math import lcm
from typing import NamedTuple

from frontier_counter import pad, trim
from snaperz import sweep


SPACING = 541
PRICE = 4 + 3*SPACING
REGISTER = ((2, 0, 3, 1, 1, 0, 1), (1, 1, 2, 2, 0, 2))
MARKER = (0, 4, 808)
FILLER = (7271, 1, 784, 2, 604, 2, 34, 2, 3356, 2, 1802, 1, 1397)


def exchange(bit):
    return (849, 1, 3001, 2, 138, 1+bit, 9108, 2-bit, 225, 2, 338, 1, 1270, 1, 318)


def size(word):
    """Tape length and total mass. Even indices count zeros."""
    return sum(word[::2]) + len(word)//2, sum(word[1::2])


def check(condition):
    if not condition:
        raise AssertionError("active join certificate failed")


@cache
def zeros(z, runs):
    """At a zero scan, the register takes PRICE independent sweeps."""
    x = pad(z)
    check(len(x) <= 9)
    states = []
    while True:
        states.append(x)
        check(len(states) <= 500)
        x = sweep(x)
        if x == states[0]:
            return trim(states[PRICE*runs % len(states)])


def positive(z, x, spacing=SPACING):
    """One positive scan and the physical tail from offset i+3."""
    y = (0,) + pad(z) + (0,)*(x-1)
    trace = []
    for _ in range(x):
        y = sweep((1+y[0],) + y[1:])
        trace.append(y)
    for _ in range(3*spacing+3):
        y = sweep(y)
        trace.append(y)
    return trim(sweep(y[1:])), y[0], trace


def execute(bit, word, register=REGISTER, marker=MARKER):
    z = register[bit]
    emitted = []
    for j, delay in enumerate(word[::2]):
        z = zeros(z, delay)
        emitted.append(delay)
        if 2*j+1 == len(word):
            break
        x = word[2*j+1]
        z, e, trace = positive(z, x)
        emitted.append(e)
        check(len(trace) == PRICE+x-1)
        if word == marker and bit == 0:
            hits = {10+111*h+u for h in range(15) for u in range(48)}
            check(all(row[10] == int(t in hits) and not any(row[11:])
                      for t, row in enumerate(trace)))
            check(all(any(row[i] for row in trace) for i in range(11)))
        else:
            check(all(not any(row[10:]) for row in trace))
    return register.index(z), tuple(emitted)


def certificate():
    for a in range(2):
        for b in range(2):
            check(size(exchange(b)) == (15254, 10))
            check(execute(a, exchange(b)) == (b, exchange(a)))
        check(size(FILLER) == (15254, 10))
        check(execute(a, FILLER) == (a, FILLER))
        check(size(MARKER) == (809, 4))
        check(execute(a, MARKER) == (a, MARKER))
    return True


class Parameters(NamedTuple):
    width: int
    active_width: int
    phase_offset: int
    turn: int
    period: int
    cover: int
    min_endpoints: int


def parameters(r):
    if type(r) is not int or r < 1:
        raise ValueError("positive number of scanners required")
    length = 809 + 15254*r
    mass = 4 + 10*r
    i = (SPACING+1)*(length-1)
    n = i + length-1 + mass + 10
    turn = PRICE*length + mass
    period = turn*lcm(*range(2, r+2))
    cover = (r+1)*turn
    return Parameters(r*n, i+13, i+2, turn, period, cover, period//cover)
