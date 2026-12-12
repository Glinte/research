"""Random access to a cubic-period family in binary width and time."""

from functools import cache

from divider_growth_clock import Parameters, certificate
from divider_masks import _locate
from frontier_divider import MARKS, SEED, SHIFT, SLOT, _block, _row

TAIL = tuple(map(int, "22223010101"))


def count(k):
    """Divider parameters after k lifts from the empty seed."""
    if type(k) is not int or k < 0:
        raise ValueError("nonnegative number of lifts required")
    p = 1 << (9*k)
    m = 3**k
    return Parameters(11*(((1 << (3*k))-1)//7), p, m+32*((p-m)//509))


def _trace(start, bit):
    state = start
    n = 0
    out = []
    for _ in range(64):
        hits = (bit,)+tuple(int(x == 3) for x in state)
        out.append((state, n, hits[-1]))
        state = tuple((x-b) % 4 for x, b in zip(state, hits))
        n += hits[-1]
    return tuple(out)


@cache
def _tails():
    return tuple(tuple(_trace(s, bit) for bit in (0, 1))
                 for s, _, _ in certificate(TAIL))


def _append(digit, age):
    return 0 if digit == 3 else (age+digit+1) % 3


@cache
def _relay(r):
    row = _trace((2,)*7, 1)[r][0]
    age = 0
    for x in row:
        age = _append(x, age)
    return row, age


def _step(t, pulses, bit, r):
    turns, j = divmod(pulses, 8)
    state, n, hit = _tails()[j][bit][r]
    total = 4*t+3*turns+(j >= 1)+2*(j >= 2)+n
    return state, total, hit


def prefix(k, t):
    """Signed pulse count up to but excluding slot t, and the bit at t."""
    if type(k) is not int or k < 0:
        raise ValueError("nonnegative number of lifts required")
    q = t >> (6*k)
    pulses, bit = q, 1
    for i in reversed(range(k)):
        r = (t >> (6*i)) % 64
        _, pulses, bit = _step(q, pulses, bit, r)
        q = 64*q+r
    return pulses, bit


def _read(k, j, t):
    """Digit j and the physical age immediately to its right. Digit zero is 3."""
    n = count(k).length
    if type(j) is not int or not 0 <= j <= n:
        raise ValueError("digit out of range")
    levels = []
    for _ in range(k):
        old = (n-11)//8
        t, r = divmod(t, 64)
        tail = j > 8*old
        j, a = (old, j-8*old) if tail else divmod(j, 8)
        levels.append((r, tail, a))
        n = old
    x, age = 3, 0
    pulses, bit = t, 1
    for r, tail, a in reversed(levels):
        active, delta = _relay(r)
        end, pulses, bit = _step(t, pulses, bit, r)
        if x != 3:
            age = (age+delta) % 3
        part = end if tail else active if x == 3 else (2,)*7
        for x in part[:a]:
            age = _append(x, age)
        t = 64*t+r
    return x, age


def digit(k, j, t):
    """One-based digit at ordinary slot t. Rank zero always triggers."""
    return _read(k, j, t)[0]


def site(k, i, t):
    """Zero-based physical occupancy at signed ordinary sweep t."""
    j, column = _locate(count(k).length, i)
    if not j:
        return _block(SEED, False)[0][-t % SLOT][column]
    slot, offset = divmod(-t-SHIFT*(j-1), SLOT)
    a = digit(k, j, -slot)
    age = _read(k, j-1, -slot)[1]
    active = digit(k, j-1, -slot-1) == 3
    return _block(_row(a, age), active)[0][offset][column]


def visits(k, start, stop):
    """Terminal occupied sweeps in [start, stop)."""
    if stop < start:
        raise ValueError("reversed sweep interval")
    n = count(k).length

    def at(t, mark):
        return prefix(k, (t+SHIFT*n+mark-1)//SLOT)[0]

    return sum(at(stop, mark)-at(start, mark) for mark in MARKS)
