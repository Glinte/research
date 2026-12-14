"""Index cycles of both long divider clocks with free relay labels."""

from collections.abc import Callable
from functools import cache
from typing import NamedTuple

from cut_time_divider_loop import retime
from divider_growth_clock import (
    ALTERNATING_TAIL,
    LONG_TAIL,
    Parameters,
    alternating_certificate,
    alternating_count,
    long_count,
)
from divider_order import lap, pulses, witness
from divider_pairs import compress, expand
from frontier_divider import advance, retreat

LOOP = tuple(map(int, "003100323"))


class Family(NamedTuple):
    levels: int
    tail: tuple
    count: Callable

    @property
    def scale(self):
        return 1 << self.levels

    @property
    def minimum(self):
        return 15*self.scale+len(self.tail)

    @property
    def cost(self):
        return self.levels+len(self.tail)

    @cache
    def boundary_states(self):
        rows = alternating_certificate(self.tail, self.scale**2)
        return frozenset(row[0] for row in rows)


LONG = Family(4, LONG_TAIL, long_count)
ALTERNATING = Family(5, ALTERNATING_TAIL, alternating_count)


def _undo(z, bit):
    """Undo one ordinary tick with known input to this tail."""
    out = []
    for a in z:
        x = (a+bit) % 4
        out.append(x)
        bit = int(x == 3)
    return tuple(out)


def cycles(k, *, family=LONG):
    """Number of distinct cycles in the family after k lifts from one digit."""
    return 3**(family.count(k).length-1-family.cost*k)


def representative(k, index=0, *, family=LONG):
    """One canonical vector per family cycle, indexed from zero."""
    if type(index) is not int or not 0 <= index < cycles(k, family=family):
        raise ValueError("cycle index outside the specified family")
    return _build((2,), (0,)*k, index, family)


def _loop_at(z):
    """Choose one compatible loop phase covariantly under all time shifts."""
    data = list(pulses(z[:15]))
    p, packet = data[6]
    q, anchor = data[15]
    if p != 64 or q != 256 or anchor.bit_count() != 1:
        return None
    phase = anchor.bit_length()-1
    for delay in range(phase, phase+64):
        x = delay % 64
        if packet == ((15 << x) | (15 >> (64-x))) & ((1 << 64)-1):
            return retime(LOOP, delay)
    return None


def _build(z, padding, index, family):
    for copies in padding:
        layers = []
        for i in range(family.levels):
            labels = [0]
            for _ in range(1, len(z) << i):
                index, digit = divmod(index, 3)
                labels.append(digit)
            layers.append(labels)
        # Move the phase correction down through the pairings.
        motion = 0
        phases = []
        for labels in reversed(layers):
            motion, phase = divmod(motion-sum(labels), 4)
            phases.append(phase)
        for _ in range(-motion):
            z = advance(z)
        for labels, phase in zip(layers, reversed(phases)):
            z = expand(z, labels, phase)
        if copies:
            z = z[:6]+_loop_at(z)*copies+z[6:]
        z += family.tail
    return z


def _decode(z, family, padding=None):
    z = tuple(z)
    if any(type(x) is not int or x not in range(4) for x in z):
        raise ValueError("base-four digits required")
    index = k = 0
    while (len(z) > 1 if padding is None else k < len(padding)):
        if padding is not None and (copies := padding[-1-k]):
            end = 6+len(LOOP)*copies
            loops = z[6:end]
            z = z[:6]+z[end:]
            template = _loop_at(z)
            if template is None or loops != template*copies:
                return None
        n = len(z)-len(family.tail)
        if n <= 0 or n % family.scale:
            return None
        z, tail = z[:n], z[n:]
        bit = int(z[-1] == 3)
        offset, scale = 0, 1
        for _ in range(family.levels):
            pair = compress(z)
            if pair is None:
                return None
            for d in reversed(pair.labels[1:]):
                index = 3*index+d
            offset += scale*(pair.phase+sum(pair.labels))
            scale *= 4
            z = pair.digits
        for _ in range(offset % scale):
            tail = _undo(tail, bit)
        if tail not in family.boundary_states():
            return None
        k += 1
    return (k, index, z) if z else None


def orbit(z, *, family=LONG):
    """Return (number of lifts, cycle index) from any phase, or None."""
    result = _decode(z, family)
    return result[:2] if result is not None else None


def plan(n, *, family=LONG):
    """Seed length and numbers of inserted loops at successive lifts."""
    if type(n) is not int or n < family.minimum:
        raise ValueError(f"use at least {family.minimum} digits")
    q, length = family.scale, len(family.tail)
    limit = ((q-1)*n+length)//(15*(q-1)+length)
    k = (limit.bit_length()-1)//family.levels
    scale = q**k
    extra = length*((scale-1)//(q-1))
    seed = 7+((n-extra-7*scale)*pow(scale, -1, 9)) % 9
    diff = (n-extra-seed*scale)//9
    padding = [diff >> (family.levels*(k-1))]
    padding.extend((diff >> (family.levels*i)) % q for i in reversed(range(k-1)))
    return seed, tuple(padding)


@cache
def _seed(s):
    return witness(s+1)[:-1]


@cache
def _seed_lap(s):
    return lap(_seed(s))


def padded_count(n, *, family=LONG):
    """Length, primitive slot period and pulse count at n >= family.minimum."""
    s, padding = plan(n, family=family)
    data = _seed_lap(s)
    _, p, m = family.count(len(padding), (s, data.slots, data.pulses))
    return Parameters(n, p, m)


def padded_cycles(n, *, family=LONG):
    """Number of indexed cycles at n >= family.minimum."""
    s, padding = plan(n, family=family)
    return 3**(n-s-family.cost*len(padding)-9*sum(padding))


def padded_representative(n, index=0, *, family=LONG):
    """Construct the indexed cycle representative at n >= family.minimum."""
    if type(index) is not int or not 0 <= index < padded_cycles(n, family=family):
        raise ValueError("cycle index outside the specified family")
    s, padding = plan(n, family=family)
    return _build(_seed(s), padding, index, family)


def padded_orbit(z, *, family=LONG):
    """Recognize any phase of the padded family and return its index or None."""
    if len(z) < family.minimum:
        return None
    s, padding = plan(len(z), family=family)
    result = _decode(z, family, padding)
    if result is None:
        return None
    _, index, y = result
    seed = _seed(s)
    for _ in range(1 << (s-1)):
        if y == seed:
            return index
        y = retreat(y)
    return None
