"""Period counting on spaced active code entries, including near-diagonal masses."""

from dataclasses import dataclass
from math import gcd, isqrt

from frontier_carrier import Lap, count as carrier_count
from frontier_rotation import Count, decode


@dataclass(frozen=True)
class Spaced:
    """q boxes and a bit. The first q-1 box slots have k ones each after them."""
    k: int
    boxes: tuple
    carrier: int = 0

    def __post_init__(self):
        if type(self.k) is not int or self.k < 2:
            raise ValueError("spacing k>=2 required")
        if type(self.carrier) is not int or self.carrier not in (0, 1):
            raise ValueError("invalid carrier")
        if len(self.boxes) < 2 or any(type(x) is not int or x < 0 for x in self.boxes):
            raise ValueError("at least two nonnegative integer boxes required")

    @property
    def width(self):
        return (len(self.boxes)-1)*(self.k+1)+4

    @property
    def mass(self):
        return len(self.boxes)*(self.k+4) + (self.k+2)*(sum(self.boxes)+self.carrier)

    def code(self):
        d = self.k+2
        w = []
        for v in self.boxes[:-1]:
            w.append(4+d*v)
            w.extend([1]*self.k)
        w.extend((0, 2+d*self.boxes[-1], self.k+d*self.carrier))
        return tuple(w)

    def state(self):
        return (1,) + decode(self.code())

    def count(self):
        q = len(self.boxes)
        c = self.carrier+sum(self.boxes)
        lap = carrier_count(self.carrier, self.boxes)
        units, rem = divmod(lap.length*c-lap.pickups, q)
        if rem:
            raise AssertionError("box moment did not telescope")
        return Count((self.k+2)*(3*lap.length+units), 2*lap.length+lap.idles,
                     (self.k+1)*lap.length, "spaced carrier")


def staircase_lap(r, q):
    """Fast special case for largest pair sizes 1,...,r, each once."""
    if type(r) is not int or r < 1 or type(q) is not int or q < 2*r+1:
        raise ValueError("require r>=1 and q>=2r+1")

    length = idles = 1
    moved = 0
    for j in range(1, r+1):
        p = 1+j*(q-2*r+j-1)
        shift = j*length-2*moved
        g = gcd(shift, p)
        repeat, wraps = p//g, shift//g
        idles *= repeat
        length = repeat*length + 2*wraps
        moved = repeat*moved + j*wraps
    return Lap(length, idles)


def staircase(r, q, k):
    staircase_lap(r, q)
    boxes = (0,) + tuple(x for j in range(1, r+1) for x in (j, 0)) + (0,)*(q-2*r-1)
    return Spaced(k, boxes)


def long_example(r, k=None):
    """A deterministic family with unbounded excess smaller than the width."""
    if type(r) is not int or r < 2:
        raise ValueError("r>=2 required")
    if k is None:
        k = max(2, isqrt(r.bit_length()))
    if type(k) is not int or k < 2:
        raise ValueError("spacing k>=2 required")
    lower = r*r*k
    q = max(range(lower, 2*lower), key=lambda x: staircase_lap(r, x).idles)
    return staircase(r, q, k)
