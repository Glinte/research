"""Balanced silent Snaperz products of log period Omega(n^(7/8) log n)."""

from dataclasses import dataclass
from math import gcd, lcm

from frontier_neutral import DELAY, Neutral, verify
from frontier_spaced import staircase, staircase_lap


def statistics(r, q):
    """Primitive scans M and input ones H on the staircase payload."""
    lap = staircase_lap(r, q)
    c = r*(r+1)//2
    h, rem = divmod(lap.length*c-lap.pickups, q)
    if rem:
        raise AssertionError("nonintegral popped count")
    return lap.length+h, h


def ratio(r, q):
    m, h = statistics(r, q)
    length = q-1+r*(r+1)//2
    return m//gcd(m, length*h)


@dataclass(frozen=True)
class Product:
    """All q^3 parameter choices, with no factorization or orbit search."""
    r: int
    q: int

    def __post_init__(self):
        staircase_lap(self.r, self.q)

    @property
    def width(self):
        q = self.q
        c = self.r*(self.r+1)//2
        length = q-1+c
        mean = (40*length+c-33 + 1370*(3*q-1) + (q-1) + (DELAY//6)*(q+1))
        return q**3*mean

    def blocks(self):
        q = self.q
        boxes = staircase(self.r, q, 2).boxes
        for z in range(q, 2*q):
            for b in range(q):
                for j in range(1, q+1):
                    yield Neutral(boxes, z, b, j)

    def state(self):
        return tuple(v for block in self.blocks() for v in block.state())

    def at(self, time):
        return tuple(v for block in self.blocks() for v in block.at(time).endpoint)

    def periods(self):
        """Generate clocks using (1) without constructing the q^3 queues."""
        verify()
        q = self.q
        scans, h = statistics(self.r, q)
        length = q-1+self.r*(self.r+1)//2
        for z in range(q, 2*q):
            m = length+70*z-1
            g = gcd(scans, length*m)
            start = m*(length*h+(116*length+8060*z)*scans)
            delay = DELAY*(m+1)*scans
            for b in range(q):
                base = start+2*b*m*scans
                for j in range(1, q+1):
                    yield (base+delay*j)//g

    def period(self):
        """Balanced LCM tree using a logarithmic stack."""
        stack = {}
        for value in self.periods():
            size = 1
            while size in stack:
                value = lcm(value, stack.pop(size))
                size *= 2
            stack[size] = value
        return lcm(*stack.values())


def large_silent(r):
    if type(r) is not int or r < 2:
        raise ValueError("r>=2 required")
    q = max(range(2*r*r, 4*r*r), key=lambda x: ratio(r, x))
    return Product(r, q)
