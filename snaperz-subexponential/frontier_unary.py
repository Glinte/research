"""Balanced simulation of unrestricted box occupancies with a three-state scanner."""

from dataclasses import dataclass
from functools import cache
from math import gcd

from binary_mass_retiming import injection_power
from frontier_box_jump import Observation, finish
from frontier_carrier import count as carrier_count
from frontier_carrier_jump import seek
from frontier_retention import untriangle
from frontier_rotation import Count, decode
from snaperz import sweep


# Packed trailing zeros are suppressed in the physical residual K(Y).
IDLE, PICKED, NEXT = range(3)
SHAPES = ((2, 1, 1), (2, 1, 1, 1), (3, 1, 1))
TABLE = (((0, IDLE), (0, PICKED)),
         ((0, NEXT), (1, PICKED)),
         ((1, IDLE), (1, NEXT)))
DELAY = 5460


@cache
def verify():
    """Check all six local transitions and the shared delay period."""
    lengths = []
    for state, z in enumerate(SHAPES):
        for bit in (0, 1):
            x = bit+1
            mass = x+sum(z)
            start = y = injection_power((0,) + z + (0,)*(mass-len(z)-1), x)
            for p in range(1, 16):
                y = sweep(y)
                if y == start:
                    break
            else:
                raise AssertionError("unrecognized scanner orbit")
            if DELAY % p:
                raise AssertionError("scanner delay changes the result")
            lengths.append(p)
            for _ in range(114 % p):
                y = sweep(y)
            b, new = TABLE[state][bit]
            target = SHAPES[new]
            if y[0] != 1+b or sweep(y[1:]) != target+(0,)*(mass-len(target)-1):
                raise AssertionError("invalid scanner transition")
    return tuple(lengths)


def queue(carrier, boxes):
    """Use one fewer separator than boxes, then a trailing zero when full."""
    word = []
    for x in boxes:
        word.extend([1]*x)
        word.append(0)
    if not carrier:
        word.pop()
    return tuple(word), NEXT if carrier else IDLE


def scan(word, controller):
    bit, new = TABLE[controller][word[0]]
    return word[1:] + (bit,), new


@dataclass(frozen=True)
class Unary:
    """Start with an empty carrier and at least three boxes."""
    boxes: tuple
    delay: int = 0

    def __post_init__(self):
        if len(self.boxes) < 3 or any(type(a) is not int or a < 0 for a in self.boxes):
            raise ValueError("at least three nonnegative integer boxes required")
        if type(self.delay) is not int or self.delay < 0:
            raise ValueError("nonnegative integer delay required")

    @property
    def slots(self):
        return len(self.boxes)-2+sum(self.boxes)

    @property
    def width(self):
        return 40*(self.slots+1) + sum(self.boxes)-33 + self.delay*(DELAY//3)

    def spacing(self, index):
        return 37 + (DELAY//3)*self.delay*int(index % self.slots == 0)

    def encode(self, word, controller, phase):
        d = 2*(self.slots+1)+sum(self.boxes)+2
        w = []
        for i, bit in enumerate(word[:-1]):
            w.append(bit+3)
            w.extend([1]*self.spacing(i+phase))
        z = SHAPES[controller]
        return tuple(w)+(0, word[-1]+1)+untriangle(z+(0,)*(d-len(z)))

    def code(self):
        word, controller = queue(0, self.boxes)
        return self.encode(word, controller, 0)

    def state(self):
        return (1,) + decode(self.code())

    def statistics(self):
        """One scanner period, before accounting for the spacing mask."""
        verify()
        lap = carrier_count(0, self.boxes)
        popped, rem = divmod(lap.length*sum(self.boxes)-lap.pickups, len(self.boxes))
        if rem:
            raise AssertionError("nonintegral scanner clock")
        return lap.length+popped, popped

    def count(self):
        ticks, ones = self.statistics()
        m = self.slots if self.delay else 1
        g = gcd(ticks, m)
        extra = self.delay*DELAY*(ticks//g)
        period = (116*ticks+ones)*(m//g)+extra
        returns = 38*ticks*(m//g)+extra//3
        return Count(period, 0, returns, "unary carrier")

    def at(self, time):
        """Exact ordinary prefix observations and endpoint in polynomial bit cost."""
        verify()
        m = self.slots

        def price(t, u):
            scans = t+u
            return 116*scans+u+DELAY*self.delay*((scans+m-1)//m)

        result = seek(0, self.boxes, time, price)
        word, controller = queue(result.state[0], result.state[1:])
        phase = result.ticks+result.popped
        remaining = time-price(result.ticks, result.popped)
        returns = 38*phase + (DELAY//3)*self.delay*((phase+m-1)//m)
        # One incomplete carrier tick scans at most a queue's worth of bits.
        for _ in range(len(word)+1):
            k = self.spacing(phase)
            elapsed = 3*k+5+word[0]
            if remaining < elapsed:
                w = self.encode(word, controller, phase)
                if remaining == 0:
                    return Observation((1,) + decode(w), 0, returns)
                return finish(w, remaining, 0, returns, k)
            remaining -= elapsed
            returns += k+1
            word, controller = scan(word, controller)
            phase += 1
        raise AssertionError("unbounded partial carrier tick")
