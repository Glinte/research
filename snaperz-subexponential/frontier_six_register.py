"""Small register certificate with a six-site controller at instruction boundaries."""

from dataclasses import dataclass
from functools import cache

from frontier_counter import catalan, pad, require, trim
from frontier_register import Port
from snaperz import sweep


SPACING = 541
PRICE = 4+3*SPACING
REGISTER = ((1, 2, 1, 2), (2, 2, 1, 0, 1), (3, 0, 1, 2), (2, 1, 1, 2))
MARKER = 262500


@dataclass(frozen=True)
class SmallPort(Port):
    delay: tuple

    def word(self, x):
        return self.before + (1+x,) + self.delay + (2-x,) + self.after

    def safe(self, a, b, x):
        """Is this input covered by the occupancy-six certificate?"""
        u, v = (b, a) if self.lane else (a, b)
        return not self.nonlinear or (u, v, x) != (0, 1, 1)


LINEAR = (177559,)
NONLINEAR = (260354, 1, 107090)
LEFT = SmallPort(0, False, (0,), LINEAR, (27, 1, 44, 1, 44, 1, 27))
RIGHT = SmallPort(
    1, False, (91, 2, 50, 1, 126, 1, 186, 1, 34, 2, 103, 1, 30, 1, 27),
    LINEAR, (27, 1, 156, 1, 46, 1, 62, 1, 92, 1, 210, 1, 108, 1, 14, 1, 156, 1, 27),
)
LEFT_XOR = SmallPort(
    0, True, (91, 2, 66, 1, 51, 1, 24, 2, 204, 2, 47, 2, 37, 1, 83),
    NONLINEAR, (58, 1, 10, 1, 244, 2, 37, 1, 10, 1, 111, 1, 181, 1, 46, 1, 14, 1, 156, 1, 27),
)
RIGHT_XOR = SmallPort(
    1, True, (91, 2, 50, 1, 26, 1, 2, 1, 89, 2, 37, 1, 83),
    NONLINEAR, (58, 1, 230, 1, 170, 1, 15, 1, 105, 2, 61, 1, 208, 1, 76, 1, 139, 1, 72),
)
PORTS = (LEFT, RIGHT, LEFT_XOR, RIGHT_XOR)


@cache
def orbit(y):
    """Check all ordinary shifts on a short Catalan support."""
    require(catalan(y) and 1 <= len(y) <= 9)
    z = y
    states = []
    for _ in range(500):
        states.append(z)
        z = sweep(z)
        if z == y:
            return tuple(states), max(map(max, states))
    raise AssertionError("unrecognized local orbit")


def execute(price, z, w):
    """Compressed zero runs alternate with positive letters. Return output and peak."""
    require(len(w) % 2 == 1)
    output = []
    peak = 0
    for i, delay in enumerate(w[::2]):
        states, top = orbit(pad(z))
        peak = max(peak, top)
        require(delay >= 0)
        z = trim(states[price*delay % len(states)])
        output.append(delay)
        if 2*i+1 == len(w):
            break
        letter = w[2*i+1]
        require(letter in (1, 2))
        y = (0,) + pad(z) + (0,)*(letter-1)
        for _ in range(letter):
            y = sweep((1+y[0],) + y[1:])
            peak = max(peak, max(y))
        states, top = orbit(y)
        peak = max(peak, top)
        y = states[(price-1) % len(states)]
        output.append(y[0])
        z = trim(sweep(y[1:]))
    return z, tuple(output), peak


@cache
def verify():
    """Check the 32 instruction transitions, the marker, and the occupancy bound."""
    for i, z in enumerate(REGISTER):
        require(sum(z) == 6 and len(pad(z)) == 6)
        result, marker, peak = execute(PRICE, z, (MARKER,))
        require(result == z and marker == (MARKER,) and peak <= 6)
        a, b = i % 2, i//2
        for port in PORTS:
            for x in (0, 1):
                w = port.word(x)
                result, out, peak = execute(PRICE, z, w)
                c, d, bit = port.step(a, b, x)
                require(result == REGISTER[c+2*d] and out == port.word(bit))
                require(peak <= 7 and (peak <= 6) == port.safe(a, b, x))
                require(sum(w[::2])+len(w)//2 == port.length)
                require(sum(w[1::2]) == port.mass)
                require(max(w[::2]) < MARKER)
                for other in PORTS:
                    require(w[-1]+other.word(0)[0] < MARKER)
    return True
