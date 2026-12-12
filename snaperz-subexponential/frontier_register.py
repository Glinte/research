"""Finite two-bit register and one-bit tape instructions for the ordinary sweep."""

from dataclasses import dataclass
from functools import cache

from frontier_counter import PRICE, SHAPES, pad, power, read, require, trim


# Index a+2*b encodes the two register bits (a,b).
REGISTER = tuple(SHAPES[i] for i in (1, 2, 0, 3))
MARKER = 71145000


@dataclass(frozen=True)
class Port:
    """Exchange one register with x, optionally updating x by XOR with a*b."""
    lane: int
    nonlinear: bool
    before: tuple
    delay: int
    after: tuple

    def word(self, x):
        """Alternating zero-run length, positive letter, ..., zero-run length."""
        return self.before + (1+x, self.delay, 2-x) + self.after

    @property
    def length(self):
        w = self.word(0)
        return sum(w[::2])+len(w)//2

    @property
    def mass(self):
        return sum(self.word(0)[1::2])

    def step(self, a, b, x):
        """Return new a, new b, and the bit appended to the tape."""
        y = x ^ (a & b & int(self.nonlinear))
        return (a, y, b) if self.lane else (y, b, a)


LEFT = Port(0, False, (0,), 1347892, (50945, 1, 50945))
RIGHT = Port(1, False, (68924, 1, 44333, 1, 57769), 1347892,
             (34205, 1, 25315, 1, 27428, 1, 48589))
LEFT_XOR = Port(0, True, (59744, 1, 625, 1, 38410, 1, 302200), 65949970,
                (24006, 1, 5727, 1, 5727, 1, 1407))
RIGHT_XOR = Port(1, True, (25334, 1, 6133, 1, 44290, 1, 302200), 65949970,
                 (62601, 1, 1053111, 1, 1010815, 1, 40002))
PORTS = (LEFT, RIGHT, LEFT_XOR, RIGHT_XOR)


def zeros(z, r):
    require(6 <= sum(z) <= 8 and r >= 0)
    return trim(power(pad(z), PRICE*r))


def scan(port, a, b, x):
    """Independently execute the compressed ordinary letter program."""
    w = port.word(x)
    z = zeros(REGISTER[a+2*b], w[0])
    out = [w[0]]
    for letter, delay in zip(w[1::2], w[2::2], strict=True):
        digit, z = read(z, letter)
        out.extend([digit, delay])
        z = zeros(z, delay)
    i = REGISTER.index(z)
    return i % 2, i//2, (port.word(0), port.word(1)).index(tuple(out))


@cache
def verify():
    """Bounded proof of the register instructions and the synchronization marker."""
    for i, z in enumerate(REGISTER):
        require(sum(z) == 7 and zeros(z, MARKER) == z)
        for port in PORTS:
            a, b = i % 2, i//2
            for x in (0, 1):
                require(scan(port, a, b, x) == port.step(a, b, x))
                w = port.word(x)
                require(sum(w[::2])+len(w)//2 == port.length)
                require(sum(w[1::2]) == port.mass)
                require(max(w[::2]) < MARKER)
                for other in PORTS:
                    require(w[-1]+other.word(0)[0] < MARKER)
    return True
