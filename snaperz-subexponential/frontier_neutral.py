"""Static delays and two neutral words for the balanced three-state scanner."""

from dataclasses import dataclass
from functools import cache
from math import gcd

from binary_mass_retiming import injection_power
from frontier_box_jump import finish
from frontier_carrier_jump import seek
from frontier_retention import untriangle
from frontier_rotation import Count, decode
from frontier_unary import IDLE, SHAPES, TABLE, Unary, queue
from snaperz import sweep


LIGHT = tuple(map(int, "0010000000000000000100100000010010000100100000010010000000000000000100"))
HEAVY = tuple(map(int, "0010000000000000000000000002200010000100000000000000000000000022000100"))
DELAY = 240240


def require(condition):
    if not condition:
        raise AssertionError("neutral scanner certificate failed")


def trim(y):
    while y and not y[-1]:
        y = y[:-1]
    return y


def catalan(y):
    return all(sum(y[:i]) >= i for i in range(len(y)+1))


@cache
def local(x, z):
    """One local transition, also verifying an optional common delay."""
    require(catalan(z) and 4 <= sum(z) <= 5 and x in (0, 1, 2))
    n = sum(z)+x
    if x == 0:
        state = z + (0,)*(n-len(z))
        exponent = 115
    else:
        state = injection_power((0,) + z + (0,)*(n-len(z)-1), x)
        exponent = 114
    require(catalan(state))
    y = state
    for p in range(1, 65):
        y = sweep(y)
        if y == state:
            break
    else:
        raise AssertionError("unrecognized local orbit")
    require(DELAY % p == 0)
    for _ in range(exponent % p):
        y = sweep(y)
    if x == 0:
        return 0, trim(y)
    return y[0], trim(sweep(y[1:]))


@cache
def verify():
    """Finite proof of payload and neutral-word behavior on all scanner states."""
    require((len(LIGHT), sum(LIGHT), len(HEAVY), sum(HEAVY)) == (70, 10, 70, 12))
    for word in (LIGHT, HEAVY):
        require(not word[0] and not word[-1])
        require(all(0 in word[i:i+3] for i in range(len(word)-2)))
    for i, initial in enumerate(SHAPES):
        for bit in (0, 1):
            b, j = TABLE[i][bit]
            require(local(bit+1, initial) == (b+1, SHAPES[j]))
        for word in (LIGHT, HEAVY):
            z = initial
            for x in word:
                out, z = local(x, z)
                require(out == x)
            require(z == initial)
    return True


@dataclass(frozen=True)
class Neutral:
    """One payload, z neutral words of which b are heavy, and one long gap."""
    boxes: tuple
    z: int
    b: int
    delay: int

    def __post_init__(self):
        if (any(type(x) is not int for x in (self.z, self.b, self.delay))
                or self.z < 1 or not 0 <= self.b <= self.z or self.delay < 1):
            raise ValueError("require z>=1, 0<=b<=z and delay>=1")
        if Unary(self.boxes).slots < 2:
            raise ValueError("the payload must have at least three letters")

    @property
    def length(self):
        return len(self.boxes)-1+sum(self.boxes)

    @property
    def slots(self):
        return self.length+70*self.z-1

    @property
    def width(self):
        return 40*self.length+2740*self.z+sum(self.boxes)+2*self.b-33+(DELAY//3)*self.delay

    def letters(self):
        return LIGHT*(self.z-self.b) + HEAVY*self.b

    def spacing(self, index):
        return 37 + (DELAY//3)*self.delay*int(index % self.slots == 0)

    def encode(self, letters, z, phase):
        d = self.width-3-38*self.slots-(DELAY//3)*self.delay
        w = []
        for i, x in enumerate(letters[:-1]):
            w.append(x+2)
            w.extend([1]*self.spacing(i+phase))
        return tuple(w)+(0, letters[-1])+untriangle(z+(0,)*(d-len(z)))

    def code(self):
        bits, _ = queue(0, self.boxes)
        return self.encode(tuple(1+x for x in bits)+self.letters(), SHAPES[IDLE], 0)

    def state(self):
        return (1,) + decode(self.code())

    def coefficients(self):
        """For payload periods S,H the ordinary period is (a*L*H+b*S)/g."""
        m = self.slots
        a = m
        b = m*(116*self.length+8060*self.z+2*self.b) + DELAY*self.delay*(m+1)
        return a, b

    def count(self):
        verify()
        s, h = Unary(self.boxes).statistics()
        m, b = self.coefficients()
        g = gcd(s, self.length*m)
        period, rem = divmod(m*self.length*h + b*s, g)
        require(not rem)
        returns = (38*m+(DELAY//3)*self.delay)*(m+1)*(s//g)
        return Count(period, 0, returns, "neutral scanner")

    def boundary(self, time):
        """Compressed last completed active block and remaining ordinary sweeps."""
        verify()
        m = self.slots

        def scans(payload):
            return payload+70*self.z*(payload//self.length)

        def price(t, h):
            u = t+h
            r = scans(u)
            return (116*u+h + (8060*self.z+2*self.b)*(u//self.length)
                    + DELAY*self.delay*((r+m-1)//m))

        result = seek(0, self.boxes, time, price)
        bits, i = queue(result.state[0], result.state[1:])
        u = result.ticks+result.popped
        cut = self.length-u % self.length
        payload = tuple(1+x for x in bits)
        letters, z = payload[:cut]+self.letters()+payload[cut:], SHAPES[i]
        phase = scans(u)
        remaining = time-price(result.ticks, result.popped)
        returns = 38*phase + (DELAY//3)*self.delay*((phase+m-1)//m)
        for _ in range(len(letters)+1):
            k = self.spacing(phase)
            elapsed = 3*k+4+letters[0]
            if remaining < elapsed:
                return letters, z, phase % m, remaining, returns
            remaining -= elapsed
            returns += k+1
            x, z = local(letters[0], z)
            letters = letters[1:] + (x,)
            phase += 1
        raise AssertionError("unbounded partial carrier tick")

    def at(self, time):
        letters, z, phase, remainder, steps = self.boundary(time)
        return finish(self.encode(letters, z, phase), remainder, 0, steps, self.spacing(phase))
