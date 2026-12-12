"""A finite scan certificate for balanced cycles of exponential primitive period."""

from dataclasses import dataclass
from functools import cache

from binary_mass_retiming import injection_power
from frontier_retention import untriangle
from frontier_rotation import Count
from snaperz import sweep


MARK = 3
SPACING = 213
PRICE = 4+3*SPACING
# States 0,1,2 are trits. State 3 is the distinguished marker.
SHAPES = ((1, 4, 0, 0, 0, 1, 1), (2, 0, 4, 0, 1), (3, 1, 0, 2, 1), (2, 4, 0, 0, 0, 1))
BITS = ((0, 1), (0, 0), (1, 0), (1, 1))
ZEROS = (1347892, 64399, 44689, 23122, 395944, 65949970, 2399, 50945)
LENGTH = 8+sum(ZEROS)
MASS = 10


def require(condition):
    if not condition:
        raise AssertionError("finite counter certificate failed")


def symbols(x):
    """The eight nonzero letters, each followed by its run in ZEROS."""
    a, b = BITS[x]
    return (1+a, 2-a, 1, 1, 1, 1+b, 2-b, 1)


def action(c, x):
    if x == MARK:
        return MARK
    return (x+1) % 3 if c in (0, MARK) else 2-x


def advance(data):
    """One full left-to-right pass on the trits."""
    y = []
    c = MARK
    for x in data:
        c = action(c, x)
        y.append(c)
    return tuple(y)


def catalan(z):
    return sum(z) == len(z) and all(sum(z[:i]) >= i for i in range(len(z)+1))


def pad(z):
    y = z+(0,)*(sum(z)-len(z))
    require(catalan(y))
    return y


def trim(y):
    while y and not y[-1]:
        y = y[:-1]
    return y


@cache
def power(y, steps):
    """A bounded local check, using only the ordinary sweep."""
    require(catalan(y) and len(y) <= 9)
    z = y
    for p in range(1, 501):
        require(max(z) <= 8)
        z = sweep(z)
        if z == y:
            break
    else:
        raise AssertionError("unrecognized local orbit")
    for _ in range(steps % p):
        z = sweep(z)
    return z


def read(z, x):
    """Read one positive letter at the active slot."""
    require(1 <= x <= 2)
    s = (0,) + pad(z) + (0,)*(x-1)
    y = power(injection_power(s, x), PRICE-1)
    return y[0], trim(sweep(y[1:]))


def run(c, x):
    """Scan a macro symbol and return its output and the new state."""
    z = SHAPES[c]
    output = []
    for a, delay in zip(symbols(x), ZEROS, strict=True):
        b, z = read(z, a)
        require(6 <= sum(z) <= 8)
        z = trim(power(pad(z), PRICE*delay))
        output.append(b)
    return tuple(map(symbols, range(4))).index(tuple(output)), SHAPES.index(z)


@cache
def verify():
    """All sixteen scan identities, including the marker."""
    require((LENGTH, PRICE) == (67879368, 643))
    require(ZEROS.count(max(ZEROS)) == 1 and min(ZEROS) >= 1)
    for c in range(4):
        require(len(pad(SHAPES[c])) == 7)
        require(sum(symbols(c)) == MASS)
        for x in range(4):
            require(run(c, x) == (c, action(c, x)))
    return True


@dataclass(frozen=True)
class CounterCycle:
    """Compressed initial state and exact counts for any positive trit count."""
    trits: int

    def __post_init__(self):
        if type(self.trits) is not int or self.trits < 1:
            raise ValueError("positive number of trits required")

    @property
    def slots(self):
        return LENGTH*self.trits-1

    @property
    def width(self):
        return (SPACING+2)*self.slots + MASS*self.trits + 9

    @property
    def residual(self):
        return self.slots + MASS*self.trits + 6

    def code_parts(self):
        """Yield (unit, repetitions) for the initial code, in O(trits) parts."""
        verify()
        for i in range(self.trits):
            for j, (a, r) in enumerate(zip(symbols(0), ZEROS, strict=True)):
                yield (2+a,)+(1,)*SPACING, 1
                last = i == self.trits-1 and j == len(ZEROS)-1
                yield (2,)+(1,)*SPACING, r-int(last)
        yield (0, 0) + untriangle(pad(SHAPES[MARK])), 1
        yield (0,), self.residual-7

    def count(self):
        verify()
        macros = (self.trits+1)*3**self.trits
        return Count((PRICE*LENGTH+MASS)*macros, 0,
                     (SPACING+1)*LENGTH*macros, "ternary counter")
