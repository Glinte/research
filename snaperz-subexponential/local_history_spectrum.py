"""Reversible counters with the active scanner joins of local_history_seams."""

from itertools import product, takewhile
from math import isqrt, prod
from typing import NamedTuple

from frontier_six import compile_six
from local_history_feedback import MARKER, REGISTER
from local_history_seams import PRICE, SPACING, check, execute, size
from period_spectrum import counter, data


# For each port the left and right words surround the two data letters.
# Even indices count zeros. Odd indices are positive letters.
ROUTES = {
    (0, False): ((332323, 1, 188534, 1, 550694),
                 (25035, 1, 621693, 1, 533192, 1, 634237)),
    (1, False): ((422660, 1, 4396659, 1, 1804704, 1, 426678),
                 (25035, 1, 1360990, 1, 5998664, 1, 178262)),
    (0, True): ((422660, 1, 1305169, 1, 2888236, 1, 865754),
                (222832, 1, 4166353, 1, 1023396, 1, 3605192, 1, 461142)),
    (1, True): ((422660, 1, 5389137, 1, 934340, 1, 457579),
                (222832, 1, 2392273, 1, 2429248, 1, 85192, 1, 336342)),
}


def port(lane, nonlinear, x):
    head, tail = ROUTES[lane, nonlinear]
    middle = (1743798820, 1, 1526223174) if nonlinear else (771572,)
    return head + (1+x,) + middle + (2-x,) + tail


def certificate():
    """Verify all 32 transitions and four markers, including physical hits."""
    for a, b in product(range(2), repeat=2):
        state = a+2*b
        check(execute(state, MARKER, REGISTER, MARKER) == (state, MARKER))
        for lane, nonlinear, x in product(range(2), repeat=3):
            y = x ^ (a & b & nonlinear)
            final = a+2*y if lane else y+2*b
            emitted = port(lane, nonlinear, b if lane else a)
            w = port(lane, nonlinear, x)
            check(size(w) == size(emitted))
            check(execute(state, w, REGISTER, MARKER) == (final, emitted))
    return True


def tape(bits, modulus, value=0):
    """At the marker, the initial controller is (1,1) for every input."""
    program = compile_six(counter(bits))
    a, b, values = program.configuration(data(bits, modulus, value))
    check((a, b) == (1, 1))
    yield MARKER
    for p, x in zip(program.ports, values, strict=True):
        yield port(p.lane, p.nonlinear, x)


class Clock(NamedTuple):
    passes: int
    letters: int
    mass: int
    width: int
    offset: int
    turn: int

    @property
    def application(self):
        return self.turn*self.passes


def clock(bits):
    if type(bits) is not int or bits < 2:
        raise ValueError("at least two bits required")
    length = 4956*bits-2106
    gates = 26*bits-8
    letters, mass = size(MARKER)
    for lane, count in enumerate((12*gates, gates)):
        for nonlinear, copies in ((False, length-1-count), (True, count)):
            d, c = size(port(lane, nonlinear, 0))
            letters += d*copies
            mass += c*copies
    width = (SPACING+2)*(letters-1)+mass+10
    offset = (SPACING+1)*(letters-1)+2
    return Clock(length, letters, mass, width, offset, PRICE*letters+mass)


def prime_powers(bits, count):
    """Select largest powers of the first count primes up to 2**bits."""
    limit = 1 << bits
    if count < 1 or count > (limit-1)//bits:
        raise ValueError("count outside the guaranteed prime supply")
    primes = []
    for candidate in range(2, limit+1):
        root = isqrt(candidate)
        if any(candidate % p == 0 for p in takewhile(lambda p: p <= root, primes)):
            continue
        primes.append(candidate)
        q = candidate
        while q*candidate <= limit:
            q *= candidate
        yield q
        if len(primes) == count:
            return
    raise AssertionError("too few primes")


class Product(NamedTuple):
    clock: Clock
    moduli: tuple
    padding: int

    @property
    def width(self):
        return len(self.moduli)*self.clock.width+self.padding

    @property
    def period(self):
        return prod(self.moduli)*self.clock.application

    @property
    def site_period_bound(self):
        return max(self.moduli)*self.clock.application

    @property
    def min_endpoints(self):
        return self.period//(6*self.clock.turn)


def build(bits, count, padding=0):
    """Interleave a modulus-one scanner between each pair of prime powers."""
    timing = clock(bits)
    if padding != 0 and padding < 4:
        raise ValueError("silent padding needs at least four sites")
    moduli = []
    for q in prime_powers(bits, count):
        if moduli:
            moduli.append(1)
        moduli.append(q)
    return Product(timing, tuple(moduli), padding)


def for_width(n):
    if type(n) is not int or n < 4:
        raise ValueError("width too small")
    bits = (n-1).bit_length()
    block = clock(bits).width
    count = ((n-4)//block+1)//2
    if not count:
        raise ValueError("width too small")
    return build(bits, count, n-(2*count-1)*block)
