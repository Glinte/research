"""A single physical site of the exponential counter at any signed sweep time."""

from dataclasses import dataclass
from functools import cache

from arithmetic_return_family import inverse_sweep
from frontier_counter import (
    LENGTH,
    MARK,
    MASS,
    PRICE,
    SHAPES,
    SPACING,
    ZEROS,
    CounterCycle,
    advance,
    pad,
    power,
    read,
    symbols,
    trim,
    verify,
)
from snaperz import sweep
from ternary_jump import unrank

STEP = SPACING+1
COST = PRICE*LENGTH + MASS


@cache
def _symbols(code):
    return symbols(code)


def letter(code, offset):
    """The actual letter at a given offset in a compressed symbol."""
    for x, zeros in zip(_symbols(code), ZEROS, strict=True):
        if not offset:
            return x
        if offset <= zeros:
            return 0
        offset -= zeros+1
    raise IndexError(offset)


def _delay(shape, steps):
    return trim(power(pad(shape), PRICE*steps))


def locate(shape, code, ticks):
    """Completed scans, current controller and time within the next scan."""
    done = 0
    for x, zeros in zip(_symbols(code), ZEROS, strict=True):
        if ticks < PRICE+x:
            return done, shape, ticks
        _, shape = read(shape, x)
        done += 1
        ticks -= PRICE+x
        if ticks < PRICE*zeros:
            n, rest = divmod(ticks, PRICE)
            return done+n, _delay(shape, n), rest
        shape = _delay(shape, zeros)
        done += zeros
        ticks -= PRICE*zeros
    raise ValueError("outside one symbol")


def phase(n, index):
    """Controller and symbol queue just before symbol step index."""
    passes, steps = divmod(index, n+1)
    data = unrank(n, passes)
    if not steps:
        return MARK, data
    prefix = advance(data[:steps])
    return prefix[-1], data[steps:] + (MARK,) + prefix[:-1]


def _injection(x):
    return sweep((x[0]+1,) + x[1:])


def _residual(e, shape, active, inactive):
    """Residual triangle just after the fixed zero. Padded to ten cells."""
    z = shape + (0,)*(10-len(shape))
    if not inactive:
        return (e,) + inverse_sweep(z)[:-1]
    y = (0,) + z[:-1]
    for _ in range(active):
        y = _injection(y)
    for _ in range(3*inactive):
        y = sweep(y)
    return y


def tail_site(e, shape, active, inactive, r, index):
    """Retimed observation for a site at or after the fixed zero."""
    if index >= 12:
        return 0
    a = 1 if inactive else 2+active
    z = _residual(e, shape, active, inactive)
    word = (0, 0) + inverse_sweep(z)
    for _ in range(min(r, a)):
        word = _injection(word)
    if r > a:
        word = sweep(word)
    return word[index]


@dataclass(frozen=True)
class Section:
    circle: tuple
    cursor: int
    shape: tuple
    inactive: int
    remainder: int
    returns: int

    def entry(self, j):
        """Current scan's input queue, zero-based."""
        i, k = divmod(j+self.cursor, LENGTH)
        return letter(self.circle[i], k)

    def positive(self, j):
        """Code before the fixed zero in the current head-one section."""
        i, k = divmod(j+self.inactive, STEP)
        return 1 if k else 2+self.entry(i)

    def retimed(self, site, fixed):
        """Site of the ordinary state min(site,fixed) ticks later."""
        r = self.remainder
        a = self.positive(0)
        if site == 0:
            return a+3-r if r else 1
        if site == 1:
            return 0 if not r else self.positive(1)+1
        if site < fixed:
            return 0 if not r else self.positive(site) + (r <= a)
        return tail_site(self.entry(fixed//STEP), self.shape, self.entry(0),
                         self.inactive, r, site-fixed)


def section(n, t):
    """Find the section containing t, with its start at t-remainder."""
    if type(n) is not int or n < 1:
        raise ValueError("positive trit count required")
    verify()
    macro, remainder = divmod(t, COST)
    c, queue = phase(n, macro)
    cursor, shape, delta = locate(SHAPES[c], queue[0], remainder)
    x = letter(queue[0], cursor)
    if delta < 4+x:
        inactive, r = 0, delta
    else:
        turns, r = divmod(delta-4-x, 3)
        inactive = turns+1
    returns = (macro*LENGTH+cursor)*STEP + inactive
    return Section(queue+(c,), cursor, shape, inactive, r, returns)


def site(n, t, j):
    """Cell j at ordinary sweep time t from the counter's compressed root."""
    cycle = CounterCycle(n)
    if type(j) is not int or not 0 <= j < cycle.width:
        raise IndexError(j)
    fixed = STEP*cycle.slots
    if j >= fixed+12:
        return 0
    return section(n, t-min(j, fixed)).retimed(j, fixed)


def head_visits(n, start, duration):
    """Head-one observations at start+1 through start+duration."""
    if duration < 0:
        raise ValueError("negative duration")
    return section(n, start+duration).returns - section(n, start).returns
