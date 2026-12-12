"""Recognize, count and jump in towers retaining literal physical prefixes."""

from dataclasses import dataclass
from math import lcm

from arithmetic_return_family import inverse_sweep
from controlled_peak import positions
from peak_gap_tower import Piece, _compress, _factors, _length, _primitive
from snaperz import catalan_number, states


def _step(y, symbol):
    # None is an unconstrained tick. Zero requires an empty receiving site.
    if symbol is not None and (symbol == -1) != bool(y[0]):
        return None
    z = inverse_sweep(y)
    return (z[0]+(symbol or 0),)+z[1:]


def _signal(y, k):
    if not y[k-1]:
        return None
    return -1 if k < len(y) and y[k] else y[k-1]-1


def _piece(y, part, k, final):
    """Emit the first k sites and one signal, with a mask of contacted cuts."""
    path = [y]
    rows = []
    signals = []
    contacts = 0
    h = len(part.bits)
    while len(rows) < part.length:
        rows.append(y[:k])
        signals.append(y[-1] if final else _signal(y, k))
        surplus = len(y)-sum(y)
        for i in range(k):
            surplus += y[i]-1
            if not surplus:
                contacts |= 1 << i
        y = _step(y, part.bits[(len(rows)-1) % h])
        if y is None:
            return None
        path.append(y)
        if y == path[0] and len(rows) % h == 0:
            y = path[part.length % len(rows)]
            break
    return (y, Piece(tuple(rows), part.length),
            Piece(tuple(signals), part.length), contacts)


@dataclass(frozen=True)
class Level:
    width: int
    cap: tuple
    period: int
    driver: tuple
    primes: tuple
    trace: tuple
    contacted: bool


@dataclass(frozen=True)
class Tower:
    """All phase indices use inverse time. The final signal is terminal occupancy."""

    levels: tuple

    @property
    def period(self):
        return self.levels[-1].period

    @property
    def erodible(self):
        return all(level.contacted for level in self.levels)

    @property
    def terminal_period(self):
        return _length(self.levels[-1].driver)

    def visits(self, ticks):
        """Count terminal ones in inverse sweeps at times 0 through ticks-1."""
        if type(ticks) is not int or ticks < 0:
            raise ValueError("nonnegative tick count required")
        q, r = divmod(ticks, self.terminal_period)
        total = 0
        for part in self.levels[-1].driver:
            k = min(part.length, r)
            total += q*part.ones(part.length)+part.ones(k)
            r -= k
        return total

    def at(self, ticks):
        """Return the state at any signed number of inverse sweeps."""
        if type(ticks) is not int:
            raise ValueError("integer tick count required")
        out = []
        for level in self.levels:
            t = ticks % _length(level.trace)
            for part in level.trace:
                if t < part.length:
                    out.extend(part.bits[t % len(part.bits)])
                    break
                t -= part.length
        return tuple(out)


def _extend(level, added, cap, final, max_period, max_breaks):
    y = initial = added+cap
    k = len(added)
    mask = 0
    trace = []
    driver = []
    for q in range(1, catalan_number(len(y))+1):
        for part in level.driver:
            result = _piece(y, part, k, final)
            if result is None:
                return None
            y, a, b, contact = result
            trace.append(a)
            driver.append(b)
            mask |= contact
        if y == initial:
            break
    else:
        raise AssertionError("an accepted permutation path must return")
    primes = tuple(sorted(set(level.primes).union(_factors(q))))
    trace = _primitive(tuple(trace), primes)
    driver = _primitive(tuple(driver), primes)
    if not final:
        driver = _compress(driver, max_period, max_breaks)
        if driver is None:
            return None
    return Level(level.width+k, cap, lcm(level.period, _length(trace)),
                 driver, primes, trace, mask == (1 << k)-1)


def _caps(h, bound):
    """List parked caps of deficit h."""
    for c in range(h, bound+1):
        for y in states(c+1):
            if y[0] == h+1:
                yield y[1:]


def count(state, max_row, max_cap, max_period, max_breaks):
    """Find a chain of physical prefix extensions, or return None.

    At each step add k>0 retained sites and append c>=0 temporary sites,
    where k+c <= max_row and c <= max_cap. Every proper level must have
    a primitive cut signal partitionable with at most max_breaks breaks
    into pieces of periods <= max_period. The last level has c=0 and
    its terminal word is unrestricted. Temporary words may be nonerodible.
    """
    x = tuple(state)
    positions(x)
    if not all(type(u) is int for u in (max_row, max_cap, max_period, max_breaks)):
        raise ValueError("integer bounds required")
    if min(max_row, max_period) < 1 or min(max_cap, max_breaks) < 0:
        raise ValueError("invalid bounds")
    base = Level(0, (), 1, (Piece((None,), 1),), (), (), True)
    paths = [[(base,)]]
    h = 0
    for j, a in enumerate(x, 1):
        h += a-1
        final = j == len(x)
        paths.append([])
        for cap in _caps(h, 0 if final else min(max_cap, max_row-1)):
            for m in range(max(0, j+len(cap)-max_row), j):
                for path in paths[m]:
                    level = _extend(path[-1], x[m:j], cap, final, max_period, max_breaks)
                    if level is not None:
                        paths[j].append(path+(level,))
                        break
                else:
                    continue
                break
    if paths[-1]:
        return Tower(paths[-1][0][1:])
    return None
