"""Recognize and count compatible erodible towers with short periodic pieces."""

from bisect import bisect_right
from dataclasses import dataclass
from itertools import accumulate
from math import lcm

from controlled_peak import positions
from mass_prefix import project
from snaperz import catalan_number
from two_cut import contacts, join, right_step, split


@dataclass(frozen=True)
class Piece:
    """The first length letters of the infinite repetition of bits."""
    bits: tuple
    length: int

    def ones(self, count):
        q, r = divmod(count, len(self.bits))
        return q*sum(self.bits)+sum(self.bits[:r])


def _length(word):
    return sum(t.length for t in word)


def _prefix(word, length):
    out = []
    for t in word:
        if not length:
            break
        k = min(length, t.length)
        out.append(Piece(t.bits[:k], k))
        length -= k
    if length:
        raise ValueError("word too short")
    return tuple(out)


def _first_mismatch(word, lag, start=0, cyclic=True):
    """First disagreement with a lag shift, optionally omitting wraparound."""
    ends = tuple(accumulate(t.length for t in word))
    n = ends[-1]
    limit = n if cyclic else n-lag
    i = start
    while i < limit:
        j = (i+lag) % n
        h, k = bisect_right(ends, i), bisect_right(ends, j)
        a, b = word[h], word[k]
        u, v = i+a.length-ends[h], j+b.length-ends[k]
        size = min(a.length-u, b.length-v, limit-i)
        period = lcm(len(a.bits), len(b.bits))
        for t in range(min(size, period)):
            if a.bits[(u+t) % len(a.bits)] != b.bits[(v+t) % len(b.bits)]:
                return i+t
        i += size
    return None


def _factors(q):
    p = 2
    while p*p <= q:
        if q % p == 0:
            yield p
            while q % p == 0:
                q //= p
        p += 1
    if q > 1:
        yield q


def _primitive(word, primes):
    n = _length(word)
    for p in primes:
        while n % p == 0 and _first_mismatch(word, n//p) is None:
            n //= p
    return _prefix(word, n)


def _compress(word, max_period, max_breaks):
    """Greedily minimize the number of pieces of bounded period."""
    ends = tuple(accumulate(t.length for t in word))
    n = ends[-1]
    out = []
    start = 0
    while start < n:
        if len(out) > max_breaks:
            return None
        stop = start
        for lag in range(1, min(n-start, max_period)+1):
            mismatch = _first_mismatch(word, lag, start, False)
            end = n if mismatch is None else mismatch+lag
            if end > stop:
                stop, period = end, lag
            if stop == n:
                break
        bits = []
        for t in range(start, start+period):
            j = bisect_right(ends, t)
            a = word[j]
            bits.append(a.bits[(t+a.length-ends[j]) % len(a.bits)])
        out.append(Piece(tuple(bits), stop-start))
        start = stop
    return tuple(out)


def _transmit(y, piece):
    """Run one periodic piece through the compatible control maps."""
    path = [y]
    bits = []
    mask = 0
    h = len(piece.bits)
    while len(bits) < piece.length:
        y = right_step(y, piece.bits[len(bits) % h])
        if y is None:
            return None
        bits.append(y[-1])
        mask |= contacts(y)
        path.append(y)
        if y == path[0] and len(bits) % h == 0:
            y = path[piece.length % len(bits)]
            break
    return y, Piece(tuple(bits), piece.length), mask


@dataclass(frozen=True)
class Level:
    width: int
    period: int
    driver: tuple
    primes: tuple
    active: tuple
    repeats: int


@dataclass(frozen=True)
class Tower:
    """Drivers start at positive time one."""

    levels: tuple

    @property
    def period(self):
        return self.levels[-1].period

    @property
    def terminal_period(self):
        return _length(self.levels[-1].driver)

    def visits(self, ticks):
        """Count terminal ones at times 1 through ticks."""
        if type(ticks) is not int or ticks < 0:
            raise ValueError("nonnegative tick count required")
        q, r = divmod(ticks, self.terminal_period)
        total = 0
        for t in self.levels[-1].driver:
            k = min(t.length, r)
            total += q*t.ones(t.length)+t.ones(k)
            r -= k
        return total

    def at(self, ticks):
        """Return the ordinary state after any signed number of sweeps."""
        if type(ticks) is not int:
            raise ValueError("integer tick count required")
        x = (1,)
        for a, b in zip(self.levels, self.levels[1:]):
            y = b.active
            n = ticks % (_length(a.driver)*b.repeats)
            for piece in _prefix(a.driver*b.repeats, n):
                y = _transmit(y, piece)[0]
            x = join(x, y)
        return x


def _extend(level, x, max_period, max_breaks, final):
    pair = split(x, level.width)
    if pair is None:
        return None
    y = start = pair[1]
    mask = 0
    pieces = []
    for q in range(1, catalan_number(len(y))+1):
        for part in level.driver:
            r = _transmit(y, part)
            if r is None:
                return None
            y, out, hits = r
            pieces.append(out)
            mask |= hits
        if y == start:
            break
    else:
        raise AssertionError("partial injection failed to return")
    if mask != (1 << (len(y)+1))-1:
        return None

    period = lcm(level.period, _length(level.driver)*q)
    primes = tuple(sorted(set(level.primes).union(_factors(q))))
    word = _primitive(tuple(pieces), primes)
    if not final:
        word = _compress(word, max_period, max_breaks)
        if word is None:
            return None
    return Level(len(x), period, word, primes, start, q)


def tower_count(state, max_added, max_period, max_breaks):
    """Find a compatible erodible chain, or None if none satisfies the bounds.

    Each lift adds at most max_added particles. Every proper level must
    have a primitive terminal word partitionable by at most max_breaks
    breaks into pieces of periods at most max_period. The last level
    has no such restriction.
    """
    x = tuple(state)
    positions(x)
    if not all(type(u) is int for u in (max_added, max_period, max_breaks)):
        raise ValueError("expected integer parameters")
    if max_added < 1 or max_period < 1 or max_breaks < 0:
        raise ValueError("invalid bounds")
    reached = {1: Level(1, 1, (Piece((1,), 1),), (), (), 1)}
    before = {}
    for j in range(2, len(x)+1):
        source = project(x, j)
        for i in range(j-1, max(0, j-max_added-1), -1):
            if i not in reached:
                continue
            level = _extend(reached[i], source, max_period, max_breaks, j == len(x))
            if level is not None:
                reached[j] = level
                before[j] = i
                break
    if len(x) not in reached:
        return None
    j = len(x)
    path = [reached[j]]
    while j > 1:
        j = before[j]
        path.append(reached[j])
    return Tower(tuple(reversed(path)))
