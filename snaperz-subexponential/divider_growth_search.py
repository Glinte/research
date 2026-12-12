"""Exhaustive search for constant-input divider clocks at short tick lengths."""

from math import gcd
from typing import NamedTuple

from divider_growth_clock import drive
from divider_order import _output, _planes
from frontier_divider import advance


class Table(NamedTuple):
    idle: tuple
    active: tuple


def _bound(ticks):
    if (type(ticks) is not int or ticks < 4 or ticks & (ticks-1)
            or ticks.bit_length() % 2 == 0):
        raise ValueError("use a positive power of four")
    return 1 << (ticks.bit_length()//2)


def normalize(ticks, state):
    """Reduce an active orbit to a prefix of twos and a three, if nontrivial."""
    bound = _bound(ticks)
    for _ in range(4):
        if 3 in state[:bound]:
            j = state.index(3)
            shift = sum((2-b)*(i & -i)**2 for i, b in enumerate(state[:j], 1))
            tail = state[j+1:]
            for _ in range(shift):
                tail = advance(tail)
            return (2,)*j+(3,)+tail
        state = drive(state, 1, ticks)[0]
    return None


def _append(ticks, table, b):
    """Track both pulse traces, repeating the active orbit until the new digit returns."""
    m = sum(w.bit_count() for w in table.active)
    idle, active = [], []
    for _ in range(4//gcd(4, m)):
        for u, v in zip(*table):
            idle.append(_output(b, *_planes(ticks, u)))
            active.append(_output(b, *_planes(ticks, v)))
            b = (b-v.bit_count()) % 4
    return Table(tuple(idle), tuple(active))


def search(ticks, limit=None, first=None, minimum=1):
    """Yield (digits, cycle length, idle sum, active sum, constant idle count).

    At 4, 16 and 64 ticks the default depth covers every admissible length.
    For longer drives give an explicit limit. 'first' fixes the first three's
    position, starting from one. 'minimum' bounds the desired cycle length.
    """
    bound = _bound(ticks)
    if limit is None:
        if ticks > 64:
            raise ValueError("give a depth limit for longer drives")
        limit = {4: 3, 16: 7, 64: 16}[ticks]
    if first is not None and not 1 <= first <= bound:
        raise ValueError("first trigger out of range")

    def visit(z, table):
        r = len(table.active)
        remaining = limit-len(z)
        if (r << (remaining+1)) < minimum:
            return
        a = tuple(w.bit_count() for w in table.idle)
        b = sum(w.bit_count() for w in table.active)
        if r >= minimum and (sum(a)+b) % 2:
            yield z, r, sum(a), b, len(set(a)) == 1
        if remaining and all(x % 4 == 0 for x in a):
            for d in range(gcd(4, b)):
                yield from visit(z+(d,), _append(ticks, table, d))

    for j in range(1, min(bound, limit)+1):
        if first is None or j == first:
            z = (2,)*(j-1)+(3,)
            table = Table((0,), ((1 << ticks)-1,))
            for d in z:
                table = _append(ticks, table, d)
            yield from visit(z, table)


def maxima(ticks):
    """Maximum cycle length, and maximum with equal counts on all idle blocks."""
    best = uniform = 0
    for _, r, _, _, constant in search(ticks):
        best = max(best, r)
        if constant:
            uniform = max(uniform, r)
    return best, uniform


if __name__ == "__main__":
    for ticks in (4, 16, 64):
        print(ticks, maxima(ticks))
    print(next(search(256, limit=20, first=5, minimum=1024)))
