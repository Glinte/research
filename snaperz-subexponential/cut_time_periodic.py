"""Periodic ordinary realizations of one supplied full/stopped lower state loop."""

from collections import Counter
from dataclasses import dataclass

from cut_time_anchor import EMPTY, Trace, _extend_cycles
from cut_time_excursions import Tables, letter, normalize
from snaperz import height, states
from two_cut import contacts


@dataclass(frozen=True)
class Loop:
    """One primitive lower state lap, starting at its maximum last position."""

    mass: int
    level: int
    driver: Trace
    coverage: bool  # whether every proper cut has a lower contact

    @classmethod
    def from_rows(cls, rows):
        """For small explicit inputs. The last row steps to the first."""
        rows = tuple(rows)
        if not rows or not rows[0]:
            raise ValueError("nonempty loop required")
        m = len(rows[0])
        if any(len(x) != m for x in rows):
            raise ValueError("inconsistent widths")
        pivot = min(range(len(rows)), key=lambda t: height(rows[t]))
        rows = rows[pivot:] + rows[:pivot]
        seen = 0
        for x in rows:
            seen |= contacts(x)
        driver = Trace.pack(letter(x, y) for x, y in zip(rows, rows[1:] + rows[:1]))
        return cls(m, m-height(rows[0]), driver, seen == (1 << (m+1))-1)


@dataclass(frozen=True)
class Active:
    state: tuple
    multiplier: int
    trace: Trace
    mask: int


def active_loops(table, width):
    """One representative of each active orbit in a compiled excursion table."""
    visited = set()
    for v in states(width):
        if v in visited:
            continue
        x = v
        trace = EMPTY
        multiplier = mask = 0
        while x not in visited:
            visited.add(x)
            row = table[x]
            if row is None:
                break
            multiplier += 1
            trace = trace.then(row.trace)
            mask |= row.mask
            x = row.state
            if x == v:
                yield Active(v, multiplier, trace, mask)
                break


def cycle_census(loop, added):
    """Count ordinary upper cycles by (period, terminal visits, erodible)."""
    if type(added) is not int or added < 1:
        raise ValueError("positive added mass required")
    parts = normalize(loop.driver)
    if len(parts) != 1 or not loop.driver.length or not 0 <= loop.level < loop.mass:
        raise ValueError("nonempty excursion starting at its maximum required")
    budget = added + 1
    n = loop.mass + added
    deficit = loop.mass - 1 - loop.level
    table = Tables(budget).compile(parts[0], loop.level)
    out = Counter()
    if not deficit:
        counts = {}
        for closed in active_loops(table, budget):
            visits = closed.trace._count(n-1, counts)
            erodible = loop.coverage and closed.mask == (1 << added)-1
            out[closed.trace.length, visits, erodible] += 1
        return out

    partial = Counter()
    for width in range(1, budget+1):
        for closed in active_loops(table, width):
            partial[width, closed.trace.length] += 1
    # Since level < mass-1, upper cut mass-1 is always unbalanced.
    for (period, visits), copies in _extend_cycles(partial, budget, deficit).items():
        out[period, visits, False] += copies
    return out
