"""One-sided period certificates for literal rank intervals. See rank-wall.md."""

from math import comb
from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


class Certificate(NamedTuple):
    ambiguous: tuple
    decreasing: tuple
    retained: tuple
    phase: int
    deviations: int
    choices: int
    multiplier: int


def step(row, wall, side):
    """Advance the left occupancy in inverse time or the right one forward."""
    if side not in (-1, 1) or not 0 <= wall < len(row):
        raise ValueError("invalid moving wall")
    if side < 0:
        if any(row[wall+1:]):
            raise ValueError("particle above the wall")
        return inverse_sweep(row[:wall+1]) + row[wall+1:]
    if any(row[:wall]):
        raise ValueError("particle below the wall")
    after = sweep((row[wall]+1,) + row[wall+1:])
    return row[:wall] + (after[0]-1,) + after[1:]


def cut(paths, j, side):
    """One-based rank j, include both endpoint rows in paths."""
    n = len(paths)
    if side not in (-1, 1) or not 1 < j < n:
        raise ValueError("expected an internal rank and a side")
    ranks = range(1, j) if side < 0 else range(j+1, n+1)
    y = tuple(paths[j])
    times = range(len(y))
    if side < 0:
        times = reversed(times)
        y = y[::-1]
    rows = []
    for t in times:
        row = [0]*n
        for i in ranks:
            row[paths[i][t]] += 1
        rows.append(tuple(row))
    return rows, y[1:]


def certificate(paths, j, d, side):
    """Measure direct dependencies and scalar order reversals at each site."""
    y = paths[j]
    if not 1 <= d < len(y) or any(y[t] != y[t-d] for t in range(d, len(y))):
        raise ValueError("the shared path must have period d")
    rows, _ = cut(paths, j, side)
    n = len(paths)
    mass = sum(rows[0])
    ambiguous = []
    decreasing = []
    for i in range(n):
        tables = {}
        for t, (x, z) in enumerate(zip(rows, rows[1:])):
            table = tables.setdefault((t % d, x[:i]), {})
            if table.setdefault(x[i], z[i]) != z[i]:
                ambiguous.append(i)
                break
        else:
            for table in tables.values():
                values = [table[k] for k in sorted(table)]
                if any(a > b for a, b in zip(values, values[1:])):
                    decreasing.append(i)
                    break
    retained = tuple(sorted(set(decreasing) | set(ambiguous) | {i+1 for i in ambiguous}))
    r = len(retained)

    def changes(phase):
        samples = rows[phase::d]
        low = {i: min(x[i] for x in samples) for i in retained}
        return max(sum(x[i] > low[i] for i in retained) for x in samples)

    k, phase = min((changes(a), a) for a in range(d))
    bound = sum(comb(r, u)*comb(mass, u) for u in range(k+1))
    # A component has one ending cut, and a retained component consists
    # of one more site than its number of ambiguous edges.
    charges = r-len(ambiguous) + (n-r)*(mass+1)
    return Certificate(tuple(ambiguous), tuple(decreasing), retained,
                       phase, k, bound, 1 + bound*charges)
