"""Read one side of a moving wall from adaptive support queries."""

from collections import defaultdict
from math import log2
from typing import NamedTuple

from rank_wall import cut


class Profile(NamedTuple):
    windows: int
    states: int
    queries: int
    errors: int
    bits_per_window: float


def decode(n, m, wall, side, read):
    """Recover the initial row. Wall and read(time, site) use inverse time.

    Inputs are promised consistent observations of m particles on one
    side of the rank. The wall includes the initial and final positions.
    """
    length = n+m
    if n < 1 or m < 1 or len(wall) <= length or side not in (-1, 1):
        raise ValueError("need a side, positive width and mass, and n+m ticks")
    if any(not 0 <= wall[t] < n for t in range(length+1)):
        raise ValueError("wall position outside the row")
    low = [int(read(0, i)) for i in range(n)]
    initial = low.copy()
    tag = [i if a else None for i, a in enumerate(low)]
    for t in range(1, length+1):
        if side < 0:
            left, right = 0, wall[t]
        else:
            left, right = wall[t-1], n-1
            low[left] += 1
        for i in range(right-1, left-1, -1):
            if not low[i]:
                continue
            if low[i+1]:
                low[i] += 1
                low[i+1] -= 1
            else:
                low[i+1], tag[i+1] = low[i]-1, tag[i]
                low[i], tag[i] = 1, None
            # Only a tagged right coordinate at lower bound zero
            # needs a query. Its value is final for this sweep.
            origin = tag[i+1]
            if origin is not None and low[i+1] == 0:
                if read(t, i+1):
                    low[i+1] = 1
                    initial[origin] += 1
                else:
                    tag[i+1] = None
        if side > 0:
            low[left] -= 1
        if sum(x is not None for x in tag) <= 1:
            break

    live = [i for i in tag if i is not None]
    rest = m-sum(initial)
    if len(live) > 1 or rest < 0 or (rest and not live):
        raise ValueError("inconsistent wall or support replies")
    if rest:
        initial[live[0]] += rest
    return tuple(initial)


def profile(paths, j, d, side, phase=0):
    """Count queries and fit one Bernoulli predictor per (offset, site)."""
    rows, _ = cut(paths, j, side)
    if side > 0:
        rows.reverse()
    wall = paths[j][::-1]
    if not 0 <= phase < d or any(wall[t] != wall[t-d] for t in range(d, len(wall))):
        raise ValueError("invalid phase or period")
    n, m = len(paths), sum(rows[0])
    length = n+m
    starts = range(phase, len(rows)-length, d)
    if not starts:
        raise ValueError("no complete window at this phase")
    counts = defaultdict(lambda: [0, 0])
    seen = set()
    for start in starts:
        def read(t, i):
            b = rows[start+t][i] > 0
            counts[t, i][b] += 1
            return b

        x = decode(n, m, wall[start:start+length+1], side, read)
        if x != rows[start]:
            raise AssertionError("incorrect reconstruction")
        seen.add(x)

    bits = sum(c*log2((a+b)/c) for a, b in counts.values() for c in (a, b) if c)
    return Profile(len(starts), len(seen), sum(map(sum, counts.values())),
                   sum(map(min, counts.values())), bits/len(starts))
