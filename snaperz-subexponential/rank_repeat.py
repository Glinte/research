"""Variable positions needed to reproduce a mark in a periodic rank interval."""

from math import comb
from typing import NamedTuple


class Section(NamedTuple):
    width: int
    span: int
    product: int
    product_span: int
    multiplier: int


def variables(path, d):
    """Phases at which the values are not all identical."""
    return {t % d for t in range(d, len(path)) if path[t] != path[t-d]}


def dependencies(paths, j, d, side):
    """Trace both directions of the sweep on the selected side of rank j."""
    n = len(paths)
    if side not in (-1, 1) or not 1 < j < n or not 1 <= d < len(paths[j]):
        raise ValueError("use an internal rank, a positive period and side -1 or 1")
    if len({len(path) for path in paths.values()}) != 1 or variables(paths[j], d):
        raise ValueError("equal path lengths and a periodic central particle required")
    ranks = range(j+side, n+1 if side == 1 else 0, side)
    changing = {i: variables(paths[i], d) for i in ranks}
    y = paths[j]
    pending = [(j+side, (t-(side == 1)) % d) for t in range(1, d+1)
               if y[t] == y[t-1]]
    live = {i: set() for i in ranks}
    while pending:
        i, t = pending.pop()
        if i not in changing or t not in changing[i] or t in live[i]:
            continue
        live[i].add(t)
        # Forward to this value and backward from the next update.
        for u in (t, (t+1) % d):
            v = (u-1) % d
            pending.extend(((i-1, u), (i, v), (i, u), (i+1, v)))
    return live


def section(paths, j, d, side):
    """Minimize live ranks or alphabet product, breaking ties by time span."""
    live = dependencies(paths, j, d, side)
    best = [(0, 0)]*d
    sizes = [(1, 0)]*d
    for i, phases in live.items():
        new, counts = [], []
        for t in range(d):
            w, span = best[(t+side) % d]
            w, span = min(best[t], (w, span+1))
            new.append((w+int(t in phases), span))
            p, span = sizes[(t+side) % d]
            p, span = min(sizes[t], (p, span+1))
            if t in phases:
                p *= len(set(paths[i][t::d]))
            counts.append((p, span))
        best, sizes = new, counts
    width, span = min(best)
    product, product_span = min(sizes)
    patterns = comb(len(paths)-1+width, width)
    # If too short for patterns+1 sections, the entire mask length works.
    q = min(patterns+(span+d-1)//d, product+(product_span+d-1)//d)
    return Section(width, span, product, product_span, q+1)
