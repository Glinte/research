"""Canonical gap lower bounds shared by all larger widths."""

import argparse
from dataclasses import dataclass

from snaperz import sweep


@dataclass(frozen=True)
class Peak:
    gap: int
    time: int
    rank: int
    site: int


def eroded_rows(width, horizon):
    """Yield G^t O_width and the least seed width exposing each rank.

    At time t the j-th entry (one-based) of the second tuple is
    min{k : |G^t O_k| >= j}. Stop before the empty row.
    """
    if width < 1 or horizon < 0:
        raise ValueError("positive width and nonnegative time required")
    x = (1,) * width
    first = tuple(range(1, width + 1))
    for t in range(horizon + 1):
        yield x, first
        if t == horizon:
            break
        y = sweep(x)
        x = y[:-1] if y[-1] else y
        if not x:
            break
        first = tuple(first[j + bool(a)] for j, a in enumerate(x))


def peaks(width, horizon):
    """Yield (n, witness) whenever the bound strictly increases with n.

    The witness is valid simultaneously at every width >= n. Include
    the surviving eroder's sentinel gap only when it is internal there.
    """
    best = [None] * (width + 1)
    for t, (x, first) in enumerate(eroded_rows(width, horizon)):
        rank = site = 0
        for j, a in enumerate(x + (1,)):
            if not a:
                continue
            if 0 < rank < width:
                n = max(rank + 1, first[rank - 1])
                if best[n] is None or j - site > best[n].gap:
                    best[n] = Peak(j - site, t, rank, site)
            rank += a
            site = j
    record = 0
    for n, event in enumerate(best):
        if event and event.gap > record:
            record = event.gap
            yield n, event


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", type=int)
    parser.add_argument("horizon", type=int)
    args = parser.parse_args()
    for n, event in peaks(args.width, args.horizon):
        print(n, event.gap, event.time, event.rank, event.site)
