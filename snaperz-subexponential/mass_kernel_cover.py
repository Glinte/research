"""Descending contact times from a single stopped prefix."""

from dataclasses import dataclass
from math import inf

from peak_gap_code import descend


@dataclass(frozen=True)
class Group:
    """Time at one site, ending in a drop or a permanent stall."""
    site: int
    pushes: int
    idle: int | float
    free: int | float


def scanner(x, i):
    """Return all contact times towards rank one, plus groups in marker order.

    x lists particle sites. Rank i is one-based. The first i particles
    suffice even if a larger occupied suffix is present.
    """
    if not 1 <= i <= len(x) or x[0] < 0 or any(a > b for a, b in zip(x, x[1:])):
        raise ValueError("need a nonempty ordered row and an existing rank")
    site = x[i-1]
    prefix = [0]*site
    for v in x[:i-1]:
        if v < site:
            prefix[v] += 1
    u = tuple(prefix)
    mass = sum(u)
    times = [inf]*(i-1)
    for k in range(mass+1, i):
        times[k-1] = i-k
    credit = i-mass-1
    groups = []
    tick = 0
    while u and mass:
        site = len(u)
        pushes = idle = 0
        seen = set()
        while True:
            if u in seen:
                groups.append(Group(site, pushes, inf, inf))
                return tuple(times), tuple(groups)
            seen.add(u)
            tick += 1
            v, drop = descend(u)
            if sum(v) < mass:
                times[mass-1] = max(tick, i-mass)
                mass -= 1
                if not drop:
                    assert not idle
                    pushes += 1
            else:
                idle += 1
            u = v
            if drop:
                break
        groups.append(Group(site, pushes, idle, max(idle-credit, 0)))
        credit = max(credit-idle, 0)
    return tuple(times), tuple(groups)


def erasure(x):
    """Full erasure clock, computed by scanning from one virtual rank."""
    ranks = tuple(j for j, a in enumerate(x) for _ in range(a))
    if len(ranks) != len(x) or any(v > j for j, v in enumerate(ranks)):
        raise ValueError("need a Catalan input")
    if not x:
        return 0
    times, _ = scanner(ranks+(len(x),), len(x)+1)
    return times[0]
