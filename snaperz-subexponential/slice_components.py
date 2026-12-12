"""Small exact checks for the component theorem in last-prime coordinates."""

from collections import Counter
from functools import cache

from prime_slices import transfer
from snaperz import catalan_number, states, sweep


@cache
def silent_cycle(x):
    """Return a canonical cycle label and period, or None at a terminal hit."""
    if not x:
        return (), 1
    y, least, h = x, x, 0
    while True:
        if y[-1]:
            return None
        y = sweep(y)
        least = min(least, y)
        h += 1
        if y == x:
            return least, h


def core_label(x):
    """Use only the original definition by permanently silent prefixes."""
    for k in range(len(x), -1, -1):
        if sum(x[:k]) == k:
            cycle = silent_cycle(x[:k])
            if cycle:
                return cycle


def component_sizes(total):
    """The predicted multiset of component sizes for physical width total+1."""
    e = [sum(core_label(x)[0] == () for x in states(i))
         for i in range(total+1)]
    counts = Counter()
    for s in range(total+1):
        r = total-s
        volume = sum(e[i]*catalan_number(r-i) for i in range(r+1))
        cycles = {silent_cycle(x) for x in states(s)} - {None}
        for _, h in cycles:
            counts[h*volume] += 1
    return counts


def components(total):
    """Enumerate components of the two permutations LR and s_N ... s_1."""
    seen = set()
    for m in range(total+1):
        for u in states(m):
            for v in states(total-m):
                if (u, v) in seen:
                    continue
                pending = [(u, v)]
                component = set()
                while pending:
                    a, b = pending.pop()
                    if (a, b) in component:
                        continue
                    component.add((a, b))
                    pending.extend(((sweep(a), sweep(b)), transfer(a, b, total)))
                seen.update(component)
                yield component


def clock_lift(n, h):
    """Enumerate the two bottom slices with an independent h-cycle."""
    if n < 1 or h < 1:
        raise ValueError("the width and period must be positive")
    seen = set()
    pending = [(0, 0, (1,)*n)]
    while pending:
        t, i, v = pending.pop()
        if (t, i, v) in seen:
            continue
        seen.add((t, i, v))
        pending.append(((t+1) % h, i, sweep(v)))
        if i:
            pending.append((t, 0, (1,)+v))
        elif v[0] == 1:
            pending.append((t, 1, v[1:]))
    return len(seen)
