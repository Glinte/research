"""Reconstruct cyclic Fuss sweeps from equality times between adjacent ranks."""

from typing import NamedTuple


class Block(NamedTuple):
    start: int
    length: int
    rise: int  # number of unit increases before the final reset
    forced: bool  # marker required on the last tick, or a free plateau


class Lift(NamedTuple):
    column: tuple[int, ...]
    required: tuple[bool, ...]
    allowed: tuple[bool, ...]
    blocks: tuple[Block, ...]


def extend(x, ties, k):
    """One cyclic transfer. For no ties the next column needs a separate offset."""
    q = len(x)
    if k < 1 or q == 0 or len(ties) != q or any(x[t] > x[t-1]+1 for t in range(q)):
        raise ValueError("invalid input trace")
    times = [t for t, tie in enumerate(ties) if tie]
    if not times:
        raise ValueError("isolated successor")
    column, required, allowed, blocks = [0]*q, [False]*q, [False]*q, []
    for t, r in zip(times, times[1:]+[times[0]+q]):
        if x[(t+1) % q] > x[t]:
            raise ValueError("a tied coordinate cannot rise")
        v = t+1
        while v < r and x[t]+v-t-x[v % q] < k:
            v += 1
        if v == r:
            required[(r-1) % q] = allowed[(r-1) % q] = True
        else:
            level = x[t]+v-t-k
            for s in range(v, r):
                if x[s % q] > level or (x[s % q] == level) != (s == r-1):
                    raise ValueError("the plateau must end at its first threshold hit")
                allowed[s % q] = True
        rise = min(v, r-1)-t
        blocks.append(Block(t, r-t, rise, v == r))
        for s in range(t, r):
            column[s % q] = x[t]+min(s-t, rise)
    return Lift(tuple(column), tuple(required), tuple(allowed), tuple(blocks))


def rebuild(markers, k, q):
    """All-contact path with one q-bit marker trace per adjacent pair."""
    if k < 1 or q < 1:
        raise ValueError("positive threshold and period required")
    columns = [(0,)*q]
    for i, ties in enumerate(markers):
        z, need, may, _ = extend(columns[-1], ties, k)
        right = markers[i+1] if i+1 < len(markers) else (False,)*q
        if len(right) != q or any((a and not b) or (b and not c)
                                  for a, b, c in zip(need, right, may)):
            raise ValueError("illegal following markers")
        if max(z) != k*(i+1):
            raise ValueError("missing contact")
        columns.append(z)
    return tuple(zip(*columns))


def physical(columns, k):
    """Positions of every kth particle at each physical sweep phase.

    The input is a closed sequence of Fuss *states*, starting at the
    diagonal code of a scalar state. Time zero for k=2 is staggered.
    """
    if k not in (1, 2):
        raise ValueError("expected one or two")
    q, m = len(columns), len(columns[0])
    p, shift = k*q, k*m-2+(k == 1)
    result = []
    for i in range(m):
        z = [None]*p
        for y in range(q):
            a, b = columns[y][i], columns[(y+1) % q][i]
            t = k*y+shift-a
            if k == 1:
                if b > a:
                    continue
                moved = a > columns[y-1][i]
                z[t % p] = a-moved
                start = t+1
            else:
                held = i+1 < m and columns[y][i+1] == a
                z[t % p] = a
                if held:
                    z[(t+1) % p] = a
                start = t+1+int(held)
            stop = k*(y+1)+shift-b
            for s in range(start, stop):
                z[s % p] = b+stop-s
        result.append(z)
    return tuple(zip(*result))
