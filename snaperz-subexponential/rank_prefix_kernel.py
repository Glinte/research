"""Prefix multiplicity at the universal kernel cuts. See rank-prefix-kernel.md."""

from collections import deque

from arithmetic_return_family import CANONICAL_FAMILIES
from snaperz import states, sweep


def height(x):
    return max((i for i, v in enumerate(x) if v), default=-1)


def powers(w, q):
    """All width-w powers through q ordinary sweeps, with output heights."""
    data = {}
    for x in states(w):
        if x in data:
            continue
        orbit = [x]
        while (y := sweep(orbit[-1])) != x:
            orbit.append(y)
        p = len(orbit)
        k = min(p, q)
        heights = list(map(height, orbit))
        window = deque()
        for j in range(1, p + k):
            h = heights[j % p]
            while window and window[-1][1] <= h:
                window.pop()
            window.append((j, h))
            if j < k:
                continue
            i = j - k
            if window[0][0] <= i:
                window.popleft()
            data[orbit[i]] = orbit[(i + q) % p], window[0][1]
    return data


def bridge(v, kernel, table):
    """Next pre-close suffix, clock, height at close and through next pre-close."""
    d, q = 2 * kernel - 1, CANONICAL_FAMILIES[kernel].q
    a, z = v[0], v[1:]
    first = kernel - 1 if not any(z) else kernel + 1 + height(sweep(z))
    high = first
    for _ in range(d):
        z = sweep(z)
        if any(z):
            high = max(high, kernel + 1 + height(z))
    u = (0,) + z
    for _ in range(a):
        u = sweep((1 + u[0],) + u[1:])
        high = max(high, kernel + height(u))
    end, h = table[u]
    return end, d + q + a, first, max(high, kernel + h)


def peak_gap(records):
    """Most marked close ticks in one run strictly below the cycle's peak."""
    peak = max(high for first, high in records)
    best = run = 0
    for first, high in records * 2:
        if first < peak:
            run += 1
            best = max(best, run)
        if high == peak:
            run = 0
    return best


def census(w, kernel=16):
    """Maximum on all suffix cycles and the full packed lap's multiplicity."""
    if kernel not in (2, 4, 8, 16) or w < 1:
        raise ValueError("use a positive suffix width and a kernel with a free run")
    table = powers(w, CANONICAL_FAMILIES[kernel].q)
    visited = set()
    bound = packed = 0
    root = (w,) + (0,) * (w - 1)
    for v in table:
        if v in visited:
            continue
        records = []
        x = v
        while x not in visited:
            visited.add(x)
            x, _, first, high = bridge(x, kernel, table)
            records.append((first, high))
        assert x == v
        bound = max(bound, peak_gap(records))
        if root in visited and not packed:
            packed = len(records)
    return bound, packed


if __name__ == "__main__":
    import sys

    for w in range(1, int(sys.argv[1]) + 1):
        print(w, *census(w), flush=True)
