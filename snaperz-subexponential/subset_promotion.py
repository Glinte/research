"""Promotion of subset chains. Bit j labels value j+1 in the note."""

from collections import Counter
from itertools import accumulate
from operator import or_


def chain(p):
    """Prefix masks of a zero-based 231-avoiding permutation."""
    return tuple(accumulate((1 << j for j in p), or_, initial=0))


def first_hole(s):
    """One-bit mask for the least omitted value."""
    return (s + 1) & ~s


def blocker(s):
    """First selected value after the hole, or zero."""
    high = s & (s + 1)
    return high & -high


def allowed(s, n):
    """Mask of possible labels on a cover out of s."""
    return ((blocker(s) or (1 << n)) - 1) & ~s


def successors(s, n):
    bits = allowed(s, n)
    while bits:
        bit = bits & -bits
        yield s | bit
        bits -= bit


def diamond(y):
    """Bottom, parent, child, top at a noninitial subset y."""
    v = blocker(y)
    if not v:
        raise ValueError("the initial interval has no parent")
    x = y ^ v
    u = first_hole(y)
    return x, x | u, y, y | u


def ancestry(y):
    """All nonroot vertices from y toward the root at its own rank."""
    while blocker(y):
        yield y
        y = diamond(y)[1]


def label(y, n):
    """The median coordinate of the edge to y's parent. Ranks start at 1."""
    stack = y & (y + 1)
    if not stack:
        raise ValueError("the initial interval has no label")
    last = []
    while stack:
        last.append(stack.bit_length() + len(last))
        stack ^= 1 << (stack.bit_length() - 1)
    i = y.bit_count()
    return i + 1, tuple(sum(t >= j for t in last) for j in range(i+1, n+1))


def gate(x, y, z):
    """New middle of a valid two-step path x < y < z."""
    lo, hi = sorted((x ^ y, y ^ z))
    return y if x & (hi-1) != lo-1 else y ^ lo ^ hi


def promote(path):
    out = list(path)
    for i in range(1, len(out)-1):
        out[i] = gate(out[i-1], out[i], out[i+1])
    return tuple(out)


def packed(n):
    if n < 1:
        raise ValueError("positive width required")
    return chain(range(n-1, -1, -1))


def cycle(start):
    path = start
    while True:
        yield path
        path = promote(path)
        if path == start:
            break


def flows(start):
    """Count ordinary phases, and both directions across each diamond."""
    vertices, covers, up, down = (Counter() for _ in range(4))
    for path in cycle(start):
        vertices.update(path)
        covers.update(zip(path, path[1:]))
        for y, z in zip(path, promote(path)):
            if y < z:
                up[z] += 1
            if y > z:
                down[y] += 1
    return vertices, covers, up, down


def expand(n, period, weights):
    """Straight path plus signed diamond boundaries, over the integers."""
    result = Counter({((1 << i)-1, (2 << i)-1): period for i in range(n)})
    for s, weight in weights.items():
        x, p, y, z = diamond(s)
        result[x, y] += weight
        result[y, z] += weight
        result[x, p] -= weight
        result[p, z] -= weight
    return result


def coefficients(vertices):
    """Subtree totals of a vertex count at each rank."""
    weights = Counter()
    for s, count in vertices.items():
        for y in ancestry(s):
            weights[y] += count
    return weights


def chain_count(n, support):
    """Count complete paths using only the supplied subsets."""
    ways = Counter({0: 1})
    for s in sorted(support):
        for v in successors(s, n):
            if v in support:
                ways[v] += ways[s]
    return ways[(1 << n)-1]
