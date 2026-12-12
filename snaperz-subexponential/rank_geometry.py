"""Median coordinates for the graph of individual Snaperz particle gates."""

from itertools import accumulate

from depth_layers import depths, state


def labels(d):
    """Sparse set of cut coordinates of a valid depth word (one-based ranks)."""
    return frozenset((i+1, tuple(min(a, x) for x in accumulate(d[i:], min)))
                     for i in range(1, len(d)) for a in range(1, d[i]+1))


def word(n, events):
    """Inverse on realizable sets. This does not test realizability."""
    result = [0]*n
    for j, shape in events:
        result[j-1] = max(result[j-1], shape[0])
    return tuple(result)


def distance(x, y):
    if len(x) != len(y):
        raise ValueError("width mismatch")
    return len(labels(depths(x)) ^ labels(depths(y)))


def middle(x, y, z):
    """The unique simultaneous shortest-path median."""
    if len(x) != len(y) or len(x) != len(z):
        raise ValueError("width mismatch")
    a, b, c = (labels(depths(w)) for w in (x, y, z))
    return state(word(len(x), a & b | a & c | b & c))


def to_intersection(d, common):
    """Return one-based gate indices. A decrement of entry j uses H_(j-1)."""
    d = list(d)
    for a in range(len(d)-1, 0, -1):
        for i in range(1, len(d)):
            if d[i] == a and a > common[i]:
                assert d[i-1] == a-1 and (i+1 == len(d) or d[i+1] <= a)
                d[i] -= 1
                yield i


def shortest(x, y):
    """Construct a shortest gate word without searching the graph."""
    if len(x) != len(y):
        raise ValueError("width mismatch")
    a, b = depths(x), depths(y)
    common = word(len(x), labels(a) & labels(b))
    return tuple(to_intersection(a, common)) + tuple(to_intersection(b, common))[::-1]


def projection(x):
    """Nearest point of the interval from all ones to the root."""
    return state(tuple(accumulate(depths(x)[::-1], min))[::-1])


def column_height(x):
    first_zero = next((i for i, a in enumerate(x) if not a), len(x))
    return x[0]+first_zero-1


def median_step(peak):
    """Three higher columns forcing a phase of a nonroot (M,0,...) column."""
    from arithmetic_return_family import inverse_sweep
    from snaperz import sweep

    m = peak[0]
    if m == len(peak) or peak[1] or m < 2:
        raise ValueError("expected a nonroot column peak")
    c = next(i-1 for i in range(2, len(peak)) if peak[i])
    hit = peak
    for _ in range(c):
        hit = sweep(hit)
    h, b, v = m-c, hit[c]-1, hit[c+2:]
    assert b > 0 and hit == (h,)+(1,)*(c-1)+(b+1, 0)+v
    plus = (h+1,)+(1,)*(c-1)+(b, 0)+v
    minus = (h,)+(1,)*(c-1)+(b, 1)+v
    tail = v
    for _ in range(c):
        tail = sweep(tail)
    high = (m+b,)+(0,)*(c+1)+tail
    third = high
    for _ in range(c):
        third = inverse_sweep(third)
    return dict(radius=c, hit=hit, plus=plus, minus=minus, high=high, third=third)
