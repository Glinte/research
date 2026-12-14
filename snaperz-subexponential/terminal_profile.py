"""Translate between the clipped last-prime cut and the two used code lists."""

from prime_slices import unpack
from terminal_word import Front


def cut(x):
    """The lower-copy bit and length before the clipped last prime."""
    n = len(x)
    return bool(x[-1]), len(unpack(x[:n-x[-1]])[0])


def is_mark(n, previous, current, next_change):
    """The first different value after current must be supplied."""
    lower, z = current
    return (not (lower and z == n-2)
            and (previous[0] != lower or previous[1] > z)
            and (next_change[0] != lower or next_change[1] > z))


def full_length(a):
    return len(a.digits)+1 if a.head else 0


def encode(a, b, z):
    """Cut trace of an interval, including both endpoints."""
    outside = a.deficit is None
    if outside:
        k, j = full_length(a), full_length(b)
        ticks = k+2+2*j-b.head-int(a.lower)
    else:
        k, j = len(a.digits), len(b.digits)
        ticks = k+j+sum(b.digits)
    delta = [0]*(ticks+1)
    t = 1
    for value in ((a.head,)+a.digits)[:k]:
        t += value
        delta[t] += 1
    t = ticks
    for i in range(j):
        if i:
            t -= 1+b.digits[i-1]
        delta[t] -= 1
    if outside:
        delta[k+1] += int(a.lower)
        if b.lower:
            delta[k+2] -= 1
    trace = []
    lower = a.lower
    for t, change in enumerate(delta):
        z += change
        if outside:
            if t == k+1:
                lower = not a.lower
            elif t > k+1:
                lower = b.lower
        trace.append((lower, z))
    return trace


def head(trace):
    """Head of a mark from the time until the next cut change."""
    return next(i-1 for i, pair in enumerate(trace) if pair != trace[0])


def decode(n, trace, next_head):
    """Two Front values from one actual marked interval and the next head."""
    first, z = trace[0]
    last, zz = trace[-1]
    ticks = len(trace)-1
    external = any(lower != first for lower, _ in trace)
    rises, falls = [], []
    for t, ((_, p), (_, q)) in enumerate(zip(trace, trace[1:]), 1):
        if p < q:
            rises.extend([t]*(q-p))
        elif q < p:
            falls.extend([ticks-t+1]*(p-q))
    falls.reverse()
    if external:
        rises = rises[:n-2-first-z]
        falls = falls[:n-2-last-zz]
    a = head(trace)
    left = tuple(y-x for x, y in zip(rises, rises[1:]))
    right = tuple(y-x-1 for x, y in zip(falls, falls[1:]))
    if external:
        return Front(first, a, left, None), Front(last, next_head, right, None)
    i = rises[-1]-len(rises)
    j = next_head+sum(right)+1-len(falls)
    s = ticks-rises[-1]-falls[-1]
    h = i+j+s-2
    return (Front(first, a, left+(j+s,), h),
            Front(last, next_head, right+(i+s,), h))


def parse(n, values):
    """Parse a complete cyclic cut trace, indexing marks by their tick."""
    m = len(values)
    i = next(i for i in range(m) if values[i] != values[i-1])
    indices = []
    change = values[i]
    for j in range(i+m-1, i-1, -1):
        u = j % m
        if values[u] != values[(u+1) % m]:
            change = values[(u+1) % m]
        if is_mark(n, values[u-1], values[u], change):
            indices.append(u)
    indices.sort()
    blocks = {}
    for t, u in zip(indices, indices[1:]+[indices[0]+m]):
        blocks[t] = [values[j % m] for j in range(t, u+1)]
    return {t: decode(n, blocks[t], head(blocks[u]))
            for t, u in zip(indices, indices[1:]+indices[:1])}
