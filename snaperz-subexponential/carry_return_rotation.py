"""Rotation and gap factors of the value correction, with zero-based labels."""

from carry_return_values import gate, packed, tick as increment


def rotate(heights, maximum, steps):
    """Power the rectangle rotation using its binary word."""
    k = len(heights)
    if not k or not maximum:
        return tuple(heights)
    bits = [0]*k + [1]*maximum
    for j, h in enumerate(heights):
        if h > (heights[j+1] if j+1 < k else 0):
            bits[j] = 1
            bits[k+h-1] = 0
    steps %= len(bits)
    bits = bits[steps:]+bits[:steps]
    columns = (i+1 for i, bit in enumerate(bits[k:]) if not bit)
    out = [0]*k
    current = 0
    for j in reversed(range(k)):
        if bits[j]:
            current = next(columns)
        out[j] = current
    return tuple(out)


def split_tick(word, m):
    """Increment, rotate spanning labels, then correct each gap through m."""
    word = list(increment(word, 1))
    n = len(word)
    b = next((j for j in range(n) if word[j] < j), n)
    if b == n:
        return tuple(word)
    s = word[b]
    labels = [j for j in range(b+1, n) if word[j] <= s]
    heights = rotate([word[j] for j in labels], s, 1)
    for j, h in zip(labels, heights):
        word[j] = h
    for i, j in zip([b]+labels, labels+[n]):
        gap = [a-i-1 for a in word[i+1:j]]
        for c in range(1, min(len(gap), m-i-1)):
            gate(gap, c)
        word[i+1:j] = [a+i+1 for a in gap]
    return tuple(word)


def tick(word, m):
    """Equivalent direct scan, with m>=0 unconditionally updated digits."""
    word = list(word)
    failure = len(word)
    for c in range(1, len(word)):
        if c < m or word[c] <= failure:
            gate(word, c)
            if word[c] < c:
                failure = min(failure, c)
    return tuple(word)


def literal(n, m):
    """Period and terminal visits from the all-one occupancy."""
    word = start = tuple(range(n))
    period = visits = 0
    while True:
        visits += word[-1] == n-1
        word = tick(word, m)
        period += 1
        if word == start:
            return period, visits


def count(n, m):
    """Pay for initial counts explicitly, then apply the doubling rule."""
    if n < 1 or m < 0:
        raise ValueError("need a positive width and nonnegative cutoff")
    if n <= m:
        return packed(n)
    start = max(2, m+1, 2*m-2)
    if n < start:
        return literal(n, m)
    base = start-1
    for j in range(1, start):
        previous, _ = packed(j) if j <= m else literal(j, m)
        base += previous
    period = ((base+1) << (n-start))-1
    return period, previous if n == start else period//2
