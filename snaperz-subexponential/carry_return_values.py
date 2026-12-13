"""Colex carries in opening-site coordinates. Labels here are zero-based."""

from math import comb, lcm

from snaperz import sweep


def openings(row):
    """For each successive closing, locate its opening site."""
    stack = []
    out = []
    for j, a in enumerate(row):
        stack.extend([j]*a)
        out.append(stack.pop())
    return tuple(out)


def occupancies(word):
    row = [0]*len(word)
    for a in word:
        row[a] += 1
    return tuple(row)


def gate(word, b):
    """In-place scan of the value pairs (0,b),...,(b-1,b)."""
    d = word[b]
    if d and word[d-1] == d-1 and d not in word[b+1:]:
        word[b] -= 1
    else:
        while d < b and word[d] == d and d not in word[d+1:b]:
            d += 1
        word[b] = d


def tick(word, m):
    """Carry through the first failed digit, then correct through width m."""
    if not 1 <= m <= len(word):
        raise ValueError("invalid lower width")
    word = list(word)
    carry = True
    for b in range(1, len(word)):
        if not carry and b >= m:
            break
        gate(word, b)
        carry &= word[b] == b
    return tuple(word)


def literal(n, m):
    """Reference orbit of the modified scan."""
    word = start = tuple(range(n))
    period = visits = 0
    while True:
        visits += word[-1] == n-1
        word = tick(word, m)
        period += 1
        if word == start:
            return period, visits


def packed(n):
    """Ordinary lower period and terminal visits by literal sweeps."""
    x = root = (n,)+(0,)*(n-1)
    period = visits = 0
    while True:
        visits += x[-1]
        x = sweep(x)
        period += 1
        if x == root:
            return period, visits


def sums(periods, limit=None):
    """Sum lcms over compositions, visiting each integer partition once.

    periods[j-1] is the supplied period at width j. Only compositions
    of length at most limit affect the result.
    """
    m = len(periods)
    limit = min(limit, m) if limit is not None else m
    total = [0]*(limit+1)

    def visit(remaining, largest, parts, ways, cost):
        if not remaining:
            total[parts] += ways*cost
            return
        for size in range(min(largest, remaining), 0, -1):
            if size*(limit-parts) < remaining:
                break
            new_cost = lcm(cost, periods[size-1])
            for k in range(1, min(remaining//size, limit-parts)+1):
                visit(remaining-k*size, size-1, parts+k,
                      ways*comb(parts+k, k), new_cost)

    visit(m, m, 0, 1, 1)
    return total


def period(total, extra):
    """Extend any array of composition sums by extra uncorrected digits."""
    return sum(r*comb(2*extra+2, extra+1-r)//(extra+1)*cost
               for r, cost in enumerate(total) if 1 <= r <= extra+1)


def count(n, m):
    """Modified period and terminal visits from the two input widths."""
    if not 1 <= m <= n:
        raise ValueError("invalid lower width")
    if n == m:
        return packed(n)
    total = sums([packed(j)[0] for j in range(1, m+1)], n-m+1)
    return period(total, n-m), period(total, n-m-1)
