"""Invertible Snaperz sampling surfaces over site and particle rank."""

from itertools import accumulate

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


def cells(n):
    """The variable cells (site, rank), both starting at zero."""
    return ((i, j) for i in range(n) for j in range(i + 1, n))


def _width(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")


def _point(n, i, j, t):
    if any(type(a) is not int for a in (i, j, t)) or not 0 <= i < j < n:
        raise ValueError("use integer site, rank and time on the proper triangle")


def extend(n, times):
    """Extend a partial table of (site, rank, time), or reject incompatibility."""
    _width(n)
    times = list(times)
    if not times:
        return {p: 0 for p in cells(n)}
    for p in times:
        _point(n, *p)
    high = max(t for _, _, t in times) + 3 * n
    d = [[high] * n for _ in range(n)]
    for i, j, t in times:
        d[i][j] = min(d[i][j], t)
    # Directed distance along rank costs zero to the right, one to the left.
    for row in d:
        for j in range(1, n):
            row[j] = min(row[j], row[j - 1])
        for j in range(n - 2, -1, -1):
            row[j] = min(row[j], row[j + 1] + 1)
    for j in range(n):
        for i in range(1, n):
            d[i][j] = min(d[i][j], d[i - 1][j] + 1)
        for i in range(n - 2, -1, -1):
            d[i][j] = min(d[i][j], d[i + 1][j] + 1)
    if any(d[i][j] != t for i, j, t in times):
        raise ValueError("no sampling surface")
    return {(i, j): d[i][j] for i, j in cells(n)}


def count(n, samples):
    """Count all compatible histories with (site, rank, time, bit) queries."""
    samples = list(samples)
    extend(n, ((i, j, t) for i, j, t, _ in samples))
    low = list(range(1, n + 1))
    high = [n] * n
    for i, j, _, v in samples:
        if v == 1:
            low[i] = max(low[i], j + 1)
        elif v == 0:
            high[i] = min(high[i], j)
        else:
            raise ValueError("a query specifies a Boolean value")
    dp = [1] + [0] * n
    for a, b in zip(low, high):
        dp = [v if a <= j <= b else 0 for j, v in enumerate(accumulate(dp))]
    return dp[n]


def _check(x, d):
    n = len(x)
    _width(n)
    if (
        any(type(a) is not int or a < 0 for a in x)
        or sum(x) != n
        or any(v < j for j, v in enumerate(accumulate(x), 1))
    ):
        raise ValueError("need a Catalan input")
    if set(d) != set(cells(n)):
        raise ValueError("one time on every variable cell required")
    for (i, j), t in d.items():
        _point(n, i, j, t)
        if abs(t - d.get((i - 1, j), t)) > 1 or t - d.get((i, j + 1), t) not in (0, 1):
            raise ValueError("invalid surface")


def _advance(x, t):
    step = sweep if t > 0 else inverse_sweep
    for _ in range(abs(t)):
        x = step(x)
    return tuple(x)


def _row(n, bit):
    prefix = [i + 1 + sum(bit(i, j) for j in range(i + 1, n)) for i in range(n)]
    return tuple(v - u for u, v in zip([0] + prefix, prefix))


def sample(x, d):
    """Read the triangle at times d. Large common shifts are paid literally."""
    _check(x, d)
    n = len(x)
    first = min(d.values(), default=0)
    y = _advance(x, first)
    rows = {first: tuple(accumulate(y))}
    for t in range(first + 1, max(d.values(), default=0) + 1):
        y = sweep(y)
        rows[t] = tuple(accumulate(y))
    return _row(n, lambda i, j: rows[d[i, j]][i] > j)


def _dependencies(key, d):
    i, j, t = key
    forward = t > d[i, j]
    a = t - 1 if forward else t
    b = a + 1
    # The right-site test may use either time a or time b.
    r = max(a, min(b, d.get((i + 1, j), a)))
    return (
        (i, j, a if forward else b),
        (i, j - 1, b),
        (i - 1, j - 1, b),
        (i, j + 1, a),
        (i + 1, j, r),
    )


def recover(y, d):
    """Read back the ordinary row without searching over Catalan states."""
    _check(y, d)
    n = len(y)
    prefix = tuple(accumulate(y))
    memo = {(i, j, t): prefix[i] > j for (i, j), t in d.items()}
    at = d.get((0, n - 1), 0)

    def read(i, j):
        root = (i, j, at)
        stack = [root]
        while stack:
            key = stack[-1]
            a, b, _ = key
            if key in memo:
                stack.pop()
            elif (a, b) not in d:
                memo[key] = a >= b
                stack.pop()
            else:
                deps = _dependencies(key, d)
                for dep in deps:
                    if dep not in memo:
                        stack.append(dep)
                        break
                else:
                    other, prev, guard, after, right = (memo[item] for item in deps)
                    memo[key] = other ^ (prev and not guard and not after and right)
                    stack.pop()
        return memo[root]

    return _advance(_row(n, read), -at)
