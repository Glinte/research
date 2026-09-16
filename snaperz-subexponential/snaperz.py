"""Reference Catalan dynamics. State coordinates are preorder outdegrees."""

from math import comb


def catalan_number(n):
    return comb(2 * n, n) // (n + 1)


def states(n):
    def visit(prefix, remaining):
        i = len(prefix)
        if i == n:
            if remaining == 0:
                yield tuple(prefix)
            return
        for a in range(max(0, i + 1 - (n - remaining)), remaining + 1):
            yield from visit(prefix + [a], remaining - a)

    yield from visit([], n)


def sweep(state):
    a = list(state)
    for i in range(len(a) - 1):
        if a[i] == 1:
            a[i], a[i + 1] = 1 + a[i + 1], 0
        elif a[i] >= 2:
            a[i] -= 1
            a[i + 1] += 1
    return tuple(a)


def height(state):
    return len(state) - max(i for i, value in enumerate(state) if value)


def reference_count(n):
    if n < 1:
        raise ValueError("length must be positive")
    root = (n,) + (0,) * (n - 1)
    orbit = [root]
    x = sweep(root)
    while x != root:
        orbit.append(x)
        x = sweep(x)
    p = len(orbit)
    epsilon = int(p % 2 == 0 and height(orbit[p // 2]) == 1)
    return {"period": p, "epsilon": epsilon, "pulses": (1 + epsilon) * p - n + 1}
