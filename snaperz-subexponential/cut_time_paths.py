"""Successive timed contacts of the same Snaperz orbit."""

from dataclasses import dataclass
from itertools import accumulate

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


def _word(x):
    x = tuple(x)
    if (
        not x
        or any(type(v) is not int or v < 0 for v in x)
        or sum(x) != len(x)
        or any(v < i for i, v in enumerate(accumulate(x), 1))
    ):
        raise ValueError("use a nonempty Catalan word")
    return x


def _move(x, t):
    for _ in range(abs(t)):
        x = (sweep if t > 0 else inverse_sweep)(x)
    return x


def _chain(n, contacts):
    """Supply cuts in decreasing order. Full width is automatically at time 0."""
    m, t = n, 0
    for k, s in contacts:
        if (
            type(k) is not int
            or type(s) is not int
            or not 0 <= k < m
            or not k - m <= s - t <= 2 * (m - k)
        ):
            raise ValueError("invalid contact path")
        yield k, s - t
        m, t = k, s


def split(x, contacts):
    """Extract isolated blocks at their indicated times, shortest prefix last."""
    x = _word(x)
    out = []
    for k, delay in _chain(len(x), contacts):
        z = _move(x, delay)
        if sum(z[:k]) != k:
            raise ValueError("missing contact")
        out.append(z[k:])
        x = z[:k]
    return tuple(out) + ((x,) if x else ())


def join(blocks, contacts):
    """Inverse of split. The blocks can be chosen independently."""
    blocks = tuple(_word(z) for z in blocks)
    if not blocks:
        raise ValueError("at least one block is required")
    steps = list(_chain(sum(map(len, blocks)), contacts))
    if steps and steps[-1][0] == 0:
        blocks += ((),)
    if len(steps) != len(blocks) - 1:
        raise ValueError("wrong number of blocks")
    x = blocks[-1]
    for (k, delay), z in zip(reversed(steps), reversed(blocks[:-1]), strict=True):
        if len(x) != k:
            raise ValueError("wrong block lengths")
        x = _move(x + z, -delay)
    return x


def _history(x):
    n = len(x)
    y = _move(x, -n)
    for t in range(-n, 2 * n + 1):
        yield t, y
        y = sweep(y)


@dataclass(frozen=True)
class Paths:
    count: int
    least: tuple
    greatest: tuple


def paths(x):
    """All compatible singleton splits, counted with their different time lists."""
    x = _word(x)
    n = len(x)
    hits = [set() for _ in range(n)]
    for t, y in _history(x):
        for i, v in enumerate(accumulate(y[:-1]), 1):
            if i == v:
                hits[i].add(t)
    count = {0: 1}
    viable = [set() for _ in range(n)]
    for k in range(n - 1, 0, -1):
        new = {}
        for t, size in count.items():
            for s in range(t - 1, t + 3):
                if s in hits[k]:
                    new[s] = new.get(s, 0) + size
        viable[k].update(new)
        count = new
    if not count:
        return Paths(0, (), ())
    for k in range(2, n):
        viable[k] = {
            t for t in viable[k] if any(s in viable[k - 1] for s in range(t - 1, t + 3))
        }

    def extreme(choose):
        return tuple((k, choose(viable[k])) for k in range(n - 1, 0, -1))

    return Paths(sum(count.values()), extreme(min), extreme(max))


def root_split(x):
    """Find a chain with every block a packed root, or return None."""
    x = _word(x)
    n = len(x)
    history = dict(_history(x))
    reached = {(n, 0): ()}
    for m in range(n, 0, -1):
        for t in range(m - n, 2 * (n - m) + 1):
            if (m, t) not in reached:
                continue
            prefix = history[t][:m]
            if prefix[0] == m:
                return reached[m, t]
            for dt, y in _history(prefix):
                # The last positive entry must be the root of the next block.
                k = m - 1
                while not y[k]:
                    k -= 1
                r = m - k
                if y[k] != r or not -r <= dt <= 2 * r:
                    continue
                key = k, t + dt
                if not k:
                    return reached[m, t] + (key,)
                if key not in reached:
                    reached[key] = reached[m, t] + (key,)
    return None
