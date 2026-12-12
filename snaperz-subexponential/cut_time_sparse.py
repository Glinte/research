"""Count terminal extensions at a fixed reverse-erasure cost.

The width m can be binary. The algorithm is exponential in the cost s,
including its finite tables, and polynomial in log(m+2).
"""

from collections import Counter
from dataclasses import dataclass
from math import lcm

from binary_mass_retiming import retiming_word_fast
from cut_time_peaks import rho
from frontier_retention import triangle
from queue_cycles import drive
from snaperz import states, sweep


@dataclass(frozen=True)
class Counts:
    total: int
    exact: int
    fixed: int


def _lists(s):
    if s == 0:
        yield ()
        return
    for r in range(1, s + 1):
        for x in states(r):
            for tail in _lists(s - r):
                yield (x,) + tail


def _period(x):
    y = retiming_word_fast(triangle(x))
    z = sweep(y)
    p = 1
    while z != y:
        p += 1
        z = sweep(z)
    return p


def follow(bits, q):
    """Update a finite deletion stream under waits. None means invalid."""
    for a in q:
        if bits is None:
            break
        if a > len(bits):
            raise ValueError("insufficient deletion horizon")
        bits = drive((1,), bits)
        if any(bits[:a]):
            return None
        bits = bits[a:]
    return bits


def _multiply(row, matrix):
    out = Counter()
    for i, a in row.items():
        for j, b in matrix[i].items():
            out[j] += a * b
    return out


def _power(row, matrix, d):
    while d:
        if d & 1:
            row = _multiply(row, matrix)
        d //= 2
        if d:
            matrix = {i: _multiply(r, matrix) for i, r in matrix.items()}
    return row


def _one_list(m, s, words):
    # The last positive wait must lie among the first m cells.
    last = max(i for i, a in enumerate(words[-1]) if a)
    budget = m - 1 - last - sum(len(x) + 1 for x in words[:-1])
    if budget < 0:
        return Counter()

    periods = tuple(map(_period, words))
    modulus = lcm(*periods)

    def packet(state):
        i, d, x, y, fixed = state
        if i == len(words):
            return None
        u = words[i]
        x = follow(x, u + (0,))
        if x is None:
            return None
        v = rho(u, d % periods[i])
        y = follow(y, v + (0,))
        return i + 1, (d + 3 * len(u) + 2) % modulus, x, y, fixed and u == v

    def close(state):
        # Zero-cost edges increase i. Every possible stopping level
        # along this deterministic chain is a separate choice.
        out = Counter()
        while state is not None:
            out[state] += 1
            state = packet(state)
        return out

    def step(state):
        i, d, x, y, fixed = state
        if i == len(words):
            return Counter({state: 1})
        return close((i, (d + 2) % modulus,
                      follow(x, (0,)), follow(y, (0,)), fixed))

    start = close((0, 1 % modulus, (0,) * s, (0,) * s, True))
    todo = list(start)
    matrix = {}
    while todo:
        state = todo.pop()
        if state not in matrix:
            matrix[state] = step(state)
            todo.extend(matrix[state])

    counts = Counter()
    for (i, _, _, y, fixed), number in _power(start, matrix, budget).items():
        if i == len(words):
            counts["total"] += number
            if y is not None:
                counts["exact"] += number
            if fixed:
                counts["fixed"] += number
    return counts


def count(m, s):
    """Among width-m prefixes with w=s, count exact and fixed long tails."""
    if type(m) is not int or type(s) is not int or min(m, s) < 0:
        raise ValueError("nonnegative width and cost required")
    if not s:
        return Counts(1, 1, 1)
    if m < 2:
        return Counts(0, 0, 0)
    out = Counter()
    for words in _lists(s):
        out.update(_one_list(m, s, words))
    return Counts(out["total"], out["exact"], out["fixed"])


if __name__ == "__main__":
    import sys
    width, cost = map(int, sys.argv[1:])
    print(count(width, cost))
