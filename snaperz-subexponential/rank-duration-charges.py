"""First three charges at both ends of a packed lap, away from the last 14 sites."""

from functools import cache
from typing import NamedTuple

from snaperz import sweep


class Contact(NamedTuple):
    ordinary: int  # pull phase from the all-ones row
    inverse: int  # reflected birth phase from the first inverse birth at this site
    charge: int  # signed inverse charge on the transition into the pull row


def scan(n, steps):
    """Literal ordinary sweeps, retaining up to three charged pairs per cut."""
    row = [1] * n
    pushes = list(range(n, 0, -1))
    after_push = [0] * n
    pairs = [[] for _ in row]
    for t in range(steps):
        for r in range(1, n):
            a = row[r - 1]
            if a > 1:
                pushes[r] += 1
                after_push[r] = t + 1
                row[r - 1] -= 1
                row[r] += 1
            elif a == 1 and row[r]:
                u = pushes[r] - row[r]
                if u and len(pairs[r]) < 3:
                    # Internal gates to the left preserve the pre-sweep prefix sum.
                    delta = sum(row[:r]) - r
                    pairs[r].append(Contact(t, after_push[r] + delta, u))
                pushes[r] = 0
                row[r - 1] += row[r]
                row[r] = 0
    return tuple(map(tuple, pairs))


@cache
def table(n, steps):
    return scan(n, steps)


def contacts(n, r):
    """Triples on a binary width. The reflected charges have opposite signs."""
    if n < 64 or not 1 <= r <= n - 15:
        raise ValueError("need n >= 64 and 1 <= r <= n-15")
    shift = 32 * max(0, (r - 64) // 32)
    width, site = min(n - shift, 128), r - shift
    steps = 2778
    if r == 48:
        width, steps = 64, 366660
    first, second, third = table(width, steps)[site]
    extra = (n - r) - (width - site)
    return first._replace(charge=first.charge + extra), second, third


def deletions(n, steps):
    row = (1,) * n
    bits = bytearray()
    for _ in range(steps):
        row = sweep(row)
        bits.append(row[-1])
        if row[-1]:
            row = row[:-1]
    return bits


def certify():
    short = deletions(64, 2778)
    assert short == deletions(96, 2778)
    assert sum(short) == sum(deletions(128, 2778)) == 8
    assert sum(deletions(64, 366660)) == 8
    assert contacts(64, 48) == (
        (435, 0, 14),
        (366643, 366638, -2),
        (366659, 366654, 2),
    )
    ordinary = inverse = 0
    for n in range(64, 129):
        for r in range(1, min(n - 14, 96)):
            if r == 48:
                continue
            first, _, third = contacts(n, r)
            assert first.inverse == 0 and first.charge > 0
            ordinary = max(ordinary, third.ordinary)
            inverse = max(inverse, third.inverse)
    assert (ordinary, inverse) == (2777, 2392)
    assert contacts(64, 16)[2].ordinary == ordinary
    assert contacts(128, 80)[2].inverse == inverse


if __name__ == "__main__":
    certify()
    print("Verified both charge windows and the exception at site 48.")
