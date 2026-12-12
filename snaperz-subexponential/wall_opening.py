"""First two active pulls at every cut of a packed equal-mass orbit."""

from collections import Counter
from typing import NamedTuple

from wall_kernels import runs

# Head of A^g O_b for b=1,...,k, constant from k onward.
HEADS = {
    0: (1,),
    1: (1, 2),
    5: (1, 2, 1, 2),
    15: (1, 2, 1, 4, 1, 2, 1, 2),
    435: (1, 2, 1, 4, 1, 2, 1, 2, 2, 2, 1, 8, 4, 2, 1, 2),
}


class Opening(NamedTuple):
    """Times are pre-sweep phases relative to the all-ones row at n-1."""

    first: int    # first active pull
    head: int     # mass at site h just before that pull
    entry: int    # first positive phase of site h after clearing
    pushes: int   # number of unit transfers between the two pulls
    second: int   # next active pull


def opening(n, h):
    """Compute one cut using O(log(n+1)) bit operations, including the arrival."""
    if type(n) is not int or type(h) is not int or not 1 <= h < n:
        raise ValueError("expected an integer cut with 1 <= h < n")
    first = runs(h, 1).first
    heads = HEADS[first]
    a = heads[min(n-h, len(heads))-1]
    wall = runs(h, a)
    t = wall.last
    if t is None:
        if h % 16 != 12 or a not in (1, 2):
            raise ArithmeticError("unexpected exceptional wall wait")
        t = 17-a
    return Opening(first, a, wall.entry, wall.pile, t)


def histogram(n):
    """Count all openings by multiplicity without iterating over the n-1 cuts."""
    if type(n) is not int or n < 1:
        raise ValueError("expected a positive width")
    # Keep suffixes shorter than 16 separate. In the interior h=16 is
    # exceptional, so use the first 16 cuts individually and start at 17.
    limit = max(0, n-16)
    counts = Counter(opening(n, h) for h in range(limit+1, n))
    counts.update(opening(n, h) for h in range(1, min(16, limit)+1))
    for h in range(17, min(48, limit)+1):
        counts[opening(n, h)] += 1+(limit-h)//32
    return counts
