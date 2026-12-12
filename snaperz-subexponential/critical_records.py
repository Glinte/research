"""Finite certificates for histories under the critical geometric law.

Window sites are 1,...,b and a supplied sample includes 1-budget,...,0
to the left and extends through budget on the right.  Only the initial
sample is used for finding certificates.  See critical-records.md.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import comb

from arithmetic_return_family import inverse_sweep


@dataclass(frozen=True)
class Certificate:
    """Zero boundaries at -left and right. Interior cells in spatial order."""

    left: int
    right: int
    interior: tuple
    steps: int

    def trace(self, b):
        if not 1 <= b < self.right:
            raise ValueError('window must lie strictly inside the boundaries')
        state = self.interior
        yield state[self.left:self.left+b]
        for _ in range(self.steps):
            state = inverse_sweep(state)
            yield state[self.left:self.left+b]


def certify(read, b, ratio, cap):
    """First ladder gap > ratio * width at width <= cap, else None.

    At most cap*(ratio+1) input sites to the left and cap to the right
    are needed.  The width includes the right zero but omits the left.
    """
    if any(type(s) is not int or s < 1 for s in (b, ratio, cap)):
        raise ValueError('positive window, ratio and cap required')
    if b >= cap:
        return None
    h = low = 0
    for r in range(1, b+1):
        h += read(r)-1
        low = min(h, low)
    j = level = 0
    while j+r <= cap:
        while h >= min(low, -level):
            if j+r >= cap:
                return None
            r += 1
            h += read(r)-1
        width = j+r
        t = width*ratio
        height = level
        for k in range(j+1, j+t+1):
            height += read(1-k)-1
            if height >= level:
                level, j = height, k
                break
        else:
            x = tuple(read(i) for i in range(1-j, r))
            assert sum(x) <= len(x) and read(-j) == read(r) == 0
            return Certificate(j, r, x, t)
    return None


def gap_tail(t):
    """Probability that a weak ascending ladder gap is strictly above t."""
    if type(t) is not int or t < 0:
        raise ValueError('nonnegative time required')
    return Fraction(comb(2*t, t), 4**t)
