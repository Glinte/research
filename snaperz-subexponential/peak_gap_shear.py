"""Simultaneous-transfer branches at odd residual width."""

from dataclasses import dataclass

from peak_gap_wide import Wide


def shear_matrix(r, j):
    """Expand by a zero, move alternating entries, and remove donor j."""
    if r < 3 or r % 2 == 0 or j % 2 or not 0 <= j < r:
        raise ValueError("need odd r >= 3 and even 0 <= j < r")
    return tuple(tuple(int(i == k)-(-1)**i * int(j == k) for k in range(r))
                 for i in range(r+1) if i != j)


def alternating(r):
    """Skew form on a cyclically ordered odd number of labels."""
    if r < 3 or r % 2 == 0:
        raise ValueError("need odd r >= 3")
    return tuple(tuple(0 if i == j else (-1)**((i-j) % r + 1)
                       for j in range(r)) for i in range(r))


@dataclass(frozen=True)
class Crossing:
    donor: int
    rounds: int
    passes: int
    updates: int
    target: tuple


class Odd(Wide):
    """The extra branch not handled by the single-pair theorem."""

    def __init__(self, s, d, q):
        if s % 2 == 0 or s < 5:
            raise ValueError("expected odd s >= 5")
        super().__init__(s, d, q)
        self.high = (2*s*s+5)*self.threshold

    def simultaneous(self, x):
        """Detect a multiple-donor transfer lasting at least one full lap."""
        z, t = x[-3:-1]
        delta = 2*t-self.d-1
        return (2 <= t < self.d and z < self.threshold <= z+delta
                and min(x[:-3]+x[-1:]) >= self.high)

    def crossing(self, x):
        """First C2 return via the explicit alternating shift and first donor."""
        if not self.simultaneous(x):
            raise ValueError("expected a simultaneous passage")
        h, r = self.s-1, self.s-2
        z, t = x[-3:-1]
        p = self.d+1-t
        delta = t-p
        u = x[-1:]+x[:-3]
        n, a, donor = min((1+(u[i]-(delta if i == 0 else t+1)-self.threshold)//delta,
                           (i-2) % h+1, i) for i in range(0, r, 2))
        v = list(u)+[z+t+1]
        v[1] -= p+1
        for i in range(h):
            v[i] += n*delta*(-1)**(i+1)
        for _ in range(a):
            v[0] += p+1
            v[2] -= t+1
            v = v[1:]+v[:1]
            p, t = t, p
        target = (v[0], p, *v[1:])
        if self.small(target) != (1, 2):
            raise AssertionError("incorrect first exit")
        return Crossing(donor, n, a, 1+r*(n*h+a), target)
