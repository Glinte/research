"""Weighted erasure to the first overfull last cell.

See overflow-clock.md. Work is capped explicitly even on silent cycles.
"""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from snaperz import sweep
from tail_clock import append_inverse, long_family


def reflection(x):
    """Contact reflection on arbitrary mass, keeping the actual site bound."""
    z = [0]*len(x)
    for rank in range(sum(x), 0, -1):
        mass = 0
        for j, a in enumerate(x):
            mass += a
            if mass >= rank:
                z[j] += 1
                break
        if rank > 1:
            x = sweep(x)
    return tuple(z)


def dual(x):
    return inverse_sweep(reflection(x))


@dataclass(frozen=True)
class Clock:
    steps: int
    drops: int
    state: tuple
    finished: bool

    @property
    def weight(self):
        return self.steps+self.drops

    @property
    def paid(self):
        return self.steps-self.drops


def check(x, limit):
    if not x or sum(x) <= len(x) or any(type(a) is not int or a < 0 for a in x):
        raise ValueError("positive surplus required")
    if type(limit) is not int or limit < 0:
        raise ValueError("nonnegative step limit required")


def reverse(x, limit):
    """Cost one for an inverse sweep at zero, two for popping one."""
    check(x, limit)
    x = tuple(x)
    t = b = 0
    while t < limit and x[-1] < 2:
        if x[-1]:
            x = x[:-1]
            b += 1
        else:
            x = inverse_sweep(x)
        t += 1
    return Clock(t, b, x, x[-1] > 1)


def forward(y, limit):
    """Return all legal forward steps, excluding the first overflow."""
    check(y, limit)
    y = tuple(y)
    t = b = 0
    while t < limit:
        z = sweep(y)
        if z[-1] > 1:
            return Clock(t, b, y, True)
        b += z[-1]
        y = z[:-1] if z[-1] else z
        t += 1
    return Clock(t, b, y, False)


@dataclass(frozen=True)
class Certificate:
    length: int
    clock: Clock
    offset: int

    def lower(self, length):
        if length < self.length:
            raise ValueError("tail shorter than the certificate")
        return 3*length+self.offset


def certificate(u, length, limit):
    """Lower bound for all tails of at least length, even after a capped run."""
    f = long_family(u, limit)
    if f is None or not f.surplus:
        raise ValueError("use a failed long-tail family within the erasure limit")
    g = length-f.s-f.surplus-1
    if g < 1:
        raise ValueError("at least one root advance required")
    x = f.cross
    for _ in range(g):
        x = append_inverse(x)
    c = reverse(x, limit)
    return Certificate(length, c, 2*f.m+f.s+c.weight-length)


if __name__ == '__main__':
    for u in [(3, 0, 0), (2, 0, 3, 0, 0), (2, 1, 0)]:
        f = long_family(u, 100)
        print(u, f)
        for g in [1, 8, 21, 32, 48, 64]:
            a = certificate(u, f.s+f.surplus+1+g, 100000)
            print(a.length, a.clock.steps, a.clock.drops, a.clock.finished, a.offset)
