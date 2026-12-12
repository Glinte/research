"""Many separated zeros and exact passages for a pair of low letters."""

from dataclasses import dataclass
from math import gcd

from frontier_rotation import Count, Rotation, _visits, _word, step


def sparse(code):
    """Rotation and terminal count when several zeros have enough space."""
    w = _word(code)
    holes = [i for i, a in enumerate(w) if not a]
    if not holes or holes[0] < 2:
        return None
    if any(b-a < 3 for a, b in zip(holes, holes[1:])):
        return None
    labels = tuple(a + 2*int(i > 0 and not w[i-1])
                   for i, a in enumerate(w) if a)
    if min(labels) < 3:
        return None
    wheel = Rotation("separated", labels)
    visits = 0
    for _ in range(wheel.returns):
        visits += _visits(w)
        w = step(w)
    return Count(wheel.period, visits, wheel.returns, wheel.family)


def guard(m):
    """Sufficient lower bound on each large label at a block start."""
    return 4*(m+3)+16


@dataclass(frozen=True)
class Contact:
    """The first zero at index i interacts with a letter low=1 or 2."""

    i: int
    low: int
    side: str

    def _check(self, u):
        m = len(u)
        if (type(self.i) is not int or type(self.low) is not int
                or self.low not in (1, 2) or self.side not in ("front", "right")
                or not 2 <= self.i <= m - int(self.side == "right")):
            raise ValueError("invalid contact or width")
        if min(u) < 8:
            raise ValueError("large labels must be at least eight")

    def code(self, labels):
        """Actual section code w at the designated contact phase."""
        u = _word(labels)
        self._check(u)
        i = self.i
        k = 0 if self.side == "front" else i+1
        y = u[:k] + (self.low,) + u[k:]
        return y[:i] + (0, y[i]-2) + y[i+1:]

    def spacing(self, m):
        """Number of returns, and rotation of the large letters."""
        if self.side == "front":
            length = self.i+self.low-1
            return length, length-1
        length = m-self.i+self.low-1
        return length, length

    def event(self, labels):
        """Closed formulas for the next contact and its physical time."""
        u = _word(labels)
        self._check(u)
        m = len(u)
        length, s = self.spacing(m)
        w = list(u)
        h = self.low + 2
        elapsed = 2*length + sum(u[:s])
        if self.side == "front":
            elapsed += self.low
            if s < m:
                w[s] -= h
                w[-1] += h
        elif self.i < m-1:
            w[self.i+1] += h
            w[self.low-1] -= h
            elapsed += h*int(self.i+1 < s)
        elif self.low == 2:
            w[0] += 2
            w[1] -= 2
        return tuple(w[s:] + w[:s]), elapsed


@dataclass(frozen=True)
class Passage:
    closed: bool
    labels: tuple
    returns: int
    elapsed: int
    terminal_ones: int
    simulated_returns: int


def passage(contact, labels):
    """Primitive lap or first exit at the specified block boundaries."""
    u = _word(labels)
    w = contact.code(u)
    m = len(u)
    threshold = guard(m)
    if min(u) < threshold:
        raise ValueError("large labels are below the block guard")
    length, s = contact.spacing(m)
    blocks = m//gcd(m, s)
    target = u
    for _ in range(blocks):
        target, _ = contact.event(target)
    shift = tuple(t-a for t, a in zip(target, u))

    x = w
    elapsed = visits = 0
    for steps in range(1, blocks*length+1):
        visits += _visits(x)
        elapsed += x[0]+2
        x = step(x)
        if x == w:
            return Passage(True, u, steps, elapsed, visits, steps)
    if not any(shift) or x != contact.code(target):
        raise AssertionError("incorrect event endpoint")
    q = min((a-threshold)//(-d)+1 for a, d in zip(u, shift) if d < 0)
    endpoint = tuple(a+q*d for a, d in zip(u, shift))
    return Passage(False, endpoint, q*steps, q*elapsed, q*visits, steps)
