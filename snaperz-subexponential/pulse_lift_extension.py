"""One-particle extensions from level crossings on smaller position cycles.

k is the tuple of positive thresholds between successive particles.
The last coordinate of each state is its final particle position.
"""

from dataclasses import dataclass
from math import lcm


def words(k):
    """Enumerate the variable-threshold parent domain."""
    if not k:
        yield (0,)
        return
    for x in words(k[:-1]):
        for a in range(x[-1], sum(k)+1):
            yield x+(a,)


def sweep(x, k, wall=None):
    """The position sweep with an optional finite wall."""
    if wall is None:
        wall = sum(k)
    y = [0]
    for j, r in enumerate(k, 1):
        gap = x[j]-x[j-1]
        if gap > r:
            y.append(x[j])
        elif gap == r or x[j] == (x[j+1] if j+1 < len(x) else wall):
            y.append(y[-1])
        else:
            y.append(x[j]+1)
    return tuple(y)


def inverse(y, k, wall=None):
    if wall is None:
        wall = sum(k)
    x = [0]
    a = 0
    for c in range(1, len(y)+1):
        if c < len(y) and y[c] == y[c-1]:
            continue
        if c == len(y):
            value = wall
        else:
            value = y[c] - (y[c] <= x[a]+sum(k[a:c]))
        for j in range(a+1, c):
            x.append(min(x[-1]+k[j-1], value))
        x.append(value)
        a = c
    return tuple(x[:-1])


def power(x, k, exponent):
    step = inverse if exponent < 0 else sweep
    y = x
    for index in range(abs(exponent)):
        y = step(y, k)
        if y == x:
            # The first repetition locates the cycle even for a huge exponent.
            period = index+1
            for _ in range(abs(exponent) % period):
                y = step(y, k)
            break
    return y


def crossing(x, k):
    """D(x), first level d, and total F-distance u including its wait."""
    d = 0
    while x[-1] > d:
        x = sweep(x, k)
        d += 1
    u = d
    while x[-1] < d:
        x = sweep(x, k)
        u += 1
    return x, d, u


def crossings(p):
    """All (d,u) from a nonempty cyclic level sequence with rises <= 1."""
    n = len(p)
    if not p or any(h < 0 or h > p[j-1]+1 for j, h in enumerate(p)):
        raise ValueError("nonnegative cyclic levels with upward steps <=1 required")
    result = [None]*n
    following = {p[j]: j+n for j in reversed(range(n))}
    for j in reversed(range(n)):
        following[p[j]] = j
        for d in range(p[j], p[j-1]+1):
            result[(j-d) % n] = d, d+following[d]-j
    return result


@dataclass(frozen=True)
class Visit:
    endpoint: tuple
    steps: int
    terminals: int


def _visit(y, bound, ell, a, d, u):
    return Visit(y, 1+ell-a+u, 1+u-d if d == bound else 0)


def tie_return(x, k, ell):
    """First return of x+(x[-1],) with final threshold ell. Omit the copy."""
    if type(ell) is not int or ell < 1:
        raise ValueError("positive final threshold required")
    a = x[-1]
    z = power(sweep(x, k, a), k, ell-1-a)
    y, d, u = crossing(z, k)
    return _visit(sweep(y, k), sum(k), ell, a, d, u)


@dataclass(frozen=True)
class Lap:
    """For every positive ell in this class, period = slope*ell+intercept."""
    modulus: int
    residue: int
    slope: int
    intercept: int
    terminals: int

    def period(self, ell):
        if type(ell) is not int or ell <= 0 or ell % self.modulus != self.residue:
            raise ValueError("wrong class or nonpositive threshold")
        return self.slope*ell+self.intercept


class Section:
    """Compile only the parent cycles used by the requested extensions."""

    def __init__(self, k):
        self.k = tuple(k)
        if any(type(a) is not int or a < 1 for a in self.k):
            raise ValueError("positive integer thresholds required")
        self.bound = sum(self.k)
        self.index = {}

    def _lookup(self, x):
        if x not in self.index:
            cycle = [x]
            y = sweep(x, self.k)
            while y != x:
                cycle.append(y)
                y = sweep(y, self.k)
            levels = crossings([w[-1] for w in cycle])
            for i, w in enumerate(cycle):
                self.index[w] = cycle, levels, i
        return self.index[x]

    def visit(self, x, ell):
        """Return the section visit and a sufficient modulus for this edge."""
        if type(ell) is not int or ell <= 0:
            raise ValueError("positive final threshold required")
        a = x[-1]
        cycle, levels, j = self._lookup(sweep(x, self.k, a))
        n = len(cycle)
        start = (j+ell-1-a) % n
        d, u = levels[start]
        y = cycle[(start+u+1) % n]
        return _visit(y, self.bound, ell, a, d, u), n

    def lap(self, ell):
        root = x = (0,)*(len(self.k)+1)
        slope = intercept = terminals = 0
        modulus = 1
        while True:
            edge, period = self.visit(x, ell)
            modulus = lcm(modulus, period)
            slope += 1
            intercept += edge.steps-ell
            terminals += edge.terminals
            x = edge.endpoint
            if x == root:
                return Lap(modulus, ell % modulus, slope, intercept, terminals)


def count(n, paired=False):
    """The ordinary and even Snaperz specializations, without a cycle cache."""
    if type(n) is not int or n < 1 or (paired and n % 2):
        raise ValueError("positive width and an even width for pairing required")
    r = 2 if paired else 1
    m = n//r
    if m == 1:
        return dict(period=r, epsilon=r-1, pulses=2*r-1)
    k = (r,)*(m-2)
    root = x = (0,)*(m-1)
    t = v = 0
    while True:
        edge = tie_return(x, k, r)
        x = edge.endpoint
        t += edge.steps
        v += edge.terminals
        if x == root:
            break
    p = r*t
    return dict(period=p, epsilon=v % 2, pulses=(1+v % 2)*p-n+1)


def single_class(k):
    """The unique class modulo the parent root period with a one-tie lap."""
    root = x = (0,)*(len(k)+1)
    bound = sum(k)
    t = 0
    before = last = -1
    while True:
        if x[-1] == bound:
            before, last = last, t
        t += 1
        x = sweep(x, k)
        if x == root:
            break
    assert last == t-1
    wait = t-2-before
    return Lap(t, (-bound-wait) % t, 1, bound+1+wait, wait+1)


def unit_chain(m):
    """Greedy sequence of one-tie thresholds and periods from one particle."""
    if type(m) is not int or m <= 0:
        raise ValueError("positive number of particles required")
    k, periods = [], [1]
    bound = wait = 0
    for _ in range(m-1):
        ell = 1+(-bound-wait-1) % periods[-1]
        k.append(ell)
        bound += ell
        periods.append(bound+1+wait)
        wait = 0 if wait else periods[-1]-1
    return tuple(k), tuple(periods)


def homogeneous_single(m, r):
    """Does the uniform threshold r give a one-tie extension of m particles?"""
    if any(type(a) is not int or a < 1 for a in (m, r)):
        raise ValueError("positive particle count and threshold required")
    return m == 1 or (r == 2 and m in (2, 4, 8))
