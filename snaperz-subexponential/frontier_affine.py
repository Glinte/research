"""Proof by affine execution of head-one returns, including counted loops.

Linear represents a*t + b + c*j. The unbounded source parameter is t.
The loop index j ranges from zero to q(t)-1. All branch choices have to
hold throughout this strip, possibly after raising the lower bound on t.
"""

from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True, slots=True)
class Linear:
    a: int = 0
    b: int = 0
    c: int = 0

    def __add__(self, y):
        if isinstance(y, int):
            return Linear(self.a, self.b+y, self.c)
        return Linear(self.a+y.a, self.b+y.b, self.c+y.c)

    def __sub__(self, y):
        if isinstance(y, int):
            return self + (-y)
        return Linear(self.a-y.a, self.b-y.b, self.c-y.c)

    def plug(self, q):
        """Substitute j=q(t)."""
        if q.c:
            raise ValueError("j depends on itself")
        return Linear(self.a+self.c*q.a, self.b+self.c*q.b)

    def at(self, t):
        return self.a*t+self.b


ZERO = Linear()
ONE = Linear(0, 1)


def linear_row(*row):
    return tuple(Linear(0, x) if isinstance(x, int) else x for x in row)


class BranchFailure(Exception):
    """The proposed path lacks a proof on this parameter domain."""


class Refine(Exception):
    """Split t into residues modulo the given positive integer."""


class HeadBranches:
    """The subclass supplies zero and small(x,k) for its affine domain."""

    def sweep(self, state):
        row = list(state)
        for i in range(len(row)-1):
            a, b = row[i:i+2]
            mode = self.small(a, 2)
            if mode == 1:
                row[i], row[i+1] = b+1, self.zero
            elif mode is None:
                row[i], row[i+1] = a-1, b+1
        return tuple(row)

    def inject(self, y, amount):
        """Compute J^amount(y) with y[0]=0, counting terminal ones half open."""
        n = len(y)-1
        if n < 1 or y[0] != self.zero:
            raise ValueError("expected at least two cells with leading zero")
        visits = 0
        count = self.small(amount, n)
        if count is None:
            count = n
            # At J^n the terminal is zero, then increases by one each time.
            visits = int(self.small(amount, n+2) is None)
        for _ in range(count):
            visits += int(self.small(y[-1], 2) == 1)
            y = self.sweep((y[0]+1,) + y[1:])
        return y[:-1] + (y[-1]+amount-count,), visits

    def step(self, z):
        """One first return of (1,z), with clock z[0]+1."""
        y, visits = self.inject((self.zero,) + self.sweep(z[1:]), z[0])
        return y, visits + int(self.small(z[-1], 2) == 1)

    def is_q(self, z):
        """The tail of (1,1,b,1,a,c,1) with b positive."""
        return (self.small(z[0], 2) == 1 and self.small(z[2], 2) == 1
                and self.small(z[5], 2) == 1 and self.small(z[1], 1) != 0)

    def walk(self, z, length, *, allow_first=False):
        """Every source in this walk must avoid Q, apart from a marked start."""
        clock, visits = self.zero, 0
        for i in range(length):
            if (i or not allow_first) and self.is_q(z):
                raise BranchFailure("intermediate Q")
            clock = clock + z[0] + 1
            z, ones = self.step(z)
            visits += ones
        return z, clock, visits


class Guards(HeadBranches):
    zero = ZERO

    def __init__(self):
        self.bounds = []

    def small(self, x, k):
        """Return a fixed value 0..k-1, or prove x>=k with a guard."""
        if x.a > 0 or x.b >= k:
            if x.a < 0:
                raise BranchFailure("decreasing source")
            self.bounds.append(x-k)
            return None
        if x.a < 0 or x.b < 0 or x.c:
            raise BranchFailure("nonconstant low branch")
        return x.b

    def repetitions(self):
        """Choose the eventual largest q with every decreasing guard valid."""
        limits = [(Fraction(y.a, -y.c), y.b//(-y.c)+1)
                  for y in self.bounds if y.c < 0]
        if not limits:
            raise BranchFailure("no decreasing guard")
        u, v = min(limits)
        if u.denominator != 1:
            raise Refine(u.denominator)
        if u <= 0:
            raise BranchFailure("bounded loop")
        return Linear(int(u), v)

    def threshold(self, q=ONE):
        """Prove q>=1 and every recorded bound at both endpoints of j."""
        ends = [q-1] + self.bounds + [y.plug(q-1) for y in self.bounds]
        lower = 0
        for x in ends:
            if x.a < 0 or (x.a == 0 and x.b < 0):
                raise BranchFailure("guard fails arbitrarily far out")
            if x.a:
                lower = max(lower, -(x.b//x.a))
        return lower


@dataclass(frozen=True)
class Path:
    lower: int
    endpoint: tuple
    origin: int
    values: tuple
    steps: int

    def evaluate(self, t):
        """Newton interpolation in t for the proven weight polynomials."""
        if t < self.lower:
            raise ValueError("parameter below the proven threshold")
        z = tuple(x.at(t) for x in self.endpoint)
        row = self.values
        result = [0]*3
        multiplier = 1
        for i in range(len(row)):
            for k, x in enumerate(row[0]):
                result[k] += multiplier*x
            row = tuple(tuple(a-b for a, b in zip(y, x)) for x, y in zip(row, row[1:]))
            multiplier = multiplier*(t-self.origin-i)//(i+1)
        return z, tuple(result)


def add_weights(samples, q, clock, visits, length):
    """Accumulate samples of formal polynomials. q need only be positive on-domain."""
    for t, weights in enumerate(samples):
        n = q.at(t)
        weights[0] += n*clock.at(t) + clock.c*n*(n-1)//2
        weights[1] += n*visits
        weights[2] += n*length


def signature(x):
    """A search heuristic only. Every proposed loop is proved afresh."""
    return tuple((v.a, None if v.a else min(v.b, 12)) for v in x)


def translated(old, x, length):
    delta = [y.b-v.b for v, y in zip(old, x)]
    start = tuple(Linear(y.a, y.b, d) for y, d in zip(x, delta))
    guards = Guards()
    end, clock, visits = guards.walk(start, length)
    if any(v+d != y for v, d, y in zip(start, delta, end)):
        raise BranchFailure("motif does not translate")
    q = guards.repetitions()
    return tuple(v.plug(q) for v in start), guards.threshold(q), q, clock, visits


def flat_path(x, *, allow_first=True, limit=1500):
    """Compile the first Q arrival, skipping a marked source if requested."""
    history, trace = {}, []
    lower = 0
    samples = [[0]*3 for _ in range(3)]
    for step in range(limit):
        guards = Guards()
        if (step or not allow_first) and guards.is_q(x):
            lower = max(lower, guards.threshold())
            return Path(lower, x, 0, tuple(map(tuple, samples)), step)
        key = signature(x)
        for pos in reversed(history.get(key, [])):
            length = len(trace)-pos
            if length > 100:
                break
            try:
                end, threshold, q, clock, visits = translated(trace[pos], x, length)
            except BranchFailure:
                continue
            add_weights(samples, q, clock, visits, length)
            x, lower = end, max(lower, threshold)
            history, trace = {}, []
            break
        else:
            history.setdefault(key, []).append(len(trace))
            trace.append(x)
            clock = x[0]+1
            x, visits = guards.step(x)
            lower = max(lower, guards.threshold())
            add_weights(samples, ONE, clock, visits, 1)
    raise BranchFailure("flat path budget exhausted")
