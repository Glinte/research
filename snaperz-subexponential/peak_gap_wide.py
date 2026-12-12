"""Polynomial-cost excursions with exactly one small shifted coordinate."""

from dataclasses import dataclass
from math import lcm

from peak_gap_kernel import EXPONENTS
from peak_gap_observe import Wall, observe_step


@dataclass(frozen=True)
class Segment:
    target: tuple
    # (duration, reduced updates, terminal maxima, terminal ones, full-gap mass)
    weights: tuple
    closed: bool = False


@dataclass(frozen=True)
class Rule:
    symbol: tuple
    perm: tuple
    shift: tuple
    ones: int


@dataclass(frozen=True)
class Program:
    length: int
    perm: tuple
    shift: tuple
    guard: tuple
    base: int
    coeff: tuple
    ones: int


def _add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def _period(x):
    for k in range(1, len(x)+1):
        if all(x[(j+k) % len(x)] == a for j, a in enumerate(x)):
            return k
    raise AssertionError("no rotation period")


def _cycles(perm):
    seen = set()
    for i in range(len(perm)):
        if i not in seen:
            row = []
            while i not in seen:
                row.append(i)
                seen.add(i)
                i = perm[i]
            if i != row[0]:
                raise AssertionError("not a permutation")
            yield row


def _limit(x, route):
    """First failed lap, or primitive period if there is no failure."""
    limit = None
    period = 1
    for cycle in _cycles(route.perm):
        c = len(cycle)
        drift = sum(route.shift[i] for i in cycle)
        if drift == 0:
            offset = 0
            values = []
            for i in cycle:
                values.append(x[i]-offset)
                offset += route.shift[i]
            period = lcm(period, _period(values))
        for start in range(c):
            v = x[cycle[start]]
            for r in range(c):
                i = cycle[(start+r) % c]
                slack = v-route.guard[i]
                if slack < 0:
                    t = r
                elif drift < 0:
                    t = r+c*(1+slack//(-drift))
                else:
                    t = None
                if t is not None and (limit is None or t < limit):
                    limit = t
                v += route.shift[i]
    if limit is None:
        return period, True
    return limit, False


def _advance_laps(x, route, laps):
    """Sum the affine clocks on whole laps without expanding the lcm."""
    clock = route.base*laps
    out = [None]*len(x)
    for cycle in _cycles(route.perm):
        c = len(cycle)
        drift = sum(route.shift[i] for i in cycle)
        h, rem = divmod(laps, c)
        for start in range(c):
            v = x[cycle[start]]
            for r in range(c):
                i = cycle[(start+r) % c]
                if r == rem:
                    out[i] = v+h*drift
                cnt = h+(r < rem)
                clock += route.coeff[i]*(cnt*v+drift*(cnt*(cnt-1)//2))
                v += route.shift[i]
    return tuple(out), (clock, route.length*laps, 0, route.ones*laps, 0)


class Wide:
    """Arbitrary s>=4, d>=1, q>=0. Arguments to dynamics use shifted tuples."""

    def __init__(self, s, d, q):
        if min(s-4, d-1, q) < 0:
            raise ValueError("need s >= 4, d >= 1 and q >= 0")
        self.s = s
        self.d = d
        self.q = q
        self.offset = (d+q-1,) + (0,)*(s-2) + (d+s-2,)
        self.radius = (s-1)**2 + d+q + max(self.offset)
        self.threshold = self.radius+s+5
        self.rules = {}

    def encode(self, x):
        if len(x) != self.s or min(x) < 0:
            raise ValueError("wrong width or negative value")
        level = 0
        for a in x:
            level += a-1
            if level < 0:
                raise ValueError("prefix bound violated")
        return _add(x, self.offset)

    def decode(self, y):
        return tuple(v-h for v, h in zip(y, self.offset))

    def direct(self, y):
        x = self.decode(y)
        z, b, u = observe_step(x, self.d, self.q)
        mark = x[-1] if not any(x[1:-1]) else 0
        return Segment(self.encode(z), (y[0]+1, 1, b, u, mark))

    def small(self, y):
        return tuple(i for i, a in enumerate(y) if a < self.threshold)

    def rule(self, symbol):
        if symbol not in self.rules:
            j, a = symbol
            h = 4*self.threshold
            probe = tuple(a if i == j else (i+1)*h for i in range(self.s))
            step = self.direct(probe)
            (k,) = self.small(step.target)
            if step.weights[2] or step.weights[4]:
                raise AssertionError("forbidden terminal or gap maximum")
            perm = [None]*self.s
            shift = [None]*self.s
            for i, v in enumerate(step.target):
                source = j if i == k else (v+h//2)//h-1
                perm[source] = i
                shift[source] = v-probe[source]
            if (None in perm or any(abs(u) > self.radius for u in shift)):
                raise AssertionError("invalid displacement probe")
            self.rules[symbol] = Rule((k, step.target[k]), tuple(perm),
                                      tuple(shift), step.weights[3])
        return self.rules[symbol]

    def program(self, symbol):
        """One cycle of the finite symbol permutation."""
        t = self.threshold
        n = self.s
        s = symbol[0]
        origin = list(range(n))
        shift = [0]*n
        guard = [t]*n
        guard[s] = 0
        coeff = [0]*n
        length = base = ones = 0
        z = symbol
        while True:
            if length >= n*t:
                raise AssertionError("symbol did not return")
            r = self.rule(z)
            first = origin[0]
            base += 1
            if first == s:
                base += z[1]
            else:
                coeff[first] += 1
                base += shift[first]
            ones += r.ones
            new = [None]*n
            for i, label in enumerate(origin):
                new[r.perm[i]] = label
                shift[label] += r.shift[i]
                if label != s:
                    guard[label] = max(guard[label], t-shift[label])
            origin = new
            length += 1
            z = r.symbol
            if z == symbol:
                break
        perm = tuple(origin.index(i) for i in range(n))
        if perm[s] != s or shift[s] or sum(shift):
            raise AssertionError("symbol cycle failed mass conservation")
        return Program(length, perm, tuple(shift), tuple(guard),
                       base, tuple(coeff), ones)

    def outside(self, y):
        """First arrival at >=2 small coordinates, or a full closed lap."""
        (i,) = self.small(y)
        route = self.program((i, y[i]))
        laps, closed = _limit(y, route)
        x, weights = _advance_laps(y, route, laps)
        if closed:
            if x != y:
                raise AssertionError("wrong primitive period")
            return Segment(x, weights, True)
        for _ in range(route.length):
            q = self.direct(x)
            x, weights = q.target, _add(weights, q.weights)
            if len(self.small(x)) >= 2:
                return Segment(x, weights)
        raise AssertionError("predicted guard did not fail")

    def first(self, x):
        """Positive first return to the core of at least two small coordinates."""
        if len(self.small(x)) < 2:
            raise ValueError("expected at least two small coordinates")
        step = self.direct(x)
        if len(self.small(step.target)) >= 2:
            return step
        passage = self.outside(step.target)
        if passage.closed:
            raise AssertionError("entered an exterior cycle")
        return Segment(passage.target, _add(step.weights, passage.weights))


def wide_wall(kernel, width, mass):
    """Returns (ordinary readouts, reduced updates, explicit core queries)."""
    if kernel not in EXPONENTS or width < kernel+4 or mass < width:
        raise ValueError("a certified kernel with >=4 remaining cells is required")
    f = Wide(width-kernel, 2*kernel-1, EXPONENTS[kernel])
    x = root = f.encode((mass-kernel,)+(0,)*(f.s-1))
    total = (0,)*5
    queries = 0
    while True:
        step = f.first(x)
        x, total = step.target, _add(total, step.weights)
        queries += 1
        if x == root:
            break
    period, returns, top, one, mark = total
    beta = mass-width+1
    o = (period-beta)//2 if mark == beta else None
    r = (o+mass-1) % period if o is not None else None
    return Wall(period, top, one, mark, o, r), returns, queries
