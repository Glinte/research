"""Split a balanced ordinary color-one orbit into a scanner and autonomous Catalan blocks."""

from dataclasses import dataclass
from math import comb, lcm

from arithmetic_return_family import inverse_sweep
from frontier_counter import catalan, require
from frontier_rotation import Count, decode, encode, step, triangle, untriangle
from snaperz import catalan_number, sweep


def _shift(x, steps):
    op = sweep if steps >= 0 else inverse_sweep
    for _ in range(abs(steps)):
        x = op(x)
    return x


def _parse(z):
    """Balanced words separated by zeros where a prefix reaches a new minimum."""
    groups = []
    first = value = 0
    for i, x in enumerate(z):
        value += x-1
        if value < 0:
            groups.append(z[first:i])
            first, value = i+1, 0
    groups.append(z[first:])
    require(all(catalan(v) for v in groups))
    return groups


def _lap(x, steps=0):
    """Primitive counts, a binary-time endpoint and terminal visits before that endpoint."""
    if not x:
        return Count(1, 0, 0, "empty"), (), 0
    y = x
    period = visits = ones = 0
    while True:
        period += 1
        visits += y[-1] == 1
        ones += y[0] == 1
        y = sweep(y)
        if y == x:
            break
    laps, rem = divmod(steps, period)
    total = laps*visits
    for _ in range(rem):
        total += y[-1] == 1
        y = sweep(y)
    return Count(period, visits, ones, "ordinary"), y, total


@dataclass(frozen=True)
class Split:
    """All components are aligned to the input's ordinary phase."""
    core: tuple
    groups: tuple
    active: int
    positive: int
    live: int

    def assemble(self, core, groups):
        """Join any simultaneous phases of the factors."""
        size = len(self.groups)
        require(len(groups) == size and not any(core[-size:]))
        values = list(core[:-size])
        for z in groups:
            values.append(0)
            values.extend(z)
        return tuple(values)

    def state(self):
        return self.assemble(self.core, self.groups)

    def core_bound(self, *, cap_five=False):
        """Primitive ordinary bound. Set cap_five only when the orbit bound is known."""
        if not self.active:
            return 3
        n = len(self.core)
        if cap_five:
            controllers = catalan_number(self.live)
        else:
            controllers = comb(max(0, self.positive+2*self.live-1), self.live)
        return 4*n*(self.active+1)*self.active*controllers

    def count(self):
        """Compute the primitive ordinary period and both visit counts."""
        primary, *_ = _lap(self.core)
        period = primary.period
        for z in self.groups:
            last, *_ = _lap(z)
            period = lcm(period, last.period)
        return Count(period, last.terminal_ones*(period//last.period),
                     primary.section_returns*(period//primary.period), "scanner split")

    def jump(self, steps):
        """Return the endpoint and the number of pre-step terminal ones."""
        if type(steps) is not int or steps < 0:
            raise ValueError("nonnegative integer step count required")
        _, core, _ = _lap(self.core, steps)
        groups = []
        for z in self.groups:
            _, y, visits = _lap(z, steps)
            groups.append(y)
        return self.assemble(core, groups), visits


def split(state):
    """Return a factorization for a code with at least two positive leading entries."""
    x = tuple(state)
    if any(type(a) is not int or a < 0 for a in x) or not catalan(x):
        raise ValueError("balanced Catalan word required")
    if len(x) < 4:
        return None
    t = x[0]-1
    w = encode(_shift(x, t)[1:])
    i = w.index(0)
    if i < 2:
        return None
    m = sum(a > 1 for a in w[:i])
    if not m:
        groups = [triangle(w[i+1:])]
        core = (1,)+decode(w[:i+1])
        offset = t+i+1
        q = h = 0
    else:
        while w[0] == 1:
            w = step(w)
            t += 3
        q = sum(a >= 3 for a in w[:i]) + int(w[i+1] > 0)
        offset = t+i+2
        z = triangle(w[i+2:])
        blocks = _parse(z)
        r = m+q-1
        groups = blocks[-r:] if q else blocks
        h = len(z)-r-sum(map(len, groups))
        require(h >= 0 and len(groups) == (r if q else m))
        core = (1,)+decode(w[:i+2]+untriangle(z[:h]+(0,)*r))
    require(catalan(core))
    data = Split(_shift(core, -t), tuple(_shift(v, -offset) for v in groups), m, q, h)
    require(data.state() == x)
    return data
