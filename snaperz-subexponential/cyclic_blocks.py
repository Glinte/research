"""Binary block products and one-sided constraints on circular Fuss returns."""

from dataclasses import dataclass
from math import lcm

from cyclic_fuss import rotate, sweep


def block(m, k):
    if k not in (1, 2) or m < 5-k:
        raise ValueError("need k=1 and m>=4, or k=2 and m>=3")
    return (0,)+(1,)*(m-1)


def _path(m, k, limit=None):
    """The distinct block states, and a period if found by limit."""
    x = block(m, k)
    path = []
    while limit is None or len(path) < limit:
        path.append(x)
        x = sweep(x, k)
        if x == path[0]:
            return path, len(path)
    path.append(x)
    return path, None


def _gaps(x):
    starts = [i for i, a in enumerate(x) if not a]
    return [(i, j-i) for i, j in zip(starts, starts[1:]+[starts[0]+len(x)])]


def _check(x, k):
    if k not in (1, 2) or not x or min(x) != 0 or max(x) != 1 or any(a not in (0, 1) for a in x):
        raise ValueError("need k=1 or 2 and a nonconstant binary word")


class Product:
    """Independent clocks for a circle of blocks satisfying the spacing test."""

    def __init__(self, x, k):
        _check(x, k)
        gaps = _gaps(x)
        self.origin = gaps[0][0]
        self.widths = tuple(m for i, m in gaps)
        if min(self.widths) < 5-k:
            raise ValueError("insufficient spacing between zeros")
        self.paths = {m: _path(m, k)[0] for m in set(self.widths)}
        self.period = lcm(*(len(p) for p in self.paths.values()))

    def at(self, t):
        """The labelled state after any signed number of sweeps on this cycle."""
        x = []
        for m in self.widths:
            path = self.paths[m]
            x.extend(path[t % len(path)])
        return rotate(tuple(x), -self.origin)


@dataclass(frozen=True)
class Guard:
    """Binary returns through 'through' must be multiples of q, or are impossible for q=None."""

    bit: int
    start: int
    width: int
    through: int
    q: int | None


def guards(x, k, horizon=None):
    """Constraints from blocks in both polarities, proved up to a finite horizon."""
    _check(x, k)
    if horizon is None:
        horizon = 2*len(x)
    if horizon < 1:
        raise ValueError("positive sweep horizon required")
    cache = {}
    result = []
    for bit in (0, 1):
        gaps = _gaps(tuple(a ^ bit for a in x))
        bad = next((i for i, (_, m) in enumerate(gaps) if m < 5-k), None)
        u = horizon
        if bad is not None:
            gaps = rotate(gaps, bad)
        for start, m in gaps:
            if m < 5-k:
                u = 1
                continue
            if m not in cache:
                cache[m] = _path(m, k, horizon)
            path, q = cache[m]
            result.append(Guard(bit, start, m, u, q))
            z = path[u % len(path)]
            delay = m + max(z[j]-j for j in range(1, m))
            u = min(horizon, u+delay)
    return tuple(result)


def lower_bound(x, k, horizon=None):
    """A polynomial lower bound with default horizon. Does not follow the full word."""
    constraints = guards(x, k, horizon)
    # The first scan writes a ramp over each constant run.
    v = tuple(int(a == x[i-1]) for i, a in enumerate(x))
    t = max(1, k*max(m-1 for _, m in _gaps(v)))
    active = sorted(constraints, key=lambda a: a.through, reverse=True)
    if not active or t > active[0].through:
        return t
    best, step = active[0].through+1, 1
    for i, g in enumerate(active):
        if g.q is None or t > g.through:
            break
        step = lcm(step, g.q)
        if step > g.through:
            break
        low = max(t, active[i+1].through+1) if i+1 < len(active) else t
        candidate = (low+step-1)//step * step
        if candidate <= g.through:
            best = candidate
    return best
