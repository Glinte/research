"""First returns at a fixed even rank by two smaller ordinary systems."""

from dataclasses import dataclass
from math import comb

from cut_time_anchor import EMPTY, Trace, forest
from local_score_obstruction import sector
from mass_prefix import partial_sweep, project
from sixteen_section import is_catalan
from snaperz import height, sweep


def _last(y):
    return len(y) - height(y)


def _inject(z):
    return sweep((z[0] + 1,) + z[1:])


def _forest_count(factors, pairs):
    """Coefficient of t^pairs in F(t)^factors, F=1+tF^3."""
    return factors * comb(3*pairs+factors, pairs) // (3*pairs+factors)


def branch_counts(y, extra):
    """Count all releases over y by (advances, proper arch, deposited mass)."""
    y = tuple(y)
    if (not is_catalan(y) or sector(y) not in (0, 1)
            or y[_last(y)] < 2 or type(extra) is not int or extra < 2 or extra % 2):
        raise ValueError("need a native post-fall row and a positive even added mass")
    delta = height(y)-1
    pairs = extra // 2
    counts = {}
    d = 0
    while True:
        v = sweep(y)
        if height(v) > height(y):
            for u in range(1, pairs+1):
                counts[d, True, 2*u] = _forest_count(delta-d+2*u, pairs-u)
            return counts
        d += 1
        y = v
        for u in range(1, pairs):
            counts[d, False, 2*u] = _forest_count(delta-d+2*u+3, pairs-u-1)


@dataclass(frozen=True)
class Release:
    """Immediately after a J at which the following rank detached."""

    left: tuple
    right: tuple

    def row(self):
        return self.left[:_last(self.left)+1] + self.right

    @classmethod
    def root(cls, width, rank):
        if (type(width) is not int or type(rank) is not int or
                not 0 < rank < width or rank % 2 or width % 2):
            raise ValueError("need a proper positive even rank at even width")
        return cls((rank,) + (0,) * (rank-1), (1,) * (width-rank) + (0,) * (rank-1))

    @classmethod
    def read(cls, state, rank):
        """Return None if the row is outside the chosen section."""
        state = tuple(state)
        if not is_catalan(state) or sector(state) not in (0, 1):
            raise ValueError("need a nonempty Catalan state in an even sector")
        if type(rank) is not int or not 0 < rank < len(state) or rank % 2:
            raise ValueError("need a proper positive even rank")
        y = project(state, rank)
        r = _last(y)
        if y[r] >= 2 and state[r] == y[r] and state[r+1]:
            return cls(y, state[r+1:])
        return None


@dataclass(frozen=True)
class Interval:
    end: Release
    advances: int
    slots: Trace
    joined: str
    visits: int

    @property
    def duration(self):
        return self.advances + 2 * self.slots.length + len(self.joined)


@dataclass(frozen=True)
class _Power:
    end: tuple
    visits: int
    pulses: Trace

    def then(self, other):
        return _Power(other.end, self.visits + other.visits,
                      self.pulses.then(other.pulses))


class Table:
    """Cache only ordinary lower rises and paired powers actually used."""

    def __init__(self):
        self.rises = {}
        self.powers = {}

    def _rise(self, y):
        """First strict rightward passage, promised to exist."""
        todo = [y]
        while todo:
            u = todo.pop()
            if u in self.rises:
                continue
            v = sweep(u)
            if _last(v) > _last(u):
                self.rises[u] = 1, v
                continue
            assert _last(v) == _last(u) - 1
            if v not in self.rises:
                todo.extend((u, v))
                continue
            a, w = self.rises[v]
            if w not in self.rises:
                todo.extend((u, w))
                continue
            b, x = self.rises[w]
            self.rises[u] = 1 + a + b, x
        return self.rises[y]

    def _power(self, v, h):
        """Take 2h sweeps. Also emit one head test per pair of sweeps."""
        out = _Power(v, 0, EMPTY)
        for i in range(h.bit_length()):
            if not (h >> i) & 1:
                continue
            todo = [(out.end, i)]
            while todo:
                key = todo.pop()
                if key in self.powers:
                    continue
                u, j = key
                if not j:
                    w = sweep(u)
                    self.powers[key] = _Power(sweep(w), u[-1]+w[-1],
                                              Trace.letter(int(u[0] == 1)))
                    continue
                a = u, j-1
                if a not in self.powers:
                    todo.extend((key, a))
                    continue
                first = self.powers[a]
                b = first.end, j-1
                if b not in self.powers:
                    todo.extend((key, b))
                    continue
                self.powers[key] = first.then(self.powers[b])
            out = out.then(self.powers[out.end, i])
        return out

    def _collision(self, z, h):
        """Advance the parked suffix through the final pull at the cut."""
        cells = []
        for i, v in enumerate(forest(z)):
            if not i:
                out = self._power(v, h-1)
                w = sweep(out.end)
                shared = w[0]
                visits = out.visits + out.end[-1] + w[-1]
                slots = out.pulses.then(Trace.letter(int(out.end[0] == 1)))
                cells.extend((0,) + sweep(w[1:]))
            else:
                cells.append(0)
                if v:
                    out = self._power(v, h)
                    cells.extend(out.end)
                    visits = out.visits
                else:
                    visits = 0
        return tuple(cells), shared, slots, visits

    def deposit(self, start):
        """Stop when the next rank first joins, before the joined part."""
        y, z = start.left, start.right
        slots = EMPTY
        advances = visits = 0
        while True:
            v = sweep(y)
            if _last(v) < _last(y):
                ticks, y = self._rise(v)
                z, e, slots, hits = self._collision(z, (ticks+1)//2)
                visits += hits
                break
            assert _last(v) == _last(y) + 1
            visits += z[-1]
            advances += 1
            e = z[0] - 1
            y, z = v, _inject(z[1:])
            if e:
                break
        assert e > 0 and not e % 2
        return y, z, e, advances, slots, visits

    def next(self, start):
        """One first return from a Release, with all pre-sweep visits."""
        y, z, e, advances, slots, visits = self.deposit(start)
        joined = []
        while e:
            visits += z[-1]
            v = sweep(y)
            if _last(v) < _last(y):
                joined.append("U")
                y, z = v, (0,) + sweep(z)
            else:
                assert _last(v) == _last(y) + 1
                joined.append("J")
                y, z = partial_sweep(y), _inject(z)
                e -= 1
        return Interval(Release(y, z), advances, slots, "".join(joined), visits)

    def count(self, width, rank):
        """Count a packed even root period from the chosen release section."""
        start = state = Release.root(width, rank)
        visits = ticks = events = 0
        while True:
            step = self.next(state)
            ticks += step.duration
            visits += step.visits
            events += 1
            state = step.end
            if state == start:
                return {"period": ticks, "epsilon": visits % 2,
                        "pulses": (1 + visits % 2) * ticks - width + 1,
                        "visits": visits, "returns": events}
