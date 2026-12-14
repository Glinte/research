"""Passages with exact first-hit certificates for early terminal stops."""

from collections import Counter
from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from snaperz import sweep
from terminal_atoms import size
from terminal_barrier import Barrier, BarrierTable, join, right
from terminal_component import Vertex
from terminal_passage import f, forest, left_choices, one, remove_left
from terminal_section import marker
from terminal_table import Result, origin, row


def combine(first, ticks, second):
    """First positive output times, with zero for unobserved sites."""
    return tuple(a or (ticks+b if b else 0) for a, b in zip(first, second))


def trim(hits, limit, diagonal=False):
    return tuple(t if t <= limit-i*diagonal else 0
                 for i, t in enumerate(hits, 1))


@dataclass(frozen=True)
class Run:
    value: tuple
    ticks: int
    hits: tuple

    @classmethod
    def start(cls, x):
        return cls(x, 0, (0,)*len(x))

    def extend(self, ticks):
        """Do a short literal continuation to the specified total length."""
        assert ticks >= self.ticks
        x, hits = self.value, list(self.hits)
        for t in range(self.ticks+1, ticks+1):
            x = sweep(x)
            for i, a in enumerate(x):
                if a and not hits[i]:
                    hits[i] = t
        return Run(x, ticks, tuple(hits))

    def before(self, later):
        hits = combine(self.hits, self.ticks, later.hits)
        if isinstance(later, Stop):
            return Stop(self.ticks+later.hit, self.ticks+later.deadline, hits)
        return Run(later.value, self.ticks+later.ticks, hits)


@dataclass(frozen=True)
class Stop:
    hit: int
    deadline: int
    hits: tuple

    def __post_init__(self):
        assert self.deadline >= self.hit+len(self.hits)-1

    def reduce(self, v):
        """A terminal visit forbids right removal on a top passage."""
        q = next((j for j in left_choices(v, size(v)) if not self.hits[j-1]), 0)
        return remove_left(v, q), Stop(self.hit, self.deadline-q, self.hits[q:])

    def lift(self, probe):
        """Use a terminal probe of the inserted prefix, possibly itself stopped."""
        q = len(probe.hits)
        d = self.deadline+q
        if isinstance(probe, Stop):
            if probe.hit <= self.deadline:
                return None
            assert probe.deadline >= d
        else:
            if probe.ticks < d:
                probe = probe.extend(d)
            if 0 < probe.hits[-1] <= self.deadline:
                return None
        hits = trim(probe.hits, d, True)+self.hits
        return Stop(self.hit, d, hits)


@dataclass(frozen=True)
class Complete:
    start: Vertex
    end: Vertex
    ticks: int
    visits: int
    hits: tuple

    @classmethod
    def turn(cls, v):
        p = one(v)
        hits = Run.start(row(v)).extend(p.ticks).hits
        return cls(v, p.end, p.ticks, p.visits, hits)

    def then(self, other):
        hits = combine(self.hits, self.ticks, other.hits)
        if isinstance(other, Stop):
            return Stop(self.ticks+other.hit, self.ticks+other.deadline, hits)
        assert self.end == other.start
        return Complete(self.start, other.end, self.ticks+other.ticks,
                        self.visits+other.visits, hits)

    def stop(self):
        """Stop on a top passage whose last turn contains its first visit."""
        d = self.ticks+f(self.end)
        r = Run(row(self.end), self.ticks, self.hits).extend(d)
        return Stop(self.hits[-1], d, trim(r.hits, d, True))

    def shorten(self):
        bits = sum(1 << i for i, t in enumerate(self.hits) if t)
        p = Barrier(self.start, self.end, self.ticks, self.visits, bits)
        small, x, r = p.reduce()
        hits = self.hits
        if r is not None:
            cut = len(hits)-1-int(self.start.lower)
            hits = hits[:cut-len(r)]+(0,)*(len(r)-sum(r))+hits[cut:]
        return Complete(small.start, small.end, self.ticks, self.visits, hits[len(x):])

    def exact(self, ticks):
        """Discard the last turn's overrun by inverse sweeps."""
        assert 0 <= self.ticks-ticks <= 3*len(self.hits)
        x = row(self.end)
        for _ in range(self.ticks-ticks):
            x = inverse_sweep(x)
        return Run(x, ticks, trim(self.hits, ticks))


class Aligned:
    """Keep the same absolute right endpoint in all smaller powers."""

    def __init__(self, leaf=1):
        if type(leaf) is not int or leaf < 1:
            raise ValueError("positive literal cutoff required")
        self.leaf = leaf
        self.complete = {}
        self.stopped = {}
        self.work = Counter()

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.complete.clear()
        self.stopped.clear()
        self.work.clear()
        if n == 1:
            return Result(1, 1, 0, 1)
        self.root = origin(n)
        p = self._block(self.root, 1 << (2*n), "root", {})
        assert p.end == self.root
        e = p.visits % 2
        return Result(p.ticks, p.visits, e, (1+e)*p.ticks-n+1)

    def power(self, x, ticks, watch=False):
        if type(ticks) is not int or ticks < 0:
            raise ValueError("nonnegative time required")
        r = self._probe(x, ticks, watch, {})
        return None if isinstance(r, Stop) else r.value

    def _probe(self, x, need, watch, group):
        """Advance to the common end or report an earlier terminal visit."""
        self.work["probes"] += 1
        if not x or not need:
            return Run(x, need, (0,)*len(x))
        if len(x) == 1:
            return Stop(1, 1, (0,)) if watch else Run(x, need, (1,))
        r = Run.start(x)
        while r.ticks < need:
            m = marker(r.value)
            if m is not None and (r.ticks or not watch):
                later = self._block(m.mirror(), need-r.ticks,
                                    "watch" if watch else "power", group)
                if isinstance(later, Complete):
                    later = later.exact(need-r.ticks)
                return r.before(later)
            r = r.extend(r.ticks+1)
            if watch and r.hits[-1]:
                d = r.ticks+len(x)-1
                return Stop(r.ticks, d, trim(r.extend(d).hits, d, True))
        return r

    def _forest(self, y, need, ticks, group):
        times = [0]*len(y)
        offset = 0

        def part(x, t, watch):
            nonlocal offset
            while not y[offset]:
                offset += 1
            run = self._probe(x, need, False, group).extend(t)
            times[offset:offset+len(x)] = run.hits
            offset += len(x)
            return run.value

        return forest(y, ticks, part), tuple(times)

    def _lift(self, v, p, x, y, need, group):
        """Test the stored right mask before starting any powers."""
        u, times = p.end, p.hits
        if y is not None:
            h = len(y)-sum(y)
            cut = size(p.start)-1-int(v.lower)-h
            if times[cut-1]:
                return None
        if x:
            r = self._probe(x, need, True, group)
            if isinstance(r, Stop):
                return None
            r = r.extend(p.ticks)
            if r.extend(p.ticks+f(u)).hits[-1]:
                return None
        if y is not None:
            z, inside = self._forest(y, need, p.ticks, group)
            u = right(u, cut, z)
            times = times[:cut]+inside+times[cut+h:]
        if x:
            u = join(u, r.value)
            times = r.hits+times
        return Complete(v, u, p.ticks, p.visits, times)

    def _lookup(self, v, need, mode, group):
        key = BarrierTable._key(v)
        rights = [(key, None), *BarrierTable._rights(key, size(v))]
        for q in [0, *left_choices(v, size(v))]:
            x = v.turn.z[:q]
            if mode == "watch":
                stop = self.stopped.get((remove_left(key, q), need))
                if stop is not None:
                    if x:
                        stop = stop.lift(self._probe(x, need, True, group))
                    if stop is not None:
                        self.work["stop_lift" if x else "stop_exact"] += 1
                        return stop
                    self.work["failed"] += 1
            for candidate, y in rights:
                p = self.complete.get((remove_left(candidate, q), need))
                if p is None or (mode == "watch" and 0 < p.hits[-1] <= need):
                    continue
                if not x and y is None:
                    self.work["exact"] += 1
                    return p
                lifted = self._lift(v, p, x, y, need, group)
                if lifted is not None:
                    self.work["both" if x and y else "left" if x else "right"] += 1
                    return lifted
                self.work["failed"] += 1
        return None

    def _direct(self, v, limit, mode):
        p = None
        while p is None or p.ticks < limit:
            self.work["turns"] += 1
            step = Complete.turn(v)
            p = step if p is None else p.then(step)
            if mode == "watch" and 0 < p.hits[-1] <= limit:
                return p.stop()
            v = p.end
            if mode == "root" and v == self.root:
                break
        return p

    def _split(self, v, need, mode):
        # Skip empty left halves, then bisect at the last dyadic midpoint.
        half = 1 << ((need-1).bit_length()-1)
        p = self._block(v, need-half, mode, {})
        if isinstance(p, Stop) or (mode == "root" and p.end == self.root):
            return p
        if mode == "watch" and 0 < p.hits[-1] <= need:
            return p.stop()
        if p.ticks >= need:
            return p
        return p.then(self._block(p.end, need-p.ticks, mode, {}))

    def _block(self, v, need, mode, group):
        # All calls in this group use one absolute dyadic endpoint. Keep
        # even failed probes and unshortened results until the group returns.
        key = (v, need, mode)
        if key in group:
            self.work["local"] += 1
            return group[key]
        if need <= self.leaf:
            p = self._direct(v, need, mode)
        else:
            p = self._large(v, need, mode, group)
        group[key] = p
        return p

    def _large(self, v, need, mode, group):
        if mode == "watch":
            early = self._direct(v, self.leaf, mode)
            if isinstance(early, Stop):
                return early
        p = self._lookup(v, need, mode, group)
        if p is not None:
            return p
        p = self._split(v, need, mode)
        if isinstance(p, Stop):
            u, short = p.reduce(v)
            self.stopped[BarrierTable._key(u), need] = short
            self.work["stored_stop"] += 1
        elif mode != "root" or p.end != self.root:
            short = p.shorten()
            self.complete[BarrierTable._key(short.start), need] = short
            self.work["stored"] += 1
        return p
