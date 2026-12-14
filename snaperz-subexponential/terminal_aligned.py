"""Passages with exact first-hit certificates for early terminal stops."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from snaperz import sweep
from terminal_atoms import size
from terminal_barrier import Barrier
from terminal_component import Vertex
from terminal_passage import f, left_choices, one, remove_left
from terminal_table import row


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
