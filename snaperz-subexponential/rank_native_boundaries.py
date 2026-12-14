"""One-sided flux decoders for strips. See rank-native-boundaries.md."""

from functools import cache
from itertools import product

from height_two_certificate import components
from rank_native_cap import pair
from rank_native_drift import GENERAL, NATIVE, flux, successors


def caps(rule):
    return ((rule.cap+1,) if rule.native else ()) + (rule.cap,)*4


@cache
def graph(rule):
    """Vertices store first-site parity, capped piles and right support."""
    bounds = caps(rule)
    first = rule._replace(cap=bounds[0])
    vertices = set()
    for q in range(1+int(rule.native)):
        for x in product(*(range(c+1) for c in bounds)):
            if rule.native and any(not pair(x[i-1], x[i]) for i in range(2-q, len(x), 2)):
                continue
            for r in (0, 1):
                if rule.native and (q+len(x)) % 2 == 0 and x[-1] and not (x[-1] % 2 and r):
                    continue
                vertices.add((q, x, r))
    edges = {u: vertices.intersection(successors(u, first)) for u in vertices}
    parts = components({u: dict(enumerate(row)) for u, row in edges.items()})
    index = {u: i for i, part in enumerate(parts) for u in part}
    inside = {u: {v for v in row if index[u] == index[v]} for u, row in edges.items()}
    return edges, index, inside


def certificate(rule):
    """Compare every pair of paths from one vertex reading equal support bits."""
    edges, index, inside = graph(rule)
    seen = {(u, u) for u in edges}
    todo = list(seen)
    while todo:
        u, v = todo.pop()
        assert flux(u) == flux(v)
        for a in inside[u]:
            for b in inside[v]:
                if a[-1] == b[-1] and (a, b) not in seen:
                    seen.add((a, b))
                    todo.append((a, b))
    return len(edges), sum(map(len, edges.values())), len(set(index.values())), len(seen)


def left_code(rows, i, start, rule):
    """Emit (length, initial vertex) or (length, constant flux) for each piece."""
    bounds = caps(rule)
    assert i >= len(bounds)
    edges, index, _ = graph(rule)
    pieces = []
    previous = None
    for t, x in enumerate(rows, start):
        piles = x[i-len(bounds):i]
        u = ((t+i-len(bounds)) % 2 if rule.native else 0, tuple(piles), int(x[i] > 0))
        if u in edges:
            if previous is not None:
                assert u in edges[previous]
            if previous is None or index[u] != index[previous]:
                pieces.append((1, u))
            else:
                size, first = pieces.pop()
                pieces.append((size+1, first))
            previous = u
        else:
            assert any(a > b for a, b in zip(piles, bounds, strict=True))
            f = flux(u)
            if pieces and pieces[-1][1] == f:
                size, _ = pieces.pop()
                pieces.append((size+1, f))
            else:
                pieces.append((1, f))
            previous = None
    return pieces


class Left:
    def __init__(self, pieces, rule):
        self.inside = graph(rule)[2]
        self.pieces = iter(pieces)
        self.remaining = 0

    def step(self, support):
        if not self.remaining:
            self.remaining, self.first = next(self.pieces)
            if not isinstance(self.first, int):
                self.options = {self.first}
        self.remaining -= 1
        if isinstance(self.first, int):
            return self.first
        now = {u for u in self.options if u[-1] == support}
        value, = {flux(u) for u in now}
        self.options = {v for u in now for v in self.inside[u]}
        return value


class Right:
    def __init__(self, support, ends, phase, rule):
        """Map starts to ends of long and terminal runs, in relative ticks."""
        self.support = support
        self.ends = ends
        self.last = -1
        self.t = 0
        self.phase = phase
        self.rule = rule

    def step(self, pile):
        t = self.t
        self.t += 1
        if not pile:
            return 0
        if not self.support:
            self.support = pile > 1
            return pile-1
        self.last = self.ends.get(t, self.last)
        self.support = t < self.last or (t > self.last and self.rule.native and (self.phase+t) % 2)
        return -1


if __name__ == "__main__":
    for r in (GENERAL, NATIVE):
        print(r.cap, certificate(r))
