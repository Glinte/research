"""Finite certificate for native trajectories in a strip of five height values.

The graph contains paths along each spatial row. Its labels encode the
height before the site and the parity of the site plus the time.
See rank-native-height.md for the projection and width estimates.
"""

from collections import Counter
from functools import cache

from height_two_certificate import components, local_height

SIZE = 5
DEPTH = 27


def index(groups):
    return {u: i for i, group in enumerate(groups) for u in group}


def preimage(graph):
    """Emit c at cut j+1 today while reading J(a,b,c) at cut j tomorrow."""
    raw = {}
    for u, row in graph.items():
        parity, = {symbol // SIZE for symbol in row}
        offset = parity * SIZE
        for a in range(SIZE):
            for b in range(max(a - 1, 0), SIZE):
                edges = raw[u, a, b] = {}
                x = 1 + b - a
                for c in range(max(b - 1, 0), SIZE):
                    y = 1 + c - b
                    if parity and not ((x == 0 and y % 2 == 0) or x % 2 == y % 2 == 1):
                        continue
                    d = local_height(a, b, c)
                    if d < SIZE and offset + d in row:
                        edges[offset + c] = (row[offset + d], b, c)
    return raw


def project(raw, where):
    """Retain internal edges of components, then quotient by label followers."""
    internal = {u: {s: v for s, v in row.items() if where[u] == where[v]}
                for u, row in raw.items()}
    kept = {u: row for u, row in internal.items() if row}
    partition = dict.fromkeys(kept, 0)
    while True:
        signs = {u: tuple((s, partition[v]) for s, v in sorted(row.items()))
                 for u, row in kept.items()}
        names = {s: i for i, s in enumerate(sorted(set(signs.values())))}
        refined = {u: names[sign] for u, sign in signs.items()}
        if len(set(refined.values())) == len(set(partition.values())):
            break
        partition = refined
    graph = {}
    for u, row in kept.items():
        edges = {s: refined[v] for s, v in row.items()}
        assert graph.setdefault(refined[u], edges) == edges
    return graph, refined


def layer(graph):
    """Record the old and new components and the condensation DAG for each step."""
    raw = preimage(graph)
    parts = components(raw)
    where = index(parts)
    reduced, labels = project(raw, where)
    before, after = index(components(graph)), index(components(reduced))
    dag = []
    for i, group in enumerate(parts):
        old, = {before[u[0]] for u in group}
        new, = {after[labels[u]] if u in labels else None for u in group}
        reach = {where[v] for u in group for v in raw[u].values() if where[v] != i}
        assert all(i < j for j in reach)
        dag.append((old, new, reach))
    return reduced, dag


def construct():
    graph = {q: {q*SIZE + a: 1-q for a in range(SIZE)} for q in range(2)}
    layers = []
    for _ in range(DEPTH):
        graph, dag = layer(graph)
        layers.append(dag)
    return graph, layers


def exceptions(layers, cost):
    """Maximum sum along a component path, charging one per crossing."""
    for dag in reversed(layers):
        weight = {}
        previous = {}
        for i in reversed(range(len(dag))):
            old, new, reach = dag[i]
            weight[i] = 0 if new is None else cost[new]
            weight[i] += max((1 + weight[j] for j in reach), default=0)
            previous[old] = max(previous.get(old, 0), 2 + weight[i])
        cost = previous
    return cost[0]


def cycle_period(graph, group):
    u = group[0]
    h = ()
    for _ in group:
        (s, u), = graph[u].items()
        h += (s % SIZE,)
    assert u == group[0]
    seen = {}
    while h not in seen:
        seen[h] = len(seen)
        h = tuple(local_height(h[i-1], h[i], h[(i+1) % len(h)]) for i in range(len(h)))
        assert all(a in range(SIZE) for a in h)
    return seen[h], len(seen) - seen[h]


def check_cones(graph, group):
    """Check all 25-letter paths, dividing the cone into two six-step parts."""
    @cache
    def apex(h):
        if len(h) == 1:
            return h[0]
        return local_height(apex(h[:-2]), apex(h[1:-1]), apex(h[2:]))

    def visit(u, h, middle):
        if len(h) == 25:
            assert h[12] == apex(middle)
            return 1
        total = 0
        for s, v in graph[u].items():
            w = h + bytes([s % SIZE])
            z = middle
            if len(w) >= 13:
                z += bytes([apex(w[-13:])])
            total += visit(v, w, z)
        return total

    return sum(visit(u, b"", b"") for u in group)


def certificate():
    graph, layers = construct()
    assert len(graph) == 123 and sum(map(len, graph.values())) == 153
    groups = components(graph)
    cycles = Counter()
    branches = []
    for group in groups:
        edges = sum(len(graph[u]) for u in group)
        if edges == len(group):
            delay, period = cycle_period(graph, group)
            assert delay <= 3 and 60 % period == 0
            cycles[len(group), delay, period] += 1
        else:
            branches.append((len(group), edges, check_cones(graph, group)))
    bound = exceptions(layers, dict.fromkeys(range(len(groups)), 128))
    return dict(cycles), sorted(branches), bound


if __name__ == "__main__":
    print(certificate())
