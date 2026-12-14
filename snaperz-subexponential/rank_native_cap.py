"""Finite certificate for isolated native strips with bounded occupancies.

See rank-native-cap.md. Time graphs are ordered along the spatial sites.
They track two adjacent occupancies and the parity of the right site.
"""

from height_two_certificate import components
from rank_native_columns import projection


def pair(x, y):
    return (x == 0 and y % 2 == 0) or x % 2 == y % 2 == 1


def inverse_center(a, b, c):
    return 1 - (a > 0) + b*(c > 0) if b else max(a-1, 0)


def first(cap):
    labels = [(q, 0, b) for q in range(2) for b in range(1, cap+1)
              if q or pair(0, b)]
    return tuple((label, tuple(j for j, v in enumerate(labels) if label[0] != v[0]))
                 for label in labels)


def extend(graph, cap):
    labels = {(i, c): (1-q, b, c) for i, ((q, _, b), _) in enumerate(graph)
              for c in range(cap+1) if not q or pair(b, c)}
    edges = {}
    for u in labels:
        i, c = u
        (_, a, b), row = graph[i]
        h = inverse_center(a, b, c)
        edges[u] = tuple((j, d) for j in row if graph[j][0][2] == h
                         for d in range(cap+1) if (j, d) in labels)
    return labels, edges


def close(graph):
    edges = {}
    for i, ((q, a, b), row) in enumerate(graph):
        if b <= 1 and (not q or pair(b, 0)):
            edges[i] = tuple(j for j in row if graph[j][0][2] == inverse_center(a, b, 0))
    return {i: tuple(j for j in row if j in edges) for i, row in edges.items()}


def as_graph(labels, edges):
    """Renumber without projecting or deleting any part of the time graph."""
    number = {u: i for i, u in enumerate(labels)}
    return tuple((labels[u], tuple(number[v] for v in edges[u])) for u in labels)


def paths(edges):
    """Find cyclic components and bound the number and length of visits."""
    parts = components({u: dict(enumerate(row)) for u, row in edges.items()})
    index = {u: j for j, part in enumerate(parts) for u in part}
    visits = [0]*len(parts)
    lengths = [0]*len(parts)
    for i in reversed(range(len(parts))):
        part = parts[i]
        exits = {index[v] for u in part for v in edges[u] if index[v] != i}
        assert all(i < v for v in exits)
        visits[i] = (len(part) > 1) + max((visits[v] for v in exits), default=0)
        if len(part) == 1:
            assert part[0] not in edges[part[0]]
            lengths[i] = 1 + max((lengths[v] for v in exits), default=0)
    return ([part for part in parts if len(part) > 1],
            max(visits, default=0), max(lengths, default=0))


def internal(part, edges):
    keep = set(part)
    return {u: tuple(v for v in edges[u] if v in keep) for u in part}


def reach(edges, period):
    """All pairs of vertices joined by a walk of exactly period transitions."""
    ids = {u: 1 << i for i, u in enumerate(edges)}
    values = ids
    for _ in range(period):
        new = {}
        for u, row in edges.items():
            value = 0
            for v in row:
                value |= values[v]
            new[u] = value
        values = new
    vertices = list(edges)
    for u, value in values.items():
        while value:
            bit = value & -value
            yield u, vertices[bit.bit_length()-1]
            value -= bit


def prefix_pairs(graphs, transfers, depth):
    """Propagate p-step endpoint pairs from an unrestricted right boundary."""
    pairs = None
    for _ in range(depth):
        prior = [set() for _ in graphs]
        for i, j, choices in transfers:
            prior[i].update((a, b) for u, v, a, b in choices
                            if pairs is None or (u, v) in pairs[j])
        pairs = prior
    assert pairs is not None
    return (sum(map(len, pairs)),
            sum(g[u][0][2] != g[v][0][2]
                for g, relation in zip(graphs, pairs, strict=True) for u, v in relation))


def certificate(cap=5, period=180, trim=107, *, open_depth=None):
    graphs = [first(cap)]
    transfers = []
    terminals = []
    bridges = []
    for i, g in enumerate(graphs):
        labels, edges = extend(g, cap)
        cyclic, visits, length = paths(edges)
        if visits > 1:
            # At the one ambiguous extension require two further spatial sites.
            h = as_graph(labels, edges)
            for _ in range(2):
                h = as_graph(*extend(h, cap))
            _, visits, length = paths({u: row for u, (_, row) in enumerate(h)})
            bridges.append((len(g), len(h), length))
        assert visits <= 1 and length <= trim
        for part in cyclic:
            nxt, names = projection(part, labels, edges)
            if nxt not in graphs:
                graphs.append(nxt)
            j = graphs.index(nxt)
            allowed = [(names[u], names[v], u[0], v[0])
                       for u, v in reach(internal(part, edges), period)]
            transfers.append((i, j, allowed))
        final = close(g)
        closed, visits, length = paths(final)
        assert visits <= 1 and length <= trim
        terminals.append({pair for part in closed
                          for pair in reach(internal(part, final), period)})

    if open_depth is not None:
        return prefix_pairs(graphs, transfers, open_depth)

    # Propagate possible endpoint pairs from terminal graphs back to the head.
    before = sum(map(len, terminals))
    old = -1
    while sum(map(len, terminals)) != old:
        old = sum(map(len, terminals))
        for i, j, choices in transfers:
            terminals[i].update((a, b) for u, v, a, b in choices if (u, v) in terminals[j])
    for g, pairs in zip(graphs, terminals, strict=True):
        assert all(g[u][0][2] == g[v][0][2] for u, v in pairs)
    return (len(graphs), max(map(len, graphs)), bridges,
            sum(len(t) for _, _, t in transfers), before, old)


if __name__ == "__main__":
    print(certificate(4, 12, 9))
    print(certificate())
