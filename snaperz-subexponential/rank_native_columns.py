"""Finite proof for the time record of one cut in a low-height rectangle.

Graphs are tuples of rows (label, successors), with no choice of start
vertex. Each step appends one spatial cut. The vertex labels retain the
two rightmost heights, their phase, and optionally an earlier height.
"""

from collections import Counter
from functools import cache

from height_two_certificate import components, local_height


def allowed(q, a, b, c):
    if b > c+1:
        return False
    if q:
        return True
    x, y = 1+b-a, 1+c-b
    return (x == 0 and y % 2 == 0) or x % 2 == y % 2 == 1


def open_pair():
    """Only downward slope, pair-left legality and one-tick height rise bounds."""
    labels = [(q, a, b, None) for q in range(2) for a in range(5)
              for b in range(max(a-1, 0), 5)
              if q or a == b+1 or (b-a) % 2 == 0]
    return tuple((label, tuple(j for j, (r, c, d, _) in enumerate(labels)
                               if r != label[0] and c <= label[1]+1 and d <= label[2]+1))
                 for label in labels)


def wall():
    """An exterior zero and a fixed first cut of height zero."""
    return (((0, 1, 0, None), (1,)), ((1, 1, 0, None), (0,)))


def extend(graph, remember=False):
    """Test J at the former rightmost cut, propagating each old transition."""
    labels = {(i, c): (1-q, b, c, b if remember else mark)
              for i, ((q, a, b, mark), _) in enumerate(graph)
              for c in range(5) if allowed(q, a, b, c)}
    edges = {}
    for i, c in labels:
        (_, a, b, _), row = graph[i]
        h = local_height(a, b, c)
        edges[i, c] = tuple((j, d) for j in row if graph[j][0][2] == h
                            for d in range(5) if (j, d) in labels)
    parts = components({u: dict(enumerate(row)) for u, row in edges.items()})
    return labels, edges, parts


def projection(part, labels, edges):
    """Merge vertices only with identical labels and successor classes."""
    inside = set(part)
    rows = {u: [v for v in edges[u] if v in inside] for u in part}
    index = dict.fromkeys(part, 0)
    while True:
        signs = {u: (labels[u], tuple(sorted({index[v] for v in rows[u]}))) for u in part}
        names = {s: i for i, s in enumerate(sorted(set(signs.values())))}
        new = {u: names[sign] for u, sign in signs.items()}
        if len(set(new.values())) == len(set(index.values())):
            break
        index = new
    result = [None] * len(names)
    for u in part:
        row = labels[u], tuple(sorted({new[v] for v in rows[u]}))
        assert result[new[u]] in (None, row) and row[1]
        result[new[u]] = row
    return tuple(result), new


def project(part, labels, edges):
    return projection(part, labels, edges)[0]


def verifies(graph, lag):
    """Every temporal path of this lag repeats the marked height."""
    values = [{label[3]} for label, _ in graph]
    assert all(None not in v for v in values)
    for _ in range(lag):
        values = [set.union(*(values[v] for v in row)) for _, row in graph]
    return all(values[u] == {label[3]} for u, (label, _) in enumerate(graph))


def certificate():
    """Start at cuts 0,1. Mark 16, extend through 19 and count periodic pieces."""
    totals = Counter()

    @cache
    def budget(graph, position):
        totals["graphs"] += 1
        if position == 19:
            if verifies(graph, 12):
                totals[12] += 1
            else:
                assert verifies(graph, 10)
                totals[10] += 1
            return 1
        labels, edges, parts = extend(graph, remember=position == 16)
        totals["vertices"] += len(labels)
        where = {u: j for j, p in enumerate(parts) for u in p}
        cost = [0] * len(parts)
        for j in reversed(range(len(parts))):
            part = parts[j]
            if len(part) == 1:
                assert part[0] not in edges[part[0]]
                local = 1
            else:
                local = budget(project(part, labels, edges), position+1)
            exits = {where[v] for u in part for v in edges[u] if where[v] != j}
            assert all(i > j for i in exits)
            cost[j] = local + max((cost[i] for i in exits), default=0)
        return max(cost, default=0)

    maximum = budget(open_pair(), 1)
    return maximum, dict(totals)


if __name__ == "__main__":
    print(certificate())
