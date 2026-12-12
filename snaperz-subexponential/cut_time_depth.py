"""Finite overapproximation for consecutive proper native ranks."""

from collections import defaultdict, deque

# (initial rises, arch half length, final falls). The last three
# letters represent all half lengths >= 4 in their residue modulo 3.
LABEL = {
    "A": (1, 1, 1), "B": (0, 1, 0),
    "C": (0, 2, 0), "D": (0, 2, 1), "E": (1, 2, 0), "F": (1, 2, 1),
    "G": (1, 3, 1),
    "X": (1, 4, 1), "Y": (1, 5, 1), "Z": (1, 6, 1),
}
NAME = {v: k for k, v in LABEL.items()}
STARTS = tuple((j-1+e, j, -1) for j in (1, 2) for e in (0, 1))


def code(block):
    l = block.half
    return NAME[block.left, l if l < 4 else 4+(l-4) % 3, block.right]


def steps(state, letter):
    """Output is empty or one bridge letter, optionally followed by A+."""
    t, prev, gap = state
    d, half, e = LABEL[letter]
    i = t-d+1
    if i < 1:
        return
    if i >= 3:
        # Passive. At the cap t=3 the actual value can be any >=3.
        new_gap = (max(0, gap)+2+d+e+2*half) % 3
        low = min(3, t-d+e)
        for new in range(low, 4 if t == 3 else low+1):
            yield (new, prev, new_gap), ""
        return
    j = (half-2-i) % 3
    if j == 0:
        return
    if gap < 0:
        bridge = NAME[prev-1, t+1, i-1]
    else:
        assert prev == i == 2 and t == 2
        bridge = "ZYX"[gap]
    yield (e+j-1, j, -1), bridge+("A" if half >= 4 else "")


def components(graph):
    """Sets of mutually reachable vertices, on the small certificate graphs."""
    reach = {}
    for u in graph:
        seen = {u}
        todo = [u]
        while todo:
            for _, v in graph.get(todo.pop(), ()):
                if v not in seen:
                    seen.add(v)
                    todo.append(v)
        reach[u] = seen
    remaining = set(graph)
    while remaining:
        u = next(iter(remaining))
        comp = {v for v in remaining & reach[u] if u in reach[v]}
        yield comp
        remaining.difference_update(comp)


def trim(graph):
    """Keep the internal edges of components containing some labelled edge."""
    out = {}
    for comp in components(graph):
        edges = {u: {(a, v) for a, v in graph[u] if v in comp} for u in comp}
        if any(a for row in edges.values() for a, _ in row):
            out.update(edges)
    return out


def image(graph, *, finite=False):
    """Expand the finite transducer and project to its output labels."""
    result = defaultdict(set)
    todo = deque((u, x) for u in graph for x in STARTS)
    seen = set(todo)
    while todo:
        u, x = todo.popleft()
        for a, v in graph[u]:
            for y, letters in steps(x, a):
                z = (v, y)
                if z not in seen:
                    seen.add(z)
                    todo.append(z)
                if len(letters) <= 1:
                    result[u, x].add((letters, z))
                else:
                    middle = (z, "A+")
                    result[u, x].add((letters[0], middle))
                    result[middle].update((("A", middle), ("A", z)))
    if finite:
        for v in seen:
            result.setdefault(v, set())
        return dict(result)
    return trim(result)


def deterministic(graph, *, finite=False):
    """Start anywhere, take epsilon closures and merge equivalent states."""
    def closure(vertices):
        reached = set(vertices)
        todo = list(reached)
        while todo:
            for a, v in graph[todo.pop()]:
                if not a and v not in reached:
                    reached.add(v)
                    todo.append(v)
        return frozenset(reached)

    start = closure(graph)
    number = {start: 0}
    todo = deque([start])
    rows = []
    while todo:
        current = todo.popleft()
        edges = defaultdict(set)
        for u in current:
            for a, v in graph[u]:
                if a:
                    edges[a].add(v)
        row = []
        for a in sorted(edges):
            block = closure(edges[a])
            if block not in number:
                number[block] = len(number)
                todo.append(block)
            row.append((a, number[block]))
        rows.append(row)

    parts = [0]*len(rows)
    while True:
        ids = {}
        new = []
        for row in rows:
            key = tuple((a, parts[v]) for a, v in row)
            new.append(ids.setdefault(key, len(ids)))
        if parts == new:
            out = {i: row for row, i in ids.items()}
            return out if finite else trim(out)
        parts = new


def graphs(count=8, *, finite=False):
    graph = {0: {(a, 0) for a in LABEL}}
    yield graph
    for _ in range(count):
        graph = deterministic(image(graph, finite=finite), finite=finite)
        yield graph


def balanced_cycles(graph):
    """Test the simple final shape, deleting edges with one-sided drift."""
    reduced = {}
    for comp in components(graph):
        drift = {a for u in comp for a, _ in graph[u]} & {"D", "E"}
        if len(drift) > 1:
            raise ValueError("the component may have cancellation")
        for u in comp:
            reduced[u] = {(a, v) for a, v in graph[u] if a not in drift}
    closed = trim(reduced)
    cycles = set()
    for comp in components(closed):
        if any(len(closed[u]) != 1 for u in comp):
            raise ValueError("expected simple cycles after removing the drift")
        start = u = next(iter(comp))
        period = ""
        while True:
            (a, u), = closed[u]
            period += a
            if u == start:
                break
        cycles.add(min(period[i:]+period[:i] for i in range(len(period))))
    return cycles


if __name__ == "__main__":
    for i, g in enumerate(graphs()):
        print(i, len(g), sum(map(len, g.values())))
    print(sorted(balanced_cycles(g)))
