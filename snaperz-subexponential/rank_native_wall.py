"""Time graphs with a fixed left wall. See rank-native-wall.md."""

from height_two_certificate import components
from rank_native_columns import extend, project, verifies, wall


def split(labels, edges, parts, limit):
    """Check that one time path visits at most one component containing a cycle."""
    where = {u: j for j, p in enumerate(parts) for u in p}
    cycles = [0] * len(parts)
    length = [0] * len(parts)
    for j in reversed(range(len(parts))):
        part = parts[j]
        exits = {where[v] for u in part for v in edges[u] if where[v] != j}
        assert all(v > j for v in exits)
        cyclic = len(part) > 1
        cycles[j] = int(cyclic) + max((cycles[v] for v in exits), default=0)
        assert cycles[j] <= 1
        if cyclic:
            yield project(part, labels, edges)
        else:
            assert part[0] not in edges[part[0]]
            length[j] = 1 + max((length[v] for v in exits), default=0)
            assert length[j] <= limit


def successors(g):
    return set(split(*extend(g), limit=9))


def close(g):
    labels = {u: label for u, (label, _) in enumerate(g)
              if label[2] == 0 and (label[0] or label[1] == 1)}
    edges = {u: [v for v in g[u][1] if v in labels] for u in labels}
    parts = components({u: dict(enumerate(row)) for u, row in edges.items()})
    return set(split(labels, edges, parts, limit=0))


def certificate():
    todo = [wall()]
    for g in todo:
        for h in successors(g):
            if h not in todo:
                todo.append(h)

    # Carry one queried height across the next three extensions.
    marked = {tuple(((q, a, b, b), row) for (q, a, b, _), row in g) for g in todo}
    counts = []
    for _ in range(3):
        closed = [v for g in marked for v in close(g)]
        assert all(verifies(g, 12) for g in closed)
        counts.append((len(marked), len(closed)))
        marked = {v for g in marked for v in successors(g)}
    assert all(verifies(g, 12) for g in marked)

    # Further restrict to periodic histories touching height zero at each cut.
    contact = {wall()}
    levels = []
    for _ in range(6):
        levels.append(len(contact))
        contact = {v for g in contact for v in successors(g)
                   if any(label[2] == 0 for label, _ in v)}
    assert levels[-1] == 0
    # Start anywhere in the finite family, with a zero available there.
    run = {g for g in todo if any(label[2] == 0 for label, _ in g)}
    streaks = []
    for _ in range(6):
        streaks.append(len(run))
        run = {v for g in run for v in successors(g)
               if any(label[2] == 0 for label, _ in v)}
    assert streaks[-1] == 0
    return len(todo), max(map(len, todo)), counts, len(marked), levels, streaks


if __name__ == "__main__":
    print(certificate())
