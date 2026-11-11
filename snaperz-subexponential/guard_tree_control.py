"""Polynomial control words for ordinary rotation and the last guard.

The selectable operations are O and S_(n-2), not Snaperz sweeps. This
constructs the leaf-slide connectivity proof, not a canonical shortcut.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class TreeControl:
    operations: tuple
    rotations: int
    slides: int
    depth_drop: int


def to_star(state, max_operations=1000000):
    x = tuple(state)
    if not x or any(type(a) is not int or a < 0 for a in x):
        raise ValueError("a nonempty Catalan state is required")
    if type(max_operations) is not int or max_operations < 0:
        raise ValueError("a nonnegative operation budget is required")
    surplus = 0
    for a in x:
        surplus += a - 1
        if surplus < 0:
            raise ValueError("negative Catalan prefix surplus")
    if surplus:
        raise ValueError("mass must equal width")
    n = len(x)
    if n == 1:
        return TreeControl((), 0, 0, 0)

    # Cyclic adjacency: parent first, then ordered children in contour order.
    adjacency = [[]]
    stack = [0]
    for a in x:
        for _ in range(a):
            parent = stack[-1]
            child = len(adjacency)
            adjacency[parent].append(child)
            adjacency.append([parent])
            stack.append(child)
        stack.pop()
    assert stack == [0] and len(adjacency) == n + 1
    center = next(v for v, neighbors in enumerate(adjacency) if len(neighbors) >= 2)
    root, first = 0, adjacency[0][0]
    operations = []
    rotations = slides = 0

    def distances():
        parent = [-1] * (n + 1)
        depth = [-1] * (n + 1)
        queue = [center]
        depth[center] = 0
        for vertex in queue:
            for neighbor in adjacency[vertex]:
                if depth[neighbor] < 0:
                    depth[neighbor] = depth[vertex] + 1
                    parent[neighbor] = vertex
                    queue.append(neighbor)
        assert len(queue) == n + 1
        return parent, depth

    initial_depth = sum(distances()[1])

    def reroot(target, target_first):
        nonlocal root, first, rotations
        count = 0
        while (root, first) != (target, target_first):
            if rotations + slides >= max_operations:
                raise ValueError("the explicit control-operation budget is exceeded")
            old_root, root = root, first
            around = adjacency[root]
            first = around[(around.index(old_root) + 1) % len(around)]
            rotations += 1
            count += 1
            assert count < 2 * n
        if count:
            operations.append(("rotate", count))

    while True:
        parent, depth = distances()
        internal = [v for v in range(n + 1) if v != center and len(adjacency[v]) >= 2]
        if not internal:
            break
        source = max(internal, key=lambda v: depth[v])
        target = parent[source]
        around = adjacency[source]
        leaf_index = (around.index(target) + 1) % len(around)
        leaf = around[leaf_index]
        assert len(adjacency[leaf]) == 1 and len(adjacency[target]) >= 2
        target_first = around[(leaf_index + 1) % len(around)]
        reroot(source, target_first)
        if rotations + slides >= max_operations:
            raise ValueError("the explicit control-operation budget is exceeded")
        before = sum(depth)
        around.remove(leaf)
        adjacency[leaf] = [target]
        # At target, the transferred leaf is the final child before source.
        adjacency[target].insert(adjacency[target].index(source), leaf)
        assert sum(distances()[1]) == before - 1
        operations.append(("slide", 1))
        slides += 1
    reroot(center, adjacency[center][0])
    assert sum(distances()[1]) == n
    assert slides == initial_depth - n <= n * (n - 1) // 2
    return TreeControl(tuple(operations), rotations, slides, initial_depth - n)
