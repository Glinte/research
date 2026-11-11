"""Finite graph proof for critical ring trajectories of parking height <= 2.

The graph construction is a proof tool, independent of the query algorithm.
See height-two-rings.md for the cyclic-language and preimage arguments.
Only the Python standard library is used.
"""

from collections import defaultdict


def local_height(a, b, c):
    """Unnormalized inverse height rule; None denotes an illegal slope."""
    if a - b > 1 or b - c > 1:
        return None
    if a == b + 1:
        return b
    if b == c + 1:
        return a
    return b + 1


def components(graph):
    """Strongly connected components, including isolated vertices."""
    reverse = defaultdict(list)
    for u, row in graph.items():
        for v in row.values():
            reverse[v].append(u)
    seen, order = set(), []
    for start in graph:
        if start in seen:
            continue
        seen.add(start)
        stack = [(start, iter(graph[start].values()))]
        while stack:
            u, edges = stack[-1]
            v = next(edges, None)
            if v is None:
                stack.pop()
                order.append(u)
            elif v not in seen:
                seen.add(v)
                stack.append((v, iter(graph[v].values())))
    seen, answer = set(), []
    for start in reversed(order):
        if start in seen:
            continue
        seen.add(start)
        stack, group = [start], []
        while stack:
            u = stack.pop()
            group.append(u)
            for v in reverse[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        answer.append(group)
    return answer


def recurrent_minimum(graph):
    """Keep cyclic paths and quotient equal deterministic follower languages.

    Inter-component edges cannot occur on closed walks. The quotient's
    transition consistency is checked, not inferred from its vertex count.
    """
    groups = components(graph)
    where = {v: i for i, group in enumerate(groups) for v in group}
    kept = {u: {a: v for a, v in row.items() if where[u] == where[v]}
            for u, row in graph.items()}
    kept = {u: row for u, row in kept.items() if row}
    if not kept:
        return {}
    partition = dict.fromkeys(kept, 0)
    while True:
        signatures = {u: tuple(partition[row[a]] if a in row else -1
                               for a in range(3)) for u, row in kept.items()}
        identifiers = {s: i for i, s in enumerate(sorted(set(signatures.values())))}
        refined = {u: identifiers[s] for u, s in signatures.items()}
        if len(set(refined.values())) == len(set(partition.values())):
            break
        partition = refined
    answer = {}
    for u, row in kept.items():
        projected = {a: refined[v] for a, v in row.items()}
        if refined[u] in answer:
            assert answer[refined[u]] == projected
        answer[refined[u]] = projected
    return answer


def initial_graph():
    return recurrent_minimum({a: {b: b for b in range(3) if a - b <= 1}
                              for a in range(3)})


def preimage(graph):
    """Graph for legal height words whose next row is in graph's language."""
    result = {}
    for u in graph:
        for a in range(3):
            for b in range(3):
                if a - b > 1:
                    continue
                row = {}
                for c in range(3):
                    d = local_height(a, b, c)
                    if d in graph[u]:
                        row[c] = (graph[u][d], b, c)
                result[(u, a, b)] = row
    return recurrent_minimum(result)


def cyclic_accepts(graph, word):
    """Whether word repeated forever labels a path; a lift may have longer period."""
    word = tuple(word)
    if not word:
        raise ValueError('nonempty word required')
    successor = {}
    for start in graph:
        u = start
        for a in word:
            u = graph[u].get(a)
            if u is None:
                break
        if u is not None:
            successor[start] = u
    # A partial function has an infinite trajectory iff it has a cycle.
    done = set()
    for start in successor:
        path, u = set(), start
        while u in successor and u not in done:
            if u in path:
                return True
            path.add(u)
            u = successor[u]
        done.update(path)
    return False


def identity_certificate(graph, duration):
    """Check every length-(2 duration+1) path against a local iterate identity."""
    checks = 0

    def visit(u, word):
        nonlocal checks
        if len(word) == 2 * duration + 1:
            image = word
            for _ in range(duration):
                image = tuple(local_height(a, b, c)
                              for a, b, c in zip(image, image[1:], image[2:]))
            assert image == (word[duration],), word
            checks += 1
            return
        for a, v in graph[u].items():
            visit(v, word + (a,))

    for u in graph:
        visit(u, ())
    return checks


def cycle_word(graph, group):
    start = u = min(group)
    word = []
    while True:
        assert len(graph[u]) == 1
        a, u = next(iter(graph[u].items()))
        word.append(a)
        if u == start:
            return tuple(word)


def periodic_trace(word):
    """An explicit small spatial-period control, with all heights checked."""
    seen, history, h = {}, [], tuple(word)
    while h not in seen:
        assert all(0 <= a <= 2 for a in h)
        seen[h] = len(history)
        history.append(h)
        h = tuple(local_height(h[i - 1], h[i], h[(i + 1) % len(h)])
                  for i in range(len(h)))
    return dict(word=word, preperiod=seen[h], period=len(history) - seen[h],
                history=history)


def build_certificate():
    graph, rounds = initial_graph(), []
    for depth in range(20):
        rounds.append(dict(depth=depth, vertices=len(graph),
                           edges=sum(map(len, graph.values()))))
        following = preimage(graph)
        if following == graph:
            break
        graph = following
    else:
        raise AssertionError('no verified fixed graph within the construction cap')
    assert depth == 18 and len(graph) == 74
    controls, branched = [], []
    for group in components(graph):
        subgraph = {u: graph[u] for u in group}
        if any(len(row) != 1 for row in subgraph.values()):
            checks = identity_certificate(subgraph, 3)
            branched.append(dict(vertices=len(group), edges=sum(map(len, subgraph.values())),
                                 period_divisor=3, local_cones=checks))
        else:
            control = periodic_trace(cycle_word(graph, group))
            assert control['preperiod'] <= 5 and control['period'] in (3, 10)
            controls.append(control)
    assert len(controls) == 12
    assert branched == [dict(vertices=10, edges=16, period_divisor=3, local_cones=347)]
    return dict(rounds=rounds, graph=graph, periodic_components=controls,
                branched_components=branched, maximum_preperiod=5,
                nonconstant_periods=[3, 10])
