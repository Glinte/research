"""Finite test for short gaps after a doubling of the all-one bulk."""

from queue_cycles import step
from snaperz import sweep


def shallow_prefix(z):
    """Necessary prefix test for a concatenation of (2) || O_(2l-2) || (0)."""
    if z and z[0] != 2:
        return False
    # In a staggered state every prime has even length.
    # This weaker test works even on unbalanced prefixes.
    return all((b == 2 if not a else b < 2) for a, b in zip(z, z[1:]))


def prime(l):
    return (2,) + (1,)*(2*l-2) + (0,)


def check_long(l, pairs):
    """Certify failure of every prime of index >=l on an initial 11."""
    def visit(q, depth):
        for bit in ((1,) if not depth else (0, 1)):
            y = q
            for _ in range(2):
                out = sweep((1,)*bit+y)
                if out[-1] > 1:
                    raise ValueError("the excess prefix overflows")
                y = out[:-1] if out[-1] else out
            if shallow_prefix(y):
                raise ValueError("the excess prefix does not exclude this drive")
            if depth+1 < pairs:
                visit(y, depth+1)

    visit(prime(l)[:-1], 0)


def _paths(l, pairs, first):
    """For each horizon, map accepted inputs to outputs using one bit per pair."""
    result = [{} for _ in range(pairs+1)]

    def visit(q, depth, a, b):
        for bit in ((first,) if not depth else (0, 1)):
            p, mid = step(q, bit)
            r, y = step(mid, bit)
            if p != r:
                raise ArithmeticError("unpaired output")
            u, v = 2*a+bit, 2*b+p
            if shallow_prefix(y):
                result[depth+1][u] = v
            if depth+1 < pairs:
                visit(y, depth+1, u, v)

    visit(prime(l), 0, 0, 0)
    return result


def odd_components(graph):
    """Keep only edges internal to strongly connected components with odd walks."""
    reverse = {}
    for vertex, edges in graph.items():
        for other, _ in edges:
            reverse.setdefault(other, []).append(vertex)

    # Kosaraju's first pass in iterative depth-first postorder.
    postorder = []
    seen = set()
    for start in graph:
        stack = [(start, False)]
        while stack:
            v, done = stack.pop()
            if done:
                postorder.append(v)
            elif v not in seen:
                seen.add(v)
                stack.append((v, True))
                stack.extend((w, False) for w, _ in graph.get(v, ()) if w not in seen)

    kept = {}
    seen.clear()
    while postorder:
        start = postorder.pop()
        if start in seen:
            continue
        color = {start: 0}
        seen.add(start)
        odd = False
        stack = [start]
        while stack:
            v = stack.pop()
            for w in reverse.get(v, ()):
                if w in color:
                    if color[v] == color[w]:
                        odd = True
                elif w not in seen:
                    color[w] = 1-color[v]
                    seen.add(w)
                    stack.append(w)
        if odd:
            for v in color:
                kept[v] = [(w, l) for w, l in graph[v] if w in color]
    return kept


def _lift(k, paths):
    """Refine the two drive words from length one up to length k."""
    graph = {(0, 1): [((0, 1), l) for l in paths]}
    for depth in range(2, k+1):
        shift = k-depth
        shortened = {
            l: tuple({a >> shift: b >> shift for a, b in drive.items()}
                     for drive in drives)
            for l, drives in paths.items()
        }
        refined = {}
        for (a, b), edges in graph.items():
            for x in (2*a, 2*a+1):
                for y in (2*b, 2*b+1):
                    for _, l in edges:
                        idle, arrival = shortened[l]
                        if x in idle and y in arrival:
                            refined.setdefault((x, y), []).append(((arrival[y], idle[x]), l))
        graph = odd_components(refined)
        if not graph:
            return {}
    return graph


def certify(pairs=16, cutoff=11):
    """Candidate odd components by physical gap, including the long-prime test."""
    if any(type(x) is not int or x < 1 for x in (pairs, cutoff)):
        raise ValueError("positive integers required")
    check_long(cutoff, pairs)
    tables = [{} for _ in range(pairs+1)]
    for l in range(1, cutoff):
        a = _paths(l, pairs, 1)
        if not any(a):
            continue
        b = _paths(l, pairs, 0)
        for k in range(1, pairs+1):
            if a[k] and b[k]:
                tables[k][l] = b[k], a[k]

    return {2*k: _lift(k, tables[k]) if tables[k] else {}
            for k in range(1, pairs+1)}


if __name__ == "__main__":
    for gap, graph in certify().items():
        print(gap, graph)
