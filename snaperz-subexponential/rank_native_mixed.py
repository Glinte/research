"""Bound lag errors on four cuts with sparse large releases or collision runs."""

from itertools import product

from rank_native_cap import pair
from rank_native_drift import GENERAL, NATIVE, flux, successors


def caps(rule, mask):
    """Bit t selects long collisions at cut j-1-t instead of large releases."""
    bounds = [rule.cap]
    for t in range(3):
        bounds.append(bounds[-1]+1 if mask >> t & 1 else rule.cap)
    return tuple(reversed(bounds))


def states(rule, bounds):
    for q in range(1 + int(rule.native)):
        for x in product(*(range(c+1) for c in bounds)):
            if rule.native and any(not pair(x[i-1], x[i]) for i in range(2-q, 4, 2)):
                continue
            for r in (0, 1):
                if rule.native and not q and x[-1] and not (x[-1] % 2 and r):
                    continue
                yield q, x, r


def graph(rule, mask):
    bounds = caps(rule, mask)
    enlarged = rule._replace(cap=bounds[0])
    cuts = [3-t for t in range(3) if mask >> t & 1]
    vertices = set(states(rule, bounds))
    edges = {}
    for u in vertices:
        _, x, _ = u
        # The counters include the current tick, starting at zero before the path.
        counts = [range(1, rule.cap) if x[i-1] and x[i] else (0,) for i in cuts]
        targets = vertices.intersection(successors(u, enlarged))
        for c in product(*counts):
            row = []
            for v in targets:
                _, y, _ = v
                d = tuple(1+a if y[i-1] and y[i] else 0 for i, a in zip(cuts, c, strict=True))
                if all(a < rule.cap for a in d):
                    row.append((v, d))
            edges[(u, c)] = tuple(row)
    return edges


def certificate(rule, mask):
    """Bound disjoint lag-length blocks of nonzero total flux on any path."""
    g = graph(rule, mask)
    constraints = []
    for u in g:
        reached = {(u, 0)}
        for _ in range(rule.lag):
            reached = {(v, s+flux(w[0])) for w, s in reached for v in g[w]}
        for v, s in reached:
            constraints.append((u, v, int(s != 0)))
    height = dict.fromkeys(g, 0)
    for _ in g:
        before = height.copy()
        for u, v, fail in constraints:
            height[v] = max(height[v], height[u]+fail)
        if height == before:
            break
    assert all(height[v] >= height[u]+fail for u, v, fail in constraints)
    return len(g), len(constraints), max(height.values())


if __name__ == "__main__":
    for r in (GENERAL, NATIVE):
        for m in range(1, 8):
            print(r.cap, m, certificate(r, m))
