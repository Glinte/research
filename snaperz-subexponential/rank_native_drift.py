"""Local drift certificates for four sites. See rank-native-drift.md."""

from itertools import product
from typing import NamedTuple

from rank_native_cap import inverse_center, pair


class Rule(NamedTuple):
    cap: int
    lag: int
    slope: int
    height: int
    native: bool

    def charge(self):
        return ((self.lag+1)*(1 + self.height + self.slope*self.lag*(self.cap-1))
                + self.slope*self.lag)


NATIVE = Rule(3, 4, 2, 5, True)
GENERAL = Rule(2, 6, 1, 2, False)


def states(rule):
    """The parity (constant zero in general), four piles and next support."""
    for q in range(1 + int(rule.native)):
        for x in product(range(rule.cap+1), repeat=4):
            if rule.native and any(not pair(x[i-1], x[i]) for i in range(2-q, 4, 2)):
                continue
            for r in (0, 1):
                if rule.native and not q and x[-1] and not (x[-1] % 2 and r):
                    continue
                yield q, x, r


def successors(u, rule):
    q, x, r = u
    if not x[-1]:
        bits = [r]
    elif not r:
        bits = [int(x[-1] > 1)]
    else:
        bits = [0, 1]
    for a in range(rule.cap+2):
        if rule.native and not q and not pair(a, x[0]):
            continue
        y = tuple(map(inverse_center, (a, *x), x, (*x[1:], r)))
        for b in bits:
            yield int(rule.native)-q, y, b


def flux(u):
    _, x, r = u
    return x[-1]*(1-r) - int(x[-1] > 0)


def arcs(rule):
    """Triples of source, destination and total flux over one lag."""
    keep = set(states(rule))
    edges = {u: keep.intersection(successors(u, rule)) for u in keep}
    for start in keep:
        reached = {(start, 0)}
        for _ in range(rule.lag):
            reached = {(v, s+flux(u)) for u, s in reached for v in edges[u]}
        for end, total in reached:
            yield start, end, total


def potential(rule):
    """Construct a bounded integer solution of all difference inequalities."""
    d = dict.fromkeys(states(rule), 0)
    constraints = [(u, v, rule.slope*s + int(s != 0)) for u, v, s in arcs(rule)]
    for _ in d:
        before = d.copy()
        for u, v, cost in constraints:
            d[v] = max(d[v], d[u]+cost)
        if d == before:
            break
    assert all(0 <= z <= rule.height for z in d.values())
    assert all(d[v] >= d[u]+cost for u, v, cost in constraints)
    return d


if __name__ == "__main__":
    for rule in (GENERAL, NATIVE):
        values = potential(rule)
        print(rule, len(values), len(list(arcs(rule))), max(values.values()), rule.charge())
