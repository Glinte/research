"""Common information of two Fredkin wire sets. See carry-return-sensors.md."""

from collections import Counter, defaultdict
from typing import NamedTuple


def wire_count(n):
    """First the 2n inputs, then the two rewritten bits of each gate."""
    return 6*n-4


def gate_bags(n):
    left, right = 0, 1
    for j in range(2*n-2):
        yield (left, right, j+2)
        left = 2*n+2*j
        right = left+1


def unroll(tape):
    """Return all wire values and the next tape, using the fixed wire numbers."""
    wires = list(tape)
    result = []
    left, right = tape[:2]
    for fresh in tape[2:]:
        result.append(left)
        left, right = (fresh, right) if left else (right, fresh)
        wires.extend((left, right))
    return wires, tuple(result)+(left, right)


def read(wires, bag):
    return sum(wires[k] << i for i, k in enumerate(bag))


def pairs(n, first, second, delay):
    """All possible label pairs, in the same or two successive ticks.

    Read the initial Dyck tape from the left. The pending two bits in
    each sweep suffice to process one additional input bit.
    """
    length = 2*n
    offset = len(first)
    masks = [[0]*wire_count(n) for _ in range(2)]
    for i, k in enumerate(first):
        masks[0][k] |= 1 << i
    for i, k in enumerate(second):
        masks[int(delay)][k] |= 1 << (offset+i)

    def push(i, bit, wait, word, layer):
        weight = masks[layer]
        word |= bit*weight[i]
        if i < 2:
            return wait+(bit,), word
        a, b = wait
        c, d = (bit, b) if a else (b, bit)
        j = length+2*(i-2)
        return (c, d), word | c*weight[j] | d*weight[j+1]

    states = {(0, (), (), 0)}
    for i in range(length):
        step = set()
        for mass, a, b, word in states:
            for bit in (0, 1):
                count = mass+bit
                if count > n or 2*count < i+1:
                    continue
                new_a, w = push(i, bit, a, word, 0)
                new_b = b
                if delay and i >= 2:
                    new_b, w = push(i-2, a[0], b, w, 1)
                step.add((count, new_a, new_b, w))
        states = step

    result = set()
    for _, a, b, word in states:
        if delay:
            for i, bit in enumerate(a, length-2):
                b, word = push(i, bit, b, word, 1)
        result.add((word & ((1 << offset)-1), word >> offset))
    return result


def components(relation):
    """Component of each left and right value in a bipartite graph."""
    adj = defaultdict(list)
    for x, y in relation:
        adj[x].append(~y)
        adj[~y].append(x)
    names = {}
    for u in adj:
        if u in names:
            continue
        names[u] = u
        queue = [u]
        while queue:
            for v in adj[queue.pop()]:
                if v not in names:
                    names[v] = u
                    queue.append(v)
    return ({x: names[x] for x, _ in relation}, {y: names[~y] for _, y in relation})


class Link(NamedTuple):
    i: int
    j: int
    delay: bool
    relation: set
    left: dict
    right: dict

    def fits(self, observed, cap):
        """Bound each sum on actually observed keys."""
        for i, labels in ((self.i, self.left), (self.j, self.right)):
            counts = Counter(labels[x] for x in observed[i])
            if max(counts.values(), default=0) > cap:
                return False
        return True

    def revise(self, domains):
        """Arc consistency on (actual, proposed) pairs for a same-tick link."""
        a, b = self.i, self.j
        p, q = defaultdict(set), defaultdict(set)
        for x, offer in domains[a]:
            p[x].add(self.left[offer])
        for y, offer in domains[b]:
            q[y].add(self.right[offer])
        ok_a, ok_b = defaultdict(set), defaultdict(set)
        for x, y in self.relation:
            ok_a[x].update(q[y])
            ok_b[y].update(p[x])
        old = len(domains[a])+len(domains[b])
        domains[a] = {(x, offer) for x, offer in domains[a] if self.left[offer] in ok_a[x]}
        domains[b] = {(y, offer) for y, offer in domains[b] if self.right[offer] in ok_b[y]}
        return old != len(domains[a])+len(domains[b])


class Relations:
    """Pair information and the greatest family passing the propagation test."""

    def __init__(self, n, bags):
        self.bags = tuple(tuple(b) for b in bags)
        self.n = n
        for b in self.bags:
            if len(set(b)) != len(b) or any(i < 0 or i >= wire_count(n) for i in b):
                raise ValueError('use sets of Fredkin wire numbers')
        self.values = {}
        self.links = []
        for i, first in enumerate(self.bags):
            for j, second in enumerate(self.bags):
                for delay in ((False, True) if i < j else (True,)):
                    rel = pairs(n, first, second, delay)
                    left, right = components(rel)
                    self.values[i] = set(left)
                    self.links.append(Link(i, j, delay, rel, left, right))

    def solve(self, allowed, observed, cap):
        """Find the largest certified subfamily among allowed indices.

        Actual labels range over all legal values. Offered labels only
        range over keys seen in a previous literal frame of this bag.
        """
        live = set(allowed)
        edges = [e for e in self.links if e.i in live and e.j in live
                 and e.fits(observed, cap)]
        while live:
            domains = {i: {(x, y) for x in self.values[i] for y in observed[i]} for i in live}
            unit = set()
            for e in edges:
                if e.delay:
                    unit.add(e.j)
                    d = e.right
                    domains[e.j] = {(x, y) for x, y in domains[e.j] if d[x] == d[y]}
            change = True
            while change:
                change = False
                for e in edges:
                    if e.delay or (e.i not in unit and e.j not in unit):
                        continue
                    if e.i not in unit or e.j not in unit:
                        unit.update((e.i, e.j))
                        change = True
                    change |= e.revise(domains)
            keep = {i for i in unit if all(x == y for x, y in domains[i])}
            if keep == live:
                break
            live = keep
            edges = [e for e in edges if e.i in live and e.j in live]
        covered = {v for i in live for v in self.bags[i]}
        if not covered.issuperset(range(2*self.n)):
            return None
        return live, edges
