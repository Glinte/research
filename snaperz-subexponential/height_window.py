"""Finite languages of possible paired bits between two saturated height columns."""

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Graph:
    label: tuple
    edges: tuple

    def reverse(self):
        rev = [[] for _ in self.label]
        for i, row in enumerate(self.edges):
            for j in row:
                rev[j].append(i)
        return Graph(self.label, tuple(tuple(row) for row in rev))

    def words(self, length):
        """Sets of all length-bit futures (including the current bit)."""
        words = [{a} for a in self.label]
        for step in range(1, length):
            words = [{(a << step) | w for j in row for w in words[j]}
                     for a, row in zip(self.label, self.edges)]
        return words

    def bits(self):
        """On the bottom row, delete odd phases labelled 1 and halve the even labels."""
        ids = {i: j for j, i in enumerate(i for i, h in enumerate(self.label) if h != 1)}
        label = tuple(self.label[i]//2 for i in ids)
        edges = tuple(tuple(sorted({ids[t] for j in self.edges[i] for t in self.edges[j]}))
                      for i in ids)
        return Graph(label, edges)

    def determinize(self):
        """Read a periodic word on a closed walk of its own primitive period."""
        states = []
        label = []
        index = {}
        edges = []

        def number(vertices, bit):
            if vertices not in index:
                index[vertices] = len(states)
                states.append(vertices)
                label.append(bit)
            return index[vertices]

        for b in (0, 1):
            start = frozenset(i for i, a in enumerate(self.label) if a == b)
            if start:
                number(start, b)
        for group in states:
            row = []
            for b in (0, 1):
                targets = frozenset(v for i in group for v in self.edges[i] if self.label[v] == b)
                if targets:
                    row.append(number(targets, b))
            edges.append(tuple(row))
        return Graph(tuple(label), tuple(edges))

    def supports(self, word):
        """Read a given word indefinitely. Vertex periods may be multiples of its length."""
        allowed = {i for i, b in enumerate(self.label) if b == word[0]}
        while allowed:
            seen = allowed
            for b in word[1:]+word[:1]:
                seen = {j for i in seen for j in self.edges[i] if self.label[j] == b}
            if seen == allowed:
                return True
            allowed = seen
        return False


def graphs(path=None, *, first=1):
    """Read the reduced bottom graphs emitted by height_window.cpp."""
    if path is None:
        path = Path(__file__).with_name('results') / 'height-window.txt'
    with open(path) as f:
        for i, line in enumerate(f, first):
            info = tuple(map(int, line.split()))
            if len(info) != 7 or info[0] != i:
                raise ValueError("unexpected graph header")
            rows = [tuple(map(int, next(f).split())) for _ in range(info[-2])]
            g = Graph(tuple(r[0] for r in rows), tuple(r[1:] for r in rows))
            if (sum(map(len, g.edges)) != info[-1] or set(g.label) - {0, 1, 2}
                    or any(not 0 <= t < len(rows) or (a+g.label[t]) % 2 == 0
                           for a, row in zip(g.label, g.edges) for t in row)):
                raise ValueError("unexpected bottom graph")
            yield info, g.bits()


def extra_graphs():
    """Read the larger durations constructed by descending from saturation."""
    path = Path(__file__).with_name('results') / 'height-window-extra.txt'
    yield from graphs(path, first=32)


def _components(edges):
    """Strongly connected component labels, using iterative depth-first traversals."""
    seen = set()
    order = []
    inv = [[] for _ in edges]
    for i, row in enumerate(edges):
        for j in row:
            inv[j].append(i)
        stack = [i]
        while stack:
            v = stack.pop()
            if v < 0:
                order.append(~v)
            elif v not in seen:
                seen.add(v)
                stack.append(~v)
                stack.extend(edges[v])
    comp = [None]*len(edges)
    for i in reversed(order):
        if comp[i] is not None:
            continue
        queue = [i]
        comp[i] = i
        for v in queue:
            for j in inv[v]:
                if comp[j] is None:
                    queue.append(j)
                    comp[j] = i
    return comp


def complementary(g, length=8):
    """Keep simultaneous paths with opposite bits and possible exchange of the two paths."""
    g = g.determinize()
    # Prefilter by looking for common complemented pasts and futures.
    progs = []
    mask = (1 << length)-1
    for z in g, g.reverse():
        words = z.words(length)
        by_prefix = defaultdict(int)
        for i, group in enumerate(words):
            for w in group:
                by_prefix[w] |= 1 << i
        progs.append((words, by_prefix))
    pairs = {}
    for i in range(len(g.label)):
        bits = (1 << len(g.label))-1
        for words, by_prefix in progs:
            matches = 0
            for w in words[i]:
                matches |= by_prefix[mask ^ w]
            bits &= matches
        while bits:
            j = (bits & -bits).bit_length()-1
            pairs[i, j] = len(pairs)
            bits &= bits-1
    edges = [tuple(pairs[a, b] for a in g.edges[i] for b in g.edges[j] if (a, b) in pairs)
             for i, j in pairs]
    comp = _components(edges)
    good = [k for (i, j), k in pairs.items() if comp[k] == comp[pairs[j, i]]]
    ren = {k: i for i, k in enumerate(good)}
    labels = [g.label[i] for i, j in pairs]
    return Graph(tuple(labels[k] for k in good),
                 tuple(tuple(ren[t] for t in edges[k] if comp[t] == comp[k]) for k in good))


def cycles(g):
    """In the special case of a disjoint union of cycles, give their cyclic words."""
    if any(len(row) != 1 for row in g.edges):
        raise ValueError("branching component")
    seen = set()
    result = []
    for i in range(len(g.label)):
        if i in seen:
            continue
        w = ''
        j = i
        while j not in seen:
            seen.add(j)
            w += str(g.label[j])
            j, = g.edges[j]
        if j != i:
            raise ValueError("transient vertex")
        result.append(min(w[t:]+w[:t] for t in range(len(w))))
    return tuple(sorted(result))


if __name__ == '__main__':
    import sys
    source = sys.argv[1] if len(sys.argv) > 1 else None
    for info, g in (extra_graphs() if source == "--down" else graphs(source)):
        paired = complementary(g)
        print(*info, len(paired.label), cycles(paired))
