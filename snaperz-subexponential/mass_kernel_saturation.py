"""Verify successive and sibling saturation exclusions in the singleton tree."""

from collections import defaultdict
from fractions import Fraction
from itertools import chain

from height_window import Graph, _components, extra_graphs, graphs


def _restrict(x, ids, comp):
    return Graph(tuple(x.label[i] for i in ids),
                 tuple(tuple(ids[j] for j in x.edges[i] if comp[j] == comp[i]) for i in ids))


def _cyclic(x):
    comp = _components(x.edges)
    ids = {}
    for i, row in enumerate(x.edges):
        if any(comp[i] == comp[j] for j in row):
            ids[i] = len(ids)
    return _restrict(x, ids, comp)


def components(x):
    """Split the closed walks into separate strongly connected components."""
    comp = _components(x.edges)
    parts = defaultdict(dict)
    for i, row in enumerate(x.edges):
        if any(comp[i] == comp[j] for j in row):
            ids = parts[comp[i]]
            ids[i] = len(ids)
    for ids in parts.values():
        yield _restrict(x, ids, comp)


def _merge(x):
    classes = {}
    ids = [classes.setdefault(pair, len(classes)) for pair in zip(x.label, x.edges)]
    return Graph(tuple(label for label, _ in classes),
                 tuple(tuple(sorted({ids[j] for j in row})) for _, row in classes))


def reduce_graph(x):
    x = _cyclic(x)
    while True:
        y = _merge(_merge(x).reverse()).reverse()
        if len(y.label) == len(x.label):
            return y
        x = y


def lift(x):
    """Take one step of the triangular height lift on all periodic words."""
    index = {}
    for i, b in enumerate(x.label):
        for c in range(b+2):
            index[i, c] = len(index)
    edges = []
    for i, c in index:
        b = x.label[i]
        edges.append(tuple(index[j, min(c, b) if x.label[j] < b else b+1-(c == b+1)]
                           for j in x.edges[i]))
    return reduce_graph(Graph(tuple(c for i, c in index), tuple(edges)))


def saturated(x):
    return reduce_graph(Graph(x.label, tuple(
        tuple(j for j in row if b == 0 or x.label[j] == b-1)
        for b, row in zip(x.label, x.edges))))


def column(x):
    """Replace each paired bit y by the two heights 2y, 1."""
    n = len(x.label)
    return Graph(tuple(2*b for b in x.label)+(1,)*n, tuple((i+n,) for i in range(n))+x.edges)


def after(x, g):
    """Paired words after reaching saturation at distance 2g from the parent."""
    y = column(x)
    for _ in range(2*g-2):
        y = lift(y)
    return lift(lift(saturated(y))).bits()


class Readings:
    """Index the possible pasts and futures of each vertex to speed up intersections."""

    def __init__(self, x, length=8):
        self.x = x
        self.length = length
        self.directions = []
        for y in (x, x.reverse()):
            words = y.words(length)
            masks = defaultdict(int)
            for i, group in enumerate(words):
                for w in group:
                    masks[w] |= 1 << i
            self.directions.append((words, masks))

    def indexed_product(self, other, opposite=False):
        """Filter vertices by their finite pasts and futures, retaining transient paths."""
        if self.length != other.length:
            raise ValueError("use equal window lengths")
        mask = (1 << self.length)-1 if opposite else 0
        x, y = self.x, other.x
        pairs = {}
        for i in range(len(x.label)):
            candidates = (1 << len(y.label))-1
            for (words, _), (_, masks) in zip(self.directions, other.directions):
                possible = 0
                for w in words[i]:
                    possible |= masks.get(w ^ mask, 0)
                candidates &= possible
            while candidates:
                j = (candidates & -candidates).bit_length()-1
                pairs[i, j] = len(pairs)
                candidates &= candidates-1
        graph = Graph(tuple(x.label[i] for i, j in pairs), tuple(
            tuple(pairs[a, b] for a in x.edges[i] for b in y.edges[j] if (a, b) in pairs)
            for i, j in pairs))
        return graph, pairs

    def product(self, other, opposite=False):
        return self.indexed_product(other, opposite)[0]

    def intersect(self, other, opposite=False):
        return reduce_graph(self.product(other, opposite))


def opposite_windows(x, margin=15):
    """Keep simultaneous opposite-bit paths that can extend by margin on either side."""
    readings = Readings(x, margin+1)
    return readings.product(readings, opposite=True)


def vote(z):
    """First bit of the strictly nearer alternating word of length four."""
    parity = sum(b ^ (i % 2) for i, b in enumerate(z))
    if len(z) != 4 or parity == 2:
        raise ValueError("need four bits with a strict majority after parity correction")
    return int(parity > 2)


def local_signs(*, extra=False):
    """Check that the signs in the two-window argument are periodic on opposed paths."""
    counts = {}
    for info, x in chain(graphs(), extra_graphs() if extra else ()):
        g = info[0]
        y = opposite_windows(x, 15 if g <= 31 else 18)
        if not y.label:
            continue
        counts[g] = len(y.label)
        if any(not row for row in y.edges+y.reverse().edges):
            raise ValueError(f"unexpected transient vertex at {g}")
        if g == 7:
            for w in set().union(*y.words(6)):
                z = tuple((w >> j) & 1 for j in reversed(range(6)))
                if vote(z[:4]) != vote(z[2:]):
                    raise ValueError("the vote fails to repeat")
        else:
            p = 8 if g == 32 else 12
            if any((w >> p) != (w & 1) for row in y.words(p+1) for w in row):
                raise ValueError(f"nonperiodic letters at {g}")
    return counts


def _back(x, cap):
    """Recover the previous heights, retaining the initial column as a second track."""
    x = x.reverse()
    edges = []
    labels = []
    for i, (start, z) in enumerate(x.label):
        for c in range(cap+1):
            row = []
            for j in x.edges[i]:
                a = x.label[j][1]
                b = c+1 if a == z else z-(a < z)
                if b <= cap:
                    row.append(j*(cap+1)+b)
            labels.append((start, c))
            edges.append(tuple(row))
    return reduce_graph(Graph(tuple(labels), tuple(edges))).reverse()


def repeats(x, g, distance):
    """Verify H^(2*distance) C(y) = S^(2*distance) C(y) on all compatible walks."""
    if not 0 < distance <= g:
        raise ValueError("distance must be positive and at most the incoming half-gap")
    y = column(x)
    y = Graph(tuple((a, a) for a in y.label), y.edges)
    for i in range(1, 2*distance+1):
        y = _back(y, 2*g+2-i)
    future = [{a} for a, _ in y.label]
    for _ in range(2*distance):
        future = [set().union(*(future[j] for j in row)) for row in y.edges]
    return bool(future) and all(f == {b} for f, (_, b) in zip(future, y.label))


def _branching(x, limit=13):
    for y in components(x):
        if any(len(row) > 1 for row in y.edges):
            yield y
        elif len(y.label) > limit:
            raise ValueError(f"unaccounted cycle of length {len(y.label)}")


def _delay(x, last):
    """Check all saturation tests through a specified half-gap on a restricted input."""
    y = column(x)
    for g in range(1, last+1):
        if list(_branching(saturated(y), limit=16)):
            raise ValueError(f"unexpected saturation family at {g}")
        if g < last:
            y = lift(lift(y))


def certificate():
    """List the surviving pairs and the simultaneous-translation obstructions."""
    tables = {info[0]: Readings(x) for info, x in graphs()}
    if set(tables) != set(range(1, 32)):
        raise ValueError("incomplete half-gap catalogue")
    isolated = {g for g, a in tables.items() if len(a.x.label) <= 13
                and all(len(row) == 1 for row in _cyclic(a.x).edges)}
    consecutive, periodic, siblings = set(), set(), set()
    for g, a in tables.items():
        if g in isolated:
            continue
        b = Readings(after(a.x, g))
        for j, c in tables.items():
            if j in isolated:
                continue
            if g <= j and list(_branching(a.intersect(c, opposite=True))):
                siblings.add((g, j))
            for x in _branching(b.intersect(c)):
                distance = 15 if g == 30 else g
                if repeats(x, g, distance):
                    periodic.add((g, j, distance))
                else:
                    consecutive.add((g, j))
    three, seven = tables[3].x, tables[7]
    _delay(after(three, 3), 33)
    _delay(Graph(tuple(1-v for v in three.label), three.edges), 33)
    _delay(after(seven.intersect(seven, opposite=True), 7), 37)
    return isolated, consecutive, periodic, siblings


def inequalities():
    """Rational lower bound for 2^(1/45) and the three nontrivial weight sums."""
    q = Fraction(2031, 2000)
    a = q**-64
    return (q**45 < 2 and 2*q**-74+q**-68 < 1 and
            q**-14*(a+2*q**-106)+a < 1 and 2*q**-80+a < 1)


if __name__ == '__main__':
    for label, result in zip(('bounded period', 'successive', 'periodic', 'siblings'),
                             certificate()):
        print(label, sorted(result))
    print('weight inequalities', inequalities())
    print('opposite windows', local_signs())
