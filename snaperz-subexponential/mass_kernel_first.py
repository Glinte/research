"""First binary visits and period losses from the reduced height strips."""

from collections import Counter
from itertools import chain

from height_window import Graph, _components, extra_graphs, graphs
from mass_kernel_exchange import _count, _odd_divisors
from mass_kernel_saturation import Readings, _cyclic, column, components, reduce_graph
from orbit_lift_returns import _determinant as _newton
from orbit_lift_returns import _trace


def _positive(value, name):
    if type(value) is not int or value < 1:
        raise ValueError(f"{name} must be a positive integer")


def _exchange(graph, half_width, modulus):
    """Keep walks of the specified length to the exchanged vertex."""
    a = Readings(graph)
    x, pairs = a.indexed_product(a, opposite=True)
    comp = _components(x.edges)
    swap = tuple(pairs[j, i] for i, j in pairs)
    keep = {i: k for k, i in enumerate(i for i, j in enumerate(swap)
                                       if comp[i] == comp[j])}
    small = Graph(tuple(x.label[i] for i in keep),
                  tuple(tuple(keep[j] for j in x.edges[i] if comp[j] == comp[i])
                        for i in keep))
    return _count(small, (keep[swap[i]] for i in keep), half_width, modulus)


def _simple_word(graph):
    """Read the whole component when it is a directed cycle."""
    if any(len(row) > 1 for row in graph.edges):
        return None
    j = 0
    word = []
    for _ in graph.label:
        word.append(graph.label[j])
        j, = graph.edges[j]
    return tuple(word)


def _marked(x):
    """Make marking optional at each doubled bit of C(y)."""
    bottom = column(x)
    n = len(x.label)
    edges = tuple(tuple(k for j in row for k in ((j, j+2*n) if j < n else (j,)))
                  for row in bottom.edges)
    label = tuple((h, None) for h in bottom.label)+tuple((2*b, (b,)) for b in x.label)
    return Graph(label, edges+edges[:n])


def _marked_lift(x, paired):
    """Retain the paired vertical profile P(z) only at marked phases."""
    ids, label = {}, []
    for i, (h, word) in enumerate(x.label):
        for c in range(h+2):
            z = word
            if z is not None:
                if paired:
                    if c != 2*h:
                        continue
                    z += (h,)
                elif c > 1:
                    continue
            ids[i, c] = len(ids)
            label.append((c, z))
    edges = []
    for i, c in ids:
        h = x.label[i][0]
        row = []
        for j in x.edges[i]:
            r = min(c, h) if x.label[j][0] < h else h+1-(c == h+1)
            if (j, r) in ids:
                row.append(ids[j, r])
        edges.append(tuple(row))
    return reduce_graph(Graph(tuple(label), tuple(edges)))


def _ambiguous(x):
    words = {z for _, z in x.label if z is not None}
    return {z for z in words if tuple(1-b for b in z) in words}


def _add(target, a, b, sign=1):
    """target += sign * a * b on sparse integer polynomials."""
    for i, x in a.items():
        for j, y in b.items():
            v = target.get(i+j, 0) + sign*x*y
            if v:
                target[i+j] = v
            else:
                target.pop(i+j, None)


def _determinant(graph):
    """Compute det(I-zA), first eliminating vertices without self-loops."""
    rows = {i: {j: {1: 1} for j in r} for i, r in enumerate(graph.edges)}
    incoming = {i: set(r) for i, r in enumerate(graph.reverse().edges)}
    while True:
        v = min((i for i in rows if i not in rows[i]), default=None,
                key=lambda i: len(rows[i])*len(incoming[i]))
        if v is None:
            break
        out = rows.pop(v)
        for j in out:
            incoming[j].remove(v)
        for i in incoming.pop(v):
            entry = rows[i].pop(v)
            for j, path in out.items():
                _add(rows[i].setdefault(j, {}), entry, path)
                incoming[j].add(i)

    if len(rows) > 12:
        return _newton({i: [(j, 0) for j in row] for i, row in enumerate(graph.edges)})

    vertices = {v: 1 << i for i, v in enumerate(rows)}
    terms = {0: {0: 1}}
    for i, row in rows.items():
        # Use the row of I-A. Elimination has changed the edge weights.
        following = {}
        for mask, w in terms.items():
            if not w:
                continue
            for j, weight in row.items():
                bit = vertices[j]
                if bit & mask:
                    continue
                sign = (-1)**((mask // bit).bit_count() % 2)
                dest = following.setdefault(mask | bit, {})
                if i == j:
                    _add(dest, w, {0: 1}, sign)
                _add(dest, w, weight, -sign)
        terms = following
    coeff = terms[(1 << len(vertices))-1]
    return tuple(coeff.get(j, 0) for j in range(max(coeff)+1))


class StripCounts:
    """Exact counts at the half-durations supplied, including every earlier one."""

    def __init__(self, strips=None):
        if strips is None:
            strips = chain(graphs(), extra_graphs())
        self.strips = []
        for info, y in strips:
            if info[0] != len(self.strips)+1:
                raise ValueError("consecutive half-durations from one required")
            self.strips.append(_cyclic(y))
        self.readings = [Readings(x) for x in self.strips]

    def _index(self, g):
        _positive(g, "half-duration")
        if g > len(self.strips):
            raise ValueError("no strip supplied for this half-duration")
        return g-1

    def _terms(self, x, before, sign):
        for part in components(x):
            word = _simple_word(part)
            if word is not None:
                if not any(self.strips[j].supports(word) for j in range(before)):
                    yield sign, part
                continue
            yield sign, part
            paths = Readings(part)
            for j in range(before):
                overlap = paths.intersect(self.readings[j])
                if overlap.label:
                    yield from self._terms(overlap, j, -sign)

    def first_terms(self, g):
        """Signed components for first binary returns at tick 2g."""
        j = self._index(g)
        if j:  # Both constant binary sources first return at tick one.
            yield from self._terms(self.strips[j], j, 1)

    def paired_test(self, g):
        """Return the window length and surviving opposite vertical words."""
        j = self._index(g)
        x = _marked(self.strips[j])
        for k in range(1, g):
            x = _marked_lift(_marked_lift(x, False), True)
            if not _ambiguous(x):
                return 2*k+2, set()
        edges = tuple(tuple(j for j in row if h == 0 or x.label[j][0] == h-1)
                      for (h, _), row in zip(x.label, x.edges))
        return 2*g, _ambiguous(_cyclic(Graph(x.label, edges)))

    def growth_witness(self, g):
        """Try short returns at branching vertices. Failure is inconclusive."""
        j = self._index(g)
        if not j:
            return None
        for part in components(self.strips[j]):
            rev = part.reverse()
            for root, row in enumerate(part.edges):
                if len(row) <= 1:
                    continue
                # Shortest paths back to the chosen branching vertex.
                back = {root: None}
                queue = [root]
                for v in queue:
                    for u in rev.edges[v]:
                        if u not in back:
                            back[u] = v
                            queue.append(u)
                for u in row:
                    path = [root]
                    while u != root:
                        path.append(u)
                        u = back[u]
                    word = tuple(part.label[i] for i in path)
                    if not any(z.supports(word) for z in self.strips[:j]):
                        return word
        return None

    def first_series(self, g):
        """Signed powers of determinants for the logarithmic derivative in width."""
        terms = Counter()
        for c, x in self.first_terms(g):
            terms[_determinant(x)] += c
        return {p: m for p, m in terms.items() if m}

    def first_count(self, g, width, modulus=None):
        """Binary starts on width boxes whose first positive binary visit is at 2g."""
        _positive(width, "width")
        if modulus is not None:
            _positive(modulus, "modulus")
        total = sum(c*_trace(p, width, modulus) for p, c in self.first_series(g).items())
        return total if modulus is None else total % modulus

    def halving_count(self, g, m, *, primitive=False, first=False, modulus=None):
        """Same conventions as mass_kernel_exchange.halving_count, using reduced strips."""
        j = self._index(g)
        _positive(m, "half-width")
        if modulus is not None:
            _positive(modulus, "modulus")
        divisors = _odd_divisors(m) if primitive else [(1, 1)]
        terms = self.first_terms(g) if first else [(1, self.strips[j])]
        total = sum(sign*c*_exchange(x, m//d, modulus)
                    for c, x in terms for d, sign in divisors)
        return total if modulus is None else total % modulus
