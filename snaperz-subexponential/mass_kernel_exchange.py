"""Cyclic classes of complementary lifts and counting the first period loss."""

from itertools import chain
from math import gcd, isqrt

from height_window import Graph, _components, extra_graphs, graphs
from mass_kernel_saturation import Readings, _cyclic, _restrict


def height_profiles(g):
    """Unmerged paired-word graph that retains every intermediate height."""
    if type(g) is not int or g < 1:
        raise ValueError("use a positive half-gap")
    x = Graph(((0,), (1,), (2,)), ((1,), (0, 2), (1,)))
    for _ in range(2*g-2):
        states = ((i, c) for i, a in enumerate(x.label) for c in range(a[0]+2))
        ids = {p: j for j, p in enumerate(states)}
        edges = []
        for i, c in ids:
            b = x.label[i][0]
            edges.append(tuple(ids[j, min(c, b) if x.label[j][0] < b else b+1-(c == b+1)]
                               for j in x.edges[i]))
        x = _cyclic(Graph(tuple((c,)+x.label[i] for i, c in ids), tuple(edges)))
    edges = tuple(tuple(j for j in row if not a[0] or x.label[j][0] == a[0]-1)
                  for a, row in zip(x.label, x.edges))
    x = _cyclic(Graph(x.label, edges))
    even = tuple(a for a in x.label if a[-1] != 1)
    bits = Graph(tuple(a[-1] for a in x.label), x.edges).bits()
    return Graph(even, bits.edges)


def _bits(x):
    return Graph(tuple(a[-1]//2 for a in x.label), x.edges)


def exact_strip(g):
    """Keep the original paired bit at each vertex of the full height strip."""
    return _bits(height_profiles(g))


def _update(a, b, c):
    return b if a == b+1 else a if b == c+1 else b+1


def departures(a):
    """Time profile of the box at one even strip vertex, on a promised input."""
    n = len(a)+1
    b = [1-t%2 for t in range(n+1)]
    for q in range(1, n//2+1):
        for i, v in enumerate(a):
            if v > q:
                b[i+q] = q+1
        a = [_update(x, y, z) for x, y, z in zip(a, a[1:], a[2:])]
    return tuple(t for t in range(n) for _ in range((b[t+1]-b[t]+1)//2))


def heights(w):
    """Recover a full height-strip vertex from just one valid departure list."""
    n = 2*len(w)
    b = [1]*(n+1)
    for t in w:
        b[t+1] += 2
    for t in range(n):
        b[t+1] += b[t]-2
    right = [max(u, v)-1 for u, v in zip(b, b[1:])]
    a = [int(v > 0) for v in right[:-1]]
    for q in range(1, n):
        for t in range(n-q):
            if b[t+q] > q:
                a[t] = q+1
        left = [0]
        for t in range(n):
            left.append(_update(left[-1], b[t], right[t]))
        right, b = b, left
    return tuple(a)


def _opposed(x, margin):
    if any(len({x.label[j] for j in row}) != len(row) for row in x.edges):
        raise ValueError("outgoing labels must be distinct")
    a = Readings(x, margin+1)
    graph, pairs = a.indexed_product(a, opposite=True)
    return graph, tuple(pairs[j, i] for i, j in pairs), tuple(pairs)


def opposed(x, margin=7):
    """Opposed readings and the vertex involution on a right-resolving graph."""
    graph, swap, _ = _opposed(x, margin)
    return graph, swap


def preserving(x, swap, *, dyadic=False):
    """Keep components preserving cyclic classes, optionally with power-of-two period."""
    comp = _components(x.edges)
    depth = {}
    keep = set()
    for i, root in enumerate(comp):
        if i in depth or comp[swap[i]] != root:
            continue
        depth[i] = 0
        todo, period = [i], 0
        for j in todo:
            for k in x.edges[j]:
                if comp[k] != root:
                    continue
                if k not in depth:
                    depth[k] = depth[j]+1
                    todo.append(k)
                else:
                    period = gcd(period, depth[j]+1-depth[k])
        if depth[swap[i]] % period == 0 and (not dyadic or period & (period-1) == 0):
            keep.add(root)
    ids = {i: j for j, i in enumerate(i for i, c in enumerate(comp) if c in keep)}
    return _restrict(x, ids, comp)


def path_bound(x, length):
    """Path entropy is at most log2(result)/length."""
    if type(length) is not int or length < 1:
        raise ValueError("use a positive path length")
    counts = [1]*len(x.label)
    for _ in range(length):
        counts = [sum(counts[j] for j in row) for row in x.edges]
    return max(1, max(counts, default=0))


def exchanged_words(x, swap, length):
    """Small check of labelled paths from a state to its exchange."""
    if type(length) is not int or length < 1:
        raise ValueError("use a positive half-period")
    out = set()
    for i in range(len(x.label)):
        paths = {(i, ())}
        for _ in range(length):
            paths = {(k, bits+(x.label[j],)) for j, bits in paths for k in x.edges[j]}
        out.update(bits for j, bits in paths if j == swap[i])
    return out


def _multiply(a, b, mod):
    rows = []
    for row in a:
        counts = {}
        for i, c in row.items():
            for j, d in b[i].items():
                counts[j] = counts.get(j, 0) + c*d
        if mod is not None:
            counts = {j: c % mod for j, c in counts.items() if c % mod}
        rows.append(counts)
    return rows


def _count(x, swap, m, mod, allowed=None):
    """Trace of A^m times the coordinate exchange on the full product strip."""
    a = [{j: 1 for j in row} if allowed is None or i in allowed else {}
         for i, row in enumerate(x.edges)]
    b = [{j: 1} for j in range(len(a))]
    while m:
        if m & 1:
            b = _multiply(b, a, mod)
        m >>= 1
        if m:
            a = _multiply(a, a, mod)
    total = sum(row.get(j, 0) for row, j in zip(b, swap))
    return total if mod is None else total % mod


def _odd_divisors(m):
    """Square-free odd divisors with their Möbius signs."""
    out = [(1, 1)]
    while m % 2 == 0:
        m //= 2
    for p in range(3, isqrt(m)+1, 2):
        if p*p > m:
            break
        if m % p == 0:
            while m % p == 0:
                m //= p
            out += [(p*d, -sign) for d, sign in out]
    if m > 1:
        out += [(m*d, -sign) for d, sign in out]
    return out


def _first_terms(profiles, pairs):
    """Inclusion-exclusion over all earlier binary visits, collecting equal masks."""
    if not pairs:
        return {}
    terms = {frozenset(range(len(pairs))): 1}
    for r in range(1, len(profiles[0]), 2):
        hits = frozenset(i for i, (a, b) in enumerate(pairs)
                         if profiles[a][r] <= 1 and profiles[b][r] <= 1)
        for vertices, c in tuple(terms.items()):
            selected = vertices & hits
            if selected:
                terms[selected] = terms.get(selected, 0) - c
        terms = {v: c for v, c in terms.items() if c}
    return terms


def halving_count(g, m, *, primitive=False, first=False, modulus=None):
    """Count binary starts on 2m boxes ending in two odd-weight halves at tick 2g.

    With primitive=True, count just the starts of full spatial period 2m.
    For these, the target condition is the first spatial period loss at 2g.
    With first=True, require the loss to be the first binary visit after time zero.
    """
    if type(m) is not int or m < 1:
        raise ValueError("use a positive half-width")
    if modulus is not None and (type(modulus) is not int or modulus < 1):
        raise ValueError("use a positive modulus")
    strip = height_profiles(g)
    x, swap, pairs = _opposed(_bits(strip), 7)
    terms = _first_terms(strip.label, pairs) if first else {None: 1}
    divisors = _odd_divisors(m) if primitive else [(1, 1)]
    total = sum(sign*c*_count(x, swap, m//d, modulus, vertices)
                for d, sign in divisors for vertices, c in terms.items())
    return total if modulus is None else total % modulus


if __name__ == '__main__':
    for info, g in chain(graphs(), extra_graphs()):
        x, swap = opposed(g.determinize())
        y = preserving(x, swap)
        print(info[0], len(x.label), len(y.label), path_bound(y, 12))
