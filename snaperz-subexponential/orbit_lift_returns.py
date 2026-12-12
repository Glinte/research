"""Finite transfers for binary returns of aligned critical rings.

See orbit-lift-returns.md. Vertices list chronological positions of
units sent by one box. Edges go from the sending box to its left
neighbor. Each edge stores the final binary digit at that neighbor.
The initial digit is the first position of the target vertex.
"""

from collections import Counter

from fuss_sweep import inverse
from orbit_lift_flow import send


def transfer(w, e):
    """Feed departures w into a box with initial bit e for 2*len(w) ticks.

    Return its departures and final bit if this is a balanced edge.
    The input is a sorted list with 0<=w[j]<=2*j+1.
    """
    t = 2*len(w)
    x = (0, 1, 3+e)+tuple(5+j for j in w)
    y = inverse(x, 2)
    f = y[-1]-3-t
    if f not in (0, 1):
        return None
    v = tuple(j-3 for j in y[2:-1])
    if any(a > 2*j+1 for j, a in enumerate(v)):
        return None
    return v, f


def _extend(arrivals, e):
    box = 1-e, e
    result = [box[0]]
    for a in arrivals:
        box = send(box, a)
        result.append(box[0])
    return tuple(result)


def _profiles(r):
    """Include every length-2r output history possible on a binary ring."""
    rows = {()}
    for _ in range(2*r):
        rows = {_extend(w, e) for w in rows for e in (0, 1)}
    for w in rows:
        if sum(w) == r:
            v = tuple(i for i, a in enumerate(w) for _ in range(a))
            if all(a <= 2*j+1 for j, a in enumerate(v)):
                yield v


def components(graph):
    """Return all strongly connected vertex sets containing a closed walk."""
    reverse = {w: [] for w in graph}
    for v, edges in graph.items():
        for w, _ in edges:
            reverse[w].append(v)
    order, seen = [], set()
    for start in graph:
        stack = [(start, False)]
        while stack:
            w, done = stack.pop()
            if done:
                order.append(w)
            elif w not in seen:
                seen.add(w)
                stack.append((w, True))
                stack.extend((v, False) for v, _ in graph[w] if v not in seen)
    seen.clear()
    while order:
        w = order.pop()
        if w in seen:
            continue
        seen.add(w)
        vertices, stack = {w}, [w]
        while stack:
            for v in reverse[stack.pop()]:
                if v not in seen:
                    seen.add(v)
                    vertices.add(v)
                    stack.append(v)
        if len(vertices) > 1 or any(v == w for v, _ in graph[w]):
            yield vertices


def restrict(graph, vertices):
    return {w: [(v, f) for v, f in graph[w] if v in vertices] for w in vertices}


def return_graph(r):
    """Balanced return transfer with only edges lying on closed walks."""
    if type(r) is not int or r < 1:
        raise ValueError("positive half-duration required")
    vertices = set(_profiles(r))
    graph = {w: [edge for e in (0, 1)
                 if (edge := transfer(w, e)) is not None and edge[0] in vertices]
             for w in vertices}
    return {w: row for s in components(graph)
            for w, row in restrict(graph, s).items()}


def _determinant(graph):
    """Coefficients of det(I-zA) by Newton identities and sparse products."""
    rows = {w: {w: 1} for w in graph}
    coeff, traces = [1], [0]
    for k in range(1, len(graph)+1):
        trace = 0
        for w, row in rows.items():
            next_row = {}
            for v, count in row.items():
                for j, _ in graph[v]:
                    next_row[j] = next_row.get(j, 0)+count
            trace += next_row.get(w, 0)
            rows[w] = next_row
        traces.append(trace)
        amount = sum(coeff[k-i]*traces[i] for i in range(1, k+1))
        if amount % k:
            raise ArithmeticError("nonintegral characteristic coefficient")
        coeff.append(-amount//k)
    while len(coeff) > 1 and not coeff[-1]:
        coeff.pop()
    return tuple(coeff)


def first_series(r):
    """Signed determinant powers for the first-return count at time 2r.

    A pair (D, a) contributes -a*z*D'(z)/D(z) to the generating
    function indexed by the labelled number of boxes d >= 1.
    """
    graph = return_graph(r)
    if r == 1:  # the only closed walk is the all-one bit source
        return {}
    sets = {frozenset(graph): 1}
    for k in range(1, r):
        for vertices, multiplicity in tuple(sets.items()):
            if multiplicity:
                part = frozenset(w for w in vertices if w[k] >= 2*k)
                if part:
                    sets[part] = sets.get(part, 0)-multiplicity
    result = Counter()
    for vertices, multiplicity in sets.items():
        if not multiplicity:
            continue
        sub = restrict(graph, vertices)
        for s in components(sub):
            result[_determinant(restrict(sub, s))] += multiplicity
    return {p: m for p, m in result.items() if m}


def _trace(coeff, d, modulus):
    """Coefficient at d in -z*D'/D via powering modulo the reciprocal."""
    degree = len(coeff)-1
    if not degree:
        return 0

    def reduce_int(x):
        return x if modulus is None else x % modulus

    def mul(a, b):
        work = [0]*(len(a)+len(b)-1)
        for i, v in enumerate(a):
            for j, w in enumerate(b):
                work[i+j] += v*w
        while len(work) > degree:
            value = work.pop()
            for j in range(degree):
                work[-1-j] -= value*coeff[j+1]
        return [reduce_int(x) for x in work]

    traces = [degree]
    for k in range(1, degree):
        amount = k*coeff[k]+sum(coeff[i]*traces[k-i] for i in range(1, k))
        traces.append(reduce_int(-amount))
    power, factor = [1], [0, 1]
    while d:
        if d % 2:
            power = mul(power, factor)
        d //= 2
        if d:
            factor = mul(factor, factor)
    return reduce_int(sum(a*b for a, b in zip(power, traces)))


def first_count(d, duration, modulus=None):
    """Count labelled binary sources whose first positive return has this duration."""
    if type(d) is not int or d < 1 or type(duration) is not int or duration < 1:
        raise ValueError("positive box count and duration required")
    if modulus is not None and (type(modulus) is not int or modulus < 1):
        raise ValueError("positive modulus required")
    if duration % 2:
        total = 2 if duration == 1 else 0
    else:
        total = sum(m*_trace(coeff, d, modulus)
                    for coeff, m in first_series(duration//2).items())
    return total if modulus is None else total % modulus
