"""One polynomial for all Catalan fixed-point counts at a supplied period."""

from collections import Counter, defaultdict
from functools import lru_cache

from periodic_contact_transfer import canonical_frontier, contact_heights
from short_cycle_count import column_choices


def minima_word(orbit):
    """The invariant Catalan word obtained from minima of all prefix surpluses."""
    n = len(orbit[0])
    minima = [n] * n
    for x in orbit:
        h = 0
        for i, a in enumerate(x):
            h += a - 1
            minima[i] = min(minima[i], h)
    return tuple(1 + h - minima[i - 1] for i, h in enumerate(minima))


def split(orbit):
    """Factor an augmented word at exactly the cells permanently empty."""
    code = minima_word(orbit) + (0,)
    word = orbit[0] + (0,)
    start = 0
    for i, m in enumerate(code, 1):
        if not m:
            block = word[start:i]
            yield block, 1 + sum(block) - len(block)
            start = i


@lru_cache(maxsize=None)
def graph(period):
    """Time-rotation quotient with edge label one plus the change in cut minimum."""
    if type(period) is not int or period < 1:
        raise ValueError("positive period required")
    root = ((0,) * period, (-1,) * period)
    index = {root: 0}
    vertices = [root]
    rows = []
    pred = defaultdict(set)
    for i, (f, e) in enumerate(vertices):
        b = contact_heights(f)[0]
        row = Counter()
        for g, r, a in column_choices(period, f, e):
            m = a + b - contact_heights(g)[0]
            key = canonical_frontier(g, r)
            if key not in index:
                index[key] = len(vertices)
                vertices.append(key)
            j = index[key]
            assert 0 <= m <= period and (m == 0) == (j == 0)
            row[j, m] += 1
            pred[j].add(i)
        rows.append(row)
    # Keep only vertices on paths from the root back to the root.
    todo = [0]
    useful = {0}
    for v in todo:
        for i in pred[v] - useful:
            useful.add(i)
            todo.append(i)
    order = sorted(useful)
    rank = {i: k for k, i in enumerate(order)}
    return tuple(tuple((rank[j], m, count) for (j, m), count in rows[i].items()
                       if j in useful) for i in order)


def coefficients(width, period):
    """Direct weighted paths to a first deficit, truncated at width."""
    if type(width) is not int or width < 0:
        raise ValueError("nonnegative width required")
    rows = graph(period)
    result = []
    layer = {(0, 0): 1}
    for _ in range(width + 1):
        nxt = defaultdict(int)
        for (i, h), count in layer.items():
            for j, m, w in rows[i]:
                nxt[j, h + m - 1] += w * count
        result.append(nxt.pop((0, -1), 0))
        layer = nxt
    return result


def _traces(rows):
    """Trace polynomials of powers 1 through D, with m marking normalized mass."""
    d = len(rows)
    traces = [Counter() for _ in range(d + 1)]
    for start in range(d):
        layer = {(start, 0): 1}
        for k in range(1, d + 1):
            nxt = defaultdict(int)
            for (i, b), weight in layer.items():
                for j, m, w in rows[i]:
                    nxt[j, b + m] += weight * w
            for (i, b), weight in nxt.items():
                if i == start:
                    traces[k][b] += weight
            layer = nxt
    return traces


@lru_cache(maxsize=None)
def polynomial(period):
    """Sparse terms (i,j,c) of P(z,Y), meaning c*z^i*Y^j, P(z,F(z))=0."""
    rows = graph(period)
    traces = _traces(rows)
    terms = [(0, 1, 1)]
    det = [{0: 1}]
    for k in range(1, len(rows) + 1):
        row = Counter()
        for i in range(1, k + 1):
            for a, v in traces[i].items():
                for b, w in det[k - i].items():
                    row[a + b] -= v * w
        assert all(not c % k for c in row.values())
        det.append({m: c // k for m, c in row.items() if c})
        for m, c in det[-1].items():
            assert m + 1 >= k
            terms.append((m, m + 1 - k, c))
    return tuple(sorted(terms))


def _mul(a, b, mod):
    out = Counter()
    for (i, j), c in a.items():
        for (u, v), d in b.items():
            out[i + u, j + v] += c * d
    return {k: v % mod for k, v in out.items() if v % mod}


@lru_cache(maxsize=None)
def _diagonal(period, prime):
    """Fixed denominator multipliers for one base-prime digit step."""
    from math import comb
    den = Counter()
    num = Counter()
    # Q(z,y)=P(z,1+y), denominator Q(zy,y)/y, numerator y Q_y(zy,y).
    for i, j, c in polynomial(period):
        for k in range(j + 1):
            v = c * comb(j, k)
            den[i, i + k - 1] += v
            if k:
                num[i, i + k] += k * v
    den = {k: v % prime for k, v in den.items() if v % prime}
    num = {k: v % prime for k, v in num.items() if v % prime}
    assert den[0, 0] == 1 and all(min(k) >= 0 for k in den)
    factor = {(0, 0): 1}
    for _ in range(prime - 1):
        factor = _mul(factor, den, prime)
    return num, factor


def residue(width, period, prime):
    """Number of states fixed by the supplied power, modulo a small prime."""
    from math import isqrt
    if type(width) is not int or width < 0:
        raise ValueError("nonnegative width required")
    if type(prime) is not int or prime < 2 or any(
            prime % i == 0 for i in range(2, isqrt(prime) + 1)):
        raise ValueError("prime modulus required")
    num, factor = _diagonal(period, prime)
    if not width:
        return 1
    while width and num:
        width, digit = divmod(width, prime)
        product = _mul(num, factor, prime)
        num = {(i // prime, j // prime): c for (i, j), c in product.items()
               if i % prime == j % prime == digit}
    return num.get((0, 0), 0)
