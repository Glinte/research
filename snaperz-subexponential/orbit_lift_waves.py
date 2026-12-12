"""Reflect travelling critical rings and enumerate the steep directions.

See orbit-lift-waves.md.  A positive spatial displacement is to the right.
The enumerator accepts a time and displacement, with no ring width input.
"""

from itertools import combinations, product
from math import lcm

from ring_dynamics import occupancy, ring_inverse
from ring_parking import parking


def _parameters(p, r):
    if type(p) is not int or p < 1 or type(r) is not int:
        raise ValueError("positive time and integer displacement required")


def _primitive(x):
    for n in range(1, len(x)+1):
        if len(x) % n == 0 and x[:n]*(len(x)//n) == x:
            return x[:n]


def _right(x, r):
    r %= len(x)
    return x[-r:]+x[:-r]


def _offsets(x):
    """For each particle rank i modulo n, record site minus i."""
    answer = [None]*len(x)
    for j, (a, h) in enumerate(zip(x, parking(x)['odometer'])):
        for i in range(j+h-a+1, j+h+1):
            answer[i % len(x)] = j-i
    return tuple(answer)


def reflect(x, p, r):
    """Return the reflected primitive row and one valid wave relation.

    Verify the supplied F^p x = right_shift(r, x) directly.  Time here
    scales with p itself.  The returned relation need not be primitive.
    """
    _parameters(p, r)
    x = occupancy(x)
    n = len(x)
    if sum(x) != n or max(x) == 1:
        raise ValueError("a nonconstant critical word is required")
    offsets, y = [], x
    for _ in range(p):
        offsets.append(_offsets(y))
        y = ring_inverse(y)
    if y != _right(x, r):
        raise ValueError("supplied wave relation does not hold")
    size = p if r == p else lcm(n, p)
    z = [0]*size
    for i in range(size):
        k, t = divmod(i, p)
        site = i+offsets[t][(i-r*k) % n]
        z[site % size] += 1
    if r == p:
        return _primitive(tuple(z)), lcm(n, p), 0
    return _primitive(tuple(z)), abs(r-p), r if r > p else -r


def _vectors(n, budget):
    """All n-tuples with nonnegative entries and total at most budget."""
    for bars in combinations(range(n+budget), n):
        yield tuple(b-a-1 for a, b in zip((-1,)+bars, bars))


def _cycles(vertices, step):
    """Report each directed cycle once in a partial functional graph."""
    done = set()
    for start in vertices:
        if start in done:
            continue
        path, pos = [], {}
        z = start
        while z is not None and z not in pos and z not in done:
            pos[z] = len(path)
            path.append(z)
            z = step(z)
        if z in pos:
            yield path[pos[z]:]
        done.update(path)


def _fast(a, k, right):
    """Strictly faster than one site per tick, k<=a/2 if right."""
    size = a+k
    budget = 3*a if right else 4*a

    def step(w):
        s = w[-2*k-1:] if right else w[:2*k+1]
        for _ in range(k):
            s = ring_inverse(s)
        new = (s[k],)+w[:-1] if right else w[1:]+(s[k],)
        return new if sum(new) <= budget else None

    for cycle in _cycles(_vectors(size, budget), step):
        if right:
            cycle.reverse()
        word = tuple(w[0] for w in cycle)
        if sum(word) == len(word) and max(word) > 1:
            yield from (_right(word, j) for j in range(len(word)))


def _cost(x, y):
    return sum(b+(a if not b else 0)-int(a > 0) for a, b in zip(x, y))


def _column(x, y):
    """Next left-moving column, disallowing the all-positive continuation."""
    p = len(x)
    base = tuple(int(not a) if b else max(a-1, 0) for a, b in zip(x, y))
    if not any(base):
        return (0,)*p
    # A positive base fixes the positivity at the following time.
    i = next(i for i, a in enumerate(base) if a)
    z = [1]*p
    for j in range(i+1, i+p+1):
        t = j % p
        z[(t+1) % p] = base[t]+(y[t] if z[t] else 0)
    return tuple(z)


def _left_endpoint(p):
    def step(pair):
        x, y = pair
        z = _column(x, y)
        if sum(z) <= 2*p and _cost(y, z) == p:
            return y, z
        return None

    cols = list(_vectors(p, 2*p))
    pairs = ((u, v) for u, v in product(cols, repeat=2) if _cost(u, v) == p)
    for cycle in _cycles(pairs, step):
        word = tuple(y[0] for x, y in cycle)
        if sum(word) == len(word) and max(word) > 1:
            yield from (_right(word, j) for j in range(len(word)))


def _spatial(p):
    rows = (x for x in _vectors(p, p) if sum(x) == p and max(x) > 1)
    for cycle in _cycles(rows, ring_inverse):
        for x in cycle:
            if max(x) > 1:
                yield reflect(x, len(cycle), 0)[0]


def catalogue(p, r):
    """All nonconstant critical labelled waves, primitive spatial widths.

    Requires r/p <= -1 or r/p >= 1/2. Rotations with distinct labelled
    coordinates are included.  No height or spatial-period cap is needed.
    """
    _parameters(p, r)
    if -p < r and 2*r < p:
        raise ValueError("direction inside the open cone")
    if p == r:
        return tuple(sorted(set(_spatial(p))))
    dual = r > 0 and (r < p or r-p < p)
    k, d = (abs(r-p), r if r > p else -r) if dual else (p, r)
    stream = _left_endpoint(k) if d == -k else _fast(abs(d), k, d > 0)
    return tuple(sorted({reflect(x, k, d)[0] if dual else _primitive(x)
                         for x in stream}))
