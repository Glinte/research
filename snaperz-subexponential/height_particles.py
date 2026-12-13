"""Odd height columns and the cyclic two-step position sweep."""

from itertools import groupby


def positions(row):
    """Expand site occupancies into weakly increasing particle positions."""
    return tuple(i for i, count in enumerate(row) for _ in range(count))


def occupancy(n, particles):
    """Fold a periodic list of particle positions into n sites."""
    row = [0]*n
    for p in particles:
        row[p % n] += 1
    return tuple(row)


def height(row):
    """The unique normalized odd column for a balanced occupancy row."""
    a = [0]
    for x in row:
        a.append(a[-1]+2*x-1)
    if a.pop() or not a or min(row) < 0:
        raise ValueError('expected a balanced nonempty row')
    low = min(a)
    return tuple(x-low for x in a)


def differences(a):
    """Read 1 plus the step of a cyclic height column."""
    return tuple(1+y-x for x, y in zip(a, a[1:]+a[:1]))


def previous(e):
    """Use H on differences, allowing a constant drift over a lap."""
    j = next((i for i, x in enumerate(e) if x != 1), None)
    if j is None:
        raise ValueError('a constant height has no predecessor')
    f = [0]*len(e)
    for i in range(j, j-len(e), -1):
        f[i] = e[i+1]+f[i+1] if e[i] == 1 else -int(e[i] >= 2)
    return tuple(x+y-z for x, y, z in zip(e[1:]+e[:1], f[1:]+f[:1], f))


def via_heights(row):
    """Apply H twice in the moving reference frame of the particles."""
    e = previous(previous(tuple(2*x for x in row)))
    return tuple(x//2 for x in e[-2:]+e[:-2])


def sweep(row):
    """One cyclic F_2. The alternating rows have no starting gap."""
    w = positions(row)
    n = len(row)
    if not w or n < 2*len(w):
        raise ValueError('expected at least two sites per particle')
    start = next((i for i, x in enumerate(w)
                  if x + (0 if i else n) > w[i-1]+2), None)
    if start is None:
        raise ValueError('alternating row')
    w = w[start:]+tuple(x+n for x in w[:start])
    out = [w[0]]
    for i in range(1, len(w)):
        d = w[i]-w[i-1]
        if d > 2:
            out.append(w[i])
        elif d == 2 or (i+1 < len(w) and w[i+1] == w[i]):
            out.append(out[-1])
        else:
            out.append(w[i]+1)
    return occupancy(n, out)


def inverses(row):
    """All same-length preimages under the cyclic sweep."""
    piles = [(x, sum(1 for _ in block)) for x, block in groupby(positions(row))]
    n = len(row)
    if not piles or n < 2*sum(row):
        raise ValueError('expected at least two sites per particle')
    following = piles[1:]+[(piles[0][0]+n, piles[0][1])]
    for initial in (0, 1):
        b = initial
        w = []
        for (x, count), (y, _) in zip(piles, following):
            a = x-b
            b = int(y <= a+2*count)
            w.extend(min(a+2*i, y-b) for i in range(count))
        if b == initial:
            yield occupancy(n, w)
