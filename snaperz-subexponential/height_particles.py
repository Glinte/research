"""Drifting height columns and level crossings for the contact conjugator."""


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


def clip(h):
    """One inverse update with one subtracted from every positive output."""
    return tuple(max(0, b-1 if a == b+1 else a-1 if b == c+1 else b)
                 for a, b, c in zip(h[-1:]+h[:-1], h, h[1:]+h[:1]))


def clip_lift(a):
    """Advance a lift, shift left, and subtract one with floor zero."""
    n = len(a)
    k = a.index(0)
    z = [0]*n
    for i in range(k+1-n, k):
        x = a[i]
        if x:
            z[i] = min(z[i-1], x-1) if a[i+1] < x else x-(z[i-1] == x)
    return tuple(z)


def _lifetimes(h, step):
    if not h or min(h) != 0 or any(a > b+1 for a, b in zip(h, h[1:]+h[:1])):
        raise ValueError('expected normalized heights with unit downward steps')
    a = [0]*len(h)
    while any(h):
        for i, x in enumerate(h):
            a[i] += x > 0
        h = step(h)
    return tuple(a)


def crossings(h):
    """Contact conjugator on heights, from lifetimes under clip."""
    return _lifetimes(h, clip)


def undo_crossings(a):
    """Inverse conjugator, without constructing larger lifted periods."""
    return _lifetimes(a, clip_lift)
