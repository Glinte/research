"""One odd pile under two decreasing sweeps, with a root split-time certificate."""

from dataclasses import dataclass

from fuss_sweep import sweep
from orbit_lift_diagonal import encode
from snaperz import sweep as ordinary
from unimodal_kernel_classification import QUIET_435, stream


def expand(w):
    return tuple(a for x in w for a in (x, x))


def parse(p):
    """Split an odd position word as doubled prefix, odd particle, doubled suffix."""
    if len(p) % 2 == 0:
        raise ValueError('odd mass required')
    i = next((i for i in range(0, len(p)-1, 2) if p[i] != p[i+1]), len(p)-1)
    if p[i+1::2] != p[i+2::2]:
        raise ValueError('more than one odd pile')
    return p[:i:2], p[i], p[i+1::2]


def emit(w, x, z):
    return expand(w)+(x,)+expand(z)


def _guard(z, left, out):
    """Run F_2 on z with prescribed preceding input and output."""
    u = [out]
    for j, a in enumerate(z):
        d = a-left
        if d > 2:
            u.append(a)
        elif d == 2 or (j+1 < len(z) and z[j+1] == a):
            u.append(u[-1])
        else:
            u.append(a+1)
        left = a
    return tuple(u[1:])


def split_step(w, y, z):
    """Return one or three unpaired positions and the entire new word.

    Inputs have the form produced by parse, with w[-1] <= y < z[0]
    whenever those entries exist. Positions in z are absolute.
    """
    next_w = sweep(w, 2) if w else ()
    if w and w[-1] == y:
        a = (y if len(w) == 1 or y > w[-2]+2 else next_w[-2])
        tail = (y+1,)+_guard(z, y, y+1)
        return (a,), emit(next_w[:-1], a, tail)
    h = y-w[-1] if w else None
    if z and z[0] == y+1:
        a = next_w[-1] if h in (1, 2) else y
        copies = next((j for j, v in enumerate(z) if v != y+1), len(z))
        tail = _guard(z[copies:], y+1, y+2)
        return ((a, y+1, y+2),
                expand(next_w)+(a,)*(2*copies-1)+(y+1, y+2)+expand(tail))
    a = y+1 if h == 1 else next_w[-1] if h == 2 else y
    tail = _guard(z, y-1, y-1)
    return (a,), emit(next_w, a, tail)


@dataclass(frozen=True)
class Split:
    contact: int
    releases: int
    odd: tuple

    @property
    def step(self):
        return self.contact+self.releases+1


def root(n):
    """Decreasing sweep time 1+2*step is the first such phase with three odd piles."""
    if type(n) is not int or n < 3 or n % 2 == 0:
        raise ValueError('odd width at least three required')
    d = n-1
    if d % 4:
        gap = 2
    elif d % 8:
        gap = 6
    elif d % 16:
        gap = 16
    else:
        gap = 436
    if n == 17:
        released = 8
    elif n % 32 == 17:
        released = 12
    else:
        released = 1+(d//2-1) % 4
    y = d-2*released
    a = y-8 if n % 16 in (13, 15) else y
    return Split(n-2+gap//2, released, (a, y+1, y+2))


def certificate():
    """Certify the uniform right boundary calculation at every odd width."""
    tile = (1,)*16
    for _ in range(435):
        tile = ordinary(tile)
        assert not tile[-1]
    assert tile == QUIET_435
    prefix, block = tile*6, tile*2
    for _ in range(502-435):
        out, a = stream(0, prefix)
        assert out[0] == 0
        prefix = out[1:]
        block, b = stream(a, block)
        assert b == a
    assert (len(prefix), len(block)) == (29, 32)
    for d in range(2, 176, 2):
        test = root(d+1)
        # Find D from O_d and also test its residue formula.
        x = (1,)*d
        for gap in range(1, 437):
            x = ordinary(x)
            if x[-1]:
                break
        assert x[-1] and test.contact == d-1+gap//2
        w = encode(ordinary(x), 2)
        m = d//2
        for j in range(test.releases):
            r = m-1-j
            if d >= 144:
                assert r >= 1 and w[r-1] >= d-40
            finish = r == 0 or w[r] > w[r-1]+2
            assert finish == (j == test.releases-1)
            y = w[r]
            w = sweep(w, 2)
        if r:
            if d >= 144:
                assert w[r-1] >= d-40
            if y-w[r-1] <= 2:
                w = sweep(w, 2)
                if d >= 144:
                    assert w[r-1] >= d-40
                a = w[r-1]
            else:
                a = y
        else:
            a = y
        assert test.odd == (a, y+1, y+2)
    return True


if __name__ == '__main__':
    print(certificate())


def _passage(w, target):
    """First time the F_2 last position reaches target. Literal cycle cost."""
    initial = w
    steps = 0
    while w[-1] != target:
        w = sweep(w, 2)
        steps += 1
        if w == initial:
            return None
    return steps, w


def first(w, y, c=None, passage=_passage):
    """Find the first split and its three positions, or return None for no split.

    The first time is counted in double sweeps from the supplied state.
    Only the first position c of the paired tail is needed. Use None for
    an empty tail. The optional F_2 oracle must return (time, endpoint)
    at the first given last position, or None if that never occurs.
    """
    t = 0
    if not w:
        return (1, (y, y+1, y+2)) if c == y+1 else None
    while w[-1] < y:
        h = y-w[-1]
        if c == y+1:
            a = sweep(w, 2)[-1] if h <= 2 else y
            return t+1, (a, y+1, y+2)
        if h >= 3:
            hit = passage(w, y-2)
            if hit is None:
                return None
            delay, w = hit
            t += delay
        w = sweep(w, 2)
        t += 1
        y = y+1 if h == 1 else w[-1]

    while w:
        t += 1
        if len(w) == 1:
            return t+1, (y, y+1, y+2)
        v = sweep(w, 2)[:-1]
        if y > w[-2]+2:
            a = y if y > v[-1]+2 else sweep(v, 2)[-1]
            return t+1, (a, y+1, y+2)
        w, y = v, v[-1]
    raise ArithmeticError('empty descent')
