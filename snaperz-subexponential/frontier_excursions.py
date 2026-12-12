"""Primitive laps for selected drifting contacts beyond the first exit."""

from functools import cache

from frontier_affine import (
    BranchFailure, Guards, Linear, ONE, Path, ZERO, add_weights, linear_row,
)
from frontier_rotation import Count, _visits, step


class CodeGuards(Guards):
    def inverse(self, x):
        row = list(x)
        for i in reversed(range(len(row)-1)):
            a, b = row[i:i+2]
            if self.small(a, 1) == 0:
                continue
            if self.small(b, 1) == 0:
                row[i], row[i+1] = ONE, a-1
            else:
                row[i], row[i+1] = a+1, b-1
        return tuple(row)

    def triangle(self, w):
        y = ()
        for a in reversed(w):
            y = (a,) + self.inverse(y)
        return y

    def untriangle(self, y):
        w = []
        while y:
            w.append(y[0])
            y = self.sweep(y[1:])
        return tuple(w)

    def code_step(self, w):
        tail = self.triangle(w[1:])
        visits = int(self.small(self.inverse(tail)[-1], 2) == 1)
        y, extra = self.inject((ZERO,) + tail, w[0]+1)
        return (y[0]-1,) + self.untriangle(self.sweep(y[1:])), visits+extra


# Each triple (h,u,v) means h individual section steps followed by
# u*t+v copies of one motif of length 3*m/2. Each row ends with two steps.
BLOCKS = {
    (4, 0): ((6, 1, -3), (28, 2, -6), (27, 2, -6), (27, 1, -4)),
    (4, 1): (
        (6, 1, -3), (37, 2, -5), (21, 2, -7), (33, 2, -6),
        (21, 2, -5), (21, 2, -7), (33, 2, -7), (36, 2, -6),
        (24, 2, -8), (33, 2, -7), (30, 2, -8), (33, 2, -8),
        (33, 2, -7), (24, 2, -8), (27, 2, -7), (24, 2, -8),
        (33, 2, -7), (24, 2, -8), (27, 2, -7), (21, 2, -6),
        (24, 2, -6), (21, 2, -6), (27, 2, -5), (21, 2, -7),
        (27, 2, -6), (24, 2, -8), (27, 2, -8), (33, 2, -7),
        (24, 2, -8), (27, 2, -7), (30, 2, -8), (21, 2, -6),
        (24, 2, -7), (27, 2, -7), (27, 2, -6), (24, 2, -7),
        (21, 2, -6), (33, 2, -6), (27, 2, -6), (21, 2, -5),
        (21, 2, -6), (27, 2, -6), (21, 2, -6), (36, 1, -4),
    ),
    (4, 2): (
        (6, 1, -2), (22, 2, -6), (21, 2, -7), (21, 2, -6),
        (24, 2, -7), (21, 2, -8), (21, 2, -7), (24, 2, -8),
        (21, 2, -7), (21, 2, -6), (24, 2, -7), (21, 2, -6),
        (21, 1, -4),
    ),
    (4, 3): (
        (6, 1, -2), (28, 2, -5), (27, 2, -4), (21, 2, -5),
        (33, 2, -5), (27, 2, -4), (21, 2, -5), (27, 2, -5),
        (33, 1, -4),
    ),
    (6, 2): (
        (9, 1, -3), (40, 2, -7), (42, 2, -8), (42, 2, -8),
        (42, 2, -8), (42, 2, -7), (42, 1, -4),
    ),
}


def source(m, a):
    return (2, a, 0, a-2) + (a,)*(m-2)


def positive(x, q):
    end = x.plug(q-1)
    return min(x.a, end.a) >= 0 and min(x.at(5), end.at(5)) > 0


def avoid_root(w, root, q):
    diff = tuple(a-b for a, b in zip(w, root))
    for x in diff:
        if positive(x, q) or positive(ZERO-x, q):
            return
    for x in diff:
        for y in diff:
            s = x+y
            if s.a == s.c == 0 and s.b:
                return
    raise BranchFailure("intermediate root not excluded")


def segment(w, root, length, q, first, samples):
    if q != ONE:
        g = CodeGuards()
        y = w
        for _ in range(length):
            y, _ = g.code_step(y)
        drift = tuple(a.b-b.b for a, b in zip(y, w))
        w = tuple(Linear(v.a, v.b, d) for v, d in zip(w, drift))
    y = w
    g, clock, visits = CodeGuards(), ZERO, 0
    for i in range(length):
        if i or not first:
            avoid_root(y, root, q)
        clock = clock + y[0] + 2
        y, extra = g.code_step(y)
        visits += extra
    if g.threshold(q) > 5:
        raise BranchFailure("guard threshold exceeds five")
    add_weights(samples, q, clock, visits, length)
    if q == ONE:
        return y
    if any(x+x.c != z for x, z in zip(w, y)):
        raise BranchFailure("motif failed translation")
    return tuple(x.plug(q) for x in w)


@cache
def certificate(m, residue):
    blocks = BLOCKS[m, residue]
    w = root = linear_row(*source(m, Linear(4, residue)))
    samples = [[0]*3 for _ in range(3)]
    length = 3*m//2
    for i, (h, u, v) in enumerate(blocks):
        w = segment(w, root, h, ONE, i == 0, samples)
        w = segment(w, root, length, Linear(u, v), False, samples)
    w = segment(w, root, 2, ONE, False, samples)
    if w != root:
        raise BranchFailure("certificate does not close")
    return Path(5, root, 0, tuple(map(tuple, samples)), 2*len(blocks)+1)


def count(m, a):
    """Count from (1,)+decode(source(m,a))."""
    if (type(m) is not int or type(a) is not int or a < 2
            or (m, a % 4) not in BLOCKS):
        raise ValueError("require a>=2 and either m=4 or m=6 with a=2 mod 4")
    t, residue = divmod(a, 4)
    if t >= 5:
        _, weights = certificate(m, residue).evaluate(t)
        return Count(*weights, "drift")
    w = root = source(m, a)
    elapsed = ones = returns = 0
    while True:
        elapsed += w[0]+2
        ones += _visits(w)
        returns += 1
        w = step(w)
        if w == root:
            return Count(elapsed, ones, returns, "drift")
