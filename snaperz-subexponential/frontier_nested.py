"""Nested Q returns on (12t+7+d,3,8), d in {0,4}.

The proof follows all head-one branches on independent nonnegative integer
parameters. Only after a polynomial degree bound has been proved do four
literal paths fix the weight polynomial. See frontier-corners.md.
"""

from dataclasses import dataclass
from functools import cache

from frontier_affine import (
    BranchFailure, Guards, HeadBranches, Linear, ONE, Path, flat_path, linear_row,
)
from snaperz import sweep


def literal_q(b, a, c):
    """First positive Q return. Used on bounded inputs only."""
    x = (1, 1, b, 1, a, c, 1)
    elapsed = visits = returns = 0
    while True:
        visits += int(x[-1] == 1)
        elapsed += 1
        x = sweep(x)
        returns += int(x[0] == 1)
        if x[0] == x[1] == x[3] == x[6] == 1 and x[2] > 0:
            return x[1:], (elapsed, visits, returns)


def require(condition):
    if not condition:
        raise BranchFailure("nested Q identity failed")


def entrance(d):
    x = linear_row(1, Linear(12, 7+d), 1, 3, 8, 1)
    moves = (
        (38, ONE, None),
        (8, Linear(3, -2+d//4), (0, 0, -4, 0, 4, 0)),
        (69, ONE, None),
        (16, Linear(4, -3+d//4), (-3, 0, 0, 0, 3, 0)),
        (97+4*d, ONE, None),
    )
    for i, (length, q, delta) in enumerate(moves):
        g = Guards()
        if delta is not None:
            x = tuple(Linear(v.a, v.b, drift) for v, drift in zip(x, delta))
        end, _, _ = g.walk(x, length, allow_first=i == 0)
        require(g.threshold(q) <= 3)
        if delta is None:
            x = end
        else:
            require(tuple(a+h for a, h in zip(x, delta)) == end)
            x = tuple(v.plug(q) for v in x)
    require(x == linear_row(1, 2, Linear(12, -2), 3, 17, d))


@dataclass(frozen=True, slots=True)
class Form:
    """j, k, z are independent nonnegative variables, b is the intercept."""
    j: int = 0
    k: int = 0
    z: int = 0
    b: int = 0

    def __add__(self, y):
        if isinstance(y, int):
            return Form(self.j, self.k, self.z, self.b+y)
        return Form(self.j+y.j, self.k+y.k, self.z+y.z, self.b+y.b)

    def __sub__(self, y):
        return self + (-y)

    def swap(self):
        return Form(self.k, self.j, self.z, self.b)


class Orthant(HeadBranches):
    zero = Form()

    def small(self, x, k):
        require(min(x.j, x.k, x.z, x.b) >= 0)
        if x.b >= k:
            return None
        require(not (x.j or x.k or x.z))
        return x.b


def row(*values):
    return tuple(Form(b=x) if isinstance(x, int) else x for x in values)


def transfer(source, target, base, *, swap=False):
    """Prove a transfer in 8*(j+base) steps, or 8*(k+base) with swap."""
    if swap:
        source = tuple(a.swap() for a in source)
        target = tuple(a.swap() for a in target)
    start, expected = [], []
    for a, b in zip(source, target):
        drift = b.j-a.j
        require(a.z == b.z == 0 and a.k == b.k and b.b-a.b == base*drift)
        # z motifs have run, j now counts motifs remaining after this one.
        # The original first variable equals j+z+1-base.
        u = Form(a.j, a.k, b.j, a.b+a.j*(1-base))
        start.append(u)
        expected.append(u+drift)
    end, _, _ = Orthant().walk(tuple(start), 8)
    require(end == tuple(expected))


def bridge(source, target, length, prefix, variable):
    """The bridge takes length+8*j steps in the variable chart."""
    g = Orthant()
    if not variable:
        require(g.walk(source, length)[0] == target)
        return
    x = g.walk(source, prefix)[0]
    # The run at j=1 suggests a drift. transfer proves it for every j.
    y = g.walk(tuple(Form(k=a.k, b=a.b+a.j) for a in x), 8)[0]
    require(all(a.k == b.k and not b.j and not b.z for a, b in zip(x, y)))
    after = tuple(Form(b.b-a.b, a.k, 0, a.b) for a, b in zip(x, y))
    transfer(x, after, 0)
    require(g.walk(after, length-prefix)[0] == target)


def outer(d, start):
    """Prove X(j,k) -> X(j+1,k-1) for k>=4. Split j=0, j=1, j>=2."""
    variable = start == 2
    four_j = Form(j=4*int(variable), b=4*start)
    four_k = Form(k=4, b=16)
    x = row(1, four_j+2, four_k-2, 3, 17, d)
    y = row(1, four_j+2, 6, 3, four_k+9, d)
    w = row(1, 17, 1, 5+d, four_j+6, four_k-9)
    p = row(1, four_k+5, 1, 5+d, four_j+6, 3)
    end = row(1, four_j+6, four_k-6, 3, 17, d)
    transfer(x, y, 2, swap=True)
    bridge(y, w, 62+2*d+8*start, 30, variable)
    transfer(w, p, 1, swap=True)
    bridge(p, end, 86+2*d+8*start, 34, variable)


@cache
def nested_path(d):
    if d not in (0, 4):
        raise ValueError("nested ray requires d=0 or d=4")
    entrance(d)
    for start in range(3):
        outer(d, start)
    # From X(0,3t) the outer transition runs 3t-3 times.
    residual = flat_path(linear_row(1, Linear(12, -10), 10, 3, 17, d),
                         allow_first=False)
    require(residual.lower <= 3)
    end = linear_row(1, Linear(12, 7+d), 1, 2, 9, 1)
    require(residual.endpoint == end)
    # The entrance and residual have degree <=2. The outer path sums
    # bivariate quadratics on j+k=3t, giving a polynomial of degree <=3.
    values = []
    for t in range(3, 7):
        z, weights = literal_q(12*t+7+d, 3, 8)
        require(z == tuple(x.at(t) for x in end))
        values.append(weights)
    return Path(3, end, 3, tuple(values), residual.steps)
