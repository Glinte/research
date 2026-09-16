"""Independent checker for weighted arithmetic return certificates.

Uses only integer inequalities, linear Diophantine equations and rational
polynomial arithmetic. Imports neither the discovery code nor its symbolic
interpreter. No sample mass, orbit enumeration or floor-bound selection is
used. A coordinate (a,b,d) denotes a*q+b+d*j.
"""

import argparse
from fractions import Fraction
import json
from math import gcd


def require(condition, message):
    if not condition:
        raise ValueError(message)


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y))


def times(x, n):
    return tuple(a * n for a in x)


def const(n):
    return (0, n, 0)


def at_index(x, index):
    a, b, d = x
    return (a + d * index[0], b + d * index[1], 0)


def nonnegative_affine(a, b, low, high):
    return a * low + b >= 0 and (
        a >= 0 if high is None else a * high + b >= 0)


def bezout(a, b):
    """Return x,y with a*x+b*y=gcd(a,b)."""
    r, s, x, u, y, v = abs(a), abs(b), 1, 0, 0, 1
    while s:
        t = r // s
        r, s, x, u, y, v = s, r - t * s, u, x - t * u, v, y - t * v
    return x * (1 if a >= 0 else -1), y * (1 if b >= 0 else -1)


def feasible_parameter(inequalities):
    """Does some integer t satisfy every a*t+b>=0?"""
    low = high = None
    for a, b in inequalities:
        if a > 0:
            bound = -(b // a)
            low = bound if low is None else max(low, bound)
        elif a < 0:
            bound = b // (-a)
            high = bound if high is None else min(high, bound)
        elif b < 0:
            return False
    return low is None or high is None or low <= high


def has_integer_solution(equations, low, high, j_low, j_high):
    """Solve a*q+b*j+c=0 subject to q bounds and affine bounds on j.

    Rank two gives a unique rational point; rank one gives a Bezout
    parameterization and integer interval; rank zero needs only bounds.
    """
    rows = []
    for a, b, c in equations:
        if a == b == 0:
            if c:
                return False
        else:
            rows.append((a, b, c))

    def valid(q, j):
        return (q >= low and (high is None or q <= high)
                and j_low[0] * q + j_low[1] <= j
                <= j_high[0] * q + j_high[1]
                and all(a * q + b * j + c == 0 for a, b, c in rows))

    if not rows:
        inequalities = [(1, -low),
                        (j_high[0] - j_low[0], j_high[1] - j_low[1])]
        if high is not None:
            inequalities.append((-1, high))
        return feasible_parameter(inequalities)

    a, b, c = rows[0]
    for d, e, f in rows[1:]:
        det = a * e - b * d
        if det:
            q, j = Fraction(b * f - c * e, det), Fraction(c * d - a * f, det)
            return q.denominator == j.denominator == 1 and valid(int(q), int(j))
        if a * f != c * d or b * f != c * e:
            return False

    divisor = gcd(a, b)
    if c % divisor:
        return False
    x, y = bezout(a, b)
    q0, j0 = -c // divisor * x, -c // divisor * y
    dq, dj = b // divisor, -a // divisor
    inequalities = [(dq, q0 - low),
                    (dj - j_low[0] * dq, j0 - j_low[0] * q0 - j_low[1]),
                    (j_high[0] * dq - dj, j_high[0] * q0 + j_high[1] - j0)]
    if high is not None:
        inequalities.append((-dq, high - q0))
    return feasible_parameter(inequalities)


class Checker:
    def __init__(self, low, high, limit=(0, 0)):
        self.low, self.high, self.limit = low, high, tuple(limit)
        require(nonnegative_affine(*self.limit, low, high), "negative loop limit")

    def ge(self, x, value=0):
        a, b, d = x
        if d < 0:
            a += d * self.limit[0]
            b += d * self.limit[1]
        return nonnegative_affine(a, b - value, self.low, self.high)

    def equal(self, x, y):
        difference = plus(x, times(y, -1))
        return self.ge(difference) and self.ge(times(difference, -1))

    def states_equal(self, x, y):
        return len(x) == len(y) and all(self.equal(a, b) for a, b in zip(x, y))

    def sweep(self, x):
        x = list(x)
        for i in range(len(x) - 1):
            a, b = x[i:i + 2]
            if self.equal(a, const(0)):
                continue
            if self.equal(a, const(1)):
                x[i], x[i + 1] = plus(b, const(1)), const(0)
            else:
                require(self.ge(a, 2), "gate branch is not uniform on the domain")
                x[i], x[i + 1] = plus(a, const(-1)), plus(b, const(1))
        return tuple(x)

    def inject(self, x, steps):
        require(x and self.ge(steps), "invalid injection count")
        cutoff = len(x) - 1
        if self.ge(steps, cutoff):
            count = cutoff
        else:
            count = steps[0] * self.low + steps[1]
            require(0 <= count < cutoff and self.equal(steps, const(count)),
                    "injection branch is not uniform on the domain")
        for _ in range(count):
            x = self.sweep((plus(x[0], const(1)),) + x[1:])
        return x[:-1] + (plus(x[-1], plus(steps, const(-count))),)

    def step(self, y):
        require(len(y) >= 2 and all(self.ge(a) for a in y), "invalid section state")
        u, c, *z = y
        tail = (const(0),) + self.sweep(z)
        return (c,) + self.sweep(self.inject(tail, u)), plus(u, const(2))

    def hits_root(self, state, root, first=(0, 0), last=(0, 0)):
        differences = [plus(a, times(b, -1)) for a, b in zip(state, root)]
        return has_integer_solution([(a, d, b) for a, b, d in differences],
                                    self.low, self.high, first, last)


def poly_affine(pair):
    return (Fraction(pair[1]), Fraction(pair[0]), Fraction(0))


def poly_product(x, y):
    full = [Fraction(0)] * 5
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            full[i + j] += a * b
    require(not any(full[3:]), "certificate exceeds quadratic degree")
    return tuple(full[:3])


def verify(data):
    require(data["format"] == "weighted-return-certificate-v1", "unknown format")
    width, modulus, residue = data["width"], data["modulus"], data["residue"]
    low, high = data["quotient_min"], data["quotient_max"]
    require(width >= 3 and modulus > 0 and 0 <= residue < modulus, "invalid parameters")
    require(low >= 0 and (high is None or high >= low), "empty parameter domain")
    require(modulus * low + residue >= width, "mass below certified range")
    ordinary = Checker(low, high)
    root = ((modulus, residue - 2, 0),) + (const(0),) * (width - 2)
    state = root
    total = (Fraction(0),) * 3
    c0, c1, c2 = data["period_coefficients"]
    expected = (Fraction(c0), c1 - Fraction(c2, 2), Fraction(c2, 2))
    blocks = data["blocks"]
    require(bool(blocks), "empty certificate")
    midpoint = data.get("midpoint")
    midpoint_checked = False
    for position, block in enumerate(blocks):
        if block["kind"] == "single":
            start = tuple(tuple(a) + (0,) for a in block["state"])
            require(ordinary.states_equal(state, start), "single entry mismatch")
            state, weight = ordinary.step(start)
            require(ordinary.equal(weight, tuple(block["weight"]) + (0,)),
                    "single weight mismatch")
            if midpoint is not None and position == midpoint["block_index"]:
                offset = midpoint["offset"]
                require(all(c % 2 == 0 for c in (c0, c1, c2)), "period is not uniformly even")
                require(isinstance(offset, int) and offset >= 0 and
                        ordinary.ge(weight, offset + 1), "midpoint outside single block")
                require(plus(total, (Fraction(offset), 0, 0)) == times(expected, Fraction(1, 2)),
                        "midpoint elapsed time mismatch")
                physical = (plus(start[0], const(2)), const(0)) + start[1:]
                for _ in range(offset):
                    physical = ordinary.sweep(physical)
                target = tuple(tuple(a) + (0,) for a in midpoint["state"])
                require(ordinary.states_equal(physical, target), "midpoint state mismatch")
                midpoint_checked = True
            duration = poly_affine(weight[:2])
        elif block["kind"] == "repeat":
            limit = tuple(block["repetitions"])
            require(ordinary.ge(limit + (0,), 1), "nonpositive repetitions")
            ray = Checker(low, high, limit)
            prefixes = [tuple(tuple(a) for a in p) for p in block["prefixes"]]
            require(bool(prefixes) and all(len(p) == width - 1 for p in prefixes),
                    "invalid loop body dimensions")
            start = prefixes[0]
            require(ordinary.states_equal(state, tuple(at_index(a, (0, 1)) for a in start)),
                    "repeat entry mismatch")
            current, weight = start, const(0)
            for prefix in prefixes:
                require(ray.states_equal(current, prefix), "loop prefix mismatch")
                require(not ray.hits_root(prefix, root, (0, 1), limit),
                        "early root inside repeated block")
                current, w = ray.step(current)
                weight = plus(weight, w)
            shifted = tuple(plus(a, const(a[2])) for a in start)
            require(ray.states_equal(current, shifted), "loop displacement mismatch")
            require(ray.equal(weight, tuple(block["weight"])), "loop weight mismatch")
            state = tuple(at_index(a, (limit[0], limit[1] + 1)) for a in start)
            repetitions = poly_affine(limit)
            duration = plus(poly_product(repetitions, poly_affine(weight[:2])),
                            times(poly_product(repetitions, plus(repetitions, (1, 0, 0))),
                                  Fraction(weight[2], 2)))
        else:
            raise ValueError("unknown block kind")
        total = plus(total, duration)
        if position + 1 < len(blocks):
            require(not ordinary.hits_root(state, root), "early root at block boundary")
        else:
            require(ordinary.states_equal(state, root), "final state is not root")
    require(total == expected, "period polynomial mismatch")
    require(midpoint is None or midpoint_checked, "midpoint block not checked")
    return {"verified": True, "width": width, "modulus": modulus, "residue": residue,
            "quotient_min": low, "quotient_max": high, "blocks": len(blocks),
            "primitive_period_coefficients": [c0, c1, c2],
            "midpoint_verified": midpoint_checked}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate")
    args = parser.parse_args()
    with open(args.certificate) as source:
        print(json.dumps(verify(json.load(source)), sort_keys=True))
